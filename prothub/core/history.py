"""Undo/redo stack.

Commands are small objects with ``do()``/``undo()``. The stack is UI-agnostic;
the UI connects to :meth:`on_change` to refresh after any stack movement.
"""
from __future__ import annotations

from typing import Callable, Dict, List, Optional, Protocol

from .commands import AddComponent


class Command(Protocol):
    text: str
    structural: bool

    def do(self) -> None: ...
    def undo(self) -> None: ...
    def affected(self) -> List[str]: ...


class UndoStack:
    def __init__(self, limit: int = 200):
        self._undo: List[Command] = []
        self._undo_seq: List[int] = []
        self._redo: List[Command] = []
        self._redo_seq: List[int] = []
        self._limit = limit
        self._listeners: List[Callable[[], None]] = []
        self._push_count = 0
        # name -> the seq of the earliest command that still counts toward
        # that name's history. Reset whenever an AddComponent push puts a
        # brand-new component under that name -- so a removed-then-reloaded
        # structure never inherits the previous, unrelated component's
        # history just because the name was reused (Assembly._unique_name
        # only checks currently-live components, so reuse is routine).
        # Absent from this dict = never reset = every matching command
        # counts, the original (correct, pre-reuse) behavior. Checked only
        # in push(), never in redo()'s replay of the same do() -- redo must
        # not re-reset history for a load that was already counted once.
        self._history_floor: Dict[str, int] = {}

    # -- mutation ---------------------------------------------------------
    def push(self, cmd: Command) -> Command:
        """Run ``cmd`` and record it (clearing the redo branch)."""
        if isinstance(cmd, AddComponent):
            self._history_floor[cmd.component.name] = self._push_count
        seq = self._push_count
        self._push_count += 1
        cmd.do()
        self._undo.append(cmd)
        self._undo_seq.append(seq)
        if len(self._undo) > self._limit:
            self._undo.pop(0)
            self._undo_seq.pop(0)
        self._redo.clear()
        self._redo_seq.clear()
        self._notify()
        return cmd

    def undo(self) -> Optional[Command]:
        if not self._undo:
            return None
        cmd = self._undo.pop()
        seq = self._undo_seq.pop()
        cmd.undo()
        self._redo.append(cmd)
        self._redo_seq.append(seq)
        self._notify()
        return cmd

    def redo(self) -> Optional[Command]:
        if not self._redo:
            return None
        cmd = self._redo.pop()
        seq = self._redo_seq.pop()
        cmd.do()
        self._undo.append(cmd)
        self._undo_seq.append(seq)
        self._notify()
        return cmd

    # -- queries ----------------------------------------------------------
    def can_undo(self) -> bool:
        return bool(self._undo)

    def can_redo(self) -> bool:
        return bool(self._redo)

    def undo_text(self) -> str:
        return self._undo[-1].text if self._undo else ""

    def redo_text(self) -> str:
        return self._redo[-1].text if self._redo else ""

    def history_for(self, name: str) -> List[str]:
        """Ordered list (oldest first) of applied commands' `.text` that
        affected component `name` — used for PDB-export provenance
        comments (see prothub.core.provenance). Only the currently-applied
        stack (self._undo), not the redo branch — an undone operation
        shouldn't be claimed as "done" in an export.

        Excludes anything before `name`'s current history floor (see
        __init__) -- otherwise removing a structure and loading a fresh one
        under the identical name would inherit the old, unrelated
        component's entire history, since names can be reused the moment
        the component holding one is gone (Assembly._unique_name only
        checks currently-live components)."""
        floor = self._history_floor.get(name, -1)
        return [c.text for c, s in zip(self._undo, self._undo_seq)
                if s >= floor and name in c.affected()]

    # -- notification -----------------------------------------------------
    def on_change(self, fn: Callable[[], None]) -> None:
        self._listeners.append(fn)

    def _notify(self) -> None:
        for fn in self._listeners:
            fn()
