"""Reversible edit commands operating on the canonical model.

Component edits are implemented as *universe reference swaps*: we never mutate a
universe in place, so undo is an exact O(1) restore of the previous object.
"""
from __future__ import annotations

from typing import List, Optional

import numpy as np

from .assembly import Assembly, Component


class Command:
    text: str = "command"
    structural: bool = False   # True if the set of components changes
    coords_only: bool = False  # True if only atom positions change (no topology)

    def do(self) -> None:
        raise NotImplementedError

    def undo(self) -> None:
        raise NotImplementedError

    def affected(self) -> List[str]:
        return []


class EditComponent(Command):
    """Replace a component's universe with an edited one.

    ``atoms_changed`` marks whether the edit can change which atoms exist or
    their order -- gap filling, mutation revert, pruning -- as opposed to an
    edit that only rewrites per-atom values in place (occupancy/beta), which
    never invalidates an attached build artifact (a PSF, say, carries no
    coordinates or PDB columns). When the atom set can have changed, every
    artifact the component has attached is either kept in sync
    (``new_artifacts``, an already-resynced ``{key: Artifact-or-None}`` map
    -- see ``prune_command`` below, the only edit that can rebuild one
    without re-running the original build tool) or detached (``None`` for
    that key), rather than carried forward silently stale.
    """

    structural = False

    def __init__(self, component: Component, new_universe, text: str, *,
                 atoms_changed: bool = True, new_artifacts: Optional[dict] = None):
        self.component = component
        self.new_universe = new_universe
        self._new_artifacts = new_artifacts or {}
        self._swap_artifacts = atoms_changed and bool(component.artifacts)
        if self._swap_artifacts:
            detached = [k for k in component.artifacts if self._new_artifacts.get(k) is None]
            if detached:
                text += " — attached artifact(s) detached, regenerate before exporting"
        self.text = text
        self._old = None
        self._old_artifacts = None

    def affected(self) -> List[str]:
        return [self.component.name]

    def do(self) -> None:
        self._old = self.component.universe
        self.component.universe = self.new_universe
        if self._swap_artifacts:
            self._old_artifacts = dict(self.component.artifacts)
            self.component.artifacts = {
                k: v for k, v in self._new_artifacts.items() if v is not None
            }

    def undo(self) -> None:
        self.component.universe = self._old
        if self._swap_artifacts:
            self.component.artifacts = self._old_artifacts


class AddComponent(Command):
    structural = True

    def __init__(self, assembly: Assembly, component: Component, text: Optional[str] = None):
        self.assembly = assembly
        self.component = component
        self.text = text or f"Load {component.name}"

    def affected(self) -> List[str]:
        return [self.component.name]

    def do(self) -> None:
        self.assembly.add(self.component)

    def undo(self) -> None:
        self.assembly.remove(self.component)


class RemoveComponent(Command):
    structural = True

    def __init__(self, assembly: Assembly, component: Component, text: Optional[str] = None):
        self.assembly = assembly
        self.component = component
        self.text = text or f"Remove {component.name}"
        self._index: Optional[int] = None

    def affected(self) -> List[str]:
        return [self.component.name]

    def do(self) -> None:
        self._index = self.assembly.components.index(self.component)
        self.assembly.remove(self.component)

    def undo(self) -> None:
        idx = self._index if self._index is not None else len(self.assembly.components)
        self.assembly.components.insert(idx, self.component)


class CoordinateSnapshot(Command):
    """Undo/redo a bulk coordinate change on one component via a full
    before/after positions snapshot, rather than a universe swap.

    For edits that already progressed the *same* universe's positions in
    place before an undo record was needed — e.g. a live-streamed
    minimization, which mutates ``comp.universe.atoms.positions`` frame by
    frame for a smooth animation and only knows it's "done" afterward, unlike
    :class:`TransformCommand` which computes its own forward transform.
    """

    structural = False
    coords_only = True

    def __init__(self, component, old_positions, new_positions, text: str):
        self.component = component
        self._old = np.asarray(old_positions, dtype=float)
        self._new = np.asarray(new_positions, dtype=float)
        self.text = text

    def affected(self) -> List[str]:
        return [self.component.name]

    def do(self) -> None:
        self.component.universe.atoms.positions = self._new

    def undo(self) -> None:
        self.component.universe.atoms.positions = self._old


class TransformCommand(Command):
    """Apply a 4x4 rigid transform to atoms in place.

    Unlike edits, this mutates coordinates directly (no universe swap). Undo
    restores an exact snapshot of the affected atoms' positions, so repeated
    do/undo cannot drift. Relies on the LIFO undo order: when this is undone,
    later commands are already undone, so the target components/indices are in
    the same state as when it was applied.
    """

    structural = False
    coords_only = True

    def __init__(self, targets, matrix, text: str):
        # targets: list of (component, indices ndarray)
        self.targets = [(c, np.asarray(idx, dtype=int)) for c, idx in targets]
        self.matrix = np.asarray(matrix, dtype=float)
        self.text = text
        self._orig = None

    def affected(self) -> List[str]:
        return [c.name for c, _ in self.targets]

    def _apply_forward(self) -> None:
        R = self.matrix[:3, :3]
        t = self.matrix[:3, 3]
        for comp, idx in self.targets:
            ag = comp.universe.atoms[idx]
            ag.positions = ag.positions @ R.T + t

    def do(self) -> None:
        if self._orig is None:  # capture originals on first application
            self._orig = [comp.universe.atoms[idx].positions.copy()
                          for comp, idx in self.targets]
        self._apply_forward()

    def undo(self) -> None:
        for (comp, idx), orig in zip(self.targets, self._orig):
            comp.universe.atoms[idx].positions = orig


class MacroCommand(Command):
    """Group several commands into one undoable unit (do in order, undo reversed).

    Each sub-command must build its state before ``do()``; ensure no two
    sub-commands edit the *same* component, since a later one's precomputed
    universe would be stale.
    """

    def __init__(self, subcommands, text: str):
        self.subs = list(subcommands)
        self.text = text
        self.structural = any(getattr(s, "structural", False) for s in self.subs)

    def do(self) -> None:
        for s in self.subs:
            s.do()

    def undo(self) -> None:
        for s in reversed(self.subs):
            s.undo()

    def affected(self) -> List[str]:
        names: List[str] = []
        for s in self.subs:
            names += s.affected()
        return names


def prune_command(
    assembly: Assembly,
    component: Component,
    keep_indices: np.ndarray,
    text: str,
) -> Command:
    """Build the right command to reduce ``component`` to ``keep_indices``.

    If nothing would remain, the whole component is removed instead.
    """
    keep = np.asarray(keep_indices, dtype=int)
    if keep.size == 0:
        return RemoveComponent(assembly, component, text=f"{text} (empties {component.name})")
    if keep.size == component.n_atoms:
        # No-op prune; still return an EditComponent for a clean, undoable record.
        pass
    new_u = component.subset_universe(keep)
    new_artifacts = {}
    if component.artifacts:
        from . import artifacts as AK
        # Registers each kind as a module-level side effect -- every kind
        # this component might actually carry needs its own explicit
        # import here (a real discovery mechanism can replace this once
        # there are enough of them to justify it).
        from prothub.builds.charmm import resync as _psf_resync  # noqa: F401
        from prothub.builds.amberff import resync as _amber_resync  # noqa: F401
        for key, artifact in component.artifacts.items():
            kind = AK.get(key)
            new_artifacts[key] = kind.resync(artifact, keep, new_u) if kind else None
    return EditComponent(component, new_u, text, new_artifacts=new_artifacts)


def keep_indices_from_drop(component: Component, drop_indices) -> np.ndarray:
    all_idx = np.arange(component.n_atoms)
    return np.setdiff1d(all_idx, np.asarray(drop_indices, dtype=int))
