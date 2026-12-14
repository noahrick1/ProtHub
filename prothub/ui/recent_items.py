"""Small "most recently used" lists (recently opened files, recently fetched
PDB IDs) -- pure UI state, so persisted the same way file_dialogs.py
remembers a dialog's last folder: QSettings (see prothub/settings.py's module
docstring for why that split exists and not this JSON store).

Each list is capped and newest-first; re-adding an item already present
moves it to the front instead of duplicating it.
"""
from __future__ import annotations

import json
from typing import Any, List

from PySide6.QtCore import QSettings

_DEFAULT_LIMIT = 10


def _decode(raw: Any) -> List[str]:
    """A stored value back into a list of strings, whatever shape QSettings
    returned it in. The INI backend does not round-trip a list reliably: a
    one-item list comes back as a bare string, and an empty list is written as
    ``@Invalid()`` and read back as ``None`` -- so a naive ``list(value)`` splits
    ``"3QAK"`` into ``3, Q, A, K`` or raises on ``None``. Values are therefore
    stored as a JSON string; the other shapes are accepted for histories written
    by earlier versions.
    """
    if raw is None or raw == "":
        return []
    if isinstance(raw, str):
        text = raw.strip()
        if text.startswith("["):
            try:
                raw = json.loads(text)
            except ValueError:
                raw = [raw]
        else:
            raw = [raw]
    try:
        items = [str(v) for v in raw]
    except TypeError:
        return []
    # A single character is never a file path or a PDB ID: it is what the
    # bare-string split described above left behind, so drop it.
    return [v for v in items if len(v) > 1]


def _store(key: str, items: List[str]) -> None:
    QSettings().setValue(f"recent/{key}", json.dumps(items))


def recent(key: str) -> List[str]:
    """The stored list for ``key``, newest first. Never raises."""
    return _decode(QSettings().value(f"recent/{key}", ""))


def add_recent(key: str, value: str, limit: int = _DEFAULT_LIMIT) -> List[str]:
    """Move ``value`` to the front of ``key``'s list (inserting it if new),
    capped at ``limit`` entries. Returns the updated list."""
    items = [v for v in recent(key) if v != value]
    items.insert(0, value)
    items = items[:limit]
    _store(key, items)
    return items


def remove_recent(key: str, value: str) -> List[str]:
    """Drop ``value`` from ``key``'s list (e.g. a file that no longer
    exists), if present. Returns the updated list."""
    items = [v for v in recent(key) if v != value]
    _store(key, items)
    return items


def clear_recent(key: str) -> None:
    _store(key, [])
