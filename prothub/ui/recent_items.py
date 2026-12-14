"""Small "most recently used" lists (recently opened files, recently fetched
PDB IDs) -- pure UI state, so persisted the same way file_dialogs.py
remembers a dialog's last folder: QSettings (see prothub/settings.py's module
docstring for why that split exists and not this JSON store).

Each list is capped and newest-first; re-adding an item already present
moves it to the front instead of duplicating it.
"""
from __future__ import annotations

from typing import List

from PySide6.QtCore import QSettings

_DEFAULT_LIMIT = 10


def recent(key: str) -> List[str]:
    """The stored list for ``key``, newest first."""
    return list(QSettings().value(f"recent/{key}", []))


def add_recent(key: str, value: str, limit: int = _DEFAULT_LIMIT) -> List[str]:
    """Move ``value`` to the front of ``key``'s list (inserting it if new),
    capped at ``limit`` entries. Returns the updated list."""
    items = [v for v in recent(key) if v != value]
    items.insert(0, value)
    items = items[:limit]
    QSettings().setValue(f"recent/{key}", items)
    return items


def remove_recent(key: str, value: str) -> List[str]:
    """Drop ``value`` from ``key``'s list (e.g. a file that no longer
    exists), if present. Returns the updated list."""
    items = [v for v in recent(key) if v != value]
    QSettings().setValue(f"recent/{key}", items)
    return items


def clear_recent(key: str) -> None:
    QSettings().setValue(f"recent/{key}", [])
