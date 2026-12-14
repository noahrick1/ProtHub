"""Prompt for a PDB ID, with the recently loaded IDs listed right in the dialog.

The same history is also reachable from the toolbar button's dropdown arrow, but
a popup menu behind a small arrow is easy to miss (and popups are the least
reliable widget on Wayland); a list inside the prompt is always visible.
"""
from __future__ import annotations

from typing import List, Optional

from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QLabel, QLineEdit, QListWidget, QPushButton, QVBoxLayout,
)

from . import recent_items as RM

KEY = "pdb_ids"


class PdbIdDialog(QDialog):
    def __init__(self, parent=None, recent: Optional[List[str]] = None):
        super().__init__(parent)
        self.setWindowTitle("Load from PDB ID")
        self.setModal(True)
        self.setMinimumWidth(340)
        lay = QVBoxLayout(self)

        lay.addWidget(QLabel("PDB ID:"))
        self.edit = QLineEdit()
        self.edit.setPlaceholderText("e.g. 1UBQ")
        lay.addWidget(self.edit)

        self.recent_label = QLabel("Recently loaded — click to fill, double-click to load:")
        lay.addWidget(self.recent_label)
        self.recent_list = QListWidget()
        self.recent_list.setMinimumHeight(150)
        lay.addWidget(self.recent_list)
        self.empty_label = QLabel("No recent IDs yet.")
        lay.addWidget(self.empty_label)

        self.clear_btn = QPushButton("Clear recent")
        self.clear_btn.clicked.connect(self._on_clear)
        lay.addWidget(self.clear_btn)

        self.buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        lay.addWidget(self.buttons)

        self.recent_list.currentTextChanged.connect(self._on_pick)
        self.recent_list.itemDoubleClicked.connect(lambda _item: self.accept())
        self.recent_list.itemActivated.connect(lambda _item: self.accept())     # Enter on a row
        self.edit.textChanged.connect(self._sync_ok)
        self.edit.returnPressed.connect(self._accept_if_filled)

        self.set_recent(recent if recent is not None else RM.recent(KEY))
        self._sync_ok()
        self.edit.setFocus()

    def set_recent(self, items: List[str]) -> None:
        self.recent_list.clear()
        self.recent_list.addItems(items)
        has = bool(items)
        self.recent_label.setVisible(has)
        self.recent_list.setVisible(has)
        self.clear_btn.setVisible(has)
        self.empty_label.setVisible(not has)

    def pdb_id(self) -> str:
        return self.edit.text().strip()

    def _on_pick(self, text: str) -> None:
        if text:
            self.edit.setText(text)

    def _on_clear(self) -> None:
        RM.clear_recent(KEY)
        self.set_recent([])

    def _sync_ok(self) -> None:
        self.buttons.button(QDialogButtonBox.Ok).setEnabled(bool(self.pdb_id()))

    def _accept_if_filled(self) -> None:
        if self.pdb_id():
            self.accept()
