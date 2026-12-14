"""List of recently opened files, in a normal dialog.

Replaces a dropdown menu on the toolbar button: on some Wayland sessions that popup
opens and accepts clicks but is never drawn, so the history looked empty. A dialog
window always renders.
"""
from __future__ import annotations

from pathlib import Path
from typing import List, Optional

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QLabel, QListWidget, QListWidgetItem, QPushButton, QVBoxLayout,
)

from . import recent_items as RM

KEY = "files"


class RecentFilesDialog(QDialog):
    def __init__(self, parent=None, recent: Optional[List[str]] = None):
        super().__init__(parent)
        self.setWindowTitle("Recent files")
        self.setModal(True)
        self.setMinimumSize(460, 300)
        lay = QVBoxLayout(self)

        self.label = QLabel("Recently opened — double-click to open:")
        lay.addWidget(self.label)
        self.list = QListWidget()
        lay.addWidget(self.list)
        self.empty_label = QLabel("No recent files yet.")
        lay.addWidget(self.empty_label)

        self.clear_btn = QPushButton("Clear recent")
        self.clear_btn.clicked.connect(self._on_clear)
        lay.addWidget(self.clear_btn)

        self.buttons = QDialogButtonBox(QDialogButtonBox.Open | QDialogButtonBox.Cancel)
        self.buttons.accepted.connect(self._accept_selected)
        self.buttons.rejected.connect(self.reject)
        lay.addWidget(self.buttons)

        self.list.itemDoubleClicked.connect(lambda _i: self._accept_selected())
        self.list.itemActivated.connect(lambda _i: self._accept_selected())
        self.list.currentItemChanged.connect(lambda *_: self._sync_open())

        self.set_recent(recent if recent is not None else RM.recent(KEY))

    def set_recent(self, paths: List[str]) -> None:
        self.list.clear()
        for p in paths:
            path = Path(p)
            item = QListWidgetItem(f"{path.name}    —    {path.parent}")
            item.setData(Qt.UserRole, p)
            item.setToolTip(p)
            self.list.addItem(item)
        if paths:
            self.list.setCurrentRow(0)
        has = bool(paths)
        self.label.setVisible(has)
        self.list.setVisible(has)
        self.clear_btn.setVisible(has)
        self.empty_label.setVisible(not has)
        self._sync_open()

    def selected_path(self) -> str:
        item = self.list.currentItem()
        return item.data(Qt.UserRole) if item is not None else ""

    def _sync_open(self) -> None:
        self.buttons.button(QDialogButtonBox.Open).setEnabled(bool(self.selected_path()))

    def _accept_selected(self) -> None:
        if self.selected_path():
            self.accept()

    def _on_clear(self) -> None:
        RM.clear_recent(KEY)
        self.set_recent([])
