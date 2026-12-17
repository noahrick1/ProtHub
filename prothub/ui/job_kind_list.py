"""The Jobs tab's job-kind list: one row per kind, with a download button for kinds that run in a container.

A kind that needs a container image is only usable once that image is on the connected resource, so the row
shows it: an image that is there is a normal, selectable entry; one that is not is dark grey, cannot be
selected, and has a **Download** button (a running download shows its progress instead); a downloaded one
shows its size and a **Delete** button. Which images are on
the resource is decided by the caller (``HpcController`` lists the resource's container folder when it
connects) and pushed in through :meth:`JobKindList.set_container_states`; this widget knows nothing about
containers beyond "this kind needs one" and the four states below. Kinds that need no image (the generic
container job, a NAMD folder export) are always selectable.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtWidgets import (
    QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QPushButton, QToolButton, QVBoxLayout, QWidget,
)

# Container states a row can be in (the strings image_pull reports); None means "not known yet".
READY, MISSING, PULLING, FAILED = "ready", "missing", "pulling", "failed"

_GREY = "#6d6f74"       # the theme's disabled-text colour
_ROW_H = 30             # every row, with or without a button, so the list never clips one


class _Row(QWidget):
    def __init__(self, key: str, label: str, tooltip: str, needs_container: bool, available: bool):
        super().__init__()
        self.key, self.needs_container, self.available = key, needs_container, available
        self.base_tooltip = tooltip
        self.state: Optional[str] = None      # what the last apply() put the row in
        self.setObjectName("jobKindRow")
        # transparent, so the list's selection highlight shows through the row
        self.setStyleSheet("#jobKindRow, #jobKindRow QLabel { background: transparent; }")
        self.setFixedHeight(_ROW_H)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 0, 6, 0)
        self.name = QLabel(label)
        lay.addWidget(self.name, 1)
        self.status = QLabel("")
        self.status.setStyleSheet(f"color: {_GREY};")
        lay.addWidget(self.status)
        self.button = QPushButton("Download")
        self.button.setVisible(needs_container)
        self.button.setFixedHeight(22)
        self.button.setStyleSheet("padding: 0px 10px;")
        lay.addWidget(self.button)
        self.selectable = available
        self.grey = not available
        self.selected = False
        self._paint()

    def _paint(self) -> None:
        # grey = locked; white = the selected row (the theme's selected-text colour does not reach a row widget)
        self.name.setStyleSheet(f"color: {_GREY};" if self.grey else ("color: white;" if self.selected else ""))

    def apply(self, state: Optional[str], detail: str, can_download: bool, unknown_reason: str,
              folder: str = "") -> None:
        """Put the row in `state` (None = not known). Returns nothing; read `selectable`/`grey` after."""
        if not self.available:
            return                              # unavailable kinds stay disabled whatever the resource has
        if not self.needs_container:
            self.selectable, self.grey = True, False
            self._paint()
            return
        tip = self.base_tooltip
        self.state = state
        where = f"the resource's container folder ({folder})" if folder else "the resource"
        if state is None:
            self.selectable, self.grey = True, False
            self.status.setText("")
            self.button.setVisible(True)
            self.button.setText("Download")
            self.button.setEnabled(False)
            self.button.setToolTip(unknown_reason or "Connect to a resource to download this container.")
        elif state == READY:
            self.selectable, self.grey = True, False
            self.status.setText(detail)           # the image's size
            self.button.setVisible(True)
            self.button.setText("Delete")
            self.button.setEnabled(can_download)
            self.button.setToolTip(f"Delete this container from {where}. It can be downloaded again."
                                   if can_download else (unknown_reason or "Connect to the resource first."))
        elif state == PULLING:
            self.selectable, self.grey = False, True
            self.status.setText("downloading…")
            self.button.setVisible(False)
            tip = f"{tip}\nDownloading: {detail}" if detail else f"{tip}\nDownloading…"
        else:                                   # MISSING / FAILED
            self.selectable, self.grey = False, True
            self.status.setText("failed" if state == FAILED else "")
            self.button.setVisible(True)
            self.button.setText("Retry" if state == FAILED else "Download")
            self.button.setEnabled(can_download)
            self.button.setToolTip(f"Download this container to {where}." if can_download
                                   else (unknown_reason or "Connect to a resource to download this container."))
            if state == FAILED and detail:
                tip = f"{tip}\nLast download failed: {detail}"
        self.setToolTip(tip)
        self._paint()


class JobKindList(QWidget):
    kindChanged = Signal(str)            # the selected job-kind key
    downloadRequested = Signal(str)      # a row's Download button was pressed
    deleteRequested = Signal(str)        # a downloaded row's Delete button was pressed
    refreshRequested = Signal()          # re-check which containers the resource has

    def __init__(self, parent=None):
        super().__init__(parent)
        self._rows: Dict[str, _Row] = {}
        self._items: Dict[str, QListWidgetItem] = {}
        # The kind the user last chose. A kind whose container is missing on the current resource falls back
        # to another one; this remembers the choice so it comes back when a resource that has it is selected.
        self._preferred = ""
        self._moving = False            # True while the list changes the selection itself (not the user)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        head = QHBoxLayout()
        head.addWidget(QLabel("Job kind:"))
        head.addStretch(1)
        self.refresh_btn = QToolButton()
        self.refresh_btn.setText("↻")
        self.refresh_btn.setFixedSize(26, 22)
        self.refresh_btn.setStyleSheet("padding: 0px;")
        self.refresh_btn.setToolTip("Check which containers are on the resource.")
        self.refresh_btn.clicked.connect(lambda: self.refreshRequested.emit())
        head.addWidget(self.refresh_btn)
        lay.addLayout(head)
        self.folder_label = QLabel("")
        self.folder_label.setWordWrap(True)
        self.folder_label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.folder_label.setStyleSheet(f"color: {_GREY};")
        self.folder_label.setVisible(False)
        lay.addWidget(self.folder_label)
        self.list = QListWidget()
        self.list.setSelectionMode(QListWidget.SingleSelection)
        # the app theme pads every list item by 4 px, which would squeeze the row widget inside it
        self.list.setStyleSheet("QListWidget::item { padding: 0px; }")
        self.list.currentItemChanged.connect(self._on_current_changed)
        lay.addWidget(self.list)

    # ------------------------------------------------------------------ build
    def set_kinds(self, kinds: List[Tuple[str, str, str, bool, bool]], current: str = "") -> None:
        """``[(key, label, tooltip, needs_container, available), ...]`` in display order."""
        self.list.blockSignals(True)
        self.list.clear()
        self._rows, self._items = {}, {}
        for key, label, tooltip, needs_container, available in kinds:
            row = _Row(key, label, tooltip, needs_container, available)
            row.setToolTip(tooltip)
            row.button.clicked.connect(lambda _c=False, k=key: self._on_row_button(k))
            item = QListWidgetItem()
            item.setSizeHint(QSize(0, _ROW_H))
            self.list.addItem(item)
            self.list.setItemWidget(item, row)
            self._rows[key], self._items[key] = row, item
            self._apply_flags(key)
        if current in self._items and self._rows[current].selectable:
            self.list.setCurrentItem(self._items[current])
        self._preferred = current if current in self._items else ""
        self.list.blockSignals(False)
        self._paint_selection()
        self._fit_height()

    def _on_row_button(self, key: str) -> None:
        """A row's one button is Delete once its image is there, Download (or Retry) otherwise."""
        (self.deleteRequested if self._rows[key].state == READY else self.downloadRequested).emit(key)

    def _fit_height(self) -> None:
        h = len(self._items) * _ROW_H + 2 * self.list.frameWidth() + 2
        self.list.setFixedHeight(max(h, _ROW_H))

    def _apply_flags(self, key: str) -> None:
        item, row = self._items[key], self._rows[key]
        flags = Qt.ItemIsEnabled
        if row.selectable:
            flags |= Qt.ItemIsSelectable
        item.setFlags(flags)

    # ------------------------------------------------------------------ state
    def set_container_states(self, states: Optional[Dict[str, Tuple[str, str]]], can_download: bool = False,
                             unknown_reason: str = "", folder: str = "") -> None:
        """Apply what the connected resource has: ``states[key] = (state, detail)`` per kind that needs a
        container, or ``None`` when nothing is known (no resource, not connected). If the selected kind
        stops being selectable, the kind the user last chose is selected if it can be, else the first
        selectable one; the user's choice returns when it becomes selectable again."""
        self.folder_label.setText(f"Container folder: {folder}" if folder else "")
        self.folder_label.setVisible(bool(folder))
        for key, row in self._rows.items():
            state, detail = (states.get(key) or (None, "")) if states is not None else (None, "")
            row.apply(state, detail, can_download, unknown_reason, folder)
            self._apply_flags(key)
        self._settle_selection()
        self._paint_selection()

    def _settle_selection(self) -> None:
        """After the rows changed: if the selected kind is no longer selectable, select the one the user last
        chose when it is, else the first selectable one; and bring the user's choice back when it has become
        selectable again (e.g. switching back to a resource that has its container)."""
        current = self.current_key()
        wanted = self._preferred
        if wanted in self._rows and self._rows[wanted].selectable and current != wanted:
            target = wanted
        elif current and self._rows[current].selectable:
            return
        else:
            target = next((k for k, r in self._rows.items() if r.selectable), "")
        self._moving = True
        try:
            if target:
                self.list.setCurrentItem(self._items[target])          # emits kindChanged
            else:
                self.list.blockSignals(True)
                self.list.clearSelection()
                self.list.setCurrentItem(None)
                self.list.blockSignals(False)
                self.kindChanged.emit("")
        finally:
            self._moving = False

    def _paint_selection(self) -> None:
        current = self.list.currentItem()
        for key, row in self._rows.items():
            row.selected = self._items[key] is current
            row._paint()

    def _on_current_changed(self, current, _previous) -> None:
        self._paint_selection()
        for key, item in self._items.items():
            if item is current:
                if not self._moving:
                    self._preferred = key
                self.kindChanged.emit(key)
                return

    # ------------------------------------------------------------------ query
    def current_key(self) -> str:
        item = self.list.currentItem()
        for key, it in self._items.items():
            if it is item:
                return key
        return ""

    def select(self, key: str) -> bool:
        """Select `key` if it exists and can be selected."""
        row = self._rows.get(key)
        if row is None or not row.selectable:
            return False
        self.list.setCurrentItem(self._items[key])
        return True

    def row_info(self, key: str) -> dict:
        """What a row currently shows (for tests and callers that want to mirror it)."""
        row = self._rows[key]
        return {"selectable": bool(self._items[key].flags() & Qt.ItemIsSelectable),
                "grey": row.grey, "button_visible": not row.button.isHidden(),
                "button_enabled": row.button.isEnabled(), "button_text": row.button.text(),
                "status": row.status.text(), "tooltip": row.toolTip()}
