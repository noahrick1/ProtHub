"""Side panel: structure list."""
from __future__ import annotations

from typing import List, Optional, Tuple

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QIcon, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QToolButton,
    QVBoxLayout,
    QWidget,
)


def _psf_icon() -> QIcon:
    """Small filled dot marking a structure that carries a generated PSF."""
    pm = QPixmap(12, 12)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    p.setBrush(QColor("#2ea043"))
    p.setPen(Qt.NoPen)
    p.drawEllipse(1, 1, 10, 10)
    p.end()
    return QIcon(pm)


def _focus_icon() -> QIcon:
    """Four corner brackets ('fit view to this structure') — the usual
    fullscreen/viewfinder glyph, drawn in-code like the PSF dot above rather
    than shipped as an image asset."""
    size = 14
    pm = QPixmap(size, size)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    pen = QPen(QColor("#9aa0a6"))
    pen.setWidth(2)
    pen.setCapStyle(Qt.SquareCap)
    p.setPen(pen)
    arm = 4
    lo, hi = 1, size - 2
    for cx, cy, dx, dy in (
        (lo, lo, arm, arm), (hi, lo, -arm, arm),
        (lo, hi, arm, -arm), (hi, hi, -arm, -arm),
    ):
        p.drawLine(cx, cy, cx + dx, cy)
        p.drawLine(cx, cy, cx, cy + dy)
    p.end()
    return QIcon(pm)


class _ClickableRow(QWidget):
    """Plain container that also reports clicks on its own background (i.e.
    not on one of its interactive children), so clicking anywhere in a
    structure row selects it, the same as clicking a native list item."""
    clicked = Signal()

    def mousePressEvent(self, event) -> None:  # noqa: N802 (Qt override)
        self.clicked.emit()
        super().mousePressEvent(event)


class StructurePanel(QWidget):
    """List of loaded components with per-component visibility checkboxes
    and a "focus view" button."""

    currentChanged = Signal(str)            # component name, or "" if none
    visibilityToggled = Signal(str, bool)
    removeRequested = Signal(str)           # right-click -> Delete
    duplicateRequested = Signal(str)        # right-click -> Duplicate
    attachPsfRequested = Signal(str)        # right-click -> Attach PSF…
    attachTrajectoryRequested = Signal(str) # right-click -> Attach trajectory…
    focusRequested = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        legend = QLabel("check = visible · ● = has PSF · ⛶ = focus view · "
                        "right-click a row for more")
        legend.setWordWrap(True)
        legend.setStyleSheet("color: #9a9ea6; font-style: italic;")
        lay.addWidget(legend)

        self.list = QListWidget()
        self.list.currentItemChanged.connect(self._on_current)
        self.list.setMinimumHeight(90)
        self.list.setMaximumHeight(220)
        self.list.setContextMenuPolicy(Qt.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._context_menu)
        lay.addWidget(self.list)
        lay.addStretch(1)

    def set_components(self, items: List[Tuple[str, str, bool, bool]]) -> None:
        """items: (name, summary, visible, has_psf). Rebuilds while preserving
        selection."""
        keep = self.current_name()
        self.list.blockSignals(True)
        self.list.clear()
        for name, summary, visible, has_psf in items:
            it = QListWidgetItem()
            it.setData(Qt.UserRole, name)
            self.list.addItem(it)
            row = self._make_row(name, summary, visible, has_psf)
            it.setSizeHint(row.sizeHint())
            self.list.setItemWidget(it, row)
            if name == keep:
                self.list.setCurrentItem(it)
        # Fallback: if nothing is selected but structures exist, select the first
        # so the edit/representation panels always target something.
        if self.current_name() is None and self.list.count():
            self.list.setCurrentRow(0)
        self.list.blockSignals(False)
        self._update_row_colors()
        # Emit current in case selection changed due to rebuild.
        self.currentChanged.emit(self.current_name() or "")

    def _update_row_colors(self) -> None:
        """The name label is a child widget, not item-painted text, so the
        stylesheet's `QListWidget::item:selected { color: white }` rule
        doesn't reach it automatically — restyle it by hand on (de)selection."""
        for i in range(self.list.count()):
            it = self.list.item(i)
            row = self.list.itemWidget(it)
            label = getattr(row, "name_label", None)
            if label is not None:
                label.setStyleSheet("color: white;" if it.isSelected() else "")

    def _make_row(self, name: str, summary: str, visible: bool, has_psf: bool) -> QWidget:
        row = _ClickableRow()
        row.clicked.connect(lambda n=name: self.select(n))
        h = QHBoxLayout(row)
        h.setContentsMargins(4, 2, 4, 2)
        h.setSpacing(6)

        chk = QCheckBox()
        chk.setObjectName("structureVisibilityCheck")  # themed apart from ACCENT — see theme.py
        chk.setChecked(visible)
        chk.toggled.connect(lambda on, n=name: self.visibilityToggled.emit(n, on))
        h.addWidget(chk)

        label = QLabel(f"{name}   ({summary})")
        label.setAttribute(Qt.WA_TransparentForMouseEvents)  # clicks fall through to the row
        h.addWidget(label, 1)
        row.name_label = label  # so _update_row_colors can restyle it on (de)selection

        if has_psf:
            psf_note = (
                "Has an attached PSF — see 'Load PDB/PSF into Simulations' "
                "in the Simulations tab.")
            row.setToolTip(psf_note)
            psf_lbl = QLabel()
            psf_lbl.setPixmap(_psf_icon().pixmap(12, 12))
            psf_lbl.setAttribute(Qt.WA_TransparentForMouseEvents)
            h.addWidget(psf_lbl)

        focus_btn = QToolButton()
        focus_btn.setIcon(_focus_icon())
        focus_btn.setAutoRaise(True)
        focus_btn.setToolTip(f"Focus view on '{name}'")
        focus_btn.clicked.connect(lambda _=False, n=name: self.focusRequested.emit(n))
        h.addWidget(focus_btn)

        return row

    def select(self, name: str) -> None:
        for i in range(self.list.count()):
            it = self.list.item(i)
            if it.data(Qt.UserRole) == name:
                self.list.setCurrentItem(it)
                return

    def current_name(self) -> Optional[str]:
        it = self.list.currentItem()
        return it.data(Qt.UserRole) if it else None

    def _on_current(self, *_):
        self._update_row_colors()
        self.currentChanged.emit(self.current_name() or "")

    def _context_menu(self, pos) -> None:
        it = self.list.itemAt(pos)
        if it is None:
            return
        name = it.data(Qt.UserRole)
        self.list.setCurrentItem(it)   # right-click also selects, like a normal list
        menu = QMenu(self)
        menu.addAction("Duplicate", lambda: self.duplicateRequested.emit(name))
        menu.addSeparator()
        menu.addAction("Attach PSF…", lambda: self.attachPsfRequested.emit(name))
        menu.addAction("Attach trajectory…",
                       lambda: self.attachTrajectoryRequested.emit(name))
        menu.addSeparator()
        menu.addAction("Delete", lambda: self.removeRequested.emit(name))
        menu.exec(self.list.viewport().mapToGlobal(pos))

