"""VMD-style Representations panel for the current structure.

An ordered, editable list of the current structure's representations. Selecting
a row loads it into the editors; changing an editor updates that row live. "Add
representation" appends a new row from the editors, "Delete" removes the selected
row, and each row's checkbox toggles its visibility.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QStandardItem, QStandardItemModel
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prothub.ui.no_scroll_widgets import NoScrollComboBox, NoScrollDoubleSpinBox
from prothub.viewer.representations import COLOR_GROUPS, REP_TYPES


def _grouped_color_model(parent: QComboBox) -> QStandardItemModel:
    """A dropdown model with a bold, disabled header row per COLOR_GROUPS
    category, so the popup reads as "By chemical property" / "Solid color"
    instead of one flat list."""
    model = QStandardItemModel(parent)
    for label, options in COLOR_GROUPS:
        header = QStandardItem(label)
        header.setFlags(header.flags() & ~(Qt.ItemIsSelectable | Qt.ItemIsEnabled))
        font = header.font()
        font.setBold(True)
        header.setFont(font)
        model.appendRow(header)
        for opt in options:
            model.appendRow(QStandardItem(opt))
    return model


def _row_label(style: str, color: str, selection: str) -> str:
    sel = selection if len(selection) <= 42 else selection[:41] + "…"
    return f"{style} · {color} · {sel}"


class RepresentationPanel(QWidget):
    """Reflects and edits the RepEntry list of the current structure."""

    addRequested = Signal(str, str, str, float)          # sel, style, color, opacity
    updateRequested = Signal(str, str, str, str, float)  # id, sel, style, color, opacity
    removeRequested = Signal(str)                        # rep id
    visibilityToggled = Signal(str, bool)                # rep id, visible

    def __init__(self, parent=None):
        super().__init__(parent)
        self._rep_data: Dict[str, Tuple[str, str, str, float]] = {}
        self._loading = False

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        info = QLabel("Representations of the selected structure. "
                      "Rows use MDAnalysis selections.")
        info.setWordWrap(True)
        info.setStyleSheet("color: #9aa0a6; font-style: italic;")
        lay.addWidget(info)

        self.rep_list = QListWidget()
        self.rep_list.setMinimumHeight(110)
        self.rep_list.currentItemChanged.connect(self._on_selected)
        self.rep_list.itemChanged.connect(self._on_checked)
        lay.addWidget(self.rep_list, 1)

        lay.addWidget(QLabel("Selection:"))
        self.sel = QLineEdit()
        self.sel.setPlaceholderText("protein  |  ligands  |  ions  |  lipids  |  resname BEN")
        self.sel.editingFinished.connect(self._apply_edits)
        lay.addWidget(self.sel)

        srow = QHBoxLayout()
        self.style = NoScrollComboBox()
        self.style.addItems(REP_TYPES)
        self.color = NoScrollComboBox()
        self.color.setEditable(True)
        self.color.setModel(_grouped_color_model(self.color))
        self.opacity = NoScrollDoubleSpinBox()
        self.opacity.setRange(0.1, 1.0)
        self.opacity.setSingleStep(0.1)
        self.opacity.setValue(1.0)
        self.style.currentTextChanged.connect(self._apply_edits)
        self.color.currentTextChanged.connect(self._apply_edits)
        self.opacity.valueChanged.connect(self._apply_edits)
        srow.addWidget(QLabel("Style:"))
        srow.addWidget(self.style, 1)
        srow.addWidget(QLabel("Color:"))
        srow.addWidget(self.color, 1)
        srow.addWidget(self.opacity)
        lay.addLayout(srow)

        brow = QHBoxLayout()
        add_btn = QPushButton("Add representation")
        add_btn.clicked.connect(self._on_add)
        del_btn = QPushButton("Delete")
        del_btn.clicked.connect(self._on_delete)
        brow.addWidget(add_btn)
        brow.addWidget(del_btn)
        lay.addLayout(brow)

    # -- population --------------------------------------------------------
    def set_reps(self, entries: List[Tuple[str, str, str, str, float, bool]]) -> None:
        """entries: (rep_id, selection, style, color, opacity, visible)."""
        keep = self.current_id()
        self._rep_data = {e[0]: (e[1], e[2], e[3], e[4]) for e in entries}
        self.rep_list.blockSignals(True)
        self.rep_list.clear()
        for rid, sel, style, color, opacity, visible in entries:
            it = QListWidgetItem(_row_label(style, color, sel))
            it.setData(Qt.UserRole, rid)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if visible else Qt.Unchecked)
            self.rep_list.addItem(it)
            if rid == keep:
                self.rep_list.setCurrentItem(it)
        self.rep_list.blockSignals(False)
        if self.rep_list.currentItem() is None and self.rep_list.count():
            self.rep_list.setCurrentRow(0)
        else:
            self._load_editors(self.current_id())
        self._set_editors_enabled(self.rep_list.count() > 0)

    def select_rep(self, rep_id: str) -> None:
        for i in range(self.rep_list.count()):
            if self.rep_list.item(i).data(Qt.UserRole) == rep_id:
                self.rep_list.setCurrentRow(i)
                return

    def update_rep_row(self, rep_id: str, selection: str, style: str,
                       color: str, opacity: float, visible: bool) -> None:
        """Refresh one row's text without disturbing the editors (live edits)."""
        self._rep_data[rep_id] = (selection, style, color, opacity)
        for i in range(self.rep_list.count()):
            it = self.rep_list.item(i)
            if it.data(Qt.UserRole) == rep_id:
                self.rep_list.blockSignals(True)
                it.setText(_row_label(style, color, selection))
                it.setCheckState(Qt.Checked if visible else Qt.Unchecked)
                self.rep_list.blockSignals(False)
                return

    def current_id(self) -> Optional[str]:
        it = self.rep_list.currentItem()
        return it.data(Qt.UserRole) if it else None

    # -- internal ----------------------------------------------------------
    def _set_editors_enabled(self, on: bool) -> None:
        for w in (self.sel, self.style, self.color, self.opacity):
            w.setEnabled(on)

    def _load_editors(self, rep_id: Optional[str]) -> None:
        self._loading = True
        data = self._rep_data.get(rep_id) if rep_id else None
        if data:
            sel, style, color, opacity = data
            self.sel.setText(sel)
            self.style.setCurrentText(style)
            self.color.setCurrentText(color)
            self.opacity.setValue(float(opacity))
        self._loading = False

    def _on_selected(self, *_):
        self._load_editors(self.current_id())

    def _on_checked(self, it: QListWidgetItem) -> None:
        if self._loading:
            return
        self.visibilityToggled.emit(
            it.data(Qt.UserRole), it.checkState() == Qt.Checked)

    def _editor_values(self) -> Tuple[str, str, str, float]:
        return (self.sel.text().strip() or "all",
                self.style.currentText(),
                self.color.currentText().strip() or "element",
                float(self.opacity.value()))

    def _apply_edits(self, *_):
        if self._loading:
            return
        rid = self.current_id()
        if not rid:
            return
        sel, style, color, opacity = self._editor_values()
        self.updateRequested.emit(rid, sel, style, color, opacity)

    def _on_add(self):
        sel, style, color, opacity = self._editor_values()
        self.addRequested.emit(sel, style, color, opacity)

    def _on_delete(self):
        rid = self.current_id()
        if rid:
            self.removeRequested.emit(rid)
