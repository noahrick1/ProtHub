"""A non-modal window for the deposited entry's own report -- what the file
says about itself beyond the coordinates (declared errors, incomplete
ligands, alternate locations, insertion codes, resolution/method, deposited
ligands, and more; see :mod:`prothub.core.structure_report`).

Its own top-level window rather than embedded in the Tools dock: the findings
table and the construct-sequence trim checkboxes both want more room than the
340px-minimum side dock can give them. Non-modal -- shown with ``.show()``,
never ``.exec()`` -- so the 3D viewer stays interactive while a finding's
residues are highlighted there, same reasoning that moved Hydration off a
modal dialog (M48).
"""
from __future__ import annotations

from typing import List, Optional

from PySide6.QtCore import Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

# Muted enough to read as emphasis rather than alarm, and distinguishable in
# both light and dark palettes -- shared with prothub.core.structure_report's
# own severity ordering.
_SEVERITY_COLOURS = {"error": "#b3261e", "warning": "#8a6d00", "info": "#5f6368"}


class StructureReportWindow(QDialog):
    """Shown with ``.show()``, never ``.exec()`` -- see module docstring.
    Owned/reused by StructureRepairController (created once, then shown/
    raised and repopulated on each "Structure report…" click) rather than
    rebuilt from scratch every time."""

    rescanRequested = Signal()
    trimRequested = Signal()
    selectionChanged = Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Structure report")
        self.resize(820, 680)
        lay = QVBoxLayout(self)

        intro = QLabel(
            "What the deposited entry records about itself — notes from the "
            "people who solved it, which the coordinates alone cannot tell "
            "you: declared errors, incomplete ligands, alternate locations, "
            "insertion codes, resolution/method, deposited ligands, and "
            "more. Findings are only shown while they still apply to the "
            "loaded structure.")
        intro.setWordWrap(True)
        lay.addWidget(intro)

        row = QHBoxLayout()
        rescan_btn = QPushButton("Rescan")
        rescan_btn.clicked.connect(self.rescanRequested.emit)
        row.addWidget(rescan_btn)
        row.addStretch(1)
        lay.addLayout(row)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setStyleSheet(f"color: {_SEVERITY_COLOURS['warning']};")
        self.status.setVisible(False)
        lay.addWidget(self.status)

        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Severity", "Category", "Finding"])
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setWordWrap(True)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self.table.itemSelectionChanged.connect(self.selectionChanged.emit)
        lay.addWidget(self.table, 1)

        self.parts_box = QGroupBox("Construct sequence")
        parts_lay = QVBoxLayout(self.parts_box)
        note = QLabel(
            "Tags, cloning artifacts or fused-in proteins rather than part "
            "of the protein itself — from the deposited header, or from "
            "residues that do not align to the reference sequence.")
        note.setWordWrap(True)
        parts_lay.addWidget(note)
        self._trim_boxes: list = []
        self.trim_btn = QPushButton("Trim selected")
        self.trim_btn.setEnabled(False)
        self.trim_btn.clicked.connect(self.trimRequested.emit)
        parts_lay.addWidget(self.trim_btn)
        self.parts_box.setVisible(False)
        lay.addWidget(self.parts_box)

    def set_findings(self, rows) -> None:
        """rows: list of (severity, category, message) -- plain strings, no
        core.structure_report import here."""
        self.table.setRowCount(len(rows))
        for i, (severity, category, message) in enumerate(rows):
            sev_item = QTableWidgetItem(severity.capitalize())
            sev_item.setForeground(QColor(_SEVERITY_COLOURS.get(severity, "#5f6368")))
            self.table.setItem(i, 0, sev_item)
            self.table.setItem(i, 1, QTableWidgetItem(category.replace("_", " ")))
            self.table.setItem(i, 2, QTableWidgetItem(message))
        self.table.resizeRowsToContents()

    def current_index(self) -> Optional[int]:
        row = self.table.currentRow()
        return row if row >= 0 else None

    def set_status(self, text: str) -> None:
        self.status.setText(text)
        self.status.setVisible(bool(text))

    def set_parts(self, entries) -> None:
        """entries: list of (label, tooltip, default_checked) -- rebuilt
        fresh each scan, always just before the Trim selected button."""
        layout = self.parts_box.layout()
        for box in self._trim_boxes:
            box.deleteLater()
        self._trim_boxes = []
        insert_at = layout.count() - 1
        for label, tooltip, checked in entries:
            box = QCheckBox(label)
            box.setChecked(checked)
            if tooltip:
                box.setToolTip(tooltip)
            layout.insertWidget(insert_at, box)
            insert_at += 1
            self._trim_boxes.append(box)
        self.parts_box.setVisible(bool(entries))
        self.trim_btn.setEnabled(bool(entries))

    def checked_parts(self) -> List[int]:
        return [i for i, box in enumerate(self._trim_boxes) if box.isChecked()]
