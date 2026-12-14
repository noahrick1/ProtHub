"""Align panel: superpose a mobile selection onto a reference selection."""
from __future__ import annotations

from typing import List

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prothub.ui.no_scroll_widgets import NoScrollComboBox


class AlignPanel(QWidget):
    # reference_name, mobile_name, scope ("structure" | "selection"),
    # mode ("order" | "sequence")
    alignRequested = Signal(str, str, str, str)

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        intro = QLabel("Superpose (mobile → reference); pick equivalent atoms.")
        intro.setWordWrap(True)
        lay.addWidget(intro)

        mrow = QHBoxLayout()
        mrow.addWidget(QLabel("Mobile:"))
        self.mobile = NoScrollComboBox()
        mrow.addWidget(self.mobile)
        lay.addLayout(mrow)

        rrow = QHBoxLayout()
        rrow.addWidget(QLabel("Reference:"))
        self.reference = NoScrollComboBox()
        rrow.addWidget(self.reference)
        lay.addLayout(rrow)

        mode_row = QHBoxLayout()
        mode_row.addWidget(QLabel("Match by:"))
        self.mode = NoScrollComboBox()
        self.mode.addItem("Same order (equal atom counts)", "order")
        self.mode.addItem("Sequence alignment (different atom counts)", "sequence")
        # Default to sequence matching: it handles the common case (comparing
        # related structures -- mutants, trimmed constructs, loop indels)
        # without the user first having to make the two atom counts equal.
        # "Same order" stays available for the full-atom index-for-index fit.
        self.mode.setCurrentIndex(1)
        # Qt sizes a combo box to its single longest item by default -- the
        # second item alone forced this one to 279px, wider than the dock
        # ever comfortably gets. Both items stay fully readable in the
        # dropdown and via the tooltip below; only the closed-box display
        # elides.
        self.mode.setSizeAdjustPolicy(NoScrollComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.mode.setMinimumContentsLength(18)
        self.mode.setToolTip(
            "Same order: mobile and reference must have the same number of "
            "atoms, paired index-for-index (e.g. two copies of one structure).\n"
            "Sequence alignment: matches residues by sequence first (like "
            "PyMOL's align / Chimera's MatchMaker), so mobile and reference can "
            "have different residue counts — mutants, truncated constructs, "
            "loop insertions/deletions.")
        mode_row.addWidget(self.mode)
        lay.addLayout(mode_row)

        srow = QHBoxLayout()
        srow.addWidget(QLabel("Move:"))
        self.scope = NoScrollComboBox()
        self.scope.addItem("Mobile's whole structure", "structure")
        self.scope.addItem("Mobile selection only", "selection")
        srow.addWidget(self.scope)
        lay.addLayout(srow)

        self.align_btn = QPushButton("Align")
        self.align_btn.clicked.connect(self._on_align)
        lay.addWidget(self.align_btn)

        self.rmsd = QLabel("RMSD: —")
        lay.addWidget(self.rmsd)
        lay.addStretch(1)

    def set_selections(self, names: List[str]) -> None:
        for combo in (self.mobile, self.reference):
            prev = combo.currentText()
            combo.blockSignals(True)
            combo.clear()
            combo.addItems(names)
            i = combo.findText(prev)
            if i >= 0:
                combo.setCurrentIndex(i)
            combo.blockSignals(False)

    def set_rmsd(self, before: float, after: float, note: str = "") -> None:
        text = f"RMSD: {before:.2f} → {after:.2f} Å"
        if note:
            text += f" ({note})"
        self.rmsd.setText(text)

    def _on_align(self):
        mob, ref = self.mobile.currentText(), self.reference.currentText()
        if mob and ref:
            self.alignRequested.emit(ref, mob, self.scope.currentData(), self.mode.currentData())
