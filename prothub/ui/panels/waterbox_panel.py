"""Waterbox panel: solvate the currently selected structure.

Hosted as a guest section inside the Modeling tab (modeling_panel.py's
add_waterbox_section). Solvation (gmx solvate) works directly on the selected
structure's live Universe -- no PSF/prmtop is needed, which is why this lives
among Modeling's other pre-topology steps. Neutralizing is on the System
building tab instead: it needs the exact net charge, which only a built
topology knows."""
from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prothub.core import tunables as T
from prothub.ui.help_button import HelpButton
from prothub.ui.no_scroll_widgets import NoScrollDoubleSpinBox


class WaterboxPanel(QWidget):
    solvateRequested = Signal(float)             # padding Å, on the selected structure

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        # -- solvate the currently selected structure --
        hdr = QWidget()
        hlay = QHBoxLayout(hdr)
        hlay.setContentsMargins(0, 0, 0, 0)
        hlay.setSpacing(6)
        lbl = QLabel("Waterbox")
        lbl.setStyleSheet("font-weight: 600;")
        hlay.addWidget(lbl)
        hlay.addWidget(HelpButton(
            "Adds a water box (gmx solvate) to the selected structure as a "
            "new structure; undoable via Undo. Neutralizing ions are added "
            "on the System building tab once a topology exists, because "
            "only a built PSF knows the exact net charge."))
        hlay.addStretch(1)
        lay.addWidget(hdr)

        srow = QHBoxLayout()
        srow.addWidget(QLabel("Water padding:"))
        self.padding = NoScrollDoubleSpinBox()
        self.padding.setRange(1.0, 50.0); self.padding.setSingleStep(1.0)
        self.padding.setValue(T.value("solvate.padding")); self.padding.setSuffix(" Å")
        srow.addWidget(self.padding)
        srow.addStretch(1)
        lay.addLayout(srow)

        mrow = QHBoxLayout()
        mrow.addWidget(QLabel("Membrane water layer:"))
        self.membrane_layer = NoScrollDoubleSpinBox()
        self.membrane_layer.setRange(5.0, 60.0); self.membrane_layer.setSingleStep(1.0)
        self.membrane_layer.setValue(T.value("solvate.membrane_layer"))
        self.membrane_layer.setSuffix(" Å")
        self.membrane_layer.setToolTip(
            "Water above and below a membrane system, from the outermost "
            "protein/lipid atom. Used instead of the padding above when the "
            "structure contains a lipid bilayer.")
        mrow.addWidget(self.membrane_layer)
        mrow.addStretch(1)
        lay.addLayout(mrow)

        self.membrane_aware = QCheckBox("Detect membrane automatically")
        self.membrane_aware.setChecked(True)
        self.membrane_aware.setToolTip(
            "When the structure holds a lipid bilayer, solvate it as a membrane "
            "system: the box's x/y is the membrane's own periodic repeat (no "
            "lateral water band), water goes above and below only, and any "
            "water that lands in the hydrophobic core is removed (water lining "
            "a protein cavity is kept). The result is rotated so the membrane "
            "normal is Z. Untick to pad the whole structure on every side.")
        lay.addWidget(self.membrane_aware)

        solvate_btn = QPushButton("Solvate")
        solvate_btn.setToolTip(
            "Adds a water box padded this far beyond the structure in every "
            "direction (gmx solvate); a lipid bilayer is solvated above and "
            "below only (see the membrane options). Does not add ions — "
            "Neutralize on the System building tab does, after Generate PSF.")
        solvate_btn.clicked.connect(lambda: self.solvateRequested.emit(self.padding.value()))
        lay.addWidget(solvate_btn)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        lay.addStretch(1)

    def set_status(self, text: str) -> None:
        self.status.setText(text)
