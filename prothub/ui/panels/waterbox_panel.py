"""Waterbox panel: solvate and/or neutralize the currently selected structure.

Hosted as a guest section inside the Modeling tab (modeling_panel.py's
add_waterbox_section). Both actions work directly on the selected structure's
live Universe (gmx solvate for the water box; prothub.core.residue_charge +
prothub.core.ion_placement for neutralization) -- no PSF/prmtop is needed,
which is exactly why this lives among Modeling's other pre-topology,
force-field-agnostic steps rather than System building (where it used to
live, back when Generate PSF had to run first)."""
from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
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
    neutralizeRequested = Signal()               # on the selected structure -- independent of
                                                  # solvateRequested, so an already-solvated
                                                  # structure (this panel's own Solvate output,
                                                  # or picked some other way) can be neutralized
                                                  # on its own

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        # -- solvate and/or neutralize the currently selected structure --
        # Solvate and Neutralize are independent actions: Neutralize works
        # equally well on any already-solvated structure, whether or not
        # Solvate here produced it.
        hdr = QWidget()
        hlay = QHBoxLayout(hdr)
        hlay.setContentsMargins(0, 0, 0, 0)
        hlay.setSpacing(6)
        lbl = QLabel("Waterbox")
        lbl.setStyleSheet("font-weight: 600;")
        hlay.addWidget(lbl)
        hlay.addWidget(HelpButton(
            "Adds a water box (gmx solvate) and/or neutralizing ions "
            "(placed geometrically from the confirmed protonation/metal "
            "state, no PSF needed) to the selected structure. Each action "
            "adds a single new structure; undoable via Undo."))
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

        solvate_btn = QPushButton("Solvate")
        solvate_btn.setToolTip(
            "Adds a water box padded this far beyond the structure in every "
            "direction (gmx solvate). Does not add ions — run Neutralize "
            "below afterward if you need a net-neutral system.")
        solvate_btn.clicked.connect(lambda: self.solvateRequested.emit(self.padding.value()))
        lay.addWidget(solvate_btn)

        neutralize_btn = QPushButton("Neutralize")
        neutralize_btn.setToolTip(
            "Adds Na+/Cl- (SOD/CLA) ions to bring the net charge to zero, "
            "estimated from any confirmed protonation/metal-coordination "
            "state (Scan protonation / Scan metals above) -- not from a "
            "built PSF. Works on any already-solvated structure.")
        neutralize_btn.clicked.connect(lambda: self.neutralizeRequested.emit())
        lay.addWidget(neutralize_btn)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        lay.addStretch(1)

    def set_status(self, text: str) -> None:
        self.status.setText(text)
