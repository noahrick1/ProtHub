"""Water and ion review.

Presents each class of crystallographic water with its count and lets the
classes to remove be chosen, with the two preparations that motivate the
split offered as one-click profiles. See :mod:`prothub.core.solvent` for what
separates the classes and why removing them is not one decision.

Ions are listed with their coordination but carry no checkbox: distinguishing
a catalytic centre from a crystallisation additive is a per-target judgement,
so this reports what is there and leaves the call to the person making it.
"""
from __future__ import annotations

from typing import Dict, List, Set

from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from prothub.core.solvent import CATEGORIES, PROFILES, SolventSurvey

# What each class is, in the terms that decide whether losing it matters.
_EXPLANATIONS = {
    "metal_shell": ("Completing an ion's coordination shell — part of the metal "
                    "site, not solvent. Removing these leaves a bare charge with "
                    "open coordination positions."),
    "ligand": ("Touching the co-crystallised ligand. Their positions belong to "
               "that compound rather than to the receptor."),
    "buried": "Enclosed by protein, with no ion or ligand contact.",
    "surface": "Exposed; interchangeable with bulk solvent.",
}

_TITLES = {"metal_shell": "Metal-shell water", "ligand": "Ligand-contacting water",
           "buried": "Buried water", "surface": "Surface water"}


class SolventDialog(QDialog):
    def __init__(self, survey: SolventSurvey, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Waters and ions")
        self._survey = survey
        self._boxes: Dict[str, QCheckBox] = {}
        counts = survey.counts()

        lay = QVBoxLayout(self)
        total = sum(counts.values())
        intro = QLabel(
            f"{total} water molecule(s), classified by what holds them in place. "
            "Ticked classes are removed. A docking receptor should keep only what "
            "belongs to the receptor whichever ligand is bound; an MD system keeps "
            "every water, since a stripped buried site may never refill.")
        intro.setWordWrap(True)
        lay.addWidget(intro)

        for category in CATEGORIES:
            box = QCheckBox(f"{_TITLES[category]} — {counts[category]}")
            box.setToolTip(_EXPLANATIONS[category])
            box.setEnabled(counts[category] > 0)
            self._boxes[category] = box
            lay.addWidget(box)
            hint = QLabel(_EXPLANATIONS[category])
            hint.setWordWrap(True)
            hint.setStyleSheet("color: gray; margin-left: 18px; margin-bottom: 4px;")
            lay.addWidget(hint)

        profiles = QHBoxLayout()
        profiles.addWidget(QLabel("Preset:"))
        for key, label in (("docking", "Docking receptor"), ("md", "MD system")):
            btn = QPushButton(label)
            btn.clicked.connect(lambda _=False, k=key: self._apply_profile(k))
            profiles.addWidget(btn)
        profiles.addStretch(1)
        lay.addLayout(profiles)

        if survey.ions:
            lay.addWidget(self._ion_group(survey.ions))
        if survey.ligand_resnames:
            note = QLabel("Treated as ligand: " + ", ".join(survey.ligand_resnames))
            note.setWordWrap(True)
            note.setStyleSheet("color: gray;")
            lay.addWidget(note)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)

        self._apply_profile("docking")
        self.resize(600, 560)

    def _ion_group(self, ions) -> QGroupBox:
        """Ions, reported rather than offered for removal. Coordination is what
        separates a functional centre from a loose additive: a catalytic metal
        is held by several protein donors, a buffer ion by none."""
        group = QGroupBox(f"Ions ({len(ions)}) — kept; shown to inform the water choice")
        inner = QVBoxLayout(group)
        table = QTableWidget(len(ions), 4, group)
        table.setHorizontalHeaderLabels(["Ion", "Protein", "Water", "To ligand"])
        table.verticalHeader().setVisible(False)
        table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        for row, ion in enumerate(ions):
            table.setItem(row, 0, QTableWidgetItem(
                f"{ion.resname} {ion.resid} (chain {ion.chain or '?'})"))
            table.setItem(row, 1, QTableWidgetItem(str(ion.n_protein)))
            table.setItem(row, 2, QTableWidgetItem(str(ion.n_water)))
            table.setItem(row, 3, QTableWidgetItem(
                "—" if ion.dist_to_ligand is None else f"{ion.dist_to_ligand:.1f} Å"))
        table.setMaximumHeight(150)
        inner.addWidget(table)
        return group

    def _apply_profile(self, key: str) -> None:
        drop = PROFILES[key]
        for category, box in self._boxes.items():
            box.setChecked(box.isEnabled() and category in drop)

    def drop_categories(self) -> Set[str]:
        return {c for c, box in self._boxes.items() if box.isChecked()}
