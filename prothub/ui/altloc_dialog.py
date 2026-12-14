"""Per-site alternate-location chooser.

Presents every residue the deposition models in more than one conformation
and lets one be chosen per site, because occupancies differ from residue to
residue and the majority conformer is not always the same letter throughout a
structure. See :mod:`prothub.core.altlocs` for why exactly one has to be picked
before a PSF is built.
"""
from __future__ import annotations

from typing import Dict, List

from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from prothub.core.altlocs import AltlocSite, SiteKey
from prothub.ui.no_scroll_widgets import NoScrollComboBox


class AltlocDialog(QDialog):
    def __init__(self, sites: List[AltlocSite], parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Resolve alternate locations")
        self._sites = sites
        self._combos: Dict[SiteKey, NoScrollComboBox] = {}

        lay = QVBoxLayout(self)
        intro = QLabel(
            f"{len(sites)} residue(s) are modelled in more than one conformation. "
            "Exactly one has to be kept: an MD topology identifies an atom by its "
            "name within a residue, so several conformations mean duplicate atom "
            "names. The default keeps the highest occupancy of each site — where "
            "occupancies are tied, the deposition's first conformer.")
        intro.setWordWrap(True)
        lay.addWidget(intro)

        self.table = QTableWidget(len(sites), 2, self)
        self.table.setHorizontalHeaderLabels(["Residue", "Keep"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        for row, site in enumerate(sites):
            self.table.setItem(row, 0, QTableWidgetItem(site.describe()))
            combo = NoScrollComboBox()
            for label in site.labels:
                combo.addItem(
                    f"{label}  ({site.occupancies.get(label, 0.0):.2f}, "
                    f"{site.n_atoms.get(label, 0)} atoms)", label)
            combo.setCurrentIndex(list(site.labels).index(site.default))
            self._combos[site.key] = combo
            self.table.setCellWidget(row, 1, combo)
        lay.addWidget(self.table)

        quick = QHBoxLayout()
        quick.addWidget(QLabel("Set all to:"))
        for label in sorted({l for site in sites for l in site.labels}):
            btn = QPushButton(label)
            btn.clicked.connect(lambda _=False, l=label: self._set_all(l))
            quick.addWidget(btn)
        highest = QPushButton("Highest occupancy")
        highest.clicked.connect(self._reset_defaults)
        quick.addWidget(highest)
        quick.addStretch(1)
        lay.addLayout(quick)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)
        self.resize(560, 420)

    def _set_all(self, label: str) -> None:
        """Apply one letter everywhere it exists. Sites that do not offer it
        keep their current choice rather than falling back to something
        arbitrary — not every site is modelled with the same letters."""
        for site in self._sites:
            if label in site.labels:
                combo = self._combos[site.key]
                combo.setCurrentIndex(list(site.labels).index(label))

    def _reset_defaults(self) -> None:
        for site in self._sites:
            self._combos[site.key].setCurrentIndex(list(site.labels).index(site.default))

    def choices(self) -> Dict[SiteKey, str]:
        return {key: combo.currentData() for key, combo in self._combos.items()}
