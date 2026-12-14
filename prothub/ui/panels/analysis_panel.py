"""Analysis tab: two sub-tabs.

* **Interactions** -- ligand interaction profiler via prothub.core.interactions
  (ProLIF). Needs a protonated structure.
* **Flexibility** -- Anisotropic Network Model normal-mode analysis via
  prothub.core.normal_modes: a mode table, a predicted-mobility / cross-
  correlation view, a perturbation ensemble, and (with a second structure of
  another state loaded) a conformational-transition analysis. Works on a raw
  as-loaded structure -- no PSF, no protonation.

Thin view -- both sub-tabs emit Signals describing user intent; the controllers
(AnalysisController, NormalModesController) do the work.
"""
from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QRadioButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from prothub.core import tunables as T
from prothub.ui.no_scroll_widgets import NoScrollDoubleSpinBox, NoScrollSpinBox
from prothub.ui.section import section_box

_ID = Qt.UserRole

_INTERACTION_LABELS = {
    "HBDonor": "H-bond (ligand is donor)",
    "HBAcceptor": "H-bond (ligand is acceptor)",
    "Hydrophobic": "Hydrophobic contact",
    "PiStacking": "Pi-stacking",
    "PiCation": "Pi-cation (ligand aromatic ring)",
    "CationPi": "Cation-pi (ligand cation)",
    "Anionic": "Salt bridge (ligand anion)",
    "Cationic": "Salt bridge (ligand cation)",
    "WaterBridge": "Water bridge",
}

_FLEX_HELP = (
    "Anisotropic Network Model normal modes: the structure is treated as a "
    "network of identical springs and its lowest-frequency eigenvectors are the "
    "large collective motions (hinge bending, a receptor's extracellular "
    "vestibule breathing, loop opening). Cheap -- no force field, PSF, MD or "
    "membrane.\n\n"
    "Captures collective backbone motion only: no sidechain rotamers, no "
    "barrier-crossing state changes. The generated conformers are geometry-"
    "perturbed, not energy-relaxed -- re-minimize before MD.\n\n"
    "Conformational transition: load a second structure of the same protein in "
    "another functional state; the modes that overlap the inter-state Ca "
    "difference define a transition coordinate, and the transition ensemble "
    "interpolates along it (for conformational-selection efficacy scoring)."
)


class AnalysisPanel(QWidget):
    """Container for the Interactions and Flexibility sub-tabs."""

    # -- Interactions --
    ligandSelectionChanged = Signal(str)               # resname, "" when cleared
    detectInteractionsRequested = Signal(str, list)     # resname, checked interaction types
    interactionSelectionChanged = Signal()
    showDiagramRequested = Signal()
    exportInteractionsRequested = Signal()

    # -- Flexibility --
    computeModesRequested = Signal(dict)
    modeSelectionChanged = Signal()
    showMobilityRequested = Signal()
    showCrossCorrelationRequested = Signal()
    colorByMobilityToggled = Signal(bool)
    exportNmaRequested = Signal()
    generateEnsembleRequested = Signal(float, int)      # rmsd, top-k modes
    saveEnsembleRequested = Signal()
    analyzeTransitionRequested = Signal(str)            # reference component name
    generateTransitionEnsembleRequested = Signal(int)   # n_steps

    def __init__(self, interaction_types=None, parent=None):
        super().__init__(parent)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        self.tabs = QTabWidget()
        outer.addWidget(self.tabs)
        self.tabs.addTab(self._build_interactions_tab(interaction_types), "Interactions")
        self.tabs.addTab(self._build_flexibility_tab(), "Flexibility")

    # ==================================================== Interactions sub-tab

    def _build_interactions_tab(self, interaction_types) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)

        setup = section_box(
            "Ligand and interaction types", "Detects H-bonds, salt bridges, "
            "hydrophobic contacts, pi-stacking/pi-cation, and water bridges "
            "between a ligand and the protein, via ProLIF. Needs a "
            "protonated structure (Generate PSF in Sim prep, or Protonation "
            "scan) — H-bond/salt-bridge geometry depends on real hydrogen "
            "positions, so this won't work on a raw, as-loaded crystal PDB.")
        sl = setup.layout()
        sl.addWidget(QLabel("Ligands in the structure:"))
        self.ligands = QListWidget()
        self.ligands.setMaximumHeight(120)
        self.ligands.currentItemChanged.connect(
            lambda *_: (self._update_buttons(),
                        self.ligandSelectionChanged.emit(self.selected_ligand_resname() or "")))
        sl.addWidget(self.ligands)

        sl.addWidget(QLabel("Interaction types:"))
        self._type_checks = {}
        for name in (interaction_types or list(_INTERACTION_LABELS)):
            cb = QCheckBox(_INTERACTION_LABELS.get(name, name))
            cb.setChecked(True)
            self._type_checks[name] = cb
            sl.addWidget(cb)

        opt_hint = QLabel(
            "Tip: run Geometry refinement (System building tab) first -- "
            "psfgen's freshly-built hydrogens/clashing atoms aren't yet in "
            "realistic positions, which can throw off H-bond/water-bridge "
            "detection here.")
        opt_hint.setWordWrap(True)
        opt_hint.setStyleSheet("color: #9aa0a6; font-style: italic;")
        sl.addWidget(opt_hint)

        self.detect_btn = QPushButton("Detect interactions")
        self.detect_btn.setEnabled(False)
        self.detect_btn.setToolTip(
            "Requires a protonated structure -- generate a PSF (Sim prep "
            "tab) or run Protonation scan first, then Detect interactions "
            "on the resulting structure.")
        self.detect_btn.clicked.connect(
            lambda: self.detectInteractionsRequested.emit(
                self.selected_ligand_resname(), self.checked_interaction_types()))
        sl.addWidget(self.detect_btn)
        lay.addWidget(setup)

        found = section_box("Interactions found")
        fl = found.layout()
        self.results = QListWidget()
        self.results.currentItemChanged.connect(
            lambda *_: self.interactionSelectionChanged.emit())
        fl.addWidget(self.results, 1)
        self.diagram_btn = QPushButton("Show interaction diagram…")
        self.diagram_btn.setEnabled(False)
        self.diagram_btn.clicked.connect(lambda: self.showDiagramRequested.emit())
        fl.addWidget(self.diagram_btn)
        self.export_btn = QPushButton("Export interactions (CSV/JSON)…")
        self.export_btn.setEnabled(False)
        self.export_btn.clicked.connect(lambda: self.exportInteractionsRequested.emit())
        fl.addWidget(self.export_btn)
        lay.addWidget(found, 1)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        return page

    # -- Interactions API (unchanged; used by AnalysisController + tests) --

    def set_ligand_groups(self, groups) -> None:
        self.ligands.clear()
        self.clear_results()
        self.ligandSelectionChanged.emit("")
        cur = self.flex_ligand.currentText()
        self.flex_ligand.clear()
        for g in groups:
            h = "" if g.has_hydrogens else " · no H"
            copies = f" · ×{g.n_copies}" if g.n_copies > 1 else ""
            it = QListWidgetItem(f"{g.resname} · {g.n_atoms} atoms{copies}{h}")
            it.setData(_ID, g.resname)
            self.ligands.addItem(it)
            self.flex_ligand.addItem(g.resname)
        if cur:
            i = self.flex_ligand.findText(cur)
            if i >= 0:
                self.flex_ligand.setCurrentIndex(i)
        self.flex_ligand.setEnabled(self.flex_ligand.count() > 0)
        self._update_buttons()

    def selected_ligand_resname(self):
        it = self.ligands.currentItem()
        return it.data(_ID) if it else None

    def checked_interaction_types(self) -> list:
        return [name for name, cb in self._type_checks.items() if cb.isChecked()]

    def _update_buttons(self) -> None:
        self.detect_btn.setEnabled(self.ligands.currentItem() is not None)

    def set_interactions(self, interactions) -> None:
        self.results.clear()
        for i, x in enumerate(interactions):
            dist = f" ({x.distance:.1f} Å)" if x.distance is not None else ""
            label = f"{x.interaction_type}: {x.lig_resname} — {x.prot_resname}{x.prot_label or x.prot_resid}{dist}"
            it = QListWidgetItem(label)
            it.setData(_ID, i)
            self.results.addItem(it)
        self.diagram_btn.setEnabled(bool(interactions))
        self.export_btn.setEnabled(bool(interactions))

    def clear_results(self) -> None:
        self.results.clear()
        self.diagram_btn.setEnabled(False)
        self.export_btn.setEnabled(False)

    def current_interaction_index(self):
        it = self.results.currentItem()
        return it.data(_ID) if it else None

    def set_status(self, text: str) -> None:
        self.status.setText(text)

    # ===================================================== Flexibility sub-tab

    def _build_flexibility_tab(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)

        # === modes ===
        modes = section_box("Normal-mode analysis (ANM)", _FLEX_HELP)
        ml = modes.layout()
        self._region_group = QButtonGroup(page)
        self.region_whole = QRadioButton("Whole protein")
        self.region_whole.setChecked(True)
        self.region_pocket = QRadioButton("Pocket around ligand")
        self._region_group.addButton(self.region_whole)
        self._region_group.addButton(self.region_pocket)
        ml.addWidget(self.region_whole)
        ml.addWidget(self.region_pocket)
        prow = QHBoxLayout()
        self.flex_ligand = QComboBox()
        self.flex_ligand.setEnabled(False)
        self.flex_ligand.setMinimumContentsLength(5)
        prow.addWidget(self.flex_ligand, 1)
        prow.addWidget(QLabel("±Å"))
        self.region_cutoff = NoScrollDoubleSpinBox()
        self.region_cutoff.setRange(2.0, 12.0)
        self.region_cutoff.setSingleStep(0.5)
        self.region_cutoff.setValue(5.0)
        prow.addWidget(self.region_cutoff)
        ml.addLayout(prow)

        self.ca_only = QCheckBox("Cα only (faster)")
        ml.addWidget(self.ca_only)
        nrow = QHBoxLayout()
        nrow.addWidget(QLabel("cutoff Å"))
        self.net_cutoff = NoScrollDoubleSpinBox()
        self.net_cutoff.setRange(6.0, 25.0)
        self.net_cutoff.setSingleStep(1.0)
        self.net_cutoff.setValue(T.value("nma.cutoff"))
        nrow.addWidget(self.net_cutoff)
        nrow.addSpacing(12)
        nrow.addWidget(QLabel("modes"))
        self.n_modes = NoScrollSpinBox()
        self.n_modes.setRange(3, 40)
        self.n_modes.setValue(T.value("nma.n_modes"))
        nrow.addWidget(self.n_modes)
        nrow.addStretch(1)
        ml.addLayout(nrow)

        self.compute_btn = QPushButton("Compute modes")
        self.compute_btn.setEnabled(False)
        self.compute_btn.clicked.connect(
            lambda: self.computeModesRequested.emit(self.flex_options()))
        ml.addWidget(self.compute_btn)

        self.mode_table = QTableWidget(0, 4)
        self.mode_table.setHorizontalHeaderLabels(["#", "√λ", "κ", "pocket"])
        self.mode_table.setToolTip("√λ: relative stiffness · κ: collectivity · "
                                   "pocket: motion localised to the chosen region")
        self.mode_table.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.mode_table.verticalHeader().setVisible(False)
        self.mode_table.setSelectionBehavior(QTableWidget.SelectRows)
        self.mode_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.mode_table.setMaximumHeight(190)
        self.mode_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.mode_table.itemSelectionChanged.connect(lambda: self.modeSelectionChanged.emit())
        ml.addWidget(self.mode_table)
        anim_hint = QLabel("Select a mode to animate it in the 3D view.")
        anim_hint.setStyleSheet("color: #9aa0a6; font-style: italic;")
        ml.addWidget(anim_hint)
        lay.addWidget(modes)

        # === analysis ===
        analysis = section_box("Analysis")
        al = analysis.layout()
        arow = QHBoxLayout()
        self.mobility_btn = QPushButton("Mobility…")
        self.mobility_btn.clicked.connect(lambda: self.showMobilityRequested.emit())
        self.ccm_btn = QPushButton("Cross-corr…")
        self.ccm_btn.clicked.connect(lambda: self.showCrossCorrelationRequested.emit())
        self.export_nma_btn = QPushButton("CSV…")
        self.export_nma_btn.clicked.connect(lambda: self.exportNmaRequested.emit())
        for b in (self.mobility_btn, self.ccm_btn, self.export_nma_btn):
            arow.addWidget(b)
        al.addLayout(arow)
        self.color_mobility = QCheckBox("Colour structure by predicted mobility")
        self.color_mobility.toggled.connect(lambda on: self.colorByMobilityToggled.emit(on))
        al.addWidget(self.color_mobility)
        lay.addWidget(analysis)

        # === perturbation ensemble ===
        ens = section_box("Perturbation ensemble")
        el = ens.layout()
        erow = QHBoxLayout()
        erow.addWidget(QLabel("±Å"))
        self.ens_rmsd = NoScrollDoubleSpinBox()
        self.ens_rmsd.setRange(0.3, 4.0)
        self.ens_rmsd.setSingleStep(0.1)
        self.ens_rmsd.setValue(T.value("nma.perturb_rmsd"))
        erow.addWidget(self.ens_rmsd)
        erow.addSpacing(12)
        erow.addWidget(QLabel("top"))
        self.ens_k = NoScrollSpinBox()
        self.ens_k.setRange(1, 20)
        self.ens_k.setValue(3)
        erow.addWidget(self.ens_k)
        erow.addWidget(QLabel("modes"))
        erow.addStretch(1)
        el.addLayout(erow)
        grow = QHBoxLayout()
        self.gen_ens_btn = QPushButton("Generate")
        self.gen_ens_btn.clicked.connect(
            lambda: self.generateEnsembleRequested.emit(self.ens_rmsd.value(), self.ens_k.value()))
        self.save_ens_btn = QPushButton("Save…")
        self.save_ens_btn.clicked.connect(lambda: self.saveEnsembleRequested.emit())
        grow.addWidget(self.gen_ens_btn)
        grow.addWidget(self.save_ens_btn)
        el.addLayout(grow)
        lay.addWidget(ens)

        # === conformational transition ===
        trans = section_box(
            "Conformational transition",
            "Load a second structure of the same protein in another functional "
            "state (e.g. active vs inactive) as its own structure, then pick it "
            "here. The overlap column is how much of the inter-state change each "
            "mode carries; the transition ensemble interpolates the loaded "
            "structure toward that state along the top modes.")
        tl = trans.layout()
        trow = QHBoxLayout()
        trow.addWidget(QLabel("ref:"))
        self.ref_state = QComboBox()
        self.ref_state.setMinimumContentsLength(6)
        trow.addWidget(self.ref_state, 1)
        self.analyze_trans_btn = QPushButton("Analyze")
        self.analyze_trans_btn.clicked.connect(
            lambda: self.analyzeTransitionRequested.emit(self.ref_state.currentText()))
        trow.addWidget(self.analyze_trans_btn)
        tl.addLayout(trow)
        self.trans_summary = QLabel("")
        self.trans_summary.setWordWrap(True)
        tl.addWidget(self.trans_summary)
        self.trans_table = QTableWidget(0, 3)
        self.trans_table.setHorizontalHeaderLabels(["mode", "overlap", "cum."])
        self.trans_table.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.trans_table.verticalHeader().setVisible(False)
        self.trans_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.trans_table.setMaximumHeight(160)
        self.trans_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        tl.addWidget(self.trans_table)
        trow2 = QHBoxLayout()
        trow2.addWidget(QLabel("steps"))
        self.trans_steps = NoScrollSpinBox()
        self.trans_steps.setRange(2, 20)
        self.trans_steps.setValue(T.value("nma.transition_steps"))
        trow2.addWidget(self.trans_steps)
        self.gen_trans_btn = QPushButton("Interpolate")
        self.gen_trans_btn.setToolTip(
            "Build a trajectory from the loaded state toward the reference state "
            "along the activation mode(s), for conformational-selection docking.")
        self.gen_trans_btn.clicked.connect(
            lambda: self.generateTransitionEnsembleRequested.emit(self.trans_steps.value()))
        trow2.addWidget(self.gen_trans_btn, 1)
        tl.addLayout(trow2)
        lay.addWidget(trans)

        self.flex_status = QLabel("")
        self.flex_status.setWordWrap(True)
        lay.addWidget(self.flex_status)
        lay.addStretch(1)

        self._set_flex_downstream_enabled(False)
        self._set_transition_enabled(False)
        return page

    # -- Flexibility API (used by NormalModesController) --

    def flex_options(self) -> dict:
        return {
            "region": "pocket" if self.region_pocket.isChecked() else "whole",
            "ligand": self.flex_ligand.currentText() or None,
            "region_cutoff": float(self.region_cutoff.value()),
            "ca_only": self.ca_only.isChecked(),
            "cutoff": float(self.net_cutoff.value()),
            "n_modes": int(self.n_modes.value()),
        }

    def set_compute_enabled(self, on: bool) -> None:
        self.compute_btn.setEnabled(on)

    def set_modes(self, rows) -> None:
        """rows: list of (mode_index, freq, collectivity, pocket_motion) already
        in display order."""
        self.mode_table.setRowCount(len(rows))
        for r, (mi, freq, coll, pkt) in enumerate(rows):
            cells = [f"{mi + 1}", f"{freq:.3g}", f"{coll:.2f}",
                     ("" if pkt is None else f"{pkt:.2f}")]
            for c, text in enumerate(cells):
                it = QTableWidgetItem(text)
                if c == 0:
                    it.setData(_ID, int(mi))
                self.mode_table.setItem(r, c, it)
        self.mode_table.clearSelection()
        self._set_flex_downstream_enabled(len(rows) > 0)

    def mode_count(self) -> int:
        return self.mode_table.rowCount()

    def selected_mode_index(self):
        rows = self.mode_table.selectionModel().selectedRows() if self.mode_table.selectionModel() else []
        if not rows:
            return None
        it = self.mode_table.item(rows[0].row(), 0)
        return it.data(_ID) if it is not None else None

    def set_reference_states(self, names) -> None:
        cur = self.ref_state.currentText()
        self.ref_state.clear()
        self.ref_state.addItems(list(names))
        if cur:
            i = self.ref_state.findText(cur)
            if i >= 0:
                self.ref_state.setCurrentIndex(i)
        self._set_transition_enabled(bool(names) and self.mode_table.rowCount() > 0)

    def selected_reference_state(self):
        return self.ref_state.currentText() or None

    def set_transition(self, rows, summary: str) -> None:
        self.trans_summary.setText(summary)
        self.trans_table.setRowCount(len(rows))
        for r, (mode_no, overlap, cumulative) in enumerate(rows):
            for c, text in enumerate([f"{mode_no}", f"{overlap:.2f}", f"{cumulative:.2f}"]):
                self.trans_table.setItem(r, c, QTableWidgetItem(text))
        self.gen_trans_btn.setEnabled(len(rows) > 0)

    def set_flex_status(self, text: str) -> None:
        self.flex_status.setText(text)

    def _set_flex_downstream_enabled(self, on: bool) -> None:
        for w in (self.mobility_btn, self.ccm_btn, self.color_mobility, self.export_nma_btn,
                  self.gen_ens_btn, self.save_ens_btn, self.analyze_trans_btn):
            w.setEnabled(on)
        if not on:
            self._set_transition_enabled(False)

    def _set_transition_enabled(self, on: bool) -> None:
        for w in (self.ref_state, self.analyze_trans_btn):
            w.setEnabled(on)
        self.gen_trans_btn.setEnabled(False)
