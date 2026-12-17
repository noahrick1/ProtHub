"""System-building panel: manage the CHARMM36 pool, assign chemistry
(protonation/disulfides/metals), generate a CHARMM PSF, then refine/dock
the result, then neutralize it. Solvation lives on the Modeling tab (it needs
no topology); neutralizing is here because the exact net charge only a built
topology knows -- lipids, ligands and patched residues included.

The panel is a thin view — the main window owns the model and does the work
(download, import, detect, build). Here we present:

* pool status + Download/Import buttons,
* a residue/parameter-coverage report (which of the loaded structure's
  residues have topology and parameters, which don't),
* an editable metal-coordination tree (per-site include, per-ligand include and
  deprotonate) that the user confirms before generating,
* a disulfide-bridge list (per-pair include) previewing/overriding autopsf's
  own automatic Cys-Cys bonding,
* a docking-prep section (box definition + receptor PDBQT) reading the
  Ligands/Metal-coordination sections' own checkboxes plus its own
  pocket-water scan, so every choice stays inspectable in the panel rather
  than behind a one-shot popup.

Everything here is CHARMM-specific (the topology pool is CHARMM36, the build
output is a PSF, chemistry choices become CHARMM patches) — that's honest to
what the code actually does today, not a naming choice to revisit until a
second force-field backend actually exists. See docs/DEVELOPMENT_NOTES.md's M17
entry for why the tab boundary (this tab starts where topology assignment
starts) was chosen to survive that anyway.

Every section below (other than the one guest section hosted from outside,
see add_geometry_refinement_section) is wrapped in a
CollapsibleSection, same widget modeling_panel.py uses -- this used to be the
one tool tab in the app with no collapsing at all, which just meant every
one of its eleven blocks sat permanently expanded in one long scroll. Sections
are also grouped by what question they answer, not by history: "Topology &
coverage" (pool status, residue/parameter coverage, the ligand list needing
CGenFF) and "Chemistry assignment" (protonation, disulfides, metal
coordination -- the three detectors that cross-check each other's confirmed
state) each used to be three separate top-level toggles.
"""
from __future__ import annotations

from typing import Optional

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QDoubleSpinBox,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QScrollArea,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from prothub.core import tunables as T
from prothub.ui.collapsible_section import CollapsibleSection
from prothub.ui.help_button import HelpButton
from prothub.ui.section import hdr as _hdr
from prothub.ui.no_scroll_widgets import NoScrollComboBox, NoScrollDoubleSpinBox
from prothub.ui.readiness_strip import ReadinessStrip

_OBJ = Qt.UserRole
_ID = Qt.UserRole


class SystemBuildPanel(QGroupBox):
    downloadRequested = Signal()
    importRequested = Signal()
    checkResiduesRequested = Signal()
    aliasChosen = Signal(str, str)              # short truncated resname, chosen full resname ("" to clear)
    scanMetalsRequested = Signal()
    scanProtonationRequested = Signal(float)    # pH
    scanDisulfidesRequested = Signal()
    generatePdbqtRequested = Signal()           # receptor .pdbqt (via Meeko) -- reads
                                                 # included_ligand_resnames()/
                                                 # included_metal_identities(); water comes
                                                 # from whatever's currently in the structure
    reviewSolventRequested = Signal()           # "Waters & ions…" inside Docking prep --
                                                 # same dialog as Modeling's own Cleanup tab,
                                                 # opened here since curating water is
                                                 # naturally the last step before building
                                                 # a docking receptor
    generateRequested = Signal()
    neutralizeRequested = Signal()              # counter-ions for the selected structure's topology
    exportMol2Requested = Signal(list)          # resnames -- per-target meaning: CGenFF MOL2
                                                 # export, antechamber parameterization, or
                                                 # (docking target) ligand PDBQT export via Meeko
    viewTopologyRequested = Signal(str)         # resname
    ligandSelectionChanged = Signal(list)       # resnames currently selected (possibly several,
                                                 # the list is multi-select) -- so main_window can
                                                 # highlight them in the viewer
    protonationSelectionChanged = Signal()      # highlight selection changed -- read the
                                                 # identity back via current_protonation_identity()
    disulfideSelectionChanged = Signal()        # read back via current_disulfide_identities()
    metalSelectionChanged = Signal()            # read back via current_metal_identities()
    inferDockingBoxRequested = Signal(str, float)   # resname, padding Å -- fills in Center/Size
    previewDockingBoxRequested = Signal()        # draw the current Center/Size fields (whether
                                                  # inferred or hand-edited) in the viewer
    exportVinaConfigRequested = Signal()         # write the current Center/Size fields to a
                                                  # Vina config file
    buildTargetChanged = Signal(str)             # "charmm" | "amber" | "docking" -- what kind
                                                  # of system every section below is building

    def __init__(self, parent=None):
        super().__init__("System building", parent)
        self._sites = []
        self._ligand_groups = []
        self._verdicts = []
        self._disulfides = []
        # (widget, {target keys it's shown for}) -- see _scope_to_targets()/
        # set_visible_for_target() below. Populated by the page builders as
        # they construct each target-specific widget; anything never
        # registered here stays visible for every target, which is the
        # correct default for genuinely shared content (the Ligands list,
        # "Check loaded structure", Docking prep, ...).
        self._target_scoped_widgets: list = []
        lay = QVBoxLayout(self)

        # The build-target picker is the mode switch deciding what every
        # section below means -- always visible, not inside a
        # CollapsibleSection like the settings groups it governs.
        target_row = QWidget()
        target_lay = QHBoxLayout(target_row)
        target_lay.setContentsMargins(0, 0, 0, 0)
        target_lay.addWidget(QLabel("Build target:"))
        self.build_target_combo = NoScrollComboBox()
        self.build_target_combo.setToolTip("What kind of system to build from the loaded structure.")
        self.build_target_combo.currentIndexChanged.connect(
            lambda _i: self.buildTargetChanged.emit(self.current_build_target()))
        target_lay.addWidget(self.build_target_combo, 1)
        lay.addWidget(target_row)

        self.readiness = ReadinessStrip()
        self.readiness.chipClicked.connect(self._on_chip_clicked)
        lay.addWidget(self.readiness)

        topo_cs = CollapsibleSection("Topology && coverage", self._build_topology_page())
        lay.addWidget(topo_cs)
        chem_cs = CollapsibleSection("Chemistry assignment", self._build_chemistry_page())
        lay.addWidget(chem_cs)
        self.generate_section = CollapsibleSection("Generate PSF", self._build_generate_page())
        lay.addWidget(self.generate_section)
        # Only CHARMM/AMBER actually persist a build artifact through this
        # button -- docking prep has its own "Generate PDBQT…" inside the
        # Docking prep section below instead (a throwaway internal build,
        # never surfaced as a kept Component.artifacts entry).
        self._scope_to_targets(self.generate_section, {"charmm", "amber"})
        self.neutralize_section = CollapsibleSection("Neutralize", self._build_neutralize_page())
        lay.addWidget(self.neutralize_section)
        self._scope_to_targets(self.neutralize_section, {"charmm", "amber"})

        # The guest section (Geometry refinement) is inserted here by
        # main_window, between Generate PSF and Docking prep -- see
        # add_geometry_refinement_section.
        self._guest_index = lay.count()
        self._body_layout = lay

        self.docking_section = CollapsibleSection("Docking prep", self._build_docking_page())
        lay.addWidget(self.docking_section)
        self._scope_to_targets(self.docking_section, {"docking"})
        lay.addStretch(1)

        # Chip key -> the CollapsibleSection to jump to on click. Several
        # keys legitimately share one section now that coverage/aliases and
        # protonation/disulfides/metals are each grouped together.
        self._chip_sections = {
            "coverage": topo_cs, "aliases": topo_cs,
            "protonation": chem_cs, "disulfides": chem_cs, "metals": chem_cs,
        }
        # Badge-group key -> section, for set_section_badges. Only two
        # groups now -- main_window combines the underlying chip states
        # itself before calling in, since a section's single badge can't
        # show more than one group's text at once.
        self._badge_sections = {"topology": topo_cs, "chemistry": chem_cs}

        self.status = QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)

    def add_geometry_refinement_section(self, widget) -> None:
        """Host the RefinementPanel (clash detection, whole-structure/
        clash-targeted minimization, conformer bursts) -- everything there
        needs a real generated PSF, so it lives in this tab rather than a
        separate pre-topology one. CHARMM-only for now: it calls
        CHARMM-specific code (a PSF loaded via _load_charmm_system) with no
        AMBER equivalent yet -- see _scope_to_targets()."""
        self.geometry_refinement_section = CollapsibleSection("Geometry refinement", widget)
        self._body_layout.insertWidget(self._guest_index, self.geometry_refinement_section)
        self._guest_index += 1
        self._scope_to_targets(self.geometry_refinement_section, {"charmm"})

    def _scope_to_targets(self, widget, targets) -> None:
        """Register ``widget`` as visible only when the current build
        target is one of ``targets`` -- called once per target-specific
        widget as each page is built. set_visible_for_target() then
        toggles all of them together whenever the target combo changes
        (SystemBuildController._on_build_target_changed). Adding a new
        target-specific widget later means one call here, not a new branch
        in some ever-growing visibility method -- and adding a *target*
        later (GROMACS, docking input files, ...) needs no change here at
        all, since every entry already keys off whatever the current
        target string actually is rather than a fixed CHARMM/AMBER pair."""
        self._target_scoped_widgets.append((widget, frozenset(targets)))

    def set_visible_for_target(self, target: str) -> None:
        """Show exactly the widgets registered (via _scope_to_targets) for
        ``target``; anything never registered stays visible regardless --
        the correct default for content that's genuinely shared across
        every target (the Ligands list, "Check loaded structure", Docking
        prep, ...). Replaces the older, CHARMM/AMBER-only
        set_charmm_only_sections_visible(bool): that shape had no room for
        a third target without a new parameter, and its unconditional
        pairing (CHARMM's own sections visible exactly when AMBER's
        aren't) is specific to there being only two targets -- this scales
        to however many are registered."""
        for widget, targets in self._target_scoped_widgets:
            widget.setVisible(target in targets)

    def set_amber_status(self, text: str) -> None:
        """AmberTools presence/availability -- refreshed whenever the
        AMBER target is selected."""
        self.amber_status.setText(text)

    def set_amber_ligand_status(self, text: str) -> None:
        """Per-ligand parameterization-cache status -- refreshed the same
        times set_ligands()/the coverage displays are (see
        SystemBuildController._refresh_coverage_displays)."""
        self.amber_ligand_status.setText(text)

    def set_docking_ligand_status(self, text: str) -> None:
        """Docking's own per-ligand parameterization-cache status -- same
        underlying cache/refresh timing as set_amber_ligand_status, worded
        for "needed before receptor inclusion" rather than "runs
        automatically"."""
        self.docking_ligand_status.setText(text)

    def set_target_labels(self, build_target) -> None:
        """Relabel the Generate section, the ligand list's per-ligand
        action button, and the Ligands section's own header/help text for
        the current build target -- all four sourced from
        ``build_target`` (a core.build_targets.BuildTarget, duck-typed
        here rather than imported so this panel stays free of core/build
        imports, matching every other setter here: the controller resolves
        which target and hands down already-decided values). CGenFF isn't
        usable for AMBER at all, so the Ligands section needs retargeting
        just as much as the button below it does -- both come from the
        same registry entry, so they can't drift apart."""
        self.generate_section.set_title(build_target.generate_verb)
        self.gen_btn.setText(f"{build_target.generate_verb}…")
        self.mol2_btn.setText(build_target.ligand_action_label)
        self.ligands_header_label.setText(build_target.ligand_section_label)
        self.ligands_header_help.set_help_text(build_target.ligand_section_help)

    # -- readiness -----------------------------------------------------------
    def set_readiness(self, key: str, state: str, detail: str = "") -> None:
        self.readiness.set_state(key, state, detail)

    def set_section_badges(self, badges: dict) -> None:
        """badges: {"topology"|"chemistry": text}. Mirrors the readiness
        strip's state onto each section's own header, so it stays visible
        once the strip itself has scrolled out of view."""
        for key, text in badges.items():
            section = self._badge_sections.get(key)
            if section is not None:
                section.set_badge(text or "")

    def _on_chip_clicked(self, key: str) -> None:
        section = self._chip_sections.get(key)
        if section is None:
            return
        section.set_expanded(True)
        self._scroll_to(section)

    def _scroll_to(self, widget) -> None:
        w = self.parentWidget()
        while w is not None and not isinstance(w, QScrollArea):
            w = w.parentWidget()
        if w is not None:
            w.ensureWidgetVisible(widget)

    # -- page builders ---------------------------------------------------
    def _build_topology_page(self) -> QWidget:
        """Topology pool status, residue/parameter coverage, and the ligand
        list needing CGenFF together: all three answer the same question --
        "does the pool have what this structure needs" -- and coverage/
        ligands already refresh from the same "Check loaded structure"
        trigger (see main_window's _refresh_coverage_displays)."""
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        # Shared across every target, not just CHARMM: this is the general
        # "rescan the loaded structure" trigger -- it refreshes whichever
        # coverage display is currently relevant (CHARMM36 pool coverage
        # below, or the AMBER ligand-parameterization status, or both,
        # via the one shared _on_check_residues -> _refresh_coverage_displays
        # -> _refresh_ligand_list chain) plus the Ligands list itself. It
        # used to live inside charmm_topology_widgets below, which meant
        # it vanished for the AMBER target along with the CHARMM-only
        # content next to it -- silently removing AMBER's only way to
        # re-check the structure for new/changed ligands after an edit.
        chk_btn = QPushButton("Check loaded structure")
        chk_btn.clicked.connect(lambda: self.checkResiduesRequested.emit())
        lay.addWidget(chk_btn)

        # CHARMM-specific: the CHARMM36 pool + its residue/parameter
        # coverage check against that pool. Hidden outright for the AMBER
        # target (charmm_topology_widgets below) -- ff14SB has no download
        # step and no truncated-name-alias concept, so none of this applies.
        self.charmm_topology_widgets = QWidget()
        clay = QVBoxLayout(self.charmm_topology_widgets)
        clay.setContentsMargins(0, 0, 0, 0)

        clay.addWidget(_hdr("Topology pool"))
        self.pool_status = QLabel("…")
        self.pool_status.setWordWrap(True)
        self.pool_status.setStyleSheet("color: #9aa0a6;")
        clay.addWidget(self.pool_status)
        prow = QHBoxLayout()
        self.dl_btn = QPushButton("Download CHARMM36 toppar")
        self.dl_btn.setToolTip("Fetch the MacKerell CHARMM36 topology set "
                               "(lipids, cofactors, ions) — one licensed download.")
        self.dl_btn.clicked.connect(lambda: self.downloadRequested.emit())
        imp_btn = QPushButton("Import topology…")
        imp_btn.setToolTip("Add a custom ligand/lipid .rtf/.str/.prm to the pool.")
        imp_btn.clicked.connect(lambda: self.importRequested.emit())
        prow.addWidget(self.dl_btn); prow.addWidget(imp_btn)
        clay.addLayout(prow)

        clay.addWidget(_hline())
        clay.addWidget(_hdr("Residue && parameter coverage"))
        self.coverage = QLabel("Load a structure, then check.")
        self.coverage.setWordWrap(True)
        clay.addWidget(self.coverage)

        # Hidden whenever there's nothing to resolve. A single unmatched name
        # that only truncation-matches ONE pool residue is auto-resolved (see
        # coverage's own note above); more than one candidate needs a pick,
        # since e.g. cardiolipin's TOCL1 (-1 charge) vs TOCL2 (-2 charge) are
        # chemically different and guessing wrong silently builds the wrong
        # structure.
        self.alias_header = _hdr("Ambiguous residue names",
            "A residue name in your structure exactly matches the first 4 "
            "characters of more than one topology entry. PDB files can only "
            "hold 4-character residue names, so e.g. a real 'TOCL2' becomes "
            "'TOCL' once written to PDB — pick which one is actually in your "
            "structure below; Generate PSF will alias the short name to it.")
        clay.addWidget(self.alias_header)
        self.alias_list = QListWidget()
        self.alias_list.setMaximumHeight(96)
        clay.addWidget(self.alias_list)
        self.alias_header.setVisible(False)
        self.alias_list.setVisible(False)

        # Topology presence (above) and parameter presence are checked
        # separately (see toppar.py: select_topologies vs. select_parameters)
        # — a residue can have a RESI card in the pool but still have no
        # paired .prm (e.g. CHARMM36 not fully downloaded yet), so both need
        # surfacing here, not just topology.
        clay.addWidget(_hdr("Parameter coverage"))
        self.param_coverage = QLabel("Load a structure, then check.")
        self.param_coverage.setWordWrap(True)
        clay.addWidget(self.param_coverage)
        lay.addWidget(self.charmm_topology_widgets)
        self._scope_to_targets(self.charmm_topology_widgets, {"charmm"})

        # AMBER-specific: AmberTools presence (fixed leaprc lines, no
        # download step -- ff14SB ships inside the AmberTools install
        # itself) + per-ligand parameterization status. Hidden for the
        # CHARMM target.
        self.amber_topology_widgets = QWidget()
        alay = QVBoxLayout(self.amber_topology_widgets)
        alay.setContentsMargins(0, 0, 0, 0)
        alay.addWidget(_hdr("AmberTools"))
        self.amber_status = QLabel("…")
        self.amber_status.setWordWrap(True)
        self.amber_status.setStyleSheet("color: #9aa0a6;")
        alay.addWidget(self.amber_status)
        alay.addWidget(_hline())
        alay.addWidget(_hdr("Ligand parameterization",
            "Whether each ligand below already has a cached GAFF2/AM1-BCC "
            "parameterization from a previous run — antechamber/parmchk2 run "
            "automatically for any that don't when you Generate topology "
            "(or press \"Parameterize…\" below to run it "
            "ahead of time and review the result). This is a cheap "
            "\"parameterized before\" hint, not a guarantee today's atoms "
            "match exactly — the real, exact-match cache check runs at "
            "build time."))
        self.amber_ligand_status = QLabel("Load a structure, then check.")
        self.amber_ligand_status.setWordWrap(True)
        alay.addWidget(self.amber_ligand_status)
        lay.addWidget(self.amber_topology_widgets)
        self._scope_to_targets(self.amber_topology_widgets, {"amber"})

        # Docking-specific: per-ligand parameterization status only --
        # Meeko itself needs no AmberTools for the protein/water/metal part
        # of a receptor (see _on_generate_pdbqt's own docstring), so unlike
        # AMBER's block above there's no separate "AmberTools" sub-status
        # here. A checked ligand still needs a cached GAFF2 parameterization
        # before it can go into the receptor -- not because Meeko needs
        # GAFF2 itself, but because it's the reliable offline alternative
        # to Meeko's own network-dependent fallback for a resname it
        # doesn't recognize (see docking.residue_template_from_mol2).
        self.docking_topology_widgets = QWidget()
        dlay = QVBoxLayout(self.docking_topology_widgets)
        dlay.setContentsMargins(0, 0, 0, 0)
        dlay.addWidget(_hdr("Ligand parameterization",
            "Whether each ligand below already has a cached GAFF2 "
            "parameterization -- required before it can be checked for "
            "inclusion in the receptor PDBQT (Meeko has no template of "
            "its own for a novel ligand, and its fallback is a live "
            "network lookup that fails offline or for a ligand that "
            "isn't a registered PDB chemical component). Switch to the "
            "AMBER target and press \"Parameterize…\" to run it ahead of "
            "time -- this only matters for a ligand you want baked into "
            "the rigid receptor; the flexible ligand PDBQT this target's "
            "own \"Export ligand PDBQT…\" writes needs none of this."))
        self.docking_ligand_status = QLabel("Load a structure, then check.")
        self.docking_ligand_status.setWordWrap(True)
        dlay.addWidget(self.docking_ligand_status)
        lay.addWidget(self.docking_topology_widgets)
        self._scope_to_targets(self.docking_topology_widgets, {"docking"})

        lay.addWidget(_hline())
        # Built by hand rather than via _hdr() so the title/help text can be
        # retargeted later by set_target_labels() -- unlike every other
        # header in this panel, this one names a specific ligand-parameterization
        # route (CGenFF vs. GAFF2/antechamber) that differs per build target.
        # Placeholder text here doesn't matter -- set_target_labels() always
        # overwrites it before this panel is ever shown (see
        # SystemBuildController.__init__'s explicit startup call).
        lig_hdr_row = QWidget()
        lhl = QHBoxLayout(lig_hdr_row)
        lhl.setContentsMargins(0, 4, 0, 0)
        lhl.setSpacing(6)
        self.ligands_header_label = QLabel("Ligands")
        self.ligands_header_label.setStyleSheet("font-weight: 600;")
        self.ligands_header_help = HelpButton("")
        lhl.addWidget(self.ligands_header_label)
        lhl.addWidget(self.ligands_header_help)
        lhl.addStretch(1)
        lay.addWidget(lig_hdr_row)
        self.ligands = QListWidget()
        self.ligands.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.ligands.setMaximumHeight(96)
        self.ligands.itemSelectionChanged.connect(
            lambda: (self._sync_view_topo_enabled(),
                    self._sync_infer_box_enabled(),
                    self.ligandSelectionChanged.emit(
                        [it.data(_OBJ) for it in self.ligands.selectedItems()])))
        self.ligands.itemDoubleClicked.connect(
            lambda it: self.viewTopologyRequested.emit(it.data(_OBJ)))
        lay.addWidget(self.ligands)
        vrow = QHBoxLayout()
        vrow.addStretch(1)
        self.view_topo_btn = QPushButton("View topology…")
        self.view_topo_btn.setEnabled(False)
        self.view_topo_btn.setToolTip(
            "Show the pool's topology (or lack of one) for the selected ligand — "
            "double-click a ligand also opens it.")
        self.view_topo_btn.clicked.connect(self._emit_view_topology)
        vrow.addWidget(self.view_topo_btn)
        lay.addLayout(vrow)
        # "View topology" has no docking equivalent -- Meeko's ligand PDBQT
        # prep produces no topology file the way CGenFF/antechamber do, just
        # the final PDBQT itself (opened as a plain file, not through this
        # dialog).
        self._scope_to_targets(self.view_topo_btn, {"charmm", "amber"})
        erow = QHBoxLayout()
        erow.addStretch(1)
        self.mol2_btn = QPushButton("Export MOL2…")
        self.mol2_btn.setEnabled(False)
        self.mol2_btn.clicked.connect(self._emit_export_mol2)
        erow.addWidget(self.mol2_btn)
        lay.addLayout(erow)
        lay.addStretch(1)
        return page

    def _build_chemistry_page(self) -> QWidget:
        """Protonation, disulfide, and metal-coordination assignment
        together: the three detectors cross-check each other's confirmed
        state (a metal-coordinating Asp/Cys can't also be a free
        protonation/disulfide choice, see main_window's
        _refresh_protonation_conflicts/_refresh_disulfide_conflicts), so
        seeing all three at once keeps that relationship visible instead of
        hiding it behind three separately-collapsed toggles."""
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        lay.addWidget(_hdr("Protonation (PropKa)",
            "Predict Asp/Glu/Lys/His protonation state at a target pH. Confirm "
            "which residues to apply below — they're patched into the PSF "
            "(ASPP/GLUP/LSN) or renamed (His → HSP) when you generate it. "
            "Unchecked/unlisted residues keep CHARMM's default state."))
        prow = QHBoxLayout()
        self.proto_ph = NoScrollDoubleSpinBox()
        self.proto_ph.setRange(0.0, 14.0); self.proto_ph.setSingleStep(0.5)
        self.proto_ph.setValue(T.value("protonation.default_ph")); self.proto_ph.setPrefix("pH ")
        prow.addWidget(self.proto_ph)
        proto_scan_btn = QPushButton("Scan protonation")
        proto_scan_btn.clicked.connect(
            lambda: self.scanProtonationRequested.emit(float(self.proto_ph.value())))
        prow.addWidget(proto_scan_btn)
        prow.addStretch(1)
        lay.addLayout(prow)

        self.proto_list = QListWidget()
        self.proto_list.setMaximumHeight(120)
        self.proto_list.currentItemChanged.connect(
            lambda *_: self.protonationSelectionChanged.emit())
        lay.addWidget(self.proto_list)

        lay.addWidget(_hline())
        lay.addWidget(_hdr("Disulfide bridges",
            "psfgen already bonds every Cys pair within 3.0 Å automatically, "
            "unconditionally. Scan to see which pairs that will be, then "
            "uncheck any you want excluded — unlike the sections above, "
            "unchecking here changes what psfgen does by default, it doesn't "
            "just skip adding something new."))
        disulfide_scan_btn = QPushButton("Scan for disulfides")
        disulfide_scan_btn.clicked.connect(lambda: self.scanDisulfidesRequested.emit())
        lay.addWidget(disulfide_scan_btn)

        self.disulfide_list = QListWidget()
        self.disulfide_list.setMaximumHeight(120)
        self.disulfide_list.currentItemChanged.connect(
            lambda *_: self.disulfideSelectionChanged.emit())
        lay.addWidget(self.disulfide_list)

        lay.addWidget(_hline())
        lay.addWidget(_hdr("Metal coordination",
            "Scan for metal centres, confirm which contacts are real "
            "coordination (left checkbox), then separately whether to "
            "actually add a bond patch for each ('Bond' column) and "
            "whether to deprotonate it. Bond starts unchecked — CHARMM36 "
            "has no generic bonded parameters for a metal-donor bond "
            "(NAMD will fail to find them even though the PSF builds "
            "fine), so only check it if you have a matching parameter "
            "set; a canonical heme's axial His is the one exception "
            "(CHARMM's own PHEM patch) and starts checked. A confirmed "
            "but unbonded ligand still counts for other checks (e.g. "
            "protonation-conflict warnings) — it's just left nonbonded "
            "(charge + LJ only) in the PSF. The 'Receptor' column (metal "
            "sites only) is a separate decision — whether that metal atom "
            "is included in the Docking prep section's receptor PDBQT below."))
        scan_btn = QPushButton("Scan for metal sites")
        scan_btn.clicked.connect(lambda: self.scanMetalsRequested.emit())
        lay.addWidget(scan_btn)

        self.tree = QTreeWidget()
        self.tree.setColumnCount(4)
        self.tree.setHeaderLabels(["Metal site / ligand", "Bond", "Deprotonate", "Receptor"])
        # Columns 1-3 only ever hold a checkbox, never text -- Qt's ~100px
        # default per unset column (meant for text) made this tree alone
        # wider than the dock (500px total), forcing a horizontal scrollbar
        # the moment this section was opened. stretchLastSection is also
        # disabled so the last column can't silently grow back to fill
        # whatever width these explicit ones leave spare.
        self.tree.header().setStretchLastSection(False)
        self.tree.setColumnWidth(0, 160)
        self.tree.setColumnWidth(1, 50)
        self.tree.setColumnWidth(2, 80)
        self.tree.setColumnWidth(3, 65)
        self.tree.setMinimumHeight(150)
        self.tree.currentItemChanged.connect(lambda *_: self.metalSelectionChanged.emit())
        lay.addWidget(self.tree, 1)
        return page

    def _build_generate_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        # PSF building is psfgen (VMD) only -- SystemBuildController forces it.
        # The VMD-free OpenMM backend still exists in prothub.builds.charmm
        # (and its own tests), but isn't offered here, so there is no picker.

        self.gen_btn = QPushButton("Generate PSF…")
        self.gen_btn.clicked.connect(lambda: self.generateRequested.emit())
        lay.addWidget(self.gen_btn)
        lay.addStretch(1)
        return page

    def _build_neutralize_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        self.neutralize_info = QLabel("")
        self.neutralize_info.setWordWrap(True)
        lay.addWidget(self.neutralize_info)
        self.neutralize_btn = QPushButton("Neutralize")
        self.neutralize_btn.clicked.connect(lambda: self.neutralizeRequested.emit())
        lay.addWidget(self.neutralize_btn)
        self.set_neutralize_state(False, "Generate a topology first: the net charge is "
                                         "read from it.")
        lay.addStretch(1)
        return page

    def set_neutralize_state(self, enabled: bool, text: str, tooltip: str = "") -> None:
        """Enable the Neutralize button and say why/what in the label above it."""
        self.neutralize_btn.setEnabled(enabled)
        self.neutralize_btn.setToolTip(tooltip or (
            "Replaces waters with Na+/Cl- ions so the topology's net charge is zero."
            if enabled else text))
        self.neutralize_info.setText(text)

    def _build_docking_page(self) -> QWidget:
        """Box definition (geometry only -- doesn't need a PSF) and receptor
        PDBQT generation (needs the same psfgen protonation/metal/disulfide
        state Generate PSF above uses) in one section: they were only ever
        split across two different tabs by history, both are "prep this
        structure for docking" to the user."""
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(_hdr("Docking box",
            "Infers an AutoDock Vina search box from a ligand's own "
            "bounding box, padded on every side -- targets whichever row "
            "is selected in the Ligands list above. Center/size "
            "are editable afterward — adjust them by hand and hit Preview "
            "box to redraw, no ligand or re-inference needed."))

        prow = QHBoxLayout()
        prow.addWidget(QLabel("Padding:"))
        self.docking_padding = NoScrollDoubleSpinBox()
        self.docking_padding.setRange(0.0, 30.0); self.docking_padding.setSingleStep(1.0)
        self.docking_padding.setValue(T.value("docking.box_padding")); self.docking_padding.setSuffix(" Å")
        prow.addWidget(self.docking_padding)
        prow.addStretch(1)
        lay.addLayout(prow)

        self.infer_box_btn = QPushButton("Infer box from selected ligand")
        self.infer_box_btn.setEnabled(False)
        self.infer_box_btn.setToolTip(
            "Computes a box centered on the selected ligand's own bounding "
            "box, padded this far on every side, and fills in the Center/"
            "Size fields below (overwriting anything typed in by hand).")
        self.infer_box_btn.clicked.connect(
            lambda: self.inferDockingBoxRequested.emit(
                self.current_ligand_resname() or "", self.docking_padding.value()))
        lay.addWidget(self.infer_box_btn)

        def _box_spin(lo, hi):
            sb = NoScrollDoubleSpinBox()
            sb.setRange(lo, hi); sb.setSingleStep(1.0); sb.setDecimals(2)
            # Capped, not left to the -1000/1000 range's natural (wider)
            # sizeHint -- three side by side is otherwise the widest single
            # row in the tab. Still wide enough for any realistic value
            # (e.g. "-123.45") without eliding.
            sb.setMaximumWidth(62)
            return sb

        crow = QHBoxLayout()
        crow.addWidget(QLabel("Center (Å):"))
        self.docking_center_x = _box_spin(-1000.0, 1000.0)
        self.docking_center_y = _box_spin(-1000.0, 1000.0)
        self.docking_center_z = _box_spin(-1000.0, 1000.0)
        for sb in (self.docking_center_x, self.docking_center_y, self.docking_center_z):
            crow.addWidget(sb)
        lay.addLayout(crow)

        srow2 = QHBoxLayout()
        srow2.addWidget(QLabel("Size (Å):"))
        self.docking_size_x = _box_spin(0.1, 200.0)
        self.docking_size_y = _box_spin(0.1, 200.0)
        self.docking_size_z = _box_spin(0.1, 200.0)
        for sb in (self.docking_size_x, self.docking_size_y, self.docking_size_z):
            sb.setValue(20.0)
            srow2.addWidget(sb)
        lay.addLayout(srow2)

        preview_box_btn = QPushButton("Preview box")
        preview_box_btn.setToolTip(
            "Draws the Center/Size above in the 3D viewer as a cyan "
            "wireframe, whether they came from Infer or were typed in by "
            "hand — replaces any Waterbox preview currently shown, and "
            "vice versa (only one preview box at a time).")
        preview_box_btn.clicked.connect(lambda: self.previewDockingBoxRequested.emit())
        lay.addWidget(preview_box_btn)

        self.export_vina_btn = QPushButton("Export Vina config…")
        self.export_vina_btn.setToolTip(
            "Writes the Center/Size above to a plain AutoDock Vina config "
            "file (center_x/y/z, size_x/y/z) — pass it to `vina --config`.")
        self.export_vina_btn.clicked.connect(lambda: self.exportVinaConfigRequested.emit())
        lay.addWidget(self.export_vina_btn)

        lay.addWidget(_hline())

        lay.addWidget(_hdr("Receptor PDBQT",
            "Builds a rigid receptor PDBQT for docking (Meeko), realizing "
            "the same confirmed protonation/metal/disulfide state Generate "
            "PSF/topology above use (preferring AMBER/tleap when available "
            "-- Meeko's own templates are AMBER-vocabulary already -- and "
            "falling back to psfgen otherwise). The protein is always "
            "included; water comes from whatever is currently in the "
            "structure (curate it with \"Waters & ions…\" below first); "
            "ligands and metal ions come from the checkboxes in the "
            "Ligands and Metal coordination sections above -- a checked "
            "ligand needs its own GAFF2 parameterization first (see "
            "Topology & coverage), since it's built into the receptor "
            "alongside the protein, not docked separately."))

        review_solvent_btn = QPushButton("Waters && ions…")   # && escapes Qt's mnemonic
        review_solvent_btn.setToolTip(
            "Review/strip crystallographic waters by class before building "
            "the receptor -- same dialog as Modeling's own Cleanup tab "
            "\"Waters & ions…\", opened here since deciding what belongs in a "
            "docking receptor is naturally the last step before building "
            "it. Ions are reported, never auto-removed.")
        review_solvent_btn.clicked.connect(lambda: self.reviewSolventRequested.emit())
        lay.addWidget(review_solvent_btn)

        self.gen_pdbqt_btn = QPushButton("Generate PDBQT…")
        self.gen_pdbqt_btn.setToolTip(
            "Prepare the receptor PDBQT using whichever ligands and metal "
            "ions are currently checked above, and whatever water is "
            "currently in the structure.")
        self.gen_pdbqt_btn.clicked.connect(lambda: self.generatePdbqtRequested.emit())
        lay.addWidget(self.gen_pdbqt_btn)
        lay.addStretch(1)
        return page

    # -- pool / coverage ---------------------------------------------------
    def set_pool_status(self, downloaded: bool, n_residues: int, n_stream: int) -> None:
        if downloaded:
            self.pool_status.setText(
                f"CHARMM36 pool ready · {n_residues} residues, {n_stream} stream files.")
            self.dl_btn.hide()          # one-time setup; no re-download
        else:
            self.pool_status.setText(
                f"Base topologies only ({n_residues} residues). Download the full "
                "CHARMM36 set for lipids/cofactors.")
            self.dl_btn.show()

    def set_residue_report(self, matched, unmatched, auto_resolved=None) -> None:
        """``auto_resolved``: [(short truncated resname, full resname)] —
        residues whose PDB-truncated name unambiguously matched exactly one
        topology-pool entry (see toppar.find_truncation_candidates), applied
        automatically. Still surfaced here (not silent) since it changes what
        Generate PSF actually builds."""
        auto_resolved = auto_resolved or []
        if not matched and not unmatched and not auto_resolved:
            self.coverage.setText("No structure selected.")
            return
        txt = f"<span style='color:#7bd88f'>{len(matched)} residue type(s) covered.</span>"
        if auto_resolved:
            txt += ("<br><span style='color:#7bd88f'>Auto-resolved truncated PDB name(s): "
                    + ", ".join(f"{s} → {f}" for s, f in auto_resolved) + "</span>")
        if unmatched:
            txt += ("<br><span style='color:#ff6b6b'>No topology for: "
                    + ", ".join(unmatched) + "</span><br>"
                    "<span style='color:#9aa0a6'>Import their .rtf/.str above, or "
                    "they'll be rejected / must be stripped.</span>")
        self.coverage.setText(txt)

    def set_residue_aliases(self, ambiguous, current) -> None:
        """``ambiguous``: {short truncated resname: [(candidate full resname,
        atom count or None, is_closest_by_atom_count), ...]} (2+ candidates
        each, see toppar.find_truncation_candidates — a single candidate is
        auto-resolved, not shown here). The atom count is shown alongside
        each candidate so the user can see why it's still ambiguous even
        after the structure's own atom count has narrowed the pool-name
        matches (e.g. two variants that happen to share an atom count, or
        none matches exactly -- a deprotonated residue instance one atom
        short of every variant, say). Whichever candidate is nearest to the
        structure's real atom count is listed first and starred as a
        suggestion — never pre-selected, still requires an explicit pick.
        ``current``: {short: chosen full resname} for whichever ones already
        have a pick, so re-checking residues on the same structure doesn't
        lose it."""
        self.alias_list.blockSignals(True)
        self.alias_list.clear()
        for short, options in ambiguous.items():
            row = QWidget()
            h = QHBoxLayout(row)
            h.setContentsMargins(4, 2, 4, 2)
            h.addWidget(QLabel(f"{short} could be:"))
            combo = NoScrollComboBox()
            combo.addItem("— choose —", "")
            ordered = sorted(options, key=lambda t: not t[2])  # closest match first
            for opt, count, is_closest in ordered:
                label = f"{opt} ({count} atoms)" if count is not None else opt
                if is_closest:
                    label = f"★ {label} — closest match"
                combo.addItem(label, opt)
            idx = combo.findData(current.get(short, ""))
            combo.setCurrentIndex(idx if idx >= 0 else 0)
            combo.currentIndexChanged.connect(
                lambda _=None, s=short, c=combo: self.aliasChosen.emit(s, c.currentData() or ""))
            h.addWidget(combo, 1)
            it = QListWidgetItem()
            self.alias_list.addItem(it)
            it.setSizeHint(row.sizeHint())
            self.alias_list.setItemWidget(it, row)
        self.alias_list.blockSignals(False)
        visible = bool(ambiguous)
        self.alias_header.setVisible(visible)
        self.alias_list.setVisible(visible)

    def set_parameter_report(self, matched, unmatched) -> None:
        if not matched and not unmatched:
            self.param_coverage.setText("No structure selected.")
            return
        txt = f"<span style='color:#7bd88f'>{len(matched)} residue type(s) covered.</span>"
        if unmatched:
            txt += ("<br><span style='color:#ff6b6b'>No parameters for: "
                    + ", ".join(unmatched) + "</span><br>"
                    "<span style='color:#9aa0a6'>Import their CGenFF .str above (bundles "
                    "its own parameters), or download the full CHARMM36 set if it's a "
                    "standard residue missing its .prm.</span>")
        self.param_coverage.setText(txt)

    # -- ligands -----------------------------------------------------------
    def set_ligands(self, groups, backend: bool = True, topo_sources=None,
                    meeko: bool = True, show_pool_status: bool = True) -> None:
        """groups: list of LigandGroup (resname, n_atoms, n_copies, has_hydrogens).
        topo_sources: optional {resname: Path | None} — pool match per ligand,
        so the user can see at a glance which ligands still need CGenFF.
        meeko: whether Meeko is installed, gating the PDBQT export button.
        show_pool_status: whether to annotate/color each row by CHARMM36
        pool coverage -- meaningful only for the CHARMM target (AMBER has
        no such pool: every ligand is auto-parameterized via antechamber
        at Generate topology time, so a red "not in pool" here would be
        actively wrong, not just irrelevant)."""
        topo_sources = topo_sources or {}
        self._ligand_groups = list(groups)
        self.ligands.clear()
        self.clear_docking_box_result()
        for g in groups:
            h = "" if g.has_hydrogens else " · no H"
            copies = f" · ×{g.n_copies}" if g.n_copies > 1 else ""
            if show_pool_status:
                src = topo_sources.get(g.resname)
                status = f" · in pool ({src.name})" if src else " · not in pool"
            else:
                src = None
                status = ""
            it = QListWidgetItem(f"{g.resname} · {g.n_atoms} atoms{copies}{h}{status}")
            it.setData(_OBJ, g.resname)
            if show_pool_status:
                it.setForeground(QColor("#ff8a80" if src is None else "#7bd88f"))
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked)
            self.ligands.addItem(it)
        # mol2_btn's enablement/tooltip depends on which tool the current
        # target's action actually runs: CHARMM/AMBER need only bond-order
        # perception (RDKit/OpenBabel); docking's ligand-PDBQT export needs
        # that *and* Meeko.
        if self.current_build_target() == "docking":
            self.mol2_btn.setEnabled(bool(groups) and backend and meeko)
            if not backend:
                self.mol2_btn.setToolTip("Needs OpenBabel (obabel) or RDKit to build the ligand.")
            elif not meeko:
                self.mol2_btn.setToolTip("Needs Meeko (pip install meeko) to write PDBQT.")
            else:
                self.mol2_btn.setToolTip("")
        else:
            self.mol2_btn.setEnabled(bool(groups) and backend)
            self.mol2_btn.setToolTip("" if backend else
                                     "Needs OpenBabel (obabel) or RDKit to write MOL2.")
        self._sync_view_topo_enabled()
        self._sync_infer_box_enabled()

    def _sync_view_topo_enabled(self) -> None:
        self.view_topo_btn.setEnabled(bool(self.ligands.selectedItems()))

    def _sync_infer_box_enabled(self) -> None:
        self.infer_box_btn.setEnabled(self.ligands.currentItem() is not None)

    def current_ligand_resname(self) -> Optional[str]:
        """The resname of whichever ligand is currently selected in the
        Ligands list, if any — for actions elsewhere (e.g. the Geometry
        refinement section's conformer burst, or Docking prep's box
        inference) that want to focus on a ligand's pocket without needing
        their own separate ligand picker."""
        it = self.ligands.currentItem() or (
            self.ligands.selectedItems()[0] if self.ligands.selectedItems() else None)
        return it.data(_OBJ) if it else None

    def included_ligand_resnames(self) -> list:
        """Resnames checked in the Ligands list -- for receptor PDBQT prep
        (Docking prep section below), independent of which row is merely
        *selected* (used for View topology/Export MOL2/PDBQT/box inference)."""
        return [self.ligands.item(i).data(_OBJ)
                for i in range(self.ligands.count())
                if self.ligands.item(i).checkState() == Qt.Checked]

    def all_ligand_resnames(self) -> list:
        """Every detected ligand resname, regardless of the Ligands list's
        own checkbox state -- for the AMBER target, where every ligand
        residue actually present in the structure needs a build-time
        template (parameterized via antechamber) or the whole build fails
        on an unrecognized residue; unlike the docking-receptor checkbox,
        there is no "leave this one out of the system" concept here."""
        return [g.resname for g in self._ligand_groups]

    def _emit_view_topology(self) -> None:
        it = self.ligands.currentItem() or (
            self.ligands.selectedItems()[0] if self.ligands.selectedItems() else None)
        if it:
            self.viewTopologyRequested.emit(it.data(_OBJ))

    def _emit_export_mol2(self) -> None:
        sel = [self.ligands.item(i).data(_OBJ)
               for i in range(self.ligands.count())
               if self.ligands.item(i).isSelected()]
        if not sel:                                  # none picked → export all
            sel = [self.ligands.item(i).data(_OBJ) for i in range(self.ligands.count())]
        if sel:
            self.exportMol2Requested.emit(sel)

    # -- metal tree --------------------------------------------------------
    def set_metal_sites(self, sites) -> None:
        self._sites = list(sites)
        self.tree.blockSignals(True)
        self.tree.clear()
        for s in self._sites:
            si = QTreeWidgetItem(self.tree, [s.label(), "", "", ""])
            si.setFlags(si.flags() | Qt.ItemIsUserCheckable)
            si.setCheckState(0, Qt.Checked if s.include else Qt.Unchecked)
            si.setCheckState(3, Qt.Checked if s.in_receptor else Qt.Unchecked)
            si.setData(0, _OBJ, ("site", s))
            for L in s.ligands:
                li = QTreeWidgetItem(si, [L.label(), "", "", "—"])
                li.setFlags(li.flags() | Qt.ItemIsUserCheckable)
                li.setCheckState(0, Qt.Checked if L.include else Qt.Unchecked)
                li.setData(0, _OBJ, ("lig", L))
                # A confirmed (include=True) ligand may still have no CHARMM
                # bonded parameters available — see prothub.core.metals' module
                # docstring — so whether to actually patch a bond in is its
                # own checkbox, independent of "is this really coordinating".
                li.setFlags(li.flags() | Qt.ItemIsUserCheckable)
                li.setCheckState(1, Qt.Checked if L.bond else Qt.Unchecked)
                if L.delete_atom:
                    li.setCheckState(2, Qt.Checked if L.deprotonate else Qt.Unchecked)
                else:
                    li.setText(2, "—")
            si.setExpanded(True)
        if not self._sites:
            QTreeWidgetItem(self.tree, ["No metal coordination detected.", "", ""])
        self.tree.blockSignals(False)
        # blockSignals above suppresses currentItemChanged for the whole
        # rebuild (clear() would otherwise fire it mid-rebuild, against a
        # tree that isn't fully populated yet) -- emit once, after, so a
        # stale highlight from a previous scan gets cleared/updated.
        self.metalSelectionChanged.emit()

    def current_metal_identities(self):
        """[(chain, resid)] for the metal site or coordinating ligand behind
        the currently selected tree row, or [] if none is selected."""
        it = self.tree.currentItem()
        data = it.data(0, _OBJ) if it else None
        if not data:
            return []
        _kind, obj = data
        return [(obj.chain, obj.resid)]

    def metal_sites(self):
        """Sync the tree's checkboxes back into the site objects and return them."""
        def walk(item):
            data = item.data(0, _OBJ)
            if data:
                kind, obj = data
                if kind == "site":
                    obj.include = item.checkState(0) == Qt.Checked
                    obj.in_receptor = item.checkState(3) == Qt.Checked
                else:
                    obj.include = item.checkState(0) == Qt.Checked
                    obj.bond = item.checkState(1) == Qt.Checked
                    if obj.delete_atom:
                        obj.deprotonate = item.checkState(2) == Qt.Checked
            for i in range(item.childCount()):
                walk(item.child(i))
        for i in range(self.tree.topLevelItemCount()):
            walk(self.tree.topLevelItem(i))
        return self._sites

    def included_metal_identities(self) -> list:
        """[(chain, resid)] for every metal SITE currently checked in the
        'Receptor' column -- for receptor PDBQT prep, independent of the
        'confirmed real coordination' column (include) used for PSF
        patching."""
        self.metal_sites()   # sync tree checkboxes back into self._sites first
        return [(s.chain, s.resid) for s in self._sites if s.in_receptor]

    # -- protonation list ---------------------------------------------------
    def set_protonation_verdicts(self, verdicts) -> None:
        """``verdicts``: prothub.builds.charmm.protonation.Verdict list. Only residues
        away from CHARMM's default state are shown — the rest need no action."""
        self._verdicts = list(verdicts)
        self.proto_list.blockSignals(True)
        self.proto_list.clear()
        changed = [v for v in self._verdicts if v.state != "default"]
        if not changed:
            it = QListWidgetItem("No non-default protonation states predicted."
                                  if self._verdicts else "Not scanned yet.")
            it.setFlags(Qt.NoItemFlags)
            self.proto_list.addItem(it)
        else:
            for v in changed:
                it = QListWidgetItem(v.label())
                it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
                it.setCheckState(Qt.Checked if v.include else Qt.Unchecked)
                it.setData(_OBJ, v)
                if v.conflict:
                    it.setForeground(QColor("#ffb74d"))
                    it.setToolTip(v.conflict)
                self.proto_list.addItem(it)
        self.proto_list.blockSignals(False)
        # blockSignals above suppresses currentItemChanged for the whole
        # repopulation (clear() would otherwise fire it mid-rebuild, against
        # a list that isn't fully populated yet) -- emit once, after, so a
        # stale highlight from a previous scan gets cleared/updated.
        self.protonationSelectionChanged.emit()

    def current_protonation_identity(self):
        """(chain, resid) of the currently selected protonation-verdict row,
        or None."""
        it = self.proto_list.currentItem()
        v = it.data(_OBJ) if it else None
        return (v.chain, v.resid) if v is not None else None

    def protonation_verdicts(self):
        """Sync the list's checkboxes back into the verdict objects and return
        all of them (including untouched defaults — callers filter on state)."""
        for i in range(self.proto_list.count()):
            v = self.proto_list.item(i).data(_OBJ)
            if v is not None:
                v.include = self.proto_list.item(i).checkState() == Qt.Checked
        return self._verdicts

    # -- disulfide list ------------------------------------------------------
    def set_disulfide_pairs(self, pairs) -> None:
        """``pairs``: prothub.core.disulfides.DisulfidePair list."""
        self._disulfides = list(pairs)
        self.disulfide_list.blockSignals(True)
        self.disulfide_list.clear()
        if not self._disulfides:
            it = QListWidgetItem("No disulfide candidates detected.")
            it.setFlags(Qt.NoItemFlags)
            self.disulfide_list.addItem(it)
        else:
            for p in self._disulfides:
                it = QListWidgetItem(p.label())
                it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
                it.setCheckState(Qt.Checked if p.include else Qt.Unchecked)
                it.setData(_OBJ, p)
                if p.conflict:
                    it.setForeground(QColor("#ffb74d"))
                    it.setToolTip(p.conflict)
                self.disulfide_list.addItem(it)
        self.disulfide_list.blockSignals(False)
        # blockSignals above suppresses currentItemChanged for the whole
        # repopulation (clear() would otherwise fire it mid-rebuild, against
        # a list that isn't fully populated yet) -- emit once, after, so a
        # stale highlight from a previous scan gets cleared/updated.
        self.disulfideSelectionChanged.emit()

    def current_disulfide_identities(self):
        """[(chain, resid), (chain, resid)] for both partners of the
        currently selected disulfide-pair row, or [] if none is selected."""
        it = self.disulfide_list.currentItem()
        p = it.data(_OBJ) if it else None
        return [(p.chain_a, p.resid_a), (p.chain_b, p.resid_b)] if p is not None else []

    def disulfide_pairs(self):
        """Sync the list's checkboxes back into the pair objects and return
        all of them."""
        for i in range(self.disulfide_list.count()):
            p = self.disulfide_list.item(i).data(_OBJ)
            if p is not None:
                p.include = self.disulfide_list.item(i).checkState() == Qt.Checked
        return self._disulfides

    # -- docking box ---------------------------------------------------------
    def set_docking_box_result(self, center, size) -> None:
        """Fill in Center/Size from a computed result (Infer box from
        selected ligand) — the fields stay freely editable afterward, see
        docking_box_center/docking_box_size."""
        self.docking_center_x.setValue(center[0])
        self.docking_center_y.setValue(center[1])
        self.docking_center_z.setValue(center[2])
        self.docking_size_x.setValue(size[0])
        self.docking_size_y.setValue(size[1])
        self.docking_size_z.setValue(size[2])

    def clear_docking_box_result(self) -> None:
        """Reset Center/Size to neutral defaults — called when the ligand
        list is (re)populated, so a box inferred against a previous
        structure/selection doesn't linger looking current."""
        for sb in (self.docking_center_x, self.docking_center_y, self.docking_center_z):
            sb.setValue(0.0)
        for sb in (self.docking_size_x, self.docking_size_y, self.docking_size_z):
            sb.setValue(20.0)

    def docking_box_center(self) -> tuple[float, float, float]:
        return (self.docking_center_x.value(), self.docking_center_y.value(),
               self.docking_center_z.value())

    def docking_box_size(self) -> tuple[float, float, float]:
        return (self.docking_size_x.value(), self.docking_size_y.value(),
               self.docking_size_z.value())

    def set_status(self, text: str) -> None:
        self.status.setText(text)

    def set_build_target_options(self, options: list, current: str = "") -> None:
        """Populate the build-target picker with ``[(key, label, tooltip), ...]``.

        An unavailable target (AmberTools not installed, say) is still
        listed, disabled, with the reason as its tooltip -- same "why is
        this greyed out?" answerability as set_backend_options."""
        self.build_target_combo.blockSignals(True)
        self.build_target_combo.clear()
        for i, (key, label, tooltip) in enumerate(options):
            self.build_target_combo.addItem(label, key)
            self.build_target_combo.setItemData(i, tooltip, Qt.ToolTipRole)
            if not tooltip.startswith("unavailable"):
                continue
            item = self.build_target_combo.model().item(i)
            if item is not None:
                item.setEnabled(False)
        if current:
            idx = self.build_target_combo.findData(current)
            if idx >= 0:
                self.build_target_combo.setCurrentIndex(idx)
        self.build_target_combo.blockSignals(False)

    def current_build_target(self) -> str:
        """The selected build-target key, e.g. "charmm"."""
        return self.build_target_combo.currentData() or "charmm"




def _hline() -> QFrame:
    """A horizontal rule marking the boundary between two sub-blocks folded
    into the same CollapsibleSection (e.g. protonation/disulfides/metals
    inside "Chemistry assignment")."""
    rule = QFrame()
    rule.setFrameShape(QFrame.HLine)
    rule.setFrameShadow(QFrame.Sunken)
    return rule
