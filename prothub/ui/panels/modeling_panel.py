"""Modeling tool panel: read the deposited entry's own report, scan gaps,
fill (per-gap or all), revert engineered mutations, crystallographic cleanup
(altlocs, waters/ions, duplicate atoms), buried-hydration placement, and
membrane embedding.

Everything here is a geometry edit that can happen before Generate PSF --
Membrane included: embedding merges in a bundled lipid patch with no PSF of
its own (prothub.core.membrane_embed.embed() trims it via a plain
MDAnalysis.Merge, never a PSF write), so the merged structure comes out
coordinate-only like every other section here, and Generate PSF (System
building) picks it up same as always.

The structure report itself is not one of these sections -- its findings
table and construct-sequence trim checkboxes both want more room than the
340px-minimum side dock can give them (see structure_report_window.py), so
it's a "Structure report…" button at the top of this panel that opens a
separate, non-modal, resizable window instead.

The remaining five workflows are independent enough (different inputs,
different "done" states) that each gets its own CollapsibleSection -- same
widget jobs_panel uses for its own Input Files/MD Settings/Simulation
stages/Runs sections, chosen here for the same reason: this is a narrow
side-dock panel, and stacking every section permanently open would push the
gap list and mutation list far down the scroll area. Unlike a QToolBox
(which always keeps exactly one page open and can't be clicked closed), each
section here collapses/expands independently, so any combination can stay
open at once.
"""
from __future__ import annotations

from typing import Optional, Tuple

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from prothub.core import membrane_download as MDL
from prothub.core import membrane_embed as ME
from prothub.core.implicit_membrane import MembraneModel
from prothub.core.presets import PRESETS
from prothub.ui.collapsible_section import CollapsibleSection
from prothub.ui.no_scroll_widgets import NoScrollDoubleSpinBox
from prothub.ui.section import hdr as _hdr
_ID = Qt.UserRole
_BLOCKED = Qt.UserRole + 1
_KIND = Qt.UserRole + 2      # "gap" (ordinary, SEQRES-detected) or "hole" (native, DBREF-detected)
_MUT_ID = Qt.UserRole

# Crystal-prep cleanups that need real per-atom detection (coordinate-overlap
# KD-tree), not just a typed MDAnalysis selection — so they get one-click
# buttons here rather than living in the Selections tab. Altlocs are not in
# this list: which conformer to keep is a per-site judgement, so that one opens
# a dialog (resolveAltlocsRequested) instead of applying a preset blind.
_PRESET_KEYS = ("duplicates",)

# H-bonds a candidate hydration site needs to be ticked by default -- see
# prothub.core.hydrate.HydrationSite.n_hbonds.
_BRIDGING = 2


class ModelingPanel(QGroupBox):
    """A "Structure report…" button (opens its own window) plus gap filling,
    mutation revert, cleanup, buried hydration, and membrane embedding --
    five independent workflows sharing one dock tab."""

    scanRequested = Signal()
    fillSelectedRequested = Signal()            # fill the highlighted gap
    gapSelectionChanged = Signal()              # highlight selection changed
    presetRequested = Signal(str)                # preset key
    resolveAltlocsRequested = Signal()           # opens the per-site altloc chooser
    reviewSolventRequested = Signal()            # opens the water/ion review
    hydrateBuriedRequested = Signal()            # (re)run the buried-hydration scan
    hydrateAddRequested = Signal()               # add the ticked hydration candidates
    structureReportRequested = Signal()          # open/raise the structure-report window
    scanMutationsRequested = Signal()
    revertMutationsRequested = Signal()          # revert the checked mutations
    mutationSelectionChanged = Signal()          # highlight selection changed -- read the
                                                  # identity back via current_mutation_identity()
    membranePresetChanged = Signal()             # read back via current_membrane_preset()
    membraneDownloadRequested = Signal()         # fetch the selected preset (is_downloadable())
    membraneSizeChanged = Signal()               # read back via current_membrane_size()
    membraneInferPlaneRequested = Signal()       # (re-)run the plane heuristic
    membranePlaneChanged = Signal()              # any inline plane field edited -- read back
                                                  # via current_membrane_plane()
    membraneEmbedRequested = Signal()            # tile the real patch, compute clashes, commit

    def __init__(self, parent=None):
        super().__init__("Modeling", parent)
        lay = QVBoxLayout(self)

        report_btn = QPushButton("Structure report…")
        report_btn.setToolTip(
            "What the deposited entry records about itself — declared "
            "errors, incomplete ligands, alternate locations, insertion "
            "codes, resolution/method, deposited ligands, and more. Opens "
            "in its own window (too much to fit in this dock).")
        report_btn.clicked.connect(self.structureReportRequested.emit)
        lay.addWidget(report_btn)

        self.gaps_section = CollapsibleSection("Gap filling", self._build_gaps_page())
        self.mutations_section = CollapsibleSection(
            "Engineered mutations", self._build_mutations_page())
        self.cleanup_section = CollapsibleSection("Cleanup", self._build_cleanup_page())
        self.hydration_section = CollapsibleSection("Hydration", self._build_hydration_tab())
        self.membrane_section = CollapsibleSection("Membrane", self._build_membrane_page())
        for section in (self.gaps_section, self.mutations_section, self.cleanup_section,
                       self.hydration_section, self.membrane_section):
            lay.addWidget(section)
        # Waterbox (solvate/neutralize) is hosted as a guest section from
        # outside -- see add_waterbox_section() -- the same "built
        # elsewhere, wrapped and inserted here" pattern system_build_panel.py
        # uses for its own guest sections, since WaterboxPanel is a
        # standalone widget with its own signals rather than something this
        # panel constructs itself.
        self._guest_index = lay.count()
        self._body_layout = lay
        lay.addStretch(1)

    def add_waterbox_section(self, widget) -> None:
        """Host the WaterboxPanel (solvate/neutralize) -- it runs directly
        on the selected structure's Universe (core.solvate: gmx solvate +
        core.residue_charge/ion_placement for neutralization), no PSF/
        prmtop needed, so it belongs among this tab's other pre-topology,
        force-field-agnostic steps rather than System building (where it
        used to live, back when solvation/ionization still needed VMD and
        an already-built PSF)."""
        self.waterbox_section = CollapsibleSection("Waterbox", widget)
        self._body_layout.insertWidget(self._guest_index, self.waterbox_section)
        self._guest_index += 1

    # -- page builders -------------------------------------------------------
    def _build_cleanup_page(self) -> QWidget:
        """Independently-triggered crystallographic cleanup -- not part of
        gap-filling or mutation reversion, just squatted at the top of the
        gaps page historically because that's where it was first added."""
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        lay.addWidget(_hdr(
            "Cleanup", "One-click structural cleanup: which conformer to "
            "keep at multi-altloc sites, which water/ion classes to strip, "
            "and other duplicate-atom presets."))

        crow = QHBoxLayout()
        altloc_btn = QPushButton("Resolve altlocs…")
        altloc_btn.clicked.connect(self.resolveAltlocsRequested.emit)
        crow.addWidget(altloc_btn)
        solvent_btn = QPushButton("Waters && ions…")   # && escapes Qt's mnemonic
        solvent_btn.clicked.connect(self.reviewSolventRequested.emit)
        crow.addWidget(solvent_btn)
        lay.addLayout(crow)
        crow2 = QHBoxLayout()
        for key in _PRESET_KEYS:
            label, _fn = PRESETS[key]
            btn = QPushButton(label)
            btn.clicked.connect(lambda _=False, k=key: self.presetRequested.emit(k))
            crow2.addWidget(btn)
        crow2.addStretch(1)
        lay.addLayout(crow2)
        lay.addStretch(1)
        return page

    def _build_gaps_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        lay.addWidget(_hdr(
            "Fill missing residues", "Scan for residues left unmodelled in "
            "the crystal (from the file's SEQRES) and for native sequence a "
            "fusion/chimera construct excised entirely (e.g. a receptor "
            "crystallized as a T4-lysozyme fusion -- computed from the "
            "file's DBREF records instead, since that sequence was never "
            "part of the deposited construct at all). A native gap is "
            "listed disabled until its fusion sequence is actually removed "
            "(Structure report -> Construct sequence) and a reference "
            "sequence has been resolved for it (e.g. via \"Load from PDB "
            "ID...\"). Built via ProMod3's real loop-closure search, one gap "
            "at a time -- click it, then Fill selected -- so each is "
            "checked before the next, then refine locally with AMBER. "
            "Terminal gaps (an open chain end) aren't fillable here: "
            "ProMod3 only closes internal gaps by design."))

        row = QHBoxLayout()
        scan_btn = QPushButton("Scan for gaps")
        scan_btn.clicked.connect(self._scan)
        row.addWidget(scan_btn)
        row.addStretch(1)
        lay.addLayout(row)

        # -- gap list (click one to select it) --
        self.gaps = QListWidget()
        self.gaps.setMinimumHeight(150)
        self.gaps.currentItemChanged.connect(lambda *_: (self._update_buttons(),
                                                         self.gapSelectionChanged.emit()))
        lay.addWidget(self.gaps, 1)

        frow = QHBoxLayout()
        self.fill_sel_btn = QPushButton("Fill selected")
        self.fill_sel_btn.setEnabled(False)
        self.fill_sel_btn.clicked.connect(lambda: self.fillSelectedRequested.emit())
        frow.addWidget(self.fill_sel_btn)
        lay.addLayout(frow)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        lay.addStretch(1)
        return page

    def _build_mutations_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        lay.addWidget(_hdr(
            "Engineered mutations", "Scan the file's SEQADV records for "
            "engineered point mutations (crystallization/expression "
            "constructs) and revert checked ones to the wildtype residue."))

        mrow = QHBoxLayout()
        mrow.addStretch(1)
        scan_mut_btn = QPushButton("Scan for mutations")
        scan_mut_btn.clicked.connect(lambda: self.scanMutationsRequested.emit())
        mrow.addWidget(scan_mut_btn)
        lay.addLayout(mrow)

        self.mutations = QListWidget()
        self.mutations.setMaximumHeight(120)
        self.mutations.currentItemChanged.connect(
            lambda *_: self.mutationSelectionChanged.emit())
        lay.addWidget(self.mutations)

        self.revert_mut_btn = QPushButton("Revert checked to wildtype")
        self.revert_mut_btn.setEnabled(False)
        self.revert_mut_btn.clicked.connect(lambda: self.revertMutationsRequested.emit())
        lay.addWidget(self.revert_mut_btn)
        lay.addStretch(1)
        return page

    # ==================================================== Hydration
    def _build_hydration_tab(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        lay.addWidget(_hdr(
            "Hydrate buried sites", "Propose a water at every buried "
            "protein hydrogen-bond donor/acceptor that has no partner — "
            "the structurally-justified 'Dowser' waters. Adds them as "
            "oxygen-only residues; run before Generate PSF. Proposed sites "
            "are marked in the 3D viewer — rotate the structure there to "
            "judge each one before ticking it."))

        scan_btn = QPushButton("Scan for buried sites…")
        scan_btn.clicked.connect(self.hydrateBuriedRequested.emit)
        lay.addWidget(scan_btn)

        self.hydration_table = QTableWidget(0, 4)
        self.hydration_table.setHorizontalHeaderLabels(["Add", "H-bonds", "Burial", "Bridges"])
        self.hydration_table.verticalHeader().setVisible(False)
        self.hydration_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.hydration_table.setSelectionMode(QAbstractItemView.NoSelection)
        # A CollapsibleSection's content only ever gets as tall as its own
        # sizeHint demands (QSizePolicy.Maximum -- see collapsible_section.py),
        # and a bare QTableWidget's sizeHint is tiny (one row's worth) --
        # without a floor here the table shows a single candidate at a time
        # even with several found, same fix as the gap list's own
        # setMinimumHeight(150) below.
        self.hydration_table.setMinimumHeight(200)
        # No resizeColumnsToContents() -- at the dock's 340px minimum that
        # would force the table wider than the dock; the Bridges column's
        # own Stretch mode plus the table's internal horizontal scrollbar
        # handle long partner strings instead.
        self.hydration_table.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch)
        lay.addWidget(self.hydration_table, 1)

        hrow = QHBoxLayout()
        tick_btn = QPushButton("Tick all bridging (≥2)")
        tick_btn.clicked.connect(self._tick_bridging_hydration)
        hrow.addWidget(tick_btn)
        self.hydrate_add_btn = QPushButton("Add selected waters")
        self.hydrate_add_btn.setEnabled(False)
        self.hydrate_add_btn.clicked.connect(self.hydrateAddRequested.emit)
        hrow.addWidget(self.hydrate_add_btn)
        lay.addLayout(hrow)
        lay.addStretch(1)
        return page

    # ==================================================== Membrane
    def _build_membrane_page(self) -> QWidget:
        self._membrane_plane_base_center = None   # set by set_membrane_plane_base()
        self._membrane_plane_base_normal = None
        self._membrane_plane_base_confidence = 0.0
        self._membrane_plane_base_description = ""

        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)

        lay.addWidget(_hdr(
            "Embed in a membrane", "Fit the structure into a small, "
            "pre-built lipid-bilayer patch instead of packing lipids fresh "
            "around it — packing takes too long to run interactively (see "
            "literature/notes.md). Infer or hand-set the membrane plane "
            "below; the patch/protein footprint preview (instant — no patch "
            "tiling or clash detection yet) updates live as the plane or "
            "patch size changes. Embed tiles the real patch, computes "
            "clashes, and commits. The protein–patch boundary is not "
            "re-equilibrated by this step — run a minimization or a short "
            "MD pass on the result afterwards."))

        prow = QHBoxLayout()
        prow.addWidget(QLabel("Preset:"))
        self.membrane_preset = QComboBox()
        # Every registered preset is listed, available or not -- otherwise
        # there would be no way to select and then download one that isn't
        # local yet. Availability is shown via membrane_availability_label
        # and the Download button below, not by hiding entries here.
        for preset in ME.MEMBRANE_PRESETS.values():
            self.membrane_preset.addItem(preset.label, preset.key)
        self.membrane_preset.currentIndexChanged.connect(self._on_membrane_preset_index_changed)
        # Same fix as align_panel.py's own mode combo: a QComboBox's default
        # AdjustToContents sizes itself to its *longest item* ("P. aeruginosa
        # inner membrane (planktonic)"), which alone forces this panel past
        # the dock's 340px minimum. Both this and the align_panel case are
        # driven by the same docs/DEVELOPMENT_NOTES.md §7 layout-overflow policy.
        # Every label stays fully readable in the dropdown and via the
        # tooltip; only the closed-box display elides.
        self.membrane_preset.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.membrane_preset.setMinimumContentsLength(18)
        self.membrane_preset.setToolTip(
            "\n".join(p.label for p in ME.MEMBRANE_PRESETS.values()))
        prow.addWidget(self.membrane_preset, 1)
        lay.addLayout(prow)

        self.membrane_download_btn = QPushButton("Download preset…")
        # Tooltip is reseeded per-preset in refresh_membrane_preset_state()
        # with the exact URL(s) a click will fetch -- never bundled into
        # ProtHub itself, see prothub/core/membrane_download.py. This
        # fallback only shows before a preset is picked.
        self.membrane_download_btn.setToolTip(
            "Fetch this preset's structure directly from its own original "
            "source -- never bundled into ProtHub itself.")
        self.membrane_download_btn.clicked.connect(self.membraneDownloadRequested.emit)
        lay.addWidget(self.membrane_download_btn)
        self.membrane_availability_label = QLabel("")
        self.membrane_availability_label.setWordWrap(True)
        lay.addWidget(self.membrane_availability_label)

        srow = QHBoxLayout()
        srow.addWidget(QLabel("Patch X:"))
        self.membrane_size_x = NoScrollDoubleSpinBox()
        self.membrane_size_x.setSingleStep(5.0)
        self.membrane_size_x.setSuffix(" Å")
        self.membrane_size_x.setToolTip(
            "Full width of the lipid patch in X, centered on the membrane "
            "plane. Up to the preset's own extent, this crops the bundled "
            "patch; beyond it, the patch is tiled (replicated at its real "
            "periodic spacing) to cover the request -- more lipids means a "
            "longer Embed (the live footprint preview stays instant either way).")
        self.membrane_size_x.valueChanged.connect(lambda _v: self.membraneSizeChanged.emit())
        srow.addWidget(self.membrane_size_x, 1)
        srow.addWidget(QLabel("Y:"))
        self.membrane_size_y = NoScrollDoubleSpinBox()
        self.membrane_size_y.setSingleStep(5.0)
        self.membrane_size_y.setSuffix(" Å")
        self.membrane_size_y.setToolTip(self.membrane_size_x.toolTip().replace("X", "Y", 1))
        self.membrane_size_y.valueChanged.connect(lambda _v: self.membraneSizeChanged.emit())
        srow.addWidget(self.membrane_size_y, 1)
        lay.addLayout(srow)
        self.refresh_membrane_preset_state()

        infer_btn = QPushButton("Infer plane")
        infer_btn.setToolTip(
            "Infer the membrane plane from the structure's own geometry "
            "(same heuristic as System building → Refinement's implicit-"
            "membrane one). Re-run any time, e.g. after moving the "
            "structure -- this resets the fields below to the fresh guess.")
        infer_btn.clicked.connect(self.membraneInferPlaneRequested.emit)
        lay.addWidget(infer_btn)
        self.membrane_plane_label = QLabel("No plane set — click Infer plane.")
        self.membrane_plane_label.setWordWrap(True)
        lay.addWidget(self.membrane_plane_label)

        # Four stacked single-purpose rows (one short label + its own
        # expanding spinbox/button group each), not a QFormLayout: a form's
        # shared label column plus three spinboxes *and* three snap buttons
        # all on one row doesn't fit the tools dock's 340px hard minimum
        # (confirmed by tests/test_ui_layout.py's overflow check) -- same
        # "short label, stretch=1 spinbox" convention the Patch X/Y row
        # above already uses successfully at that width.
        nrow = QHBoxLayout()
        nrow.addWidget(QLabel("Normal:"))
        self.membrane_normal_x = NoScrollDoubleSpinBox()
        self.membrane_normal_y = NoScrollDoubleSpinBox()
        self.membrane_normal_z = NoScrollDoubleSpinBox()
        for w in (self.membrane_normal_x, self.membrane_normal_y, self.membrane_normal_z):
            w.setRange(-1.0, 1.0)
            w.setSingleStep(0.05)
            w.setDecimals(3)
            nrow.addWidget(w, 1)
        self.membrane_normal_z.setValue(1.0)
        lay.addLayout(nrow)

        snap_row = QHBoxLayout()
        snap_row.addWidget(QLabel("Snap to axis:"))
        for axis, vec in (("X", (1.0, 0.0, 0.0)), ("Y", (0.0, 1.0, 0.0)), ("Z", (0.0, 0.0, 1.0))):
            b = QPushButton(axis)
            b.setMaximumWidth(28)
            b.setToolTip(f"Snap the normal to the {axis} axis.")
            b.clicked.connect(lambda _=False, v=vec: self._snap_membrane_normal(v))
            snap_row.addWidget(b)
        snap_row.addStretch(1)
        lay.addLayout(snap_row)

        orow = QHBoxLayout()
        orow.addWidget(QLabel("Centre offset:"))
        self.membrane_offset = NoScrollDoubleSpinBox()
        self.membrane_offset.setRange(-40.0, 40.0)
        self.membrane_offset.setSingleStep(1.0)
        self.membrane_offset.setDecimals(1)
        self.membrane_offset.setSuffix(" Å")
        self.membrane_offset.setToolTip(
            "Shift the plane's centre along the normal, relative to the "
            "last inferred position.")
        orow.addWidget(self.membrane_offset, 1)
        lay.addLayout(orow)

        hrow = QHBoxLayout()
        hrow.addWidget(QLabel("Half-thickness:"))
        self.membrane_half_thickness = NoScrollDoubleSpinBox()
        self.membrane_half_thickness.setRange(8.0, 25.0)
        self.membrane_half_thickness.setSingleStep(0.5)
        self.membrane_half_thickness.setDecimals(1)
        self.membrane_half_thickness.setSuffix(" Å")
        self.membrane_half_thickness.setToolTip(
            "Core half-thickness of the membrane -- also how far the patch/"
            "protein footprint boxes extend above and below the plane in "
            "the preview.")
        hrow.addWidget(self.membrane_half_thickness, 1)
        lay.addLayout(hrow)

        for w in (self.membrane_normal_x, self.membrane_normal_y, self.membrane_normal_z,
                 self.membrane_offset, self.membrane_half_thickness):
            w.valueChanged.connect(lambda _v: self.membranePlaneChanged.emit())

        self.membrane_preview_label = QLabel("")
        self.membrane_preview_label.setWordWrap(True)
        lay.addWidget(self.membrane_preview_label)

        self.membrane_embed_btn = QPushButton("Embed")
        self.membrane_embed_btn.setEnabled(False)
        self.membrane_embed_btn.setToolTip(
            "Tiles the real patch, computes which patch residues clash with "
            "the protein or fall outside the chosen size, and commits the "
            "merged system.")
        self.membrane_embed_btn.clicked.connect(self.membraneEmbedRequested.emit)
        lay.addWidget(self.membrane_embed_btn)
        lay.addStretch(1)
        return page

    def current_membrane_preset(self) -> Optional[str]:
        return self.membrane_preset.currentData()

    def _on_membrane_preset_index_changed(self, _i: int) -> None:
        self.refresh_membrane_preset_state()
        self.membranePresetChanged.emit()

    # Cap on how far a patch can be tiled past its own single-unit extent --
    # generous enough for a large multi-pass membrane protein (the motivating
    # case) while still keeping a runaway tile count (and the VMD merge time
    # that comes with it) bounded. Purely a UI guard; tile_patch() itself has
    # no such limit.
    _MAX_TILE_MULTIPLE = 4.0

    def refresh_membrane_preset_state(self) -> None:
        """(Re)seed the patch-size range and the Download button/
        availability label from the currently selected preset -- called on
        construction, whenever the preset changes, and by the controller
        after a download finishes (the preset that was just fetched may now
        be the selected one)."""
        key = self.current_membrane_preset()
        preset = ME.MEMBRANE_PRESETS.get(key) if key else None
        if preset is not None and preset.available():
            half_x, half_y = ME.patch_half_extent(preset)
            unit_x, unit_y = 2.0 * half_x, 2.0 * half_y
            max_x, max_y = unit_x * self._MAX_TILE_MULTIPLE, unit_y * self._MAX_TILE_MULTIPLE
            self.membrane_size_x.setEnabled(True)
            self.membrane_size_y.setEnabled(True)
            self.membrane_size_x.setRange(min(20.0, unit_x), max_x)
            self.membrane_size_y.setRange(min(20.0, unit_y), max_y)
            self.membrane_size_x.setValue(unit_x)      # default: use one whole patch, no tiling
            self.membrane_size_y.setValue(unit_y)
            self.membrane_download_btn.setVisible(False)
            self.membrane_availability_label.setText("")
            return

        self.membrane_size_x.setRange(0.0, 0.0)
        self.membrane_size_y.setRange(0.0, 0.0)
        self.membrane_size_x.setValue(0.0)
        self.membrane_size_y.setValue(0.0)
        self.membrane_size_x.setEnabled(False)
        self.membrane_size_y.setEnabled(False)
        if preset is not None and preset.is_downloadable():
            self.membrane_download_btn.setVisible(True)
            self.membrane_download_btn.setEnabled(True)
            urls = MDL.source_urls(preset)
            self.membrane_download_btn.setToolTip(
                "Will fetch directly from the original source, never "
                "bundled into ProtHub itself:\n" + "\n".join(urls))
            self.membrane_availability_label.setText(
                "Not downloaded yet — click Download preset… to fetch it "
                f"from its own source ({preset.citation_key or 'see description'}).")
        else:
            self.membrane_download_btn.setVisible(False)
            self.membrane_availability_label.setText(
                "Not built yet — see scripts/trim_membrane_patch.py."
                if preset is not None else "")

    def current_membrane_size(self) -> Tuple[float, float]:
        """(full_x, full_y) -- the chosen patch size in each in-plane
        dimension. Full widths, matching how they're shown/edited; the
        controller halves them for plan_embed's half_x/half_y (measured from
        the plane's own center) and doubles the halved figure back for
        tile_patch's target_x/target_y (the same full width, just routed
        through the same one spot)."""
        return self.membrane_size_x.value(), self.membrane_size_y.value()

    def set_membrane_plane_summary(self, text: str) -> None:
        self.membrane_plane_label.setText(text or "No plane set — click Infer plane.")

    def set_membrane_preview_summary(self, text: str) -> None:
        self.membrane_preview_label.setText(text)

    def set_membrane_embed_enabled(self, enabled: bool) -> None:
        self.membrane_embed_btn.setEnabled(bool(enabled))

    def _snap_membrane_normal(self, vec) -> None:
        self.membrane_normal_x.setValue(float(vec[0]))
        self.membrane_normal_y.setValue(float(vec[1]))
        self.membrane_normal_z.setValue(float(vec[2]))

    def _membrane_plane_fields(self):
        return (self.membrane_normal_x, self.membrane_normal_y, self.membrane_normal_z,
               self.membrane_offset, self.membrane_half_thickness)

    def set_membrane_plane_base(self, model: MembraneModel) -> None:
        """Reset the inline plane editor to ``model`` as the new base
        (offset=0) -- called after Infer plane runs. Mirrors the old
        MembraneDialog's own base-center/base-normal + offset scheme, just
        living in this panel instead of a transient dialog instance.
        Blocked signals avoid redundant membranePlaneChanged emissions for
        what is, from the user's point of view, one action."""
        self._membrane_plane_base_center = np.asarray(model.center, dtype=float)
        n = np.asarray(model.normal, dtype=float)
        self._membrane_plane_base_normal = n / (np.linalg.norm(n) or 1.0)
        self._membrane_plane_base_confidence = model.confidence
        self._membrane_plane_base_description = model.description
        fields = self._membrane_plane_fields()
        for w in fields:
            w.blockSignals(True)
        self.membrane_normal_x.setValue(float(self._membrane_plane_base_normal[0]))
        self.membrane_normal_y.setValue(float(self._membrane_plane_base_normal[1]))
        self.membrane_normal_z.setValue(float(self._membrane_plane_base_normal[2]))
        self.membrane_offset.setValue(0.0)
        self.membrane_half_thickness.setValue(float(model.half_thickness))
        for w in fields:
            w.blockSignals(False)
        self.set_membrane_plane_summary(model.summary())

    def clear_membrane_plane(self) -> None:
        """Reset to the no-plane-set state -- same fresh-start the old
        dialog-based flow got for free by never persisting a draft across
        sessions of opening it."""
        self._membrane_plane_base_center = None
        self._membrane_plane_base_normal = None
        self._membrane_plane_base_confidence = 0.0
        self._membrane_plane_base_description = ""
        fields = self._membrane_plane_fields()
        for w in fields:
            w.blockSignals(True)
        self.membrane_normal_x.setValue(0.0)
        self.membrane_normal_y.setValue(0.0)
        self.membrane_normal_z.setValue(1.0)
        self.membrane_offset.setValue(0.0)
        self.membrane_half_thickness.setValue(15.0)
        for w in fields:
            w.blockSignals(False)
        self.set_membrane_plane_summary("")

    def current_membrane_plane(self) -> Optional[MembraneModel]:
        """The live MembraneModel from the current inline field values, or
        None until Infer plane has established a base to offset from.
        confidence/description carry over from whatever Infer plane last
        found -- they describe how the plane was *found*, not how it's
        being edited, so tweaking the normal/offset/thickness fields by
        hand doesn't invalidate them."""
        if self._membrane_plane_base_center is None:
            return None
        n = np.array([self.membrane_normal_x.value(), self.membrane_normal_y.value(),
                     self.membrane_normal_z.value()], dtype=float)
        if np.linalg.norm(n) < 1e-6:
            n = self._membrane_plane_base_normal.copy()
        n = n / np.linalg.norm(n)
        center = self._membrane_plane_base_center + n * float(self.membrane_offset.value())
        return MembraneModel(
            normal=n, center=center,
            half_thickness=float(self.membrane_half_thickness.value()),
            confidence=self._membrane_plane_base_confidence,
            description=self._membrane_plane_base_description)

    def set_hydration_sites(self, rows) -> None:
        """rows: list of (n_hbonds, burial, partners_str)."""
        self.hydration_table.setRowCount(len(rows))
        for i, (n_hbonds, burial, partners) in enumerate(rows):
            chk = QTableWidgetItem()
            chk.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
            chk.setCheckState(Qt.Checked if n_hbonds >= _BRIDGING else Qt.Unchecked)
            self.hydration_table.setItem(i, 0, chk)
            self.hydration_table.setItem(i, 1, QTableWidgetItem(str(n_hbonds)))
            self.hydration_table.setItem(i, 2, QTableWidgetItem(str(burial)))
            self.hydration_table.setItem(i, 3, QTableWidgetItem(partners))
        self.hydrate_add_btn.setEnabled(bool(rows))

    def checked_hydration_indices(self) -> list:
        return [i for i in range(self.hydration_table.rowCount())
                if self.hydration_table.item(i, 0).checkState() == Qt.Checked]

    def clear_hydration_results(self) -> None:
        self.hydration_table.setRowCount(0)
        self.hydrate_add_btn.setEnabled(False)

    def _tick_bridging_hydration(self) -> None:
        for i in range(self.hydration_table.rowCount()):
            n_hbonds = int(self.hydration_table.item(i, 1).text())
            self.hydration_table.item(i, 0).setCheckState(
                Qt.Checked if n_hbonds >= _BRIDGING else Qt.Unchecked)

    # -- population --------------------------------------------------------
    def set_gaps(self, entries) -> None:
        """entries: list of (identity, label, blocked, kind) -- kind is
        "gap" (ordinary, SEQRES-detected) or "hole" (native, DBREF-detected,
        see core/construct.py's FusionHole); both share one list and one
        Fill selected button since, from here, they're the same action:
        residues missing at a known spot, blocked/grayed until fillable."""
        self.gaps.blockSignals(True)
        self.gaps.clear()
        for identity, label, blocked, kind in entries:
            it = QListWidgetItem(("⚠ " if blocked else "") + label)
            it.setData(_ID, identity)
            it.setData(_BLOCKED, bool(blocked))
            it.setData(_KIND, kind)
            if blocked:
                it.setForeground(Qt.gray)
            self.gaps.addItem(it)
        self.gaps.blockSignals(False)
        self._update_buttons()

    def current_gap(self):
        it = self.gaps.currentItem()
        return it.data(_ID) if it else None

    def _update_buttons(self):
        it = self.gaps.currentItem()
        self.fill_sel_btn.setEnabled(bool(it) and not it.data(_BLOCKED))

    def set_mutations(self, entries) -> None:
        """entries: list of (identity, label, checked, revertible, tooltip)."""
        self.mutations.blockSignals(True)
        self.mutations.clear()
        any_revertible = False
        for identity, label, checked, revertible, tooltip in entries:
            it = QListWidgetItem(label)
            it.setData(_MUT_ID, identity)
            if revertible:
                it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
                it.setCheckState(Qt.Checked if checked else Qt.Unchecked)
                any_revertible = True
            else:
                it.setFlags(it.flags() & ~Qt.ItemIsUserCheckable)
                it.setForeground(QColor("#9aa0a6"))
            if tooltip:
                it.setToolTip(tooltip)
            self.mutations.addItem(it)
        self.mutations.blockSignals(False)
        self.revert_mut_btn.setEnabled(any_revertible)
        # blockSignals above suppresses currentItemChanged for the whole
        # repopulation (clear() would otherwise fire it mid-rebuild, against
        # a list that isn't fully populated yet) -- emit once, after, so a
        # stale highlight from a previous scan gets cleared/updated.
        self.mutationSelectionChanged.emit()

    def checked_mutation_targets(self) -> list:
        """Identities of checked, checkable rows."""
        out = []
        for i in range(self.mutations.count()):
            it = self.mutations.item(i)
            if (it.flags() & Qt.ItemIsUserCheckable) and it.checkState() == Qt.Checked:
                out.append(it.data(_MUT_ID))
        return out

    def current_mutation_identity(self):
        """(chain, resid) of the currently highlighted row, or None."""
        it = self.mutations.currentItem()
        return it.data(_MUT_ID) if it else None

    def set_status(self, text: str) -> None:
        self.status.setText(text)

    # -- signal emitters ---------------------------------------------------
    def _scan(self):
        self.scanRequested.emit()
