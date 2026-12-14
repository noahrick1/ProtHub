"""StructureRepairController: pre-topology structure repair -- the structure
report (its own non-modal window, StructureReportWindow), gap filling,
engineered-mutation revert, cleanup (altloc resolution, waters & ions),
buried hydration, membrane embedding, and the waterbox (solvate/neutralize,
a guest section hosting WaterboxPanel) -- the "Modeling" tab's
modeling_panel (five independent CollapsibleSections plus the Waterbox guest
one, plus the report's own top button). Force-field-agnostic by
construction (plain coordinates/sequence via MDAnalysis) per the M17 tab
split's own stated design intent -- membrane embedding is the one section
that *can* end up touching a PSF, but only because the bundled lipid patch
already has one; see modeling_panel.py's own module docstring for the exact
"combined PSF if the protein already had one, coordinate-only otherwise"
behaviour.
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Optional

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox

from prothub.core import altlocs as ALT
from prothub.core import clashes as CL
from prothub.core import commands as C
from prothub.core import construct as CON
from prothub.core import hydrate as HY
from prothub.core import labels as LBL
from prothub.core import membrane_embed as ME
from prothub.core import pdb_header as PH
from prothub.core import rcsb_fetch as RCSB
from prothub.core import solvate as SV
from prothub.core import solvent as SOL
from prothub.core import structure_report as SR
from prothub.core.implicit_membrane import infer_membrane
from prothub.core.presets import PRESETS
from prothub.ui.altloc_dialog import AltlocDialog
from prothub.ui.solvent_dialog import SolventDialog
from prothub.viewer.representations import RepEntry

# Å. Past this a refinement has stopped producing a molecule -- the PDB writer
# refuses coordinates outside -1000..9999.999, and NGL sizes its buffers from
# the structure's extent -- so the frame is dropped rather than committed.
_MAX_STRUCTURE_COORD = 1.0e4

class StructureRepairController:
    def __init__(self, ctx, win, modeling_panel, waterbox_panel):
        self.ctx = ctx
        self.win = win
        self.modeling_panel = modeling_panel
        self.waterbox_panel = waterbox_panel

        self.modeling_panel.scanRequested.connect(self._on_scan_gaps)
        self.modeling_panel.fillSelectedRequested.connect(self._on_fill_selected)
        self.modeling_panel.gapSelectionChanged.connect(self._on_gap_selected)
        self.modeling_panel.presetRequested.connect(self._on_preset)
        self.modeling_panel.resolveAltlocsRequested.connect(self._on_resolve_altlocs)
        self.modeling_panel.reviewSolventRequested.connect(self._on_review_solvent)
        self.modeling_panel.hydrateBuriedRequested.connect(self._on_hydrate_scan)
        self.modeling_panel.hydrateAddRequested.connect(self._on_hydrate_add)
        self.modeling_panel.structureReportRequested.connect(self._on_structure_report_open)
        self.modeling_panel.scanMutationsRequested.connect(self._on_scan_mutations)
        self.modeling_panel.revertMutationsRequested.connect(self._on_revert_mutations)
        self.modeling_panel.mutationSelectionChanged.connect(
            lambda: self.win._highlight_mutation(self.modeling_panel.current_mutation_identity()))
        self.modeling_panel.hydration_section.toggled.connect(
            self._on_hydration_section_toggled)
        self.modeling_panel.membranePresetChanged.connect(self._refresh_membrane_preview)
        self.modeling_panel.membraneDownloadRequested.connect(self._on_membrane_download)
        self.modeling_panel.membraneSizeChanged.connect(self._refresh_membrane_preview)
        self.modeling_panel.membraneInferPlaneRequested.connect(self._on_membrane_infer_plane)
        self.modeling_panel.membranePlaneChanged.connect(self._refresh_membrane_preview)
        self.modeling_panel.membraneEmbedRequested.connect(self._on_membrane_embed)
        self.modeling_panel.membrane_section.toggled.connect(
            self._on_membrane_section_toggled)

        self.waterbox_panel.solvateRequested.connect(self._on_solvate)
        self.waterbox_panel.neutralizeRequested.connect(self._on_neutralize)
        self.modeling_panel.add_waterbox_section(self.waterbox_panel)

        self._structure_report_win = None   # StructureReportWindow, created on first open
        self._structure_report_findings: list = []
        self._construct_parts: list = []
        self._hydration_sites: list = []
        self._membrane_plane = None         # last inferred/set MembraneModel, read from the panel's inline fields

    def _on_scan_gaps(self) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        from prothub.core import rebuild as RB
        # Terminal gaps aren't fillable at all (ProMod3 -- the only
        # gap-fill backend this app has -- refuses to close them by
        # design), so there is nothing to gain from surfacing them here.
        res = RB.scan_gaps(comp.universe, comp.source, include_termini=False)
        self._compute_fusion_holes(comp)
        holes = self.ctx._fusion_holes
        gaps = self._exclude_fusion_leftover_gaps(res.gaps, holes)
        self.ctx._scan_gaps = gaps
        self.ctx._gap_points = self._compute_gap_points(comp, gaps + holes)
        # Native gaps (fusion-excised loops, see core/construct.py's
        # FusionHole) are listed in the *same* list as ordinary
        # crystallographic gaps -- both are "residues missing here," just
        # identified a different way and, for a native gap, disabled until
        # its fusion partner is actually gone (its own resolved+ready).
        self.modeling_panel.set_gaps(
            [(g.identity, g.label(), g.blocked, "gap") for g in gaps]
            + [(h.identity, "native loop: " + h.label(), not (h.resolved and h.ready), "hole")
               for h in holes])
        self._show_gap_markers()
        n_fillable = sum(1 for g in gaps if g.filled) + sum(1 for h in holes if h.resolved and h.ready)
        total = len(gaps) + len(holes)
        if total:
            self.modeling_panel.set_status(
                f"{total} gap(s) ({len(holes)} native); {n_fillable} fillable now. "
                "Click one, then Fill selected.")
        else:
            self.modeling_panel.set_status(res.error or "No missing residues found.")

    def _compute_gap_points(self, comp, gaps):
        """{gap identity: red-sphere position} — midpoint of the flanking anchor
        Cα atoms (single anchor for a terminus), in the current universe."""
        u = comp.universe
        points = {}
        for g in gaps:
            coords = []
            for anchor in (g.anchor_before, g.anchor_after):
                if anchor is None:
                    continue
                try:
                    sel = u.select_atoms(f"chainID {g.chain} and resid {anchor} and name CA")
                    if sel.n_atoms == 0:
                        sel = u.select_atoms(f"resid {anchor} and name CA")
                except Exception:
                    sel = u.atoms[[]]
                if sel.n_atoms:
                    coords.append(sel.positions.mean(axis=0))
            if coords:
                points[g.identity] = np.mean(coords, axis=0)
        return points

    def _show_gap_markers(self):
        """Red spheres for all scanned gaps; the selected one magenta and larger."""
        sel = self.modeling_panel.current_gap()
        specs = []
        for ident, pt in (self.ctx._gap_points or {}).items():
            chosen = ident == sel
            specs.append({"pos": [float(v) for v in pt],
                          "color": [0.85, 0.1, 0.85] if chosen else [0.9, 0.1, 0.1],
                          "radius": 2.4 if chosen else 1.6})
        self.ctx.viewer.set_marker_specs(specs)

    def _on_gap_selected(self) -> None:
        self._show_gap_markers()

    def _on_fill_selected(self) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        ident = self.modeling_panel.current_gap()
        if ident is None:
            return
        ident = tuple(ident)
        hole = next((h for h in self.ctx._fusion_holes if h.identity == ident), None)
        if hole is not None:
            self._fill_hole(comp, hole)
        else:
            self._fill_target(comp, ident)

    def _fill_target(self, comp, ident) -> None:
        from prothub.core import rebuild as RB
        self.win.statusBar().showMessage("Building residues via ProMod3…")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = RB.fill_gaps(comp.universe, comp.source, [ident], backend="promod3")
        finally:
            QApplication.restoreOverrideCursor()
        if not self._commit_fill(comp, res, boundaries=self._format_boundaries(ident)):
            return
        # Refresh the (merged) gap list -- the filled gap is gone -- and
        # markers; _on_scan_gaps recomputes fusion holes too, so the two
        # never drift out of sync with each other over a longer session.
        self._on_scan_gaps()

    def _compute_fusion_holes(self, comp) -> None:
        """Recompute ``ctx._fusion_holes`` from every detection path --
        DBREF dual-stretch arithmetic against the header (offline, always
        available), and, when a cache entry exists (only after "Load from
        PDB ID..."), RCSB's per-accession alignment against a modelled gap
        (accession_fusion_holes) and its reference-space coverage gap
        (sifts_fusion_holes, which catches a splice the header doesn't name
        -- 6S0L). Each can find holes the others can't (see core/construct.py's
        module docstring), so all run and are merged, de-duplicating by
        identity. Pure computation, no panel/status side effects."""
        header = PH.read(comp.source)
        cached = RCSB.cached_entry_for_source(comp.source) if comp.source else None
        ref_seqs = ({acc: rs.sequence for acc, rs in cached.reference_sequences.items()}
                    if cached else {})
        merged = list(CON.fusion_holes(comp.universe, header, ref_seqs))
        seen = {h.identity for h in merged}
        if cached:
            extra = (CON.accession_fusion_holes(comp.universe, comp.source, cached.entities, ref_seqs)
                     + CON.sifts_fusion_holes(comp.universe, cached.entities, ref_seqs))
            for h in extra:
                if h.identity not in seen:
                    seen.add(h.identity)
                    merged.append(h)
        merged.sort(key=lambda h: (h.chain, h.anchor_before))
        self.ctx._fusion_holes = merged

    @staticmethod
    def _format_boundaries(ident) -> str:
        """'chain A 5-7' for ``(chain, anchor_before, anchor_after)`` -- so
        the processing history names where a fill happened without a
        reader needing to reopen the structure. ``None`` at a chain terminus
        (no anchor on that side) reads as "start"/"end"."""
        chain, before, after = ident
        b = "start" if before is None else before
        a = "end" if after is None else after
        return f"chain {chain} {b}-{a}"

    @staticmethod
    def _merge_construct_parts(header_parts, sifts_parts):
        """Combine header-derived construct runs (SEQADV/DBREF) with
        SIFTS-derived ones, dropping a SIFTS run wherever it overlaps a
        header run on the same chain -- the header's label ("expression tag",
        the named partner accession) is the more specific of the two."""
        claimed = [(p.chain, set(p.resids)) for p in header_parts]
        out = list(header_parts)
        for sp in sifts_parts:
            sp_resids = set(sp.resids)
            if any(ch == sp.chain and rs & sp_resids for ch, rs in claimed):
                continue
            out.append(sp)
        out.sort(key=lambda p: (p.chain, p.resids[0]))
        return out

    @staticmethod
    def _exclude_fusion_leftover_gaps(gaps, holes):
        """Drop any ordinary gap starting or ending exactly at a native
        gap's own anchor -- the excised fusion partner's own leftover
        SEQRES content can land at either boundary of a filled native loop
        (or split across both), never a real gap, whether or not the
        native gap is itself fillable yet."""
        hole_anchors = {(h.chain, h.anchor_before, "before") for h in holes} | \
                       {(h.chain, h.anchor_after, "after") for h in holes}
        return [g for g in gaps
                if (g.chain, g.anchor_before, "before") not in hole_anchors
                and (g.chain, g.anchor_after, "after") not in hole_anchors]

    def _fill_hole(self, comp, hole) -> None:
        from prothub.core import rebuild as RB
        self.win.statusBar().showMessage("Building native loop via ProMod3…")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = RB.fill_fusion_hole(comp.universe, hole, backend="promod3")
        finally:
            QApplication.restoreOverrideCursor()
        boundaries = self._format_boundaries((hole.chain, hole.anchor_before, hole.anchor_after))
        if not self._commit_fill(comp, res, what="native loop residue(s)", boundaries=boundaries):
            return
        self._on_scan_gaps()

    def _commit_fill(self, comp, res, what: str = "residue(s)", boundaries: str = "") -> bool:
        """Shared tail of both fill flows once a RebuildResult is in hand:
        report failure, or apply a success (EditComponent, a yellow
        ball+stick highlight on the new atoms). Returns whether anything
        was actually applied, so each caller knows whether its own
        follow-up refresh still makes sense. ``boundaries`` (see
        :meth:`_format_boundaries`) names which anchor residues each fill
        happened between, so the processing history records where a fill
        was made, not just how many residues."""
        if not res.ok:
            QMessageBox.warning(self.win, "Fill failed", res.error)
            self.modeling_panel.set_status(res.error)
            return False
        if res.universe is None or not res.filled_residues:
            self.modeling_panel.set_status("Nothing to fill (already filled?).")
            return False
        suffix = f" ({boundaries})" if boundaries else ""
        self.win._run(C.EditComponent(
            comp, res.universe, f"Fill {res.n_residues} {what} in {comp.name}{suffix}"))
        if res.filled_selection:
            self.ctx._reps.setdefault(comp.name, []).append(
                RepEntry(self.win._new_rep_id(), res.filled_selection, "ball+stick", "yellow"))
            self.win._apply_structure_reps(comp.name)
            if self.ctx._current == comp.name:
                self.win._refresh_reps_ui()
        self.modeling_panel.set_status(
            f"Built {res.n_residues} {what} / +{res.n_atoms} atoms — yellow "
            "ball+stick.")
        return True

    # ============================================= engineered mutations (SEQADV)

    def _on_scan_mutations(self) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        from prothub.core import mutations as MU
        res = MU.detect_mutations(comp.universe, comp.source)
        entries = [(m.identity, m.label(), m.include, m.revertible, m.note)
                   for m in res.mutations]
        self.modeling_panel.set_mutations(entries)
        if not res.ok:
            self.modeling_panel.set_status(res.error)
        elif not res.mutations:
            self.modeling_panel.set_status(
                "No engineered mutations recorded (SEQADV) for this structure.")
        else:
            n = sum(1 for m in res.mutations if m.revertible)
            self.modeling_panel.set_status(
                f"{len(res.mutations)} engineered mutation(s) found; {n} revertible. "
                "Check/uncheck, then Revert checked to wildtype.")

    def _on_revert_mutations(self) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        targets = self.modeling_panel.checked_mutation_targets()
        if not targets:
            self.modeling_panel.set_status("No mutations checked.")
            return
        from prothub.core import mutations as MU
        self.win.statusBar().showMessage("Reverting mutation(s) via PDBFixer…")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = MU.revert_mutations(comp.universe, comp.source, targets)
        finally:
            QApplication.restoreOverrideCursor()
        if not res.ok:
            QMessageBox.warning(self.win, "Revert failed", res.error)
            self.modeling_panel.set_status(res.error)
            return
        self.win._run(C.EditComponent(
            comp, res.universe, f"Revert {len(res.reverted)} mutation(s) in {comp.name}"))
        if res.selection:
            self.ctx._reps.setdefault(comp.name, []).append(
                RepEntry(self.win._new_rep_id(), res.selection, "ball+stick", "orange"))
            self.win._apply_structure_reps(comp.name)
            if self.ctx._current == comp.name:
                self.win._refresh_reps_ui()
        self._on_scan_mutations()   # refresh the list against the new universe

        # PDBFixer rebuilds each side chain from a template, with no knowledge
        # of what is packed around it — two reverted residues that neighbour
        # each other are placed independently and can end up overlapping badly
        # enough to diverge a later refinement. Report it here, where the cause
        # is visible; resolving it belongs to the CHARMM clash minimization,
        # which sees the ligand and the real parameters. The local AMBER
        # refinement offered after gap filling is deliberately NOT offered
        # here: it strips heterogens and water, so a mutation reverted near the
        # binding site would relax into space the ligand actually occupies.
        from prothub.core import loop_minimize as LM
        status = (f"Reverted {len(res.reverted)} mutation(s) to wildtype "
                  f"({res.n_atoms} atom(s) rebuilt) — orange ball+stick.")
        contacts = LM.severe_contacts(comp.universe)
        if contacts:
            i, j, dist = contacts[0]
            a, b = comp.universe.atoms[i], comp.universe.atoms[j]
            status += (f" {len(contacts)} severe overlap(s) introduced — worst "
                       f"{dist:.2f} Å between {LBL.atom_label(a)} and "
                       f"{LBL.atom_label(b)}. Generate the PSF, then "
                       "minimize clashing atoms, before refining hydrogens.")
        self.modeling_panel.set_status(status)

    # --------------------------------- shared live-minimization streaming
    # Used by system_build_controller's own minimize flows (clashing
    # residues, whole structure, hydrogen positions) via win._start_min_stream/
    # win._stop_min_stream -- lives here only because MainWindow.__getattr__
    # forwards unresolved attributes to every registered controller.

    def _start_min_stream(self, comp, minimizer, label: str,
                          on_done=None) -> None:
        """Refine `comp` with `minimizer`, animating the viewer as it runs.

        One uninterrupted L-BFGS pass (:meth:`LoopMinimizer.run`) rather than a
        timer driving short bursts: each minimize() call restarts the
        optimizer, and short repeated calls never escape a severe overlap, so a
        timer-driven version reports convergence having moved nothing. The
        frame callback pumps the event loop instead, so the structure still
        animates as it relaxes without a worker thread.

        Coordinates stream to the viewer live, but the universe is written only
        once, at the end — a run that diverges or is abandoned must not leave a
        half-applied structure behind.
        """
        if minimizer.n_atoms != comp.n_atoms:
            return                              # atom order/count mismatch — skip
        if self.ctx._min_busy:
            return                              # re-entered through processEvents()

        name = comp.name
        note = getattr(minimizer, "note", "")
        shell = minimizer.n_shell_residues     # 0 for the whole-structure runs
        old_positions = comp.universe.atoms.positions.copy()
        self.ctx._min_cancel = False
        diverged = False

        what = f"{label} + {shell}-residue shell" if shell else label
        self.win.statusBar().showMessage(f"Refining {what} in '{name}' ({note}), live…")

        def _frame(pos) -> bool:
            # Checked before the frame is shown, let alone committed: NGL sizes
            # its buffers from the structure's extent, so a diverged frame
            # breaks the viewer as surely as it corrupts the structure.
            nonlocal diverged
            if (not np.isfinite(pos).all()
                    or float(np.abs(pos).max()) > _MAX_STRUCTURE_COORD):
                diverged = True
                return False
            self.ctx.viewer.update_coordinates(name, pos)
            QApplication.processEvents()
            return not self.ctx._min_cancel

        self.ctx._min_busy = True
        try:
            frames = minimizer.run(on_frame=_frame)
        except Exception:
            frames, diverged = 0, True
        finally:
            self.ctx._min_busy = False

        if self.ctx.asm.get(name) is not comp:      # structure replaced under us
            return
        if self.ctx._min_cancel:
            # Only _sync_all sets this, meaning something invalidated the
            # structure mid-run (a reload, an undo, a fresh fill). Committing
            # these positions on top of whatever it did would undo it, so the
            # run is abandoned rather than half-applied.
            self.ctx.viewer.update_coordinates(name, comp.universe.atoms.positions)
            self.win.statusBar().showMessage(
                f"Refinement of {label} in '{name}' stopped — structure unchanged.")
            return

        pos = None if diverged else minimizer.positions_angstrom()
        if pos is not None and (not np.isfinite(pos).all()
                                or float(np.abs(pos).max()) > _MAX_STRUCTURE_COORD):
            diverged = True
        if diverged:
            self.ctx.viewer.update_coordinates(name, old_positions)
            QMessageBox.warning(self.win, "Refinement diverged",
                f"Refining {label} in '{name}' diverged and was stopped — the "
                "structure is unchanged.\n\nThis usually means two atoms start "
                "essentially on top of each other. Run \"Detect clashes\", then "
                "\"Minimize clashing atoms\", before refining again.")
            self.win.statusBar().showMessage(
                f"Refinement of {label} diverged — structure left unchanged.")
            return

        comp.universe.atoms.positions = pos
        # A relaxed bond (e.g. a badly-stretched one pulled back to a normal
        # length) can only be recognized by re-perceiving bonds from the new
        # geometry — the clash cache is deliberately sticky across in-place
        # position changes (so a dragged-in overlap doesn't "bond" and hide
        # itself), which this minimization isn't.
        CL.invalidate_bonds(comp)
        # Streamed frames only pushed coordinates, so NGL's bond perception
        # (done once at load, from the pre-minimization geometry) can be off —
        # force a reload now to re-derive bonds from the relaxed geometry.
        self.win._sync_all(force_reload={name})
        self.win._refresh_clashes()
        self.win.statusBar().showMessage(f"Refined {label} in '{name}'.")
        if on_done:
            on_done(frames)

    def _stop_min_stream(self) -> None:
        """Abandon an in-flight refinement at its next frame.

        _sync_all calls this when something invalidates the structure, and the
        frame callback's processEvents() means that can now arrive *during* a
        run rather than only between timer ticks.
        """
        self.ctx._min_cancel = True

    # ========================================================== trajectory

    def _run_prune(self, comp, keep, text: str) -> str:
        """Run a prune (see ``C.prune_command``) and return a status-bar
        suffix reporting what happened to any PSF attached to ``comp`` —
        kept in sync, or detached because it couldn't be."""
        had_psf = comp.psf_path is not None
        self.win._run(C.prune_command(self.ctx.asm, comp, keep, text))
        # Any prune can be the one that makes a fusion hole's two anchors
        # file-adjacent (readiness -- see construct.FusionHole), not just a
        # structure-report fusion-partner removal specifically -- cheap
        # (local file/cache reads, no network) so it's fine to just always
        # refresh the (merged) gap list rather than have every one of this
        # method's callers guess whether their own prune was the relevant
        # one.
        self._on_scan_gaps()
        if not had_psf:
            return ""
        if comp.psf_path is not None:
            return " Attached PSF re-synced."
        return " Attached PSF could not be kept in sync — detached; regenerate before exporting."

    def _on_preset(self, key: str) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        label, fn = PRESETS[key]
        drop = fn(comp.universe)
        if drop.size == 0:
            self.win.statusBar().showMessage(f"{label}: nothing to remove.")
            return
        keep = C.keep_indices_from_drop(comp, drop)
        note = self._run_prune(comp, keep, label)
        self.win.statusBar().showMessage(f"{label}: removed {drop.size} atoms.{note}")

    def _on_resolve_altlocs(self) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        sites = ALT.scan(comp.universe)
        if not sites:
            self.win.statusBar().showMessage(
                "Resolve altlocs: this structure models no residue in more than "
                "one conformation.")
            return
        dlg = AltlocDialog(sites, self.win)
        if dlg.exec() != QDialog.Accepted:
            return
        drop = ALT.indices_to_drop(comp.universe, dlg.choices())
        if drop.size == 0:
            self.win.statusBar().showMessage("Resolve altlocs: nothing to remove.")
            return
        keep = C.keep_indices_from_drop(comp, drop)
        note = self._run_prune(comp, keep, "Resolve altlocs")
        self.win.statusBar().showMessage(
            f"Resolve altlocs: kept one conformer at {len(sites)} site(s), "
            f"removed {drop.size} atoms.{note}")

    def _on_structure_report_open(self) -> None:
        """"Structure report…" button: create the window on first use (its
        findings table and construct-trim checkboxes want more room than the
        340px-minimum dock can give them), otherwise just bring the existing
        one to the front -- then (re)scan into it. Non-modal (.show(), never
        .exec()), so the 3D viewer stays interactive and a finding row's
        residues can be highlighted there while the window is up."""
        if self._structure_report_win is None:
            from prothub.ui.structure_report_window import StructureReportWindow
            win = StructureReportWindow(self.win)
            win.rescanRequested.connect(self._on_structure_report_scan)
            win.trimRequested.connect(self._on_structure_report_trim)
            win.selectionChanged.connect(self._on_structure_report_row_changed)
            self._structure_report_win = win
        self._on_structure_report_scan()
        self._structure_report_win.show()
        self._structure_report_win.raise_()
        self._structure_report_win.activateWindow()

    def _on_structure_report_scan(self) -> None:
        """(Re)build the structure report and construct-sequence parts for
        the active component and populate the report window, if open."""
        win = self._structure_report_win
        comp = self.win._current_component()
        if not comp:
            self._structure_report_findings = []
            self._construct_parts = []
            if win is not None:
                win.set_findings([])
                win.set_status("")
                win.set_parts([])
            return
        findings, unavailable = SR.build(comp.universe, comp.source)
        self._structure_report_findings = findings
        if win is not None:
            win.set_findings([(f.severity, f.category, f.message) for f in findings])
            win.set_status(f"No header available: {unavailable}." if unavailable else "")

        # Construct runs come from the header (SEQADV/DBREF) and, independently,
        # from RCSB's SIFTS alignment when the structure was fetched by PDB ID
        # -- the latter catches a fusion partner the header doesn't name (6S0L),
        # and works even for an mmCIF-only entry with no PDB header at all.
        parts = CON.scan(comp.universe, PH.read(comp.source))
        cached = RCSB.cached_entry_for_source(comp.source) if comp.source else None
        if cached is not None:
            parts = self._merge_construct_parts(
                parts, CON.sifts_unaligned_runs(comp.universe, cached.entities))
        self._construct_parts = parts
        if win is not None:
            win.set_parts([
                (p.describe(),
                 "" if p.terminal else "Inside the chain — removing it leaves a "
                 "break that needs capping or gap filling.",
                 p.default_drop)
                for p in parts])

        if unavailable:
            summary = f"Structure report: {unavailable}."
        else:
            worst = SR.worst_severity(findings)
            summary = (f"Structure report: {len(findings)} finding(s) for '{comp.name}'"
                       + (f", worst is {worst}." if worst else "."))
        self.win.statusBar().showMessage(summary)

    def _on_structure_report_row_changed(self) -> None:
        """Selecting a finding with residues attached highlights them in the
        viewer -- same mechanism as the Engineered-mutations list's row
        selection (win._highlight_identities)."""
        win = self._structure_report_win
        idx = win.current_index() if win is not None else None
        residues = (self._structure_report_findings[idx].residues
                   if idx is not None and idx < len(self._structure_report_findings) else ())
        self.win._highlight_identities([(r.chain, r.resid) for r in residues])

    def _on_structure_report_trim(self) -> None:
        comp = self.win._current_component()
        win = self._structure_report_win
        if not comp or not self._construct_parts or win is None:
            return
        idx = win.checked_parts()
        chosen = [self._construct_parts[i] for i in idx]
        if not chosen:
            self.win.statusBar().showMessage("Structure report: nothing selected to trim.")
            return
        drop = CON.indices_to_drop(comp.universe, chosen)
        if drop.size == 0:
            self.win.statusBar().showMessage("Structure report: nothing removed.")
            return
        # Name what went and why: the history entry becomes a REMARK in every
        # PDB written afterwards, and "these residues were construct" is
        # exactly what a reader needs to know was deliberate.
        detail = ", ".join(f"{p.n_residues} {p.kind.replace('_', ' ')}" for p in chosen)
        text = f"Trim construct sequence from {comp.name} ({detail})"
        keep = C.keep_indices_from_drop(comp, drop)
        note = self._run_prune(comp, keep, text)
        self.win.statusBar().showMessage(
            f"Structure report: removed {drop.size} atom(s): {detail}.{note}")
        # The findings/parts just used are stale after a structural edit.
        self._on_structure_report_scan()

    def _confirm_report_errors(self, comp) -> bool:
        """Ask before building a PSF on a structure the entry says is broken.

        An incomplete ligand or a sugar with declared wrong chirality builds
        without complaint and simulates without complaint, so the moment it
        would otherwise pass unremarked is the moment worth interrupting. It
        warns rather than blocks: some incomplete het groups genuinely do not
        matter, and being unable to proceed is worse than being told.
        """
        findings, unavailable = SR.build(comp.universe, comp.source)
        if unavailable:
            return True
        errors = [f for f in findings if f.severity == "error"]
        if not errors:
            return True
        shown = "\n".join(f"• {f.message}" for f in errors[:6])
        more = f"\n…and {len(errors) - 6} more." if len(errors) > 6 else ""
        answer = QMessageBox.question(
            self.win, "Structure report",
            f"The deposited entry records {len(errors)} problem(s) with "
            f"'{comp.name}':\n\n{shown}{more}\n\nBuild the PSF anyway?",
            QMessageBox.Yes | QMessageBox.No, QMessageBox.Yes)
        return answer == QMessageBox.Yes

    def _on_review_solvent(self) -> None:
        comp = self.win._current_component()
        if not comp:
            return
        survey = SOL.scan(comp.universe)
        counts = survey.counts()
        if not sum(counts.values()):
            self.win.statusBar().showMessage(
                "Waters & ions: this structure models no water — nothing to review."
                + (f" {len(survey.ions)} ion(s) present, kept." if survey.ions else ""))
            return
        dlg = SolventDialog(survey, self.win)
        if dlg.exec() != QDialog.Accepted:
            return
        dropped = dlg.drop_categories()
        drop = SOL.indices_to_drop(comp.universe, survey, dropped)
        if drop.size == 0:
            self.win.statusBar().showMessage("Waters & ions: nothing to remove.")
            return

        # Name what survived, not just what went: the history entry becomes a
        # REMARK in every PDB written from this structure, and "kept the metal
        # shells" is the part a reader later needs to know was deliberate.
        kept = [f"{counts[c]} {c.replace('_', ' ')}"
                for c in SOL.CATEGORIES if c not in dropped and counts[c]]
        text = (f"Strip {drop.size} atoms of "
                + "/".join(sorted(c.replace('_', ' ') for c in dropped)) + " water"
                + (f" (kept {', '.join(kept)})" if kept else ""))
        keep = C.keep_indices_from_drop(comp, drop)
        note = self._run_prune(comp, keep, text)
        self.win.statusBar().showMessage(
            f"Waters & ions: {text.lower()}; {len(survey.ions)} ion(s) kept.{note}")

    def _on_hydrate_scan(self) -> None:
        """Propose a water at every buried, unsatisfied protein hydrogen-bond
        group (see :mod:`prothub.core.hydrate`) and populate the Modeling ->
        Hydration section's table -- non-modal (a CollapsibleSection, not a
        dialog), so the 3D viewer keeps accepting mouse-drag rotation while
        the candidates are marked and reviewed, unlike the modal dialog this
        replaced."""
        comp = self.win._current_component()
        if not comp:
            return
        self.win.statusBar().showMessage("Scanning for buried hydration sites…")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            result = HY.find_buried_hydration_sites(comp.universe)
        finally:
            QApplication.restoreOverrideCursor()
        if not result.ok:
            QMessageBox.warning(self.win, "Hydrate buried sites", result.error)
            return
        self._hydration_sites = list(result.sites)
        if not result.sites:
            self.modeling_panel.clear_hydration_results()
            self.ctx.viewer.clear_markers()
            self.win.statusBar().showMessage(
                "Hydrate buried sites: found no buried hydrogen-bond group without "
                "a partner — the structure's polar interior is already satisfied.")
            return

        self.ctx.viewer.set_marker_specs([
            {"pos": [float(v) for v in s.position], "color": (0.35, 0.6, 0.95),
             "radius": 0.55} for s in result.sites])
        self.modeling_panel.set_hydration_sites([
            (s.n_hbonds, s.burial, ", ".join(f"{lbl} {d:.1f} Å" for lbl, d in s.partners[:4]))
            for s in result.sites])
        self.win.statusBar().showMessage(
            f"Hydrate buried sites: {len(result.sites)} candidate(s) marked in the "
            "viewer — rotate to inspect, tick the ones to keep, then Add selected waters.")

    def _on_hydrate_add(self) -> None:
        chosen = self.modeling_panel.checked_hydration_indices()
        comp = self.win._current_component()
        if not comp or not chosen or not self._hydration_sites:
            self.win.statusBar().showMessage("Hydrate buried sites: nothing added.")
            return

        sites = [self._hydration_sites[i] for i in chosen]
        n_before = comp.universe.atoms.n_atoms
        had_psf = comp.psf_path is not None
        new_u = HY.add_sites(comp.universe, sites)
        self.win._run(C.EditComponent(
            comp, new_u, f"Add {len(sites)} buried water(s) to {comp.name}"))

        sel = HY.added_water_selection(n_before, comp.universe.atoms.n_atoms)
        self.ctx._reps.setdefault(comp.name, []).append(
            RepEntry(self.win._new_rep_id(), sel, "ball+stick", "yellow"))
        self.win._apply_structure_reps(comp.name)
        if self.ctx._current == comp.name:
            self.win._refresh_reps_ui()

        self.modeling_panel.clear_hydration_results()
        self.ctx.viewer.clear_markers()
        self._hydration_sites = []

        detached = " Attached PSF detached — regenerate before exporting." \
            if had_psf and comp.psf_path is None else ""
        self.win.statusBar().showMessage(
            f"Added {len(sites)} buried water(s) to '{comp.name}' (oxygen only — "
            f"Generate PSF builds the hydrogens).{detached}")

    def _on_hydration_section_toggled(self, *_args) -> None:
        """Clear the Hydration section's markers/table whenever it is *not*
        currently expanded -- covers both collapsing it directly and
        switching away to a different outer tool tab while it's still open
        (see the two connections in __init__ and main_window.py). Expanding
        a *different* CollapsibleSection must not clear it: sections are
        independently collapsible (any combination can be open at once), so
        this checks Hydration's own expanded state, not "the active
        sub-tab" -- there is no single one. Rotating the viewer itself never
        triggers this, since that's direct mouse interaction with the (now
        unblocked) NGL dock, not a section toggle."""
        tb = self.win.tool_tabbar
        on_modeling = tb.tabText(tb.currentIndex()) == "Modeling"
        hydration_open = on_modeling and self.modeling_panel.hydration_section.is_expanded()
        if not hydration_open and self._hydration_sites:
            self._hydration_sites = []
            self.modeling_panel.clear_hydration_results()
            self.ctx.viewer.clear_markers()

    # ================================================================ membrane

    def _on_membrane_download(self) -> None:
        """Fetch the selected preset's structure straight from its own
        source (see prothub.core.membrane_download's module docstring for
        why ProtHub never bundles a copy of its own) -- same wait-cursor/
        status-bar/QMessageBox convention system_build_controller's own
        toppar download (_on_download_toppar) already uses."""
        key = self.modeling_panel.current_membrane_preset()
        preset = ME.MEMBRANE_PRESETS.get(key) if key else None
        if preset is None or not preset.is_downloadable():
            return
        from prothub.core import membrane_download as MDL
        self.win.statusBar().showMessage(f"Downloading '{preset.label}'…")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = MDL.download_patch(preset)
        finally:
            QApplication.restoreOverrideCursor()
        self.modeling_panel.refresh_membrane_preset_state()
        if not res.ok:
            QMessageBox.critical(self.win, "Membrane preset download failed", res.error)
            self.win.statusBar().showMessage(f"Download of '{preset.label}' failed.")
            return
        n_residues = sum(res.resname_counts.values())
        toppar_note = (f" Also added {len(res.added_toppar_files)} parameter "
                       f"file(s) to the pool: {', '.join(res.added_toppar_files)}."
                       if res.added_toppar_files else "")
        self.win.statusBar().showMessage(
            f"'{preset.label}' ready: {n_residues} lipid residue(s), {res.n_atoms} atoms."
            + toppar_note)

    def _on_membrane_infer_plane(self) -> None:
        """Run the plane heuristic and seed the inline plane fields
        (normal/offset/half-thickness, in the panel itself now rather than
        a MembraneDialog popup) from the result -- the panel's "Infer
        plane" button. Falls back to a horizontal plane through the
        structure's centroid, flagged as a manual guess, when
        core.implicit_membrane.infer_membrane can't find a real one (e.g. a
        soluble protein with no membrane to detect)."""
        comp = self.win._current_component()
        if not comp:
            return
        model = infer_membrane(comp.universe)
        if model is None:
            from prothub.core.implicit_membrane import MembraneModel
            model = MembraneModel(
                normal=(0.0, 0.0, 1.0),
                center=comp.universe.atoms.positions.mean(axis=0),
                description="no automatic guess — adjust normal/offset by hand")
        self.modeling_panel.set_membrane_plane_base(model)
        self._refresh_membrane_preview()

    def _refresh_membrane_preview(self) -> None:
        """Cheap, geometry-only sanity check, redrawn live on every plane/
        preset/size change (membranePlaneChanged, membranePresetChanged,
        membraneSizeChanged) rather than behind a dedicated Preview button:
        the requested patch footprint and the protein's own in-plane
        footprint (core.membrane_embed.estimate_footprint), both drawn as 3D
        wireframe boxes spanning the plane's half_thickness so the
        membrane's depth is visible too -- no patch atoms loaded, no
        tiling, no clash detection. The real tile+clash computation only
        runs once, at Embed time (see _on_membrane_embed)."""
        comp = self.win._current_component()
        plane = self.modeling_panel.current_membrane_plane()
        if comp is None or plane is None:
            self._membrane_plane = None
            self.modeling_panel.set_membrane_preview_summary("")
            self.modeling_panel.set_membrane_embed_enabled(False)
            self.ctx.viewer.clear_membrane_footprint()
            return
        self._membrane_plane = plane
        self.modeling_panel.set_membrane_plane_summary(plane.summary())
        key = self.modeling_panel.current_membrane_preset()
        preset = ME.MEMBRANE_PRESETS.get(key) if key else None
        if preset is None or not preset.available():
            self.modeling_panel.set_membrane_preview_summary(
                "Select a downloaded preset to preview/embed." if preset is None
                else (f"'{preset.label}' isn't downloaded yet — "
                     + ("click Download preset… above." if preset.is_downloadable()
                        else "see scripts/trim_membrane_patch.py.")))
            self.modeling_panel.set_membrane_embed_enabled(False)
            self.ctx.viewer.clear_membrane_footprint()
            return
        full_x, full_y = self.modeling_panel.current_membrane_size()
        fp = ME.estimate_footprint(comp.universe, plane)
        self.modeling_panel.set_membrane_preview_summary(
            f"Patch footprint: {full_x:.0f}×{full_y:.0f} Å (blue). Protein "
            f"footprint in the membrane: ~{2 * fp.protein_half_x:.0f}×"
            f"{2 * fp.protein_half_y:.0f} Å (orange). Actual clashes/removals "
            "are only computed when you click Embed.")
        self.ctx.viewer.set_membrane_footprint(
            plane.center, plane.normal, full_x / 2.0, full_y / 2.0, plane.half_thickness,
            fp.protein_center, fp.protein_half_x, fp.protein_half_y)
        self.modeling_panel.set_membrane_embed_enabled(True)

    def _on_membrane_embed(self) -> None:
        comp = self.win._current_component()
        if not comp or self._membrane_plane is None:
            self.modeling_panel.set_status("Membrane: set a plane and a downloaded preset first.")
            return
        key = self.modeling_panel.current_membrane_preset()
        preset = ME.MEMBRANE_PRESETS.get(key) if key else None
        if preset is None or not preset.available():
            self.modeling_panel.set_status("Membrane: select a downloaded preset first.")
            return
        full_x, full_y = self.modeling_panel.current_membrane_size()
        self.win.statusBar().showMessage("Tiling membrane patch and checking for clashes…")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            tile_dir = Path(tempfile.mkdtemp(prefix="prothub_membrane_tile_"))
            tiled = ME.tile_patch(preset, full_x, full_y, tile_dir)
            if not tiled.ok:
                QMessageBox.warning(self.win, "Embed failed", tiled.error)
                return
            patch_u = ME.load_patch_files(tiled.psf_path, tiled.pdb_path)
            plan = ME.plan_embed(comp.universe, patch_u, self._membrane_plane, preset_key=key,
                                 half_x=full_x / 2.0, half_y=full_y / 2.0)
            if not plan.ok:
                QMessageBox.warning(self.win, "Embed failed", plan.error)
                return
            res = ME.embed(self.ctx.asm, comp, plan, preset, name=f"{comp.name}_membrane")
        finally:
            QApplication.restoreOverrideCursor()
        if not res.ok:
            QMessageBox.warning(self.win, "Embed failed", res.error)
            self.modeling_panel.set_status(res.error)
            return

        comp.visible = False   # keep the bare protein, but hide it -- same convention _merge uses
        self.win._run(res.command)
        merged = res.command.component
        self.win.structure_panel.select(merged.name)
        self.ctx.viewer.clear_membrane_footprint()
        # The plane was set relative to the bare protein; the newly-current
        # component is now the merged protein+lipid system, against which
        # that same plane's footprint would wrongly include the lipids just
        # added. Clear it so another Embed starts from a fresh Infer plane.
        self._membrane_plane = None
        self.modeling_panel.clear_membrane_plane()
        self.modeling_panel.set_membrane_embed_enabled(False)
        self.modeling_panel.set_membrane_preview_summary("")

        psf_note = (" Has a combined PSF." if merged.psf_path is not None
                   else " No PSF yet — Generate PSF (System building) builds one "
                        "for the combined system.")
        self.win.statusBar().showMessage(
            f"Embedded '{comp.name}' into '{merged.name}' ({merged.n_atoms} atoms, "
            f"{plan.n_removed_residues()} patch residue(s) removed for clashing/size)."
            f"{psf_note} The protein–patch boundary is not re-equilibrated — run "
            "Minimize whole structure (Refinement) or a short MD pass before using "
            "this for production.")

    def _on_membrane_section_toggled(self, *_args) -> None:
        """Same convention as _on_hydration_section_toggled: reset the
        Membrane section's plane/preview and clear its viewer overlay
        whenever it is not currently expanded (collapsed directly, or the
        outer tab switched away)."""
        tb = self.win.tool_tabbar
        on_modeling = tb.tabText(tb.currentIndex()) == "Modeling"
        membrane_open = on_modeling and self.modeling_panel.membrane_section.is_expanded()
        if not membrane_open and self._membrane_plane is not None:
            self._membrane_plane = None
            self.modeling_panel.clear_membrane_plane()
            self.modeling_panel.set_membrane_preview_summary("")
            self.modeling_panel.set_membrane_embed_enabled(False)
            self.ctx.viewer.clear_membrane_footprint()

    # ==================================================== solvate / ionize

    def _on_solvate(self, padding: float) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.waterbox_panel.set_status("Select a structure first.")
            return

        self.win.statusBar().showMessage("Solvating (gmx solvate)… this can take a moment")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            solv_res = SV.solvate_box(comp.universe, padding=padding)
        finally:
            QApplication.restoreOverrideCursor()

        if not solv_res.ok:
            QMessageBox.critical(self.win, "Solvate failed", solv_res.error or "See log.")
            self.waterbox_panel.set_status("Solvate failed — see dialog.")
            return

        new_comp = self.win._add_derived_component(
            comp, solv_res.universe, f"{comp.name}_solvated",
            f"Solvate '{comp.name}' (+{solv_res.n_waters_added} waters)")
        self.waterbox_panel.set_status(
            f"Solvated '{comp.name}' → new structure '{new_comp.name}': "
            f"+{solv_res.n_waters_added} waters, box ~"
            f"{solv_res.box_dims[0]:.0f}×{solv_res.box_dims[1]:.0f}×{solv_res.box_dims[2]:.0f} Å.")
        self.win.statusBar().showMessage(
            f"Solvated '{comp.name}' → '{new_comp.name}' "
            f"(+{solv_res.n_waters_added} waters; original kept, hidden).")

    def _on_neutralize(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.waterbox_panel.set_status("Select a structure first.")
            return

        self.win.statusBar().showMessage("Neutralizing… this can take a moment")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            # Protonation/metal confirmation lives on the System building
            # tab's Chemistry assignment section -- reached across tabs the
            # same way every controller reaches self.win.<other panel>,
            # since the net-charge estimate itself (core.residue_charge) is
            # keyed off those confirmed states, not a build target or a
            # built PSF (neither of which Waterbox depends on at all).
            ion_res = SV.ionize_neutralize(
                comp.universe,
                verdicts=self.win.system_build_panel.protonation_verdicts(),
                metal_sites=self.win.system_build_panel.metal_sites())
        finally:
            QApplication.restoreOverrideCursor()

        if not ion_res.ok:
            QMessageBox.critical(self.win, "Neutralize failed", ion_res.error or "See log.")
            self.waterbox_panel.set_status("Neutralize failed — see dialog.")
            return
        if ion_res.warnings:
            QMessageBox.warning(self.win, "Neutralize — incomplete charge estimate",
                "The net charge used to decide how many ions to add may be "
                "incomplete:\n\n" + "\n".join(ion_res.warnings))

        new_comp = self.win._add_derived_component(
            comp, ion_res.universe, f"{comp.name}_ionized",
            f"Neutralize '{comp.name}' (+{ion_res.n_ions_added} ions)")
        self.waterbox_panel.set_status(
            f"Neutralized '{comp.name}' → new structure '{new_comp.name}': "
            f"charge {ion_res.charge_before:+d} → {ion_res.charge_after:+d} "
            f"(+{ion_res.n_ions_added} ions).")
        self.win.statusBar().showMessage(
            f"Neutralized '{comp.name}' → '{new_comp.name}' "
            f"(+{ion_res.n_ions_added} ions; original kept, hidden).")

    # =============================================================== undo

