"""SystemBuildController: everything that needs or produces a build
artifact (a PSF today; an AMBER prmtop/inpcrd once Phase 3b lands) --
topology pool/coverage, ligand handling, protonation/disulfide/metal
chemistry assignment, PSF generation, geometry refinement (a guest section
hosting RefinementPanel), and docking prep. The "System building" tab's
system_build_panel, plus its one guest panel. Waterbox (solvate/neutralize)
moved to the Modeling tab (structure_repair_controller.py) once it stopped
needing a built PSF at all.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path
from typing import Dict, List, Optional

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QApplication, QDialog, QLabel, QMessageBox, QPlainTextEdit, QVBoxLayout,
)

from prothub.builds.amberff import backend as ABK
from prothub.builds.amberff import chemistry as ACHEM
from prothub.builds.amberff import ligand as ALIG
from prothub.builds.amberff import pool as APOOL
from prothub.builds.amberff import resync as _amber_resync  # noqa: F401 -- registers "amber" ArtifactKind
from prothub.builds.charmm import resync as _charmm_resync  # noqa: F401 -- registers "psf" ArtifactKind
# Order matters for these two (unlike the resync imports above, which are
# keyed lookups): core.build_targets.all_keys() returns registration order,
# and that's also the build-target picker's display order -- CHARMM before
# AMBER, matching today's combo order.
from prothub.builds.charmm import ui_target as _charmm_ui_target  # noqa: F401 -- registers "charmm" BuildTarget
from prothub.builds.amberff import ui_target as _amber_ui_target  # noqa: F401 -- registers "amber" BuildTarget
from prothub.builds.docking import ui_target as _docking_ui_target  # noqa: F401 -- registers "docking" BuildTarget
from prothub.core import artifacts as AK
from prothub.core import build_targets as BT
from prothub.core import clashes as CL
from prothub.core import commands as C
from prothub.core import conformers as CONF
from prothub.core import docking as DOCK
from prothub.core import io_mol2 as IM
from prothub.core import io_pdb
from prothub.core import labels as LBL
from prothub.core import implicit_membrane as IMEM
from prothub.core import loop_minimize as LM
from prothub.core import metals as MET
from prothub.core import disulfides as DIS
from prothub.core import provenance as PROV
from prothub.core import solvate as SV
from prothub.core import trajectory as TR
from prothub.builds.charmm import backend as BK
from prothub.builds.charmm import patches as PA
from prothub.builds.charmm import protonation as PR
from prothub.builds.charmm import psfbuilder as PB
from prothub.builds.charmm import toppar as TP
from prothub.builds.charmm import toppar_download as TD
from prothub.ui.file_dialogs import QFileDialog, TOPPAR
from prothub.viewer.representations import RepEntry
from prothub.ui.background import on_main_thread, run_blocking


def _build_target_options():
    """``[(key, label, tooltip), ...]`` for the build-target picker, sourced
    from the core.build_targets registry -- lists every target, an
    unavailable one disabled with the reason as its tooltip. Generic over
    however many targets are registered: a third target (GROMACS, docking
    input files, ...) needs only its own core.build_targets registration,
    not a change here. Docking-input-files isn't a registered target yet
    (sub-phase 3d)."""
    options = []
    for key in BT.all_keys():
        bt = BT.get(key)
        available, reason = bt.available()
        label = bt.label if available else f"{bt.label} — unavailable"
        tooltip = bt.description if available else f"unavailable: {reason}"
        options.append((key, label, tooltip))
    return options


class SystemBuildController:
    def __init__(self, ctx, win, system_build_panel, refinement_panel):
        self.ctx = ctx
        self.win = win
        self.system_build_panel = system_build_panel
        self.refinement_panel = refinement_panel

        self.refinement_panel.detectRequested.connect(self._on_detect_clashes)
        self.refinement_panel.liveToggled.connect(self._on_clash_live)
        self.refinement_panel.clearRequested.connect(self._clear_clashes_display)
        self.refinement_panel.minimizeRequested.connect(self._on_minimize_clashes)
        self.refinement_panel.globalMinimizeRequested.connect(self._on_global_minimize)
        self.refinement_panel.conformerBurstRequested.connect(self._on_conformer_burst)
        self.refinement_panel.optimizeHydrogensRequested.connect(self._on_optimize_hydrogens)
        self.refinement_panel.solventEnvironmentChanged.connect(self._on_solvent_env_changed)
        self.refinement_panel.editMembraneRequested.connect(self._on_edit_membrane)

        self.system_build_panel.downloadRequested.connect(self._on_download_toppar)
        self.system_build_panel.importRequested.connect(self._on_import_topology)
        self.system_build_panel.checkResiduesRequested.connect(self._on_check_residues)
        self.system_build_panel.scanMetalsRequested.connect(self._on_scan_metals)
        self.system_build_panel.scanProtonationRequested.connect(self._on_scan_protonation)
        self.system_build_panel.scanDisulfidesRequested.connect(self._on_scan_disulfides)
        self.system_build_panel.exportMol2Requested.connect(self._on_export_mol2)
        self.system_build_panel.viewTopologyRequested.connect(self._on_view_topology)
        self.system_build_panel.ligandSelectionChanged.connect(self.win._highlight_ligands)
        self.system_build_panel.protonationSelectionChanged.connect(
            lambda: self.win._highlight_mutation(self.system_build_panel.current_protonation_identity()))
        self.system_build_panel.disulfideSelectionChanged.connect(
            lambda: self.win._highlight_identities(self.system_build_panel.current_disulfide_identities()))
        self.system_build_panel.metalSelectionChanged.connect(
            lambda: self.win._highlight_identities(self.system_build_panel.current_metal_identities()))
        self.system_build_panel.generateRequested.connect(self._on_generate_psf)
        self.system_build_panel.neutralizeRequested.connect(self._on_neutralize)
        self.system_build_panel.generatePdbqtRequested.connect(self._on_generate_pdbqt)
        self.system_build_panel.reviewSolventRequested.connect(
            lambda: self.win._on_review_solvent())
        self.system_build_panel.aliasChosen.connect(self._on_alias_chosen)
        self.system_build_panel.inferDockingBoxRequested.connect(self._on_infer_docking_box)
        self.system_build_panel.previewDockingBoxRequested.connect(self._on_preview_docking_box)
        self.system_build_panel.exportVinaConfigRequested.connect(self._on_export_vina_config)
        self.system_build_panel.buildTargetChanged.connect(self._on_build_target_changed)
        self.system_build_panel.add_geometry_refinement_section(self.refinement_panel)
        self.system_build_panel.set_build_target_options(_build_target_options(), "charmm")
        # set_build_target_options() sets the combo's initial index with its
        # own signals blocked (so this doesn't recurse into buildTargetChanged
        # at construction time -- see its own docstring), which means nothing
        # else establishes the startup-correct visible/labeled state. Do that
        # explicitly here, through the exact same registry-driven calls
        # _on_build_target_changed uses for every later switch -- one source
        # of truth for "what's visible/labeled at target X" instead of a
        # separate, easily-drifting set of per-widget construction-time
        # defaults.
        self._on_build_target_changed("charmm")

    def _generate_verb(self) -> str:
        """The Generate action's target-appropriate verb ("Generate PSF" /
        "Generate topology" / ...), read from the core.build_targets
        registry -- the same source SystemBuildPanel.set_target_labels()
        uses -- so status/warning messages elsewhere in this controller
        always name the right action instead of a hardcoded "Generate
        PSF" regardless of the selected target."""
        bt = BT.get(self.system_build_panel.current_build_target())
        return bt.generate_verb if bt else "Generate"

    def _on_build_target_changed(self, target: str) -> None:
        """Toggle what the sections below mean for the selected build
        target: which target-scoped sections/guest sections are visible
        (SystemBuildPanel.set_visible_for_target -- CHARMM's pool/coverage
        block, PSF-backend picker, and the Geometry-refinement/Waterbox
        guest sections all have no AMBER equivalent yet, and vice versa
        for AMBER's own topology block) and the Generate/ligand-action
        labels (set_target_labels), both sourced from the
        core.build_targets registry so a third target needs no new
        branch here for either. Docking-input-files isn't a registered
        target yet (sub-phase 3d)."""
        bt = BT.get(target)
        self.system_build_panel.set_visible_for_target(target)
        self.system_build_panel.set_target_labels(bt)
        if target == "amber":
            self._refresh_amber_status()
        # The ligand list's per-row annotation (CHARMM pool coverage vs.
        # nothing) is target-dependent -- without this, switching targets
        # would leave a stale CHARMM "in pool"/"not in pool" annotation
        # showing under the just-relabeled "Ligands -> GAFF2 (antechamber)"
        # header until the next explicit "Check loaded structure".
        comp = self.win._export_target()
        if comp is not None:
            self._refresh_ligand_list(comp)

    def _refresh_amber_status(self) -> None:
        """AmberTools presence -- cheap, doesn't depend on the loaded
        structure, so refreshed whenever the AMBER target is (re)selected
        rather than only on "Check loaded structure"."""
        available, reason = APOOL.ambertools_available()
        if available:
            tleap = APOOL.find_tleap()
            self.system_build_panel.set_amber_status(f"Found: {tleap}")
        else:
            self.system_build_panel.set_amber_status(f"Not found — {reason}")

    def _on_detect_clashes(self) -> None:
        tol = self.refinement_panel.tolerance()
        # hidden components (e.g. a Merge/Solvate/Ionize/Generate-PSF source,
        # kept but hidden once its derived structure is added) sit at
        # essentially the same coordinates as their visible successor — as
        # separate components they're never "bonded", so leaving them in
        # would flag that near-total self-overlap as clashes against
        # everything actually shown.
        visible = [c for c in self.ctx.asm.components if c.visible]
        clashes, hlmap, n_total = CL.find_clashes(visible, tolerance=tol)
        self.ctx.viewer.set_clashes(hlmap)
        self.refinement_panel.set_results(clashes, n_total)
        self.win.statusBar().showMessage(f"{n_total} clash(es) with overlap > {tol:g} Å")

    def _on_clash_live(self, checked: bool) -> None:
        self.ctx._clash_live = checked
        if checked:
            self._on_detect_clashes()

    def _on_minimize_clashes(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.refinement_panel.set_status("Select a structure first.")
            return

        from prothub.core import loop_minimize as LM
        if not LM.HAVE_OPENMM:
            QMessageBox.warning(self.win, "Minimize clashes",
                "OpenMM/PDBFixer is not installed — this action is unavailable.")
            self.refinement_panel.set_status("Unavailable — OpenMM/PDBFixer not installed.")
            return
        if comp.psf_path is None:
            self.refinement_panel.set_status(
                "This action needs a real CHARMM PSF — Generate PSF above first.")
            return

        # Always re-detect fresh (visible components only, same as Detect
        # clashes) rather than reusing a possibly-stale prior result.
        visible = [c for c in self.ctx.asm.components if c.visible]
        _, hlmap, _ = CL.find_clashes(visible, tolerance=self.refinement_panel.tolerance())
        idx = hlmap.get(comp.name)
        if idx is None or len(idx) == 0:
            self.refinement_panel.set_status(
                f"No clashes detected for '{comp.name}' — nothing to minimize.")
            return

        self.win.statusBar().showMessage(
            "Preparing CHARMM refinement for clashing residues…")
        mzr = run_blocking(self.win, LM.build_clash_minimizer, comp.universe, comp.psf_path, idx,
                label="Setting up the CHARMM minimization…")
        if mzr is None:
            QMessageBox.warning(self.win, "Minimize clashes",
                "Could not set up the CHARMM minimization for this structure.")
            self.refinement_panel.set_status("Could not set up CHARMM minimization — see dialog.")
            return

        n_atoms = len(idx)
        old_positions = comp.universe.atoms.positions.copy()

        def _finish(frames: int, comp=comp, old=old_positions, n_atoms=n_atoms) -> None:
            new_positions = comp.universe.atoms.positions.copy()
            self.win._run(C.CoordinateSnapshot(
                comp, old, new_positions,
                f"Minimize {n_atoms} clashing atom(s) in {comp.name}"))
            self.refinement_panel.set_status(
                f"Minimized clashing atoms in '{comp.name}' — re-run Detect clashes "
                "to see what's left.")

        self.win._start_min_stream(comp, mzr, label="clashing residues", on_done=_finish)

    def _on_global_minimize(self) -> None:
        """Relax the whole selected structure unconditionally -- same
        physics as _on_minimize_clashes (build_clash_minimizer already
        minimizes every atom regardless of which ones "clashed"), just
        without requiring a clash to already be detected. Useful as a
        general pre-analysis relaxation pass, e.g. before Detect
        interactions (Analysis tab). Surfaced as the "Minimize whole
        structure" button."""
        comp = self.win._export_target()
        if comp is None:
            self.refinement_panel.set_status("Select a structure first.")
            return

        from prothub.core import loop_minimize as LM
        if not LM.HAVE_OPENMM:
            QMessageBox.warning(self.win, "Minimize whole structure",
                "OpenMM/PDBFixer is not installed — this action is unavailable.")
            self.refinement_panel.set_status("Unavailable — OpenMM/PDBFixer not installed.")
            return
        if comp.psf_path is None:
            self.refinement_panel.set_status(
                "This action needs a real CHARMM PSF — Generate PSF above first.")
            return

        env = self._resolve_environment(comp, "Minimize whole structure")
        if env is None:
            return
        implicit_solvent, membrane = env
        env_label = LM._env_label(implicit_solvent, membrane)

        self.win.statusBar().showMessage(
            f"Preparing whole-structure CHARMM minimization{env_label}…")
        mzr = run_blocking(self.win, LM.build_clash_minimizer, comp.universe, comp.psf_path,
                list(range(comp.n_atoms)),
                implicit_solvent=implicit_solvent,
                membrane=membrane,
                label="Setting up the CHARMM minimization…")
        if mzr is None:
            QMessageBox.warning(self.win, "Minimize whole structure",
                "Could not set up the CHARMM minimization for this structure.")
            self.refinement_panel.set_status("Could not set up CHARMM minimization — see dialog.")
            return

        old_positions = comp.universe.atoms.positions.copy()

        def _finish(frames: int, comp=comp, old=old_positions, env_label=env_label) -> None:
            new_positions = comp.universe.atoms.positions.copy()
            self.win._run(C.CoordinateSnapshot(
                comp, old, new_positions,
                f"Whole-structure minimization of {comp.name}{env_label}"))
            self.refinement_panel.set_status(
                f"Minimized the whole structure of '{comp.name}'{env_label}.")

        self.win._start_min_stream(comp, mzr, label="whole structure", on_done=_finish)

    def _on_conformer_burst(self, n_frames: int, steps_per_frame: int,
                            pocket_cutoff: float) -> None:
        """Run a brief real-CHARMM MD burst on the whole selected structure
        and report how much a region of interest moved from the starting
        pose — see prothub.core.conformers.build_conformer_burst. Focuses on
        the ligand currently selected in the Ligands → CGenFF list above,
        if any; otherwise reports whole-backbone RMSD."""
        comp = self.win._export_target()
        if comp is None:
            self.refinement_panel.set_status("Select a structure first.")
            return

        from prothub.core import conformers as CONF
        if not CONF.HAVE_OPENMM:
            QMessageBox.warning(self.win, "Conformational ensemble",
                "OpenMM is not installed — this action is unavailable.")
            self.refinement_panel.set_status("Unavailable — OpenMM not installed.")
            return
        if comp.psf_path is None:
            self.refinement_panel.set_status(
                "This action needs a real CHARMM PSF — Generate PSF above first.")
            return

        env = self._resolve_environment(comp, "Conformational ensemble")
        if env is None:
            return
        _implicit, membrane = env   # the burst always uses OBC2 GB; only the membrane is optional
        env_note = " + membrane" if membrane is not None else ""

        ligand_resname = self.system_build_panel.current_ligand_resname()
        self.win.statusBar().showMessage(
            f"Preparing conformer burst (CHARMM + OBC2{env_note})…")
        burst = run_blocking(self.win, CONF.build_conformer_burst, comp.universe, comp.psf_path, ligand_resname=ligand_resname,
                n_frames=int(n_frames), steps_per_frame=int(steps_per_frame),
                pocket_cutoff=float(pocket_cutoff), membrane=membrane,
                label="Setting up the conformer ensemble…")
        if burst is None:
            QMessageBox.warning(self.win, "Conformational ensemble",
                "Could not set up the conformer burst for this structure.")
            self.refinement_panel.set_status("Could not set up the conformer burst — see dialog.")
            return

        old_positions = comp.universe.atoms.positions.copy()

        def _finish(comp=comp, burst=burst, old=old_positions) -> None:
            new_positions = comp.universe.atoms.positions.copy()
            self.win._run(C.CoordinateSnapshot(
                comp, old, new_positions,
                f"Conformer burst of {comp.name} ({burst.n_frames} frames)"))
            self._attach_conformer_trajectory(comp, burst)

        self._start_conformer_stream(comp, burst, on_done=_finish)

    def _attach_conformer_trajectory(self, comp, burst) -> None:
        """Attach the burst's captured frames as a scrubbable trajectory (via
        the shared SessionController helper) and report the pocket RMSD."""
        summary = burst.summary()
        rmsd_msg = (
            f"{summary.pocket_description}:\n"
            f"mean RMSD {summary.mean_rmsd:.2f} Å, max {summary.max_rmsd:.2f} Å "
            f"over {summary.n_frames} frame(s).")
        if summary.still_relaxing:
            rmsd_msg += ("\n\nThe second half of the burst still moved noticeably more "
                         "than the first — this may not have converged yet; consider a "
                         "longer burst (more frames and/or steps/frame).")

        ok = self.win._attach_frames_as_trajectory(
            comp, burst.frames, info_title="Conformer burst finished", info_message=rmsd_msg)
        if ok:
            self.refinement_panel.set_status(
                f"Conformer burst of '{comp.name}': {summary.mean_rmsd:.2f} Å mean RMSD "
                f"({summary.n_frames} frames, now scrubbable in the Trajectory panel).")
        else:
            self.refinement_panel.set_status(
                f"Conformer burst done, trajectory not attached: {summary.mean_rmsd:.2f} Å mean RMSD.")

    def _start_conformer_stream(self, comp, burst, on_done=None) -> None:
        self._stop_conformer_stream()
        self.ctx._conformer_state = {"comp": comp, "name": comp.name, "burst": burst,
                                 "on_done": on_done}
        self.ctx._conformer_timer = QTimer(self.win)
        self.ctx._conformer_timer.timeout.connect(self._conformer_tick)
        self.ctx._conformer_timer.start(35)
        self.win.statusBar().showMessage(
            f"Running conformer burst on '{comp.name}' ({burst.pocket_description}), live…")

    def _conformer_tick(self) -> None:
        st = self.ctx._conformer_state
        if st is None:
            self._stop_conformer_stream(); return
        comp, burst, name = st["comp"], st["burst"], st["name"]
        if self.ctx.asm.get(name) is not comp:      # structure changed/removed
            self._stop_conformer_stream(); return
        done = burst.step()
        pos = burst.positions_angstrom()
        comp.universe.atoms.positions = pos
        self.ctx.viewer.update_coordinates(name, pos)
        rmsd = burst.rmsd_per_frame[-1] if burst.rmsd_per_frame else 0.0
        self.win.statusBar().showMessage(
            f"Conformer burst on '{name}': frame {len(burst.frames)}/{burst.n_frames} "
            f"(RMSD {rmsd:.2f} Å)…")
        if done:
            on_done = st["on_done"]
            self._stop_conformer_stream()
            CL.invalidate_bonds(comp)
            self.win._sync_all(force_reload={name})
            self._refresh_clashes()
            if on_done:
                on_done()

    def _stop_conformer_stream(self) -> None:
        if self.ctx._conformer_timer is not None:
            self.ctx._conformer_timer.stop()
            self.ctx._conformer_timer = None
        self.ctx._conformer_state = None

    def _on_optimize_hydrogens(self) -> None:
        """Reorient hydrogens (water H1/H2, polar sidechain H, ...) via a
        short CHARMM minimization (the structure's own real PSF + toppar
        parameters) that freezes every heavy atom and lets only hydrogens
        relax — see prothub.core.loop_minimize.build_hydrogen_minimizer."""
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure first.")
            return

        from prothub.core import loop_minimize as LM
        if not LM.HAVE_OPENMM:
            QMessageBox.warning(self.win, "Optimize hydrogens",
                "OpenMM/PDBFixer is not installed — this action is unavailable.")
            return
        if comp.psf_path is None:
            self.system_build_panel.set_status(
                "This action needs a real CHARMM PSF — Generate PSF first.")
            return

        # This refinement freezes the heavy atoms, so a pair of atoms sitting on
        # top of each other cannot relax: its strain has nowhere to go, and the
        # 300 K warmup that exists to rotate hydrogens over real barriers ejects
        # them instead. Minimize clashing atoms first -- that one moves every
        # atom and has a warmup built for this case.
        contacts = LM.severe_contacts(comp.universe)
        if contacts:
            i, j, dist = contacts[0]
            a, b = comp.universe.atoms[i], comp.universe.atoms[j]
            QMessageBox.warning(self.win, "Optimize hydrogens",
                f"{len(contacts)} pair(s) of atoms in '{comp.name}' are closer than "
                f"{LM.SEVERE_CONTACT_A} Å — the worst is {dist:.2f} Å between "
                f"{LBL.atom_label(a)} and {LBL.atom_label(b)}.\n\n"
                "Hydrogen refinement holds every heavy atom fixed, so an overlap "
                "this severe cannot relax and the refinement would diverge.\n\n"
                "Run \"Minimize clashing atoms\" first — it relaxes the whole "
                "structure and is built to resolve overlaps like this.")
            self.system_build_panel.set_status(
                f"Severe overlap ({dist:.2f} Å) — minimize clashing atoms "
                "(Geometry refinement) before optimizing hydrogens.")
            return

        self.win.statusBar().showMessage(
            "Preparing CHARMM hydrogen-only refinement (heavy atoms frozen)…")
        mzr = run_blocking(self.win, LM.build_hydrogen_minimizer, comp.universe, comp.psf_path,
                label="Setting up the CHARMM minimization…")
        if mzr is None:
            QMessageBox.warning(self.win, "Optimize hydrogens",
                "Could not set up the CHARMM hydrogen minimization for this structure.")
            return

        old_positions = comp.universe.atoms.positions.copy()

        def _finish(frames: int, comp=comp, old=old_positions) -> None:
            new_positions = comp.universe.atoms.positions.copy()
            self.win._run(C.CoordinateSnapshot(
                comp, old, new_positions,
                f"Optimize hydrogen positions in {comp.name}"))
            self.system_build_panel.set_status(
                f"Optimized hydrogen positions in '{comp.name}'. Re-run Detect "
                "clashes (Geometry refinement) to see what's left.")

        self.win._start_min_stream(comp, mzr, label="hydrogen positions", on_done=_finish)

    # ------------------------------------------------ solvent environment
    def _membrane_for(self, comp):
        """The stored MembraneModel iff it was inferred/edited for exactly this
        structure (invalidated by any atom-count-changing edit), else None."""
        key = (comp.name, comp.universe.atoms.n_atoms)
        if self.ctx._membrane_model_for == key:
            return self.ctx._membrane_model
        return None

    def _set_membrane(self, comp, model) -> None:
        self.ctx._membrane_model = model
        self.ctx._membrane_model_for = (comp.name, comp.universe.atoms.n_atoms)
        if model is not None:
            self.refinement_panel.set_membrane_summary(model.summary())
            self.ctx.viewer.set_membrane_slab(model.center, model.normal,
                                              model.half_thickness)
        else:
            self.refinement_panel.set_membrane_summary("")
            self.ctx.viewer.clear_membrane_slab()

    def _on_solvent_env_changed(self, env: str) -> None:
        if env != "membrane":
            self.ctx.viewer.clear_membrane_slab()
            return
        comp = self.win._export_target()
        if comp is None:
            self.refinement_panel.set_membrane_summary("select a structure first")
            return
        model = self._membrane_for(comp)
        if model is None:
            model = IMEM.infer_membrane(comp.universe)
            self._set_membrane(comp, model)
            if model is None:
                self.refinement_panel.set_membrane_summary(
                    "no membrane-like axis found — open Membrane… to set it manually")
        else:
            self._set_membrane(comp, model)   # redraw the slab

    def _refresh_membrane_preview(self) -> None:
        """Re-sync the viewer's membrane slab after a structure change / reload
        (called from session_controller._sync_all). The stored plane is
        invalidated by :meth:`_membrane_for`'s identity check; this clears or
        redraws the overlay to match."""
        self._on_solvent_env_changed(self.refinement_panel.solvent_environment())

    def _on_edit_membrane(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            return
        from prothub.ui.membrane_dialog import MembraneDialog
        model = self._membrane_for(comp) or IMEM.infer_membrane(comp.universe)
        if model is None:
            model = IMEM.MembraneModel(
                normal=(0.0, 0.0, 1.0),
                center=comp.universe.atoms.positions.mean(axis=0),
                description="no automatic guess — set the plane by hand")
        dlg = MembraneDialog(model, self.win)

        def _preview():
            self.ctx.viewer.set_membrane_slab(
                dlg.model().center, dlg.model().normal, dlg.model().half_thickness)

        def _reinfer():
            fresh = IMEM.infer_membrane(comp.universe)
            if fresh is not None:
                dlg.accept()
                self._set_membrane(comp, fresh)
                self._on_edit_membrane()

        dlg.previewChanged.connect(_preview)
        dlg.reinferRequested.connect(_reinfer)
        from PySide6.QtWidgets import QDialog
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._set_membrane(comp, dlg.model())
        else:                                   # restore the slab to the stored plane
            self._set_membrane(comp, self._membrane_for(comp))

    def _resolve_environment(self, comp, title: str):
        """(implicit_solvent, membrane) for a whole-structure relaxation, or
        None if the user asked for a membrane that couldn't be placed."""
        env = self.refinement_panel.solvent_environment()
        if env == "vacuum":
            return False, None
        if env == "gb":
            return True, None
        membrane = self._membrane_for(comp)
        if membrane is None:
            QMessageBox.warning(self.win, title,
                "No membrane plane is set for this structure. Open "
                "'Membrane…' (Solvent environment) to place it, or switch to "
                "'Implicit solvent (GB)'.")
            return None
        return True, membrane

    def _clear_clashes_display(self) -> None:
        self.ctx.viewer.clear_clashes()
        self.refinement_panel.clear_results()

    def _refresh_clashes(self) -> None:
        """After a model change: re-detect if live, else drop stale results."""
        if self.ctx._clash_live:
            self._on_detect_clashes()
        else:
            self._clear_clashes_display()

    # ============================================= preparation: gaps + fill + refine

    def _refresh_pool_status(self) -> None:
        st = TP.pool_status()
        self.system_build_panel.set_pool_status(bool(st["downloaded"]), int(st["n_residues"]),
                                       int(st["n_stream_files"]))

    def _on_download_toppar(self) -> None:
        self.win.statusBar().showMessage("Downloading CHARMM36 toppar (~14 MB)…")
        res = run_blocking(self.win, TD.download_toppar,
                label="Downloading the CHARMM36 parameters…")
        self._refresh_pool_status()
        if res.ok:
            self.system_build_panel.set_status(
                f"Downloaded {res.version}: {res.n_files} files, {res.n_residues} residues.")
            self.win.statusBar().showMessage(f"toppar ready — {res.n_residues} residues.")
            self._on_check_residues()
        else:
            QMessageBox.critical(self.win, "toppar download failed", res.error)
            self.win.statusBar().showMessage("toppar download failed.")

    def _sync_alias_state(self, comp) -> None:
        """Scope resname-alias state to the current structure. Aliases (auto
        or user-picked) and pending ambiguities stick across repeated checks
        of the SAME structure; only a genuinely different one starts over."""
        if id(comp.universe) != self.ctx._alias_universe_id:
            self.ctx._resname_aliases = {}
            self.ctx._pending_ambiguous = {}
        self.ctx._alias_universe_id = id(comp.universe)

    def _refresh_coverage_displays(self, comp) -> None:
        """Residue/Parameter coverage + the Ligands list, reflecting the
        CURRENT self.ctx._resname_aliases. Shared by _on_check_residues (after a
        plain check), _on_import_topology (after possibly auto-resolving or
        flagging a new ambiguity), and _on_alias_chosen (after a manual
        pick) — never touches the ambiguous-names list itself, see
        _on_alias_chosen's docstring for why."""
        resnames = set(comp.universe.atoms.resnames)
        matched, unmatched = TP.check_residues(resnames, resname_aliases=self.ctx._resname_aliases)
        self.system_build_panel.set_residue_report(matched, unmatched)
        _param_files, param_unmatched = TP.select_parameters(
            resnames, resname_aliases=self.ctx._resname_aliases)
        param_matched = sorted(resnames - set(param_unmatched))
        self.system_build_panel.set_parameter_report(param_matched, param_unmatched)
        self._refresh_ligand_list(comp)

    def _refresh_ligand_list(self, comp) -> None:
        """The Ligands list + its AMBER-side parameterization-cache status,
        reflecting the CURRENT build target. Split out from
        _refresh_coverage_displays so _on_build_target_changed can correct
        a stale CHARMM-pool/AMBER-cache annotation immediately on a target
        switch, without re-running the residue/parameter/alias scan above
        -- none of that has any target-dependence, and shouldn't restart
        just because the target combo changed."""
        groups = IM.ligand_groups(comp.universe)
        # Only CHARMM has a pool for a ligand to be "in"/"not in" -- AMBER
        # auto-parameterizes via antechamber (see _refresh_amber_ligand_status
        # below) and docking's Meeko prep needs no topology pool at all, so
        # skip the CHARMM-pool lookup entirely for any other target rather
        # than compute a CHARMM-pool answer to a question it doesn't ask.
        show_pool = self.system_build_panel.current_build_target() == "charmm"
        if show_pool:
            topo_sources = {g.resname: (src[0] if (src := TP.topology_source(
                                g.resname, self.ctx._resname_aliases)) else None)
                           for g in groups}
        else:
            topo_sources = {}
        self.system_build_panel.set_ligands(groups, backend=IM.have_backend(),
                                   topo_sources=topo_sources, meeko=DOCK.HAVE_MEEKO,
                                   show_pool_status=show_pool)
        self._refresh_amber_ligand_status(groups)

    def _refresh_amber_ligand_status(self, groups) -> None:
        """AMBER/docking analogue of the CHARMM residue/parameter coverage
        report above -- ff14SB itself needs no coverage check (it's not a
        pool to run out of), so the only per-structure question worth
        surfacing for either target is whether each ligand already has a
        cached GAFF2/AM1-BCC parameterization (see AmberLigandResult.cached
        / ligand.py's own content-hash cache). Updates both targets'
        status labels together from one pass over ``groups`` (harmless
        when the other target's own widget is hidden) rather than
        scanning the cache twice -- the two labels differ only in wording:
        AMBER's own build runs antechamber automatically if needed,
        docking's receptor build does not (see _on_generate_pdbqt's own
        gate). Runs the same times set_ligands() does, from the one shared
        _refresh_coverage_displays -- ``groups`` is exactly what that call
        just built the ligand list from, so this doesn't re-scan."""
        if not groups:
            self.system_build_panel.set_amber_ligand_status("No ligands detected.")
            self.system_build_panel.set_docking_ligand_status("No ligands detected.")
            return
        amber_lines, docking_lines = [], []
        for g in groups:
            variants = ALIG.cached_variants(g.resname)
            cached = f"parameterized before ({len(variants)} cached variant(s))"
            amber_lines.append(f"{g.resname}: " + (
                cached if variants else "not yet parameterized — will run automatically"))
            docking_lines.append(f"{g.resname}: " + (
                cached if variants else
                "not yet parameterized — needed before it can be included in the receptor"))
        self.system_build_panel.set_amber_ligand_status("\n".join(amber_lines))
        self.system_build_panel.set_docking_ligand_status("\n".join(docking_lines))

    def _atom_counts_by_resname(self, comp) -> dict:
        """{resname: atom count}, from the actual loaded structure -- only for
        names where every residue instance in THIS structure agrees on a
        count (a single alias can't correctly resolve two differently-sized
        instances sharing one truncated name anyway, so we don't try). Shared
        by _detect_and_apply_resname_aliases (exact-match narrowing) and
        _on_check_residues (nearest-match suggestion for whatever's still
        ambiguous after that)."""
        counts_by_name: dict = {}
        for res in comp.universe.residues:
            counts_by_name.setdefault(res.resname.upper(), set()).add(len(res.atoms))
        return {name: counts.pop() for name, counts in counts_by_name.items()
               if len(counts) == 1}

    def _detect_and_apply_resname_aliases(self, comp) -> list:
        """Check whether the topology pool resolves any of the structure's
        still-unmatched residue names via PDB's 4-character truncation (e.g.
        cardiolipin's real "TOCL2" can only ever appear as "TOCL" in a PDB).
        Runs on every residue check (not just right after an import): the
        pool may already have had the right file — e.g. from "Download
        CHARMM36 toppar" — well before the structure carrying the truncated
        name was ever loaded, so gating this on the import action alone
        would miss that case entirely. Returns the newly auto-resolved
        [(short, full), ...] pairs, if any, so the caller can fold them into
        its own status message rather than racing it with one of its own."""
        resnames = set(comp.universe.atoms.resnames)
        _matched, unmatched = TP.check_residues(resnames, resname_aliases=self.ctx._resname_aliases)
        atom_counts = self._atom_counts_by_resname(comp)
        candidates = TP.find_truncation_candidates(unmatched, atom_counts=atom_counts)
        auto_resolved = []
        for short, options in candidates.items():
            if short in self.ctx._pending_ambiguous or short in self.ctx._resname_aliases:
                continue  # already known about (awaiting a pick, or resolved)
            if len(options) == 1:
                self.ctx._resname_aliases[short] = options[0]
                auto_resolved.append((short, options[0]))
            else:
                self.ctx._pending_ambiguous[short] = options
        return auto_resolved

    def _on_import_topology(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self.win, "Import topology files", "",
            "CHARMM topology (*.rtf *.str *.top *.prm);;All files (*)", scope=TOPPAR)
        if not paths:
            return
        import shutil
        dest = TP.USER_TOPPAR_DIR
        dest.mkdir(parents=True, exist_ok=True)
        for p in paths:
            shutil.copy2(p, dest / Path(p).name)
        TP.refresh()
        self._refresh_pool_status()
        auto_resolved = self._on_check_residues() or []

        self.system_build_panel.set_status(f"Imported {len(paths)} topology file(s) into the pool.")
        msg = f"Imported {len(paths)} topology file(s)."
        if auto_resolved:
            msg += " Auto-resolved: " + ", ".join(f"{s} → {f}" for s, f in auto_resolved)
        self.win.statusBar().showMessage(msg)

    def _on_check_residues(self) -> list:
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_residue_report([], [])
            self.system_build_panel.set_residue_aliases({}, {})
            self.system_build_panel.set_parameter_report([], [])
            self.system_build_panel.set_ligands([])
            self.ctx._alias_universe_id = None
            self.ctx._resname_aliases = {}
            self.ctx._pending_ambiguous = {}
            self._refresh_readiness(None)
            return []
        self._sync_alias_state(comp)
        auto_resolved = self._detect_and_apply_resname_aliases(comp)
        # A pick made via the combo box (_on_alias_chosen) deliberately never
        # removes its own row from _pending_ambiguous — it can't safely touch
        # the list it lives in mid-signal. This is the safe place to drop
        # anything that's since been resolved, so a re-check doesn't keep
        # re-showing an already-answered row.
        self.ctx._pending_ambiguous = {s: opts for s, opts in self.ctx._pending_ambiguous.items()
                                   if s not in self.ctx._resname_aliases}
        self._refresh_coverage_displays(comp)
        # For whatever's still ambiguous even after exact-match narrowing
        # (see _detect_and_apply_resname_aliases): surface the atom-count-
        # nearest candidate as a labeled suggestion, e.g. a deprotonated
        # residue instance one atom short of every pool variant's exact
        # count. This never auto-applies anything -- it's still the user's
        # explicit combo-box pick that creates a resname_aliases entry.
        atom_counts = self._atom_counts_by_resname(comp)
        ambiguous_with_counts = {}
        for short, options in self.ctx._pending_ambiguous.items():
            n = atom_counts.get(short)
            closest = TP.closest_candidate_by_atom_count(options, n) if n is not None else None
            ambiguous_with_counts[short] = [
                (full, TP.resi_atom_count(full), full == closest) for full in options]
        self.system_build_panel.set_residue_aliases(ambiguous_with_counts, dict(self.ctx._resname_aliases))
        if auto_resolved:
            self.win.statusBar().showMessage(
                "Auto-resolved truncated residue name(s): "
                + ", ".join(f"{s} → {f}" for s, f in auto_resolved))
        self._refresh_readiness(comp)
        return auto_resolved

    def _on_alias_chosen(self, short: str, full: str) -> None:
        if full:
            self.ctx._resname_aliases[short] = full
            self.system_build_panel.set_status(f"Residue name alias: {short} → {full}")
        else:
            self.ctx._resname_aliases.pop(short, None)
        # Reflect the pick in Residue/Parameter coverage and the Ligands
        # list's color right away — but never touch the ambiguous-names list
        # itself (self.system_build_panel.alias_list): this handler runs synchronously
        # inside the picked combo box's own currentIndexChanged signal, and
        # rebuilding the list that combo box lives in would destroy it while
        # its own signal is still on the call stack. set_ligands rebuilds a
        # different, unrelated QListWidget, so that one's safe to refresh.
        comp = self.win._export_target()
        if comp is not None:
            self._refresh_coverage_displays(comp)
            self._refresh_readiness(comp)

    def _on_export_mol2(self, resnames) -> None:
        """The Ligands list's one per-ligand action button means a
        different thing per target (CGenFF MOL2 export, antechamber
        parameterization, ligand PDBQT export for docking) -- explicit
        3-way dispatch, no trailing ``else`` that would silently run
        CHARMM's own handler for an unrecognized target (see
        core.build_targets' module docstring on why)."""
        target = self.system_build_panel.current_build_target()
        if target == "charmm":
            self._on_export_mol2_charmm(resnames)
        elif target == "amber":
            self._on_parameterize_ligand_amber(resnames)
        elif target == "docking":
            self._on_export_ligand_pdbqt(resnames)

    def _on_export_mol2_charmm(self, resnames) -> None:
        comp = self.win._export_target()
        if comp is None:
            return
        if not IM.have_backend():
            QMessageBox.warning(self.win, "MOL2 export",
                "Need OpenBabel (obabel) or RDKit to write MOL2 with bond orders.")
            return
        if len(resnames) == 1:
            path, _ = QFileDialog.getSaveFileName(
                self.win, f"Export {resnames[0]} as MOL2", f"{resnames[0]}.mol2",
                "MOL2 (*.mol2);;All files (*)")
            if not path:
                return
            if not path.lower().endswith(".mol2"):
                path += ".mol2"
            targets = [(resnames[0], Path(path))]
        else:
            d = QFileDialog.getExistingDirectory(self.win, "Export MOL2 files to folder…")
            if not d:
                return
            targets = [(rn, Path(d) / f"{rn}.mol2") for rn in resnames]

        results = run_blocking(
            self.win, lambda: [IM.export_mol2(comp.universe, rn, p) for rn, p in targets],
            label="Exporting MOL2…")

        ok = [r for r in results if r.ok]
        bad = [r for r in results if not r.ok]
        if ok:
            lines = [f"{r.resname}: {r.n_atoms} atoms"
                     + (f", net charge {r.net_charge:+d}" if r.net_charge is not None else "")
                     + f" ({r.tool}) — {r.note}" for r in ok]
            body = "Wrote:\n• " + "\n• ".join(lines)
            body += ("\n\nUpload each MOL2 to the CGenFF server, then Import the "
                     "returned .str back into the pool.")
            if bad:
                body += "\n\nFailed:\n• " + "\n• ".join(f"{r.resname}: {r.error}" for r in bad)
            QMessageBox.information(self.win, "MOL2 exported", body)
            self.system_build_panel.set_status(f"Exported {len(ok)} MOL2 file(s) for CGenFF.")
        else:
            QMessageBox.warning(self.win, "MOL2 export failed",
                                "\n".join(f"{r.resname}: {r.error}" for r in bad))

    def _on_parameterize_ligand_amber(self, resnames) -> None:
        """AMBER analogue of _on_export_mol2_charmm: antechamber/parmchk2
        run in-process (no network hand-off the way CGenFF needs), so this
        writes the GAFF2 mol2/frcmod pair straight into the content-hash
        cache (see prothub.amberff.ligand's module docstring) rather than
        somewhere the user picks -- Generate topology's automatic path and
        this explicit button both read the same cache, so running this
        first just means Generate topology's own pass is a cache hit."""
        comp = self.win._export_target()
        if comp is None:
            return
        available, reason = APOOL.ambertools_available()
        if not available:
            QMessageBox.warning(self.win, "Ligand parameterization",
                f"AmberTools unavailable: {reason}")
            return

        results = run_blocking(
            self.win, lambda: [ALIG.parameterize_ligand(comp.universe, rn) for rn in resnames],
            label="Parameterizing ligand(s) (antechamber)…")

        ok = [r for r in results if r.ok]
        bad = [r for r in results if not r.ok]
        if ok:
            lines = [f"{r.resname}: {r.n_atoms} atoms, net charge {r.net_charge:+d}"
                     + (" (cached)" if r.cached else "")
                     + (f" — {len(r.needs_revision)} parameter(s) flagged for revision"
                        if r.needs_revision else "")
                     for r in ok]
            body = "Parameterized:\n• " + "\n• ".join(lines)
            if any(r.needs_revision for r in ok):
                body += ("\n\nSome GAFF2 parameters were filled in by analogy "
                         "(parmchk2's \"ATTN, need revision\" flag) — review before "
                         "production use.")
            if bad:
                body += "\n\nFailed:\n• " + "\n• ".join(f"{r.resname}: {r.error}" for r in bad)
            QMessageBox.information(self.win, "Ligand parameterized", body)
            self.system_build_panel.set_status(f"Parameterized {len(ok)} ligand(s) via antechamber.")
        else:
            QMessageBox.warning(self.win, "Ligand parameterization failed",
                                "\n".join(f"{r.resname}: {r.error}" for r in bad))

    def _on_export_ligand_pdbqt(self, resnames) -> None:
        comp = self.win._export_target()
        if comp is None:
            return
        if not DOCK.HAVE_MEEKO:
            QMessageBox.warning(self.win, "Ligand PDBQT export",
                "Meeko is not installed (pip install meeko) — cannot write a ligand PDBQT.")
            return
        if len(resnames) == 1:
            path, _ = QFileDialog.getSaveFileName(
                self.win, f"Export {resnames[0]} as ligand PDBQT", f"{resnames[0]}.pdbqt",
                "PDBQT (*.pdbqt);;All files (*)")
            if not path:
                return
            if not path.lower().endswith(".pdbqt"):
                path += ".pdbqt"
            targets = [(resnames[0], Path(path))]
        else:
            d = QFileDialog.getExistingDirectory(self.win, "Export ligand PDBQT files to folder…")
            if not d:
                return
            targets = [(rn, Path(d) / f"{rn}.pdbqt") for rn in resnames]

        remarks = PROV.build_provenance_remarks(comp.source, self.win._full_history_for(comp))
        results = run_blocking(
            self.win,
            lambda: [DOCK.prepare_ligand_pdbqt(comp.universe, rn, p, remarks=remarks)
                     for rn, p in targets],
            label="Preparing ligand PDBQT…")

        ok = [r for r in results if r.ok]
        bad = [r for r in results if not r.ok]
        if ok:
            lines = [f"{r.resname}: {r.n_atoms} atoms"
                     + (f", net charge {r.net_charge:+d}" if r.net_charge is not None else "")
                     + f" ({r.tool}) — {r.note}" for r in ok]
            body = "Wrote:\n• " + "\n• ".join(lines)
            if bad:
                body += "\n\nFailed:\n• " + "\n• ".join(f"{r.resname}: {r.error}" for r in bad)
            QMessageBox.information(self.win, "Ligand PDBQT exported", body)
            self.system_build_panel.set_status(f"Exported {len(ok)} ligand PDBQT file(s).")
        else:
            QMessageBox.warning(self.win, "Ligand PDBQT export failed",
                                "\n".join(f"{r.resname}: {r.error}" for r in bad))

    def _on_view_topology(self, resname: str) -> None:
        if self.system_build_panel.current_build_target() == "amber":
            self._on_view_topology_amber(resname)
        else:
            self._on_view_topology_charmm(resname)

    def _on_view_topology_charmm(self, resname: str) -> None:
        entry = TP.topology_source(resname, self.ctx._resname_aliases)
        if entry is None:
            QMessageBox.information(self.win, "No topology yet",
                f"No CHARMM topology for {resname} in the pool.\n\n"
                "Export it as MOL2, parameterise it on the CGenFF server, then "
                "import the returned .str.")
            return
        path, text = entry
        self._show_topology_dialog(
            resname, path, text or "(RESI found but block could not be extracted)")

    def _on_view_topology_amber(self, resname: str) -> None:
        """AMBER analogue of _on_view_topology_charmm: there's no pool
        entry to look up (see ligand.py's module docstring) -- the closest
        equivalent is whatever antechamber/parmchk2 already wrote to the
        content-hash cache for this resname, if anything has. Uses the
        same cheap cached_variants() the ligand-status label already uses,
        not parameterize_ligand()'s own exact-match check -- viewing
        doesn't need to prove the cached result still matches the
        structure's current atoms, only that *something* was cached."""
        variants = ALIG.cached_variants(resname)
        if not variants:
            QMessageBox.information(self.win, "No topology yet",
                f"{resname} hasn't been parameterized yet.\n\n"
                "It will be parameterized automatically (GAFF2 atom types + "
                "AM1-BCC charges via antechamber) when you Generate topology, "
                "or press \"Parameterize…\" above to run it ahead of time.")
            return
        cache_dir = max(variants, key=lambda p: p.stat().st_mtime)
        parts = []
        if len(variants) > 1:
            parts.append(f"({len(variants)} cached variant(s) for {resname} — "
                         "showing the most recently parameterized)")
        for fname in ("lig_gaff2.mol2", "lig.frcmod"):
            fpath = cache_dir / fname
            if fpath.exists():
                parts.append(f"--- {fname} ---\n{fpath.read_text()}")
        self._show_topology_dialog(resname, cache_dir, "\n\n".join(parts))

    def _show_topology_dialog(self, resname: str, path, text: str) -> None:
        dlg = QDialog(self.win)
        dlg.setWindowTitle(f"{resname} — {path.name}")
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel(f"From {path}"))
        view = QPlainTextEdit(text)
        view.setReadOnly(True)
        view.setFont(QFont("monospace"))
        lay.addWidget(view)
        dlg.resize(600, 440)
        dlg.exec()

    def _on_scan_metals(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure first.")
            return
        sites = run_blocking(self.win, MET.detect_sites, comp.universe,
                label="Scanning for metal sites…")
        self.ctx._metal_universe_id = id(comp.universe)
        self.system_build_panel.set_metal_sites(sites)
        self.system_build_panel.set_status(
            f"{len(sites)} metal site(s) — confirm ligands, then {self._generate_verb()}."
            if sites else "No metal coordination detected.")
        self._refresh_protonation_conflicts(comp)
        self._refresh_disulfide_conflicts(comp)
        self._refresh_readiness(comp)

    def _refresh_protonation_conflicts(self, comp) -> None:
        """Re-flag protonation verdicts against currently confirmed metal
        ligands, whichever scan (metals or protonation) just changed. A
        metal-coordinating Asp/Glu/His donates a specific electronic state to
        the metal that PropKa has no way to know about — see
        `protonation.flag_metal_conflicts`. No-op unless a protonation scan
        for this exact structure exists to refresh."""
        if id(comp.universe) != self.ctx._protonation_universe_id:
            return
        verdicts = self.system_build_panel.protonation_verdicts()
        if not verdicts:
            return
        sites = (self.system_build_panel.metal_sites()
                 if id(comp.universe) == self.ctx._metal_universe_id else [])
        newly = PR.flag_metal_conflicts(verdicts, sites)
        self.system_build_panel.set_protonation_verdicts(verdicts)
        if newly:
            cur = self.system_build_panel.status.text()
            self.system_build_panel.set_status(
                cur + f" {len(newly)} also coordinate a metal site — "
                f"unconfirmed by default; review before {self._generate_verb()}.")

    def _on_scan_disulfides(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure first.")
            return
        pairs = run_blocking(self.win, DIS.detect_pairs, comp.universe,
                label="Scanning for disulfides…")
        self.ctx._disulfide_universe_id = id(comp.universe)
        self.system_build_panel.set_disulfide_pairs(pairs)
        self.system_build_panel.set_status(
            f"{len(pairs)} disulfide candidate(s) — confirm, then {self._generate_verb()}."
            if pairs else "No disulfide candidates detected.")
        self._refresh_disulfide_conflicts(comp)
        self._refresh_readiness(comp)

    def _refresh_disulfide_conflicts(self, comp) -> None:
        """Re-flag disulfide pairs against currently confirmed metal ligands,
        whichever scan (metals or disulfides) just changed — a Cys can't be
        both a confirmed metal ligand and a disulfide partner (see
        `disulfides.flag_metal_conflicts`). No-op unless a disulfide scan for
        this exact structure exists to refresh."""
        if id(comp.universe) != self.ctx._disulfide_universe_id:
            return
        pairs = self.system_build_panel.disulfide_pairs()
        if not pairs:
            return
        sites = (self.system_build_panel.metal_sites()
                 if id(comp.universe) == self.ctx._metal_universe_id else [])
        newly = DIS.flag_metal_conflicts(pairs, sites)
        self.system_build_panel.set_disulfide_pairs(pairs)
        if newly:
            cur = self.system_build_panel.status.text()
            self.system_build_panel.set_status(
                cur + f" {len(newly)} disulfide pair(s) also coordinate a "
                f"metal site — unconfirmed by default; review before {self._generate_verb()}.")

    def _on_scan_protonation(self, pH: float) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure first.")
            return
        if not PR.HAVE_PROPKA:
            QMessageBox.warning(self.win, "Protonation scan",
                "PropKa is not installed — protonation scanning is unavailable.")
            self.system_build_panel.set_status("Protonation scan unavailable — PropKa not installed.")
            return

        self.win.statusBar().showMessage("Scanning protonation states (PropKa)…")
        scan = run_blocking(self.win, PR.predict, comp.universe, pH=pH,
                label="Predicting protonation (PropKa)…")

        if not scan.ok:
            QMessageBox.critical(self.win, "Protonation scan failed", scan.error or "See log.")
            self.system_build_panel.set_status("Protonation scan failed — see dialog.")
            return

        self.ctx._protonation_universe_id = id(comp.universe)
        self.system_build_panel.set_protonation_verdicts(scan.verdicts)
        n = len(scan.changed())
        # "the default state" is deliberately not attributed to any one
        # force field: PropKa's verdict is force-field-agnostic (see
        # Verdict's own docstring) -- "default" means "nothing unusual
        # flagged", and whichever builder runs then applies *its own*
        # default tautomer/protonation for that residue (CHARMM's autopsf
        # and AMBER's ff14SB pick different defaults for HIS, for one).
        self.system_build_panel.set_status(
            f"Protonation scan (pH {pH:g}): {n} residue(s) predicted away from "
            "the default state"
            + (f" — confirm which to apply, then {self._generate_verb()}." if n else "."))
        self._refresh_protonation_conflicts(comp)
        self._refresh_readiness(comp)

    def _refresh_readiness(self, comp=None) -> None:
        """Surface the id(universe) staleness state _gather_charmm_patches
        already checks at Generate-PSF time (this class's own
        _metal_universe_id/_protonation_universe_id/_disulfide_universe_id/
        _alias_universe_id) proactively, via the System-building tab's
        ReadinessStrip -- a pure read of existing state, no new detection
        logic. Called after every scan (metals/protonation/disulfides/
        residue check/alias pick) so a chip flips the moment its own scan
        changes. Also reached from _on_current_changed's tail call to
        _on_check_residues -- _refresh_structure_panel (called by every
        _sync_all, i.e. after any structural edit) always re-emits
        StructurePanel.currentChanged even when the selected row didn't
        change, so that reset-and-recheck already runs after every edit,
        not just an actual selection change; no separate hook was needed
        here."""
        if comp is None:
            comp = self.win._export_target()
        self._refresh_neutralize_state(comp)
        if comp is None:
            for key in ("coverage", "protonation", "disulfides", "metals", "aliases"):
                self.system_build_panel.set_readiness(key, "unknown", "No structure selected.")
            self.system_build_panel.set_section_badges({"topology": "", "chemistry": ""})
            return
        uid = id(comp.universe)

        # "Coverage"/"aliases" are specifically about matching residues
        # against a CHARMM36-style topology pool (toppar.py) -- a concept
        # that doesn't exist for every target (AMBER's ff14SB ships inside
        # AmberTools, no pool to be missing from). Computed for real only
        # for the one target that actually has this concept; every other
        # target gets an explicit, honest "not applicable" rather than
        # silently inheriting CHARMM's answer -- a target that gains its
        # own equivalent concept later should get its own real branch here,
        # the same way "charmm" does, not fall into this default.
        if self.system_build_panel.current_build_target() == "charmm":
            resnames = set(comp.universe.atoms.resnames)
            _matched, unmatched = TP.check_residues(resnames, resname_aliases=self.ctx._resname_aliases)
            cov_state = "attention" if unmatched else "ok"
            cov_detail = (f"{len(unmatched)} residue type(s) with no topology — import "
                         "their .rtf/.str, or they'll be rejected/stripped."
                         if unmatched else "Every residue type has a topology.")
            alias_state = "attention" if self.ctx._pending_ambiguous else "ok"
            alias_detail = (f"{len(self.ctx._pending_ambiguous)} truncated residue name(s) "
                            "still need a pick below." if self.ctx._pending_ambiguous else
                            "No ambiguous residue names pending.")
        else:
            cov_state, cov_detail = "ok", "Not applicable for this build target."
            alias_state, alias_detail = "ok", "Not applicable for this build target."
        self.system_build_panel.set_readiness("coverage", cov_state, cov_detail)
        self.system_build_panel.set_readiness("aliases", alias_state, alias_detail)

        def _scan_state(scanned_uid, n_review):
            if scanned_uid is None:
                return "unknown", "Not yet scanned for this structure."
            if scanned_uid != uid:
                return "attention", ("Stale — the structure changed since this scan. "
                                     f"Re-scan before {self._generate_verb()}.")
            if n_review:
                return "attention", f"{n_review} item(s) flagged for review below."
            return "ok", "Scanned and current."

        n_proto = (sum(1 for v in self.system_build_panel.protonation_verdicts() if v.conflict)
                  if self.ctx._protonation_universe_id == uid else 0)
        proto_state, proto_detail = _scan_state(self.ctx._protonation_universe_id, n_proto)
        self.system_build_panel.set_readiness("protonation", proto_state, proto_detail)

        n_disu = (sum(1 for p in self.system_build_panel.disulfide_pairs() if p.conflict)
                 if self.ctx._disulfide_universe_id == uid else 0)
        disu_state, disu_detail = _scan_state(self.ctx._disulfide_universe_id, n_disu)
        self.system_build_panel.set_readiness("disulfides", disu_state, disu_detail)

        metal_state, metal_detail = _scan_state(self.ctx._metal_universe_id, 0)
        self.system_build_panel.set_readiness("metals", metal_state, metal_detail)

        def _badge(*states):
            return "⚠" if "attention" in states else ""
        self.system_build_panel.set_section_badges({
            "topology": _badge(cov_state, alias_state),
            "chemistry": _badge(proto_state, disu_state, metal_state),
        })

    def _check_stale_scans(self, comp) -> dict:
        """Which of metals/protonation/disulfides/resname-aliases were
        confirmed on a *different* structure state than ``comp``'s current
        universe -- shared by the CHARMM and AMBER chemistry gatherers,
        since both need to warn and skip a scan that's gone stale (e.g. a
        metal ligand toggled after protonation/disulfides were already
        scanned) rather than silently building from data that no longer
        matches. A scan that was simply never run (nothing confirmed) is
        not "stale", just not requested -- only True when something *is*
        confirmed but against a different universe instance.
        """
        uid = id(comp.universe)
        return {
            "metals": bool(self.system_build_panel.metal_sites())
                     and uid != self.ctx._metal_universe_id,
            "protonation": bool(self.system_build_panel.protonation_verdicts())
                          and uid != self.ctx._protonation_universe_id,
            "disulfides": bool(self.system_build_panel.disulfide_pairs())
                         and uid != self.ctx._disulfide_universe_id,
            "aliases": bool(self.ctx._resname_aliases)
                      and uid != self.ctx._alias_universe_id,
        }

    def _gather_charmm_patches(self, comp):
        """Resolve the System-building panel's currently-confirmed metal/protonation/
        disulfide/resname-alias state into (work_u, patches, manage_disulfides,
        resname_aliases) — the inputs psfgen needs, shared by Generate PSF and
        Generate PDBQT so both build from identical, consistent state. Also
        re-checks for stale conflicts (e.g. a metal ligand toggled after
        protonation/disulfides were already scanned) so one can't sneak
        through unnoticed."""
        self._refresh_protonation_conflicts(comp)
        self._refresh_disulfide_conflicts(comp)
        stale = self._check_stale_scans(comp)

        calls, notes = [], []
        sites = self.system_build_panel.metal_sites()
        if sites:
            if stale["metals"]:
                QMessageBox.warning(self.win, "Re-scan metals",
                    "The metal sites were detected on a different structure state. "
                    "Re-scan for metal sites before generating, or the PSF will be "
                    "built without metal patches.")
            else:
                metal_patches = PA.build_patches(sites)
                calls += metal_patches.calls
                notes += metal_patches.notes

        work_u = comp.universe
        verdicts = self.system_build_panel.protonation_verdicts()
        if verdicts:
            if stale["protonation"]:
                QMessageBox.warning(self.win, "Re-scan protonation",
                    "Protonation states were predicted on a different structure "
                    "state. Re-scan protonation before generating, or the PSF "
                    "will use CHARMM's default states.")
            else:
                work_u = PR.apply_his_states(comp.universe, verdicts)
                proto_patches = PA.build_protonation_patches(verdicts)
                calls += proto_patches.calls
                notes += proto_patches.notes

        manage_disulfides = False
        pairs = self.system_build_panel.disulfide_pairs()
        if pairs:
            if stale["disulfides"]:
                QMessageBox.warning(self.win, "Re-scan disulfides",
                    "The disulfide pairs were detected on a different structure "
                    "state. Re-scan before generating, or psfgen's own automatic "
                    "≤3.0 Å disulfide detection will be used instead of your "
                    "confirmed selection.")
            else:
                manage_disulfides = True
                disu_patches = PA.build_disulfide_patches(pairs)
                calls += disu_patches.calls
                notes += disu_patches.notes

        resname_aliases = dict(self.ctx._resname_aliases)
        if resname_aliases and stale["aliases"]:
            QMessageBox.warning(self.win, "Re-check residues",
                "Residue-name aliases were resolved on a different structure "
                "state. Re-check residues before generating, or the PSF will "
                "be built without them (any residue that needs one will "
                "fail to match a topology).")
            resname_aliases = {}

        patches = PA.PatchSet(calls=calls, notes=notes) if calls else None
        return work_u, patches, manage_disulfides, resname_aliases

    def _gather_amber_chemistry(self, comp):
        """AMBER analogue of :meth:`_gather_charmm_patches`: resolve the
        panel's currently-confirmed protonation/disulfide/metal state into
        the inputs :func:`prothub.builds.amberff.backend.generate_amber` needs.

        Cannot reuse ``psf/patches.py``'s ``PatchSet``/``PatchCall``
        machinery -- that module's whole shape (slot-indexed patches,
        atoms resolved after a first psfgen pass) exists because psfgen's
        patch model needs post-build atom resolution; tleap has none of
        that, it is entirely pre-``loadpdb`` resname rewrites plus explicit
        ``bond`` lines (see :mod:`prothub.builds.amberff.chemistry`). Returns
        ``(verdicts, disulfide_pairs, metal_sites)`` -- the confirmed
        objects themselves, filtered to what's still fresh; a caller passes
        these straight into ``generate_amber``, which does the actual
        resname/bond-line translation.
        """
        self._refresh_protonation_conflicts(comp)
        self._refresh_disulfide_conflicts(comp)
        stale = self._check_stale_scans(comp)

        sites = self.system_build_panel.metal_sites()
        if sites and stale["metals"]:
            QMessageBox.warning(self.win, "Re-scan metals",
                "The metal sites were detected on a different structure state. "
                "Re-scan for metal sites before generating, or the AMBER build "
                "will run without the metal-site gating check.")
            sites = []

        verdicts = self.system_build_panel.protonation_verdicts()
        if verdicts and stale["protonation"]:
            QMessageBox.warning(self.win, "Re-scan protonation",
                "Protonation states were predicted on a different structure "
                "state. Re-scan protonation before generating, or the AMBER "
                "build will use ff14SB's default states.")
            verdicts = []

        pairs = self.system_build_panel.disulfide_pairs()
        if pairs and stale["disulfides"]:
            QMessageBox.warning(self.win, "Re-scan disulfides",
                "The disulfide pairs were detected on a different structure "
                "state. Re-scan before generating, or every Cys will build as "
                "a free thiol instead of your confirmed disulfides.")
            pairs = []

        return verdicts, pairs, sites

    def _on_generate_psf(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure to build a topology for.")
            return
        if not self.win._confirm_report_errors(comp):
            self.win.statusBar().showMessage(
                "Generation cancelled — see the Structure report.")
            return
        if self.system_build_panel.current_build_target() == "amber":
            self._generate_amber_topology(comp)
        else:
            self._generate_charmm_psf(comp)

    def _confirm_psf_segments(self, segments) -> bool:
        """BK.generate_psf's confirm_segments callback: show what the build
        actually produced -- segment assignment is a real decision the
        backend makes on its own (autopsf's own resid-gap/geometry
        heuristics on the psfgen path, see psfbuilder.py's module
        docstring) -- and let the user back out before it's written to the
        chosen path."""
        lines = [f"{s.segid}: {s.n_residues} residue(s), {s.n_atoms} atom(s) "
                 f"({s.first_resname}{s.first_resid} – {s.last_resname}{s.last_resid})"
                 for s in segments]
        text = (f"This build produced {len(segments)} segment(s):\n\n" + "\n".join(lines)
               + "\n\nContinue?")
        return QMessageBox.question(
            self.win, "Confirm segments", text,
            QMessageBox.Yes | QMessageBox.No) == QMessageBox.Yes

    def _generate_charmm_psf(self, comp) -> None:
        work_u, patches, manage_disulfides, resname_aliases = self._gather_charmm_patches(comp)

        path, _ = QFileDialog.getSaveFileName(
            self.win, f"Generate PSF for '{comp.name}'", f"{comp.name}.psf",
            "PSF (*.psf);;All files (*)")
        if not path:
            return
        if not path.lower().endswith(".psf"):
            path += ".psf"
        self.win.statusBar().showMessage(
            f"Generating PSF via {BK.BACKEND_LABELS[BK.PSFGEN]}… "
            "(this can take a moment)")
        # The segment-confirmation callback opens a dialog, so it must run on the
        # UI thread even though generate_psf itself runs on the worker.
        res = run_blocking(
            self.win, BK.generate_psf, work_u, path, patches=patches,
            manage_disulfides=manage_disulfides,
            resname_aliases=resname_aliases,
            backend=BK.PSFGEN,
            confirm_segments=on_main_thread(self._confirm_psf_segments),
            label="Generating the PSF (psfgen)…")

        if res.ok:
            gen_text = (f"Generate PSF for '{comp.name}' "
                        f"({res.n_atoms} atoms, charge {res.total_charge:+.2f})")
            if resname_aliases:
                gen_text += " — resname aliases: " + ", ".join(
                    f"{old}→{new}" for old, new in resname_aliases.items())
            if res.patches_applied:
                gen_text += f" — {len(res.patches_applied)} patch(es): " + "; ".join(
                    res.patches_applied)
            if res.resid_map:
                gen_text += (f" — {len(res.resid_map)} residue(s) renumbered "
                             "for insertion codes (deposited numbers preserved, see REMARK)")
            # psfgen writes the output PDB itself, so the provenance block
            # io_pdb.write_pdb would have carried is applied afterwards. The
            # new component (and its AddComponent command, tagged with just
            # gen_text) doesn't exist yet at this point, so gen_text is
            # appended by hand here rather than coming from _full_history_for.
            remarks = PROV.build_provenance_remarks(
                comp.source, self.win._full_history_for(comp) + [gen_text],
                resid_map=res.resid_map)
            run_blocking(self.win, PROV.prepend_remarks, res.pdb_path, remarks,
                         label="Writing the PDB…")

            self.ctx._last_psf, self.ctx._last_pdb = res.psf_path, res.pdb_path
            psf_artifact = AK.Artifact(kind="psf", paths={"psf": res.psf_path, "pdb": res.pdb_path})
            new_u = run_blocking(self.win, AK.get("psf").load, psf_artifact,
                                 label="Loading the new PSF…")
            # psfgen renumbered any insertion-code residue; put the deposited
            # numbering back as a label so what is reported matches the file
            # and the literature, while the topology keeps its unique integers.
            LBL.apply_original_numbering(new_u, res.resid_map)
            new_comp = None
            if new_u is not None:
                new_comp = self.win._add_derived_component(
                    comp, new_u, f"{comp.name}_psf", gen_text,
                    psf_path=res.psf_path, pdb_path=res.pdb_path)
                if new_comp is not None:
                    new_comp.resid_map = dict(res.resid_map)
            self.ctx._last_comp = new_comp

            msg = (f"PSF: {res.psf_path}\nPDB: {res.pdb_path}\n\n"
                   f"Atoms: {res.n_atoms}\nTotal charge: {res.total_charge:+.3f}")
            if res.patches_applied:
                msg += "\n\nPatches:\n• " + "\n• ".join(res.patches_applied)
            if res.warnings:
                msg += "\n\nNotes:\n• " + "\n• ".join(res.warnings)
            if new_comp is None:
                msg += "\n\n(Written to disk, but couldn't be loaded back in as a structure.)"
            QMessageBox.information(self.win, "PSF generated", msg)

            status = (f"PSF written — {res.n_atoms} atoms, charge {res.total_charge:+.2f}"
                      + (f", {len(res.patches_applied)} patch(es)." if res.patches_applied else "."))
            if new_comp is not None:
                status += f" Loaded as new structure '{new_comp.name}'."
            else:
                status += " Could not reload it as a structure — see dialog."
            self.system_build_panel.set_status(status)
            self.win.statusBar().showMessage(
                f"PSF generated: {res.n_atoms} atoms, charge {res.total_charge:+.2f}")
        elif res.error == "cancelled by user":
            self.system_build_panel.set_status("PSF generation cancelled — segments not confirmed.")
            self.win.statusBar().showMessage("PSF generation cancelled.")
        else:
            QMessageBox.critical(self.win, "PSF generation failed", res.error or "See log.")
            self.system_build_panel.set_status("PSF generation failed — see dialog.")
            self.win.statusBar().showMessage("PSF generation failed.")

    def _generate_amber_topology(self, comp) -> None:
        verdicts, pairs, sites = self._gather_amber_chemistry(comp)

        ligand_resnames = self.system_build_panel.all_ligand_resnames()
        ligand_results = []
        if ligand_resnames:
            self.win.statusBar().showMessage(
                f"Parameterizing {len(ligand_resnames)} ligand(s) via antechamber… "
                "(this can take a moment)")
            ligand_results = run_blocking(
                self.win,
                lambda: [ALIG.parameterize_ligand(comp.universe, rn) for rn in ligand_resnames],
                label="Parameterizing ligand(s) (antechamber)…")
            failed = [r for r in ligand_results if not r.ok]
            if failed:
                QMessageBox.critical(self.win, "Ligand parameterization failed",
                    "\n".join(f"{r.resname}: {r.error}" for r in failed))
                self.system_build_panel.set_status(
                    "Ligand parameterization failed — see dialog.")
                self.win.statusBar().showMessage("Ligand parameterization failed.")
                return

        path, _ = QFileDialog.getSaveFileName(
            self.win, f"Generate AMBER topology for '{comp.name}'", f"{comp.name}.prmtop",
            "AMBER prmtop (*.prmtop);;All files (*)")
        if not path:
            return
        if not path.lower().endswith(".prmtop"):
            path += ".prmtop"
        out_prmtop = Path(path)
        out_inpcrd = out_prmtop.with_suffix(".inpcrd")

        self.win.statusBar().showMessage(
            "Generating AMBER topology via tleap… (this can take a moment)")
        res = run_blocking(self.win, ABK.generate_amber, comp.universe, out_prmtop, out_inpcrd,
                protonation_verdicts=verdicts, disulfide_pairs=pairs,
                metal_sites=sites, ligands=ligand_results,
                label="Building the AMBER topology (tleap)…")

        if res.ok:
            gen_text = (f"Generate AMBER topology for '{comp.name}' "
                        f"({res.n_atoms} atoms, charge {res.total_charge:+.2f})")
            if res.renames_applied:
                gen_text += f" — {len(res.renames_applied)} protonation rename(s): " + "; ".join(
                    res.renames_applied)
            if res.disulfides_applied:
                gen_text += f" — {len(res.disulfides_applied)} disulfide(s) applied"
            if ligand_results:
                gen_text += f" — {len(ligand_results)} ligand(s) parameterized via antechamber"
            # Unlike a psfgen PDB, prmtop/inpcrd have no REMARK-equivalent
            # comment convention to prepend provenance into -- gen_text/
            # _full_history_for is the only record for this artifact.

            amber_artifact = AK.Artifact(
                kind="amber", paths={"prmtop": res.prmtop_path, "inpcrd": res.inpcrd_path})
            new_u = AK.get("amber").load(amber_artifact)
            new_comp = None
            if new_u is not None:
                new_comp = self.win._add_derived_component(
                    comp, new_u, f"{comp.name}_amber", gen_text, artifact=amber_artifact)
                if new_comp is not None:
                    new_comp.resid_map = dict(res.resid_map)
            self.ctx._last_comp = new_comp

            msg = (f"prmtop: {res.prmtop_path}\ninpcrd: {res.inpcrd_path}\n\n"
                   f"Atoms: {res.n_atoms}\nTotal charge: {res.total_charge:+.3f}")
            if res.renames_applied:
                msg += "\n\nProtonation renames:\n• " + "\n• ".join(res.renames_applied)
            if res.disulfides_applied:
                msg += f"\n\nDisulfides applied: {len(res.disulfides_applied)}"
            if res.unmatched:
                msg += "\n\nUnrecognized residues:\n• " + "\n• ".join(res.unmatched)
            if res.warnings:
                msg += "\n\nNotes:\n• " + "\n• ".join(res.warnings)
            if new_comp is None:
                msg += "\n\n(Written to disk, but couldn't be loaded back in as a structure.)"
            QMessageBox.information(self.win, "AMBER topology generated", msg)

            status = f"AMBER topology written — {res.n_atoms} atoms, charge {res.total_charge:+.2f}."
            if new_comp is not None:
                status += f" Loaded as new structure '{new_comp.name}'."
            else:
                status += " Could not reload it as a structure — see dialog."
            self.system_build_panel.set_status(status)
            self.win.statusBar().showMessage(
                f"AMBER topology generated: {res.n_atoms} atoms, charge {res.total_charge:+.2f}")
        else:
            QMessageBox.critical(self.win, "AMBER topology generation failed",
                                 res.error or "See log.")
            self.system_build_panel.set_status("AMBER topology generation failed — see dialog.")
            self.win.statusBar().showMessage("AMBER topology generation failed.")

    # ============================================================ neutralize

    @staticmethod
    def _topology_kind(comp) -> Optional[str]:
        """"psf" / "amber" when ``comp`` has that built topology attached, else None."""
        if comp.psf_path is not None:
            return "psf"
        if "amber" in comp.artifacts:
            return "amber"
        return None

    def _refresh_neutralize_state(self, comp=None) -> None:
        """Enable Neutralize only for a structure with a topology, and say what
        it will do -- the net charge is read from that topology, so without one
        there is nothing to read."""
        panel = self.system_build_panel
        if comp is None:
            comp = self.win._export_target()
        if comp is None:
            panel.set_neutralize_state(False, "Select a structure first.")
            return
        kind = self._topology_kind(comp)
        if kind is None:
            panel.set_neutralize_state(
                False, "This structure has no topology yet. Generate it first: the net "
                       "charge, including lipids and ligands, is read from it.")
            return
        charge = SV.topology_charge(comp.universe)
        if charge is None:
            text = "Topology attached; its net charge is read when you press Neutralize."
        elif abs(charge - round(charge)) < 0.1 and round(charge) == 0:
            text = "The topology's net charge is already zero."
        else:
            text = f"The topology's net charge is {charge:+.2f} e."
        if kind == "amber":
            text += " AMBER: ions are placed, then the topology must be generated again."
        panel.set_neutralize_state(True, text)

    def _on_neutralize(self) -> None:
        """Add counter-ions so the selected structure's topology is neutral.

        The charge is the exact sum of the PSF/prmtop's own atom charges. Ions
        replace waters (pure geometry). For a CHARMM PSF the PSF is edited in
        place -- each replaced water's oxygen becomes the ion -- so confirmed
        disulfides/metal patches survive and no scan goes stale. An AMBER
        prmtop would need new LJ types, so there the ions are placed and the
        topology is detached for the user to generate again."""
        comp = self.win._export_target()
        panel = self.system_build_panel
        if comp is None:
            panel.set_status("Select a structure first.")
            return
        kind = self._topology_kind(comp)
        if kind is None:
            panel.set_status("Generate a topology first -- the net charge is read from it.")
            return

        def _work():
            source = comp.universe
            if kind == "psf" and SV.topology_charge(source) is None:
                source = AK.get("psf").load(comp.artifacts["psf"])   # attached PSF: charges live there
            if source is None:
                return None, None, "Could not load the attached topology."
            charge = SV.topology_charge(source)
            if charge is None:
                return None, None, "The topology carries no atom charges."
            res = SV.neutralize(source, charge, target="charmm" if kind == "psf" else "amber")
            topo = None
            if res.ok and res.n_ions_added and kind == "psf":
                topo = _charmm_resync.add_ions_to_psf(
                    comp.psf_path, res.keep_indices, res.ion_indices,
                    res.ion_resname, res.universe)
            return charge, res, topo

        self.win.statusBar().showMessage("Neutralizing… this can take a moment")
        charge, res, topo = run_blocking(self.win, _work, label="Adding ions…")
        if charge is None:
            panel.set_status(topo if isinstance(topo, str) else res or "Could not read the charge.")
            QMessageBox.warning(self.win, "Neutralize", panel.status.text())
            return
        if not res.ok:
            QMessageBox.critical(self.win, "Neutralize failed", res.error or "See log.")
            panel.set_status("Neutralize failed — see dialog.")
            return
        if res.n_ions_added == 0:
            panel.set_status(f"'{comp.name}' is already neutral (charge {charge:+.2f} e).")
            self.win.statusBar().showMessage("Already neutral — no ions added.")
            return
        if res.warnings:
            QMessageBox.warning(self.win, "Neutralize — charge not a whole number",
                                "\n".join(res.warnings))

        text = f"Neutralize '{comp.name}' (+{res.n_ions_added} {res.ion_resname})"
        new_comp, note = None, ""
        if topo is not None:
            psf_path, pdb_path = topo
            new_u = run_blocking(self.win, AK.get("psf").load,
                                 AK.Artifact(kind="psf", paths={"psf": psf_path, "pdb": pdb_path}),
                                 label="Loading the new PSF…")
            if new_u is not None:
                new_comp = self.win._add_derived_component(
                    comp, new_u, f"{comp.name}_ionized", text,
                    psf_path=psf_path, pdb_path=pdb_path)
                self.ctx._last_psf, self.ctx._last_pdb = psf_path, pdb_path
        if new_comp is None:
            new_comp = self.win._add_derived_component(
                comp, res.universe, f"{comp.name}_ionized", text)
            note = (" Its topology was detached; generate it again." if kind == "amber" else
                    " The PSF could not be updated, so it was detached; generate it again.")
        panel.set_status(
            f"Neutralized '{comp.name}' → new structure '{new_comp.name}': charge "
            f"{res.charge_before:+.2f} → {res.charge_after:+.2f} e (+{res.n_ions_added} "
            f"{res.ion_resname}).{note}")
        self.win.statusBar().showMessage(
            f"Neutralized '{comp.name}' → '{new_comp.name}' "
            f"(+{res.n_ions_added} ions; original kept, hidden).")

    def _gather_docking_chemistry(self, comp):
        """Confirmed protonation Verdicts + disulfide pairs, filtered for
        staleness -- the only confirmed state docking's own receptor
        realization needs (see :func:`prothub.builds.amberff.chemistry.apply_confirmed_chemistry`).
        No metal-site patches: a rigid docking receptor needs no bonded
        force-field parameters for a coordinated metal (nothing is being
        simulated/integrated -- the atoms just need to sit where they
        already are), unlike a real AMBER/CHARMM topology, so the
        complex-vs-simple metal-site gate that blocks the AMBER build
        target doesn't apply here at all. No CHARMM patch machinery
        either -- that exists for psfgen's own post-build atom
        resolution, which this path doesn't use."""
        self._refresh_protonation_conflicts(comp)
        self._refresh_disulfide_conflicts(comp)
        stale = self._check_stale_scans(comp)

        verdicts = self.system_build_panel.protonation_verdicts()
        if verdicts and stale["protonation"]:
            QMessageBox.warning(self.win, "Re-scan protonation",
                "Protonation states were predicted on a different structure "
                "state. Re-scan protonation before generating, or the "
                "receptor will use ff14SB's default states.")
            verdicts = []

        pairs = self.system_build_panel.disulfide_pairs()
        if pairs and stale["disulfides"]:
            QMessageBox.warning(self.win, "Re-scan disulfides",
                "The disulfide pairs were detected on a different structure "
                "state. Re-scan before generating, or every Cys will build as "
                "a free thiol instead of your confirmed disulfides.")
            pairs = []
        return verdicts, pairs

    def _on_generate_pdbqt(self) -> None:
        """Realizes confirmed protonation/disulfide state as a plain
        resname rewrite (ACHEM.apply_confirmed_chemistry -- no tleap, no
        psfgen, no PSF-backend dependency at all) rather than a real
        build: confirmed directly that Meeko's own Polymer construction
        does its own complete, template-based atom placement for every
        residue regardless of what it's given (protein or ligand alike --
        the same mechanism that lets it handle a residue Meeko has never
        seen before, see residue_template_from_mol2's own docstring), so
        a full build's own atom placement would just be thrown away and
        re-derived by Meeko anyway. A checked ligand still needs its own
        cached GAFF2 parameterization first -- not because Meeko needs
        GAFF2 specifically, but because its own fallback for an
        unrecognized resname is a live RCSB CCD network fetch that fails
        offline or for a non-deposited ligand, and antechamber is the
        reliable local alternative this app already has."""
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure to build a receptor PDBQT for.")
            return
        if not DOCK.HAVE_MEEKO:
            QMessageBox.warning(self.win, "Generate PDBQT",
                "Meeko is not installed (pip install meeko) — cannot write a "
                "receptor PDBQT.")
            self.system_build_panel.set_status("Meeko not found — cannot prepare a receptor PDBQT.")
            return

        ligand_resnames = self.system_build_panel.included_ligand_resnames()
        metal_identities = self.system_build_panel.included_metal_identities()

        ligand_mol2_paths: Dict[str, Path] = {}
        missing = []
        for rn in ligand_resnames:
            variants = ALIG.cached_variants(rn)
            if not variants:
                missing.append(rn)
            else:
                ligand_mol2_paths[rn] = max(variants, key=lambda p: p.stat().st_mtime) / "lig_gaff2.mol2"
        if missing:
            QMessageBox.warning(self.win, "Generate PDBQT",
                "These ligand(s) need parameterizing (antechamber/GAFF2) "
                "before they can be included in the receptor: " + ", ".join(missing) +
                ".\n\nSwitch to the AMBER target and use \"Parameterize…\" "
                "on them first, or uncheck them here.")
            self.system_build_panel.set_status("Receptor PDBQT needs ligand parameterization first.")
            return

        verdicts, pairs = self._gather_docking_chemistry(comp)

        path, _ = QFileDialog.getSaveFileName(
            self.win, f"Generate receptor PDBQT for '{comp.name}'", f"{comp.name}_receptor.pdbqt",
            "PDBQT (*.pdbqt);;All files (*)")
        if not path:
            return
        if not path.lower().endswith(".pdbqt"):
            path += ".pdbqt"

        self.win.statusBar().showMessage("Generating receptor PDBQT (Meeko)… this can take a moment")
        remarks = PROV.build_provenance_remarks(comp.source, self.win._full_history_for(comp))

        def _work():
            work_u = ACHEM.apply_confirmed_chemistry(comp.universe, verdicts, pairs)
            # source_ff="charmm" always: it's a safety net over the explicit
            # renames just applied above, not an alternative to them -- it
            # only touches a residue still literally named CYS/HSD/etc
            # (see _meeko_ready_pdb's own docstring), so it can't
            # double-process anything apply_confirmed_chemistry already
            # renamed, and it correctly catches a component that's already
            # CHARMM-built from an earlier step in this session.
            receptor_ag = work_u.select_atoms("protein or water")
            if ligand_resnames:
                receptor_ag = receptor_ag | work_u.select_atoms(
                    "resname " + " ".join(ligand_resnames))
            if metal_identities:
                receptor_ag = receptor_ag | DOCK.select_residues_by_identity(
                    work_u, metal_identities)
            return DOCK.prepare_receptor_pdbqt(receptor_ag, path, remarks=remarks,
                                               source_ff="charmm",
                                               ligand_mol2_paths=ligand_mol2_paths)
        res = run_blocking(self.win, _work, label="Generating the receptor PDBQT (Meeko)…")

        if res.ok:
            msg = f"Receptor PDBQT: {res.path}\n\nAtoms: {res.n_atoms}\nResidues: {res.n_residues}"
            if res.renamed:
                msg += "\n\nProtonation/disulfide-state renames applied for Meeko:\n• " + \
                       "\n• ".join(res.renamed)
            extras = []
            if ligand_resnames:
                extras.append(f"{len(ligand_resnames)} ligand(s) ({', '.join(ligand_resnames)})")
            if metal_identities:
                extras.append(f"{len(metal_identities)} metal ion(s)")
            msg += ("\n\nProtein + water + " + ", ".join(extras) + "." if extras else
                   "\n\nProtein + water — nothing else was checked in the options popup.")
            QMessageBox.information(self.win, "Receptor PDBQT generated", msg)
            self.system_build_panel.set_status(
                f"Receptor PDBQT written — {res.n_atoms} atoms, {res.n_residues} residues.")
            self.win.statusBar().showMessage(f"Receptor PDBQT generated: {res.path}")
        else:
            QMessageBox.critical(self.win, "Receptor PDBQT generation failed", res.error or "See log.")
            self.system_build_panel.set_status("Receptor PDBQT generation failed — see dialog.")
            self.win.statusBar().showMessage("Receptor PDBQT generation failed.")

    # ============================================================ docking box

    def _on_infer_docking_box(self, resname: str, padding: float) -> None:
        """Fills in the Center/Size fields only -- doesn't draw. Preview box
        (below) reads whatever's currently in those fields, whether it came
        from here or was typed in by hand, so inference and drawing stay
        independently repeatable (adjust the numbers, redraw, without
        needing a ligand re-selected)."""
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure first.")
            return
        if not resname:
            self.system_build_panel.set_status("Select a ligand in the Ligands → CGenFF list first.")
            return
        result = DOCK.infer_docking_box(comp.universe, resname, padding=padding)
        if not result.ok:
            self.system_build_panel.set_status(f"Could not infer a box: {result.error}")
            return
        self.system_build_panel.set_docking_box_result(result.center, result.size)
        self.system_build_panel.set_status(
            f"Docking box for '{resname}' ({result.n_atoms} atoms, +{padding:g} Å padding): "
            f"center ({result.center[0]:.1f}, {result.center[1]:.1f}, {result.center[2]:.1f}) Å, "
            f"size {result.size[0]:.1f} × {result.size[1]:.1f} × {result.size[2]:.1f} Å. "
            "Adjust the fields below if needed, then Preview box.")

    def _on_preview_docking_box(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.system_build_panel.set_status("Select a structure to draw the box against.")
            return
        center = self.system_build_panel.docking_box_center()
        size = self.system_build_panel.docking_box_size()
        if any(s <= 0 for s in size):
            self.system_build_panel.set_status("Set box size (all > 0) first.")
            return
        # Reuses the same single-slot box preview as the Waterbox page's "Draw
        # box" (see _set_pbc_box_rep) -- drawing this one replaces that one
        # and vice versa, distinguished by color (cyan here, yellow there).
        self.win._set_pbc_box_rep(comp, center, size, color_name="cyan", color_rgb=(0.0, 1.0, 1.0))
        self.system_build_panel.set_status(
            f"Docking box drawn for '{comp.name}': center "
            f"({center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}) Å, "
            f"size {size[0]:.1f} × {size[1]:.1f} × {size[2]:.1f} Å.")

    def _on_export_vina_config(self) -> None:
        center = self.system_build_panel.docking_box_center()
        size = self.system_build_panel.docking_box_size()
        if any(s <= 0 for s in size):
            self.system_build_panel.set_status("Set box size (all > 0) first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self.win, "Export Vina config", "vina_config.txt", "Text files (*.txt);;All files (*)")
        if not path:
            return
        DOCK.write_vina_config(path, center, size)
        self.system_build_panel.set_status(f"Wrote Vina config to {path}.")
        self.win.statusBar().showMessage(f"Vina config written: {path}")

    # =============================================== simulation setup (NAMD/HPC)

