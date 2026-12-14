"""NormalModesController: the Analysis tab's "Flexibility" sub-tab -- ANM
normal-mode analysis, mode animation, perturbation and conformational-transition
ensembles, via prothub.core.normal_modes. Force-field-free: works on a raw
as-loaded structure, no PSF or protonation.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Optional

import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import QApplication, QMessageBox

from prothub.core import normal_modes as NM
from prothub.ui.file_dialogs import QFileDialog
from prothub.ui.nma_analysis_dialog import NmaAnalysisDialog

_ANIM_INTERVAL_MS = 40
_MIN_NODES = 20


class NormalModesController:
    def __init__(self, ctx, win, analysis_panel):
        self.ctx = ctx
        self.win = win
        self.panel = analysis_panel

        p = analysis_panel
        p.computeModesRequested.connect(self._on_compute_modes)
        p.modeSelectionChanged.connect(self._on_mode_selected)
        p.showMobilityRequested.connect(self._on_show_mobility)
        p.showCrossCorrelationRequested.connect(self._on_show_cross_correlation)
        p.colorByMobilityToggled.connect(self._on_color_by_mobility)
        p.exportNmaRequested.connect(self._on_export_nma)
        p.generateEnsembleRequested.connect(self._on_generate_ensemble)
        p.saveEnsembleRequested.connect(self._on_save_ensemble)
        p.analyzeTransitionRequested.connect(self._on_analyze_transition)
        p.generateTransitionEnsembleRequested.connect(self._on_generate_transition_ensemble)

    # ------------------------------------------------------------------ state

    def _on_analysis_tab(self) -> bool:
        tb = self.win.tool_tabbar
        return tb.tabText(tb.currentIndex()) == "Analysis"

    def _result(self, comp):
        """The stored NormalModeResult if it belongs to ``comp``'s current
        state, else None (and clears the stale one)."""
        key = (comp.name, comp.universe.atoms.n_atoms)
        if self.ctx._nm_result_for != key:
            self.ctx._nm_result = None
            self.ctx._nm_transition = None
        return self.ctx._nm_result

    def _refresh(self) -> None:
        """Enable/disable the tab's controls for the current structure, keep the
        reference-state list current, drop a stale result. Called on tab change
        and on structure change; also stops the mode animation when the Analysis
        tab is not the visible one."""
        if not self._on_analysis_tab():
            self._stop_mode_animation()
            return
        comp = self.win._export_target()
        bak = self.ctx._nm_mobility_backup
        if bak and (comp is None or bak["name"] != comp.name):
            self._restore_mobility_colors()
            self.panel.color_mobility.setChecked(False)
        n_prot = comp.universe.select_atoms("protein and name CA").n_atoms if comp else 0
        self.panel.set_compute_enabled(n_prot >= _MIN_NODES)
        if comp is None:
            self.panel.set_flex_status("Load a protein structure to analyse its flexibility.")
        elif n_prot < _MIN_NODES:
            self.panel.set_flex_status(f"'{comp.name}' has too few residues for normal-mode analysis.")
        others = [c.name for c in self.ctx.asm.components if comp is None or c.name != comp.name]
        self.panel.set_reference_states(others)
        if comp is not None and self._result(comp) is None:
            self.panel.set_modes([])
            self.panel.set_transition([], "")

    # --------------------------------------------------------------- compute

    def _on_compute_modes(self, opts: dict) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.panel.set_flex_status("Select a structure first.")
            return
        self._stop_mode_animation()
        region_sel = None
        if opts["region"] == "pocket" and opts["ligand"]:
            region_sel = (f"byres (protein and around {opts['region_cutoff']:g} "
                          f"(resname {opts['ligand']}))")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            result = NM.compute_modes(
                comp.universe, nodes="ca" if opts["ca_only"] else "heavy",
                region_selection=region_sel, cutoff=opts["cutoff"], n_modes=opts["n_modes"])
        finally:
            QApplication.restoreOverrideCursor()
        if not result.ok:
            self.ctx._nm_result = None
            self.panel.set_modes([])
            self.panel.set_flex_status(f"Could not compute modes: {result.error}")
            return
        self.ctx._nm_result = result
        self.ctx._nm_result_for = (comp.name, comp.universe.atoms.n_atoms)
        self.ctx._nm_transition = None
        self.panel.set_transition([], "")

        region_active = bool(region_sel) and np.any(result.region_msf > 0)
        order = (np.argsort(result.region_msf)[::-1] if region_active
                 else np.arange(result.n_modes))
        rows = [(int(m), float(result.frequencies[m]), float(result.collectivity[m]),
                 (float(result.region_msf[m]) if region_active else None)) for m in order]
        self.panel.set_modes(rows)
        note = f"{result.n_modes} modes ({'Cα' if opts['ca_only'] else 'all-heavy-atom'} network)"
        if region_active:
            note += f"; ranked by motion in {result.region_description}"
        self.panel.set_flex_status(note + ". Select a mode to animate it.")
        # re-enable transition controls now that modes exist
        self.panel.set_reference_states(
            [c.name for c in self.ctx.asm.components if c.name != comp.name])

    # ------------------------------------------------------- mode animation

    def _on_mode_selected(self) -> None:
        mi = self.panel.selected_mode_index()
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        if mi is None or result is None or not self._on_analysis_tab():
            self._stop_mode_animation()
            return
        try:
            frames = NM.mode_trajectory(comp.universe, result, int(mi), n_frames=28, rmsd=1.5)
        except Exception:
            self._stop_mode_animation()
            return
        self._stop_mode_animation()
        self.ctx._nm_anim_state = {"name": comp.name, "comp": comp, "frames": frames, "i": 0}
        self.ctx._nm_anim_timer = QTimer(self.win)
        self.ctx._nm_anim_timer.timeout.connect(self._nm_anim_tick)
        self.ctx._nm_anim_timer.start(_ANIM_INTERVAL_MS)
        self.win.statusBar().showMessage(f"Animating mode {int(mi) + 1} of '{comp.name}'…")

    def _nm_anim_tick(self) -> None:
        st = self.ctx._nm_anim_state
        if st is None:
            self._stop_mode_animation(); return
        if self.ctx.asm.get(st["name"]) is not st["comp"]:
            self._stop_mode_animation(); return
        frames = st["frames"]
        st["i"] = (st["i"] + 1) % len(frames)
        self.ctx.viewer.update_coordinates(st["name"], frames[st["i"]])

    def _stop_mode_animation(self) -> None:
        if self.ctx._nm_anim_timer is not None:
            self.ctx._nm_anim_timer.stop()
            self.ctx._nm_anim_timer = None
        st = self.ctx._nm_anim_state
        self.ctx._nm_anim_state = None
        if st is not None:
            comp = self.ctx.asm.get(st["name"])
            if comp is not None:                       # restore the real coordinates
                self.ctx.viewer.update_coordinates(st["name"], comp.universe.atoms.positions)

    # ---------------------------------------------------------- analysis views

    def _plot_dialog(self, svg_dark, svg_light, title, stem) -> None:
        if svg_dark is None or svg_light is None:
            self.panel.set_flex_status("Could not build the plot.")
            return
        dlg = NmaAnalysisDialog(svg_dark, svg_light, title, stem, self.win)
        dlg.show()
        self.ctx._nm_dialogs = self.ctx._nm_dialogs + [dlg]

    def _on_show_mobility(self) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        if result is None:
            return
        self._plot_dialog(
            NM.msf_profile_svg(result, comp.universe, dark=True),
            NM.msf_profile_svg(result, comp.universe, dark=False),
            f"Predicted mobility — {comp.name}", f"{comp.name}_mobility")

    def _on_show_cross_correlation(self) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        if result is None:
            return
        ccm = NM.cross_correlation(result)
        self._plot_dialog(
            NM.cross_correlation_svg(ccm, dark=True),
            NM.cross_correlation_svg(ccm, dark=False),
            f"Dynamic cross-correlation — {comp.name}", f"{comp.name}_crosscorr")

    def _on_color_by_mobility(self, on: bool) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        name = comp.name if comp is not None else None
        if on:
            if result is None:
                self.panel.color_mobility.setChecked(False)
                return
            u = comp.universe
            if not hasattr(u.atoms, "tempfactors"):
                u.add_TopologyAttr("tempfactors", np.zeros(u.atoms.n_atoms))
            norm = NM._robust_norm(result.msf) * 100.0
            by_resix = {int(rix): float(v) for rix, v in zip(result.msf_resix, norm)}
            new_tf = np.array([by_resix.get(int(r), 0.0) for r in u.atoms.resindices])
            reps = self.ctx._reps.get(name, [])
            self.ctx._nm_mobility_backup = {
                "name": name,
                "tempfactors": np.asarray(u.atoms.tempfactors).copy(),
                "colors": [e.color for e in reps]}
            u.atoms.tempfactors = new_tf
            for e in reps:
                e.color = "bfactor"
            self.win._apply_structure_reps(name)
            self.win._refresh_reps_ui()
        else:
            self._restore_mobility_colors()

    def _restore_mobility_colors(self) -> None:
        bak = self.ctx._nm_mobility_backup
        self.ctx._nm_mobility_backup = None
        if not bak:
            return
        comp = self.ctx.asm.get(bak["name"])
        if comp is not None:
            try:
                comp.universe.atoms.tempfactors = bak["tempfactors"]
            except Exception:
                pass
            reps = self.ctx._reps.get(bak["name"], [])
            for e, col in zip(reps, bak["colors"]):
                e.color = col
            self.win._apply_structure_reps(bak["name"])
            self.win._refresh_reps_ui()

    def _on_export_nma(self) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        if result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self.win, "Export normal-mode analysis", f"{comp.name}_nma.csv", "CSV (*.csv)")
        if not path:
            return
        if not path.lower().endswith(".csv"):
            path += ".csv"
        ccm = NM.cross_correlation(result)
        try:
            with open(path, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["mode", "eigenvalue", "sqrt_eigenvalue", "collectivity", "region_motion"])
                for m in range(result.n_modes):
                    w.writerow([m + 1, f"{result.eigenvalues[m]:.6g}", f"{result.frequencies[m]:.6g}",
                                f"{result.collectivity[m]:.4f}", f"{result.region_msf[m]:.6g}"])
                w.writerow([])
                w.writerow(["residue_ix", "predicted_mobility"])
                for rix, val in zip(result.msf_resix, result.msf):
                    w.writerow([int(rix), f"{val:.6g}"])
                w.writerow([])
                w.writerow(["cross_correlation_matrix (residue x residue)"])
                for row in ccm:
                    w.writerow([f"{v:.4f}" for v in row])
        except OSError as exc:
            QMessageBox.warning(self.win, "Export failed", str(exc))
            return
        self.panel.set_flex_status(f"Exported analysis to {path}")

    # --------------------------------------------------------------- ensembles

    def _top_modes(self, k: int) -> list:
        """The first ``k`` mode indices in the mode table's current display
        order (already ranked by pocket motion when a region was set)."""
        n = self.panel.mode_count()
        out = []
        for r in range(min(k, n)):
            it = self.panel.mode_table.item(r, 0)
            if it is not None:
                out.append(int(it.data(Qt.UserRole)))
        return out

    def _on_generate_ensemble(self, rmsd: float, k: int) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        if result is None:
            self.panel.set_flex_status("Compute modes first.")
            return
        modes = self._top_modes(int(k))
        if not modes:
            return
        self._stop_mode_animation()
        frames = NM.generate_ensemble(comp.universe, result, mode_indices=modes, rmsd=float(rmsd))
        msg = (f"Normal-mode ensemble of '{comp.name}':\n"
               f"{len(frames)} conformers -- reference + modes "
               f"{', '.join(str(m + 1) for m in modes)} at +/-{rmsd:g} A Ca-RMSD.\n\n"
               "Geometry-perturbed, not energy-relaxed -- re-minimize before MD.")
        ok = self.win._attach_frames_as_trajectory(
            comp, frames, info_title="Normal-mode ensemble", info_message=msg)
        self.panel.set_flex_status(
            f"Ensemble of {len(frames)} conformers attached (Trajectory panel)." if ok
            else "Ensemble built but the trajectory could not be attached.")
        self.ctx._nm_last_frames = frames

    def _on_save_ensemble(self) -> None:
        frames = getattr(self.ctx, "_nm_last_frames", None)
        comp = self.win._export_target()
        if not frames or comp is None:
            self.panel.set_flex_status("Generate an ensemble first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self.win, "Save ensemble as multi-model PDB", f"{comp.name}_ensemble.pdb", "PDB (*.pdb)")
        if not path:
            return
        if not path.lower().endswith(".pdb"):
            path += ".pdb"
        import MDAnalysis as mda
        snap = comp.universe.copy()
        try:
            with mda.Writer(path, n_atoms=comp.n_atoms, multiframe=True) as w:
                for fr in frames:
                    snap.atoms.positions = fr
                    w.write(snap.atoms)
        except Exception as exc:
            QMessageBox.warning(self.win, "Save failed", str(exc))
            return
        self.panel.set_flex_status(f"Saved {len(frames)} models to {path}")

    # -------------------------------------------------------------- transition

    def _on_analyze_transition(self, ref_name: str) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        ref = self.ctx.asm.get(ref_name) if ref_name else None
        if result is None or ref is None or ref is comp:
            self.panel.set_flex_status("Compute modes, then pick a different structure as the reference state.")
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            ta = NM.transition_analysis(comp.universe, ref.universe, result)
        finally:
            QApplication.restoreOverrideCursor()
        if not ta.ok:
            self.panel.set_transition([], "")
            self.panel.set_flex_status(f"Transition analysis failed: {ta.error}")
            return
        self.ctx._nm_transition = ta
        self.ctx._nm_transition_ref = ref.name
        order = np.argsort(ta.overlap)[::-1]
        rows = [(int(m) + 1, float(ta.overlap[m]), float(ta.cumulative_overlap[pos]))
                for pos, m in enumerate(order)]
        act = ", ".join(str(m + 1) for m in ta.activation_modes)
        captured = float(ta.cumulative_overlap[len(ta.activation_modes) - 1]) if ta.activation_modes else 0.0
        self.panel.set_transition(
            rows,
            f"Inter-state Cα RMSD {ta.delta_rmsd:.1f} Å over {ta.n_matched} residues; "
            f"{captured * 100:.0f}% captured by mode(s) {act} (the activation mode(s)).")
        self.panel.set_flex_status(
            "Transition analysed. Generate a transition ensemble to interpolate toward that state.")

    def _on_generate_transition_ensemble(self, n_steps: int) -> None:
        comp = self.win._export_target()
        result = self._result(comp) if comp is not None else None
        ta = self.ctx._nm_transition
        ref = self.ctx.asm.get(getattr(self.ctx, "_nm_transition_ref", "") or "")
        if result is None or ta is None or not ta.ok or ref is None:
            self.panel.set_flex_status("Analyze a transition first.")
            return
        self._stop_mode_animation()
        frames = NM.transition_ensemble(
            comp.universe, ref.universe, result,
            mode_indices=ta.activation_modes, n_steps=int(n_steps))
        if not frames:
            self.panel.set_flex_status("Could not build the transition ensemble.")
            return
        msg = (f"Transition ensemble of '{comp.name}' toward '{ref.name}':\n"
               f"{len(frames)} frames along activation mode(s) "
               f"{', '.join(str(m + 1) for m in ta.activation_modes)}. Frame 1 is the loaded state.")
        ok = self.win._attach_frames_as_trajectory(
            comp, frames, info_title="Transition ensemble", info_message=msg)
        self.ctx._nm_last_frames = frames
        self.panel.set_flex_status(
            f"Transition ensemble of {len(frames)} frames attached (Trajectory panel)." if ok
            else "Transition ensemble built but could not be attached.")
