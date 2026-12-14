"""AnalysisController: protein-ligand interaction detection and display --
the Analysis tab's analysis_panel.
"""
from __future__ import annotations

from typing import Optional

from PySide6.QtWidgets import QMessageBox

from prothub.core import interactions as INT
from prothub.core import interaction_style as STY
from prothub.core.interaction_diagram import build_interaction_diagram_svg
from prothub.ui.file_dialogs import QFileDialog
from prothub.ui.interaction_diagram_dialog import InteractionDiagramDialog
from prothub.viewer.representations import RepEntry

# Interaction-type colour/name vocabulary shared with the 2D interaction diagram.
_INTERACTION_COLORS = STY.INTERACTION_COLORS
_DEFAULT_INTERACTION_COLOR = STY.DEFAULT_INTERACTION_COLOR
_INTERACTION_NAMES = STY.INTERACTION_NAMES
# Same pseudo-representation trick as System building's PBC-box preview --
# not a real NGL representation type, just enough to piggyback on the
# existing per-structure Representations list/panel so the interaction
# lines show only while their owning structure is selected and can be
# hidden/deleted the same way as any other rep.
_INTERACTIONS_STYLE = "Interactions"


class AnalysisController:
    def __init__(self, ctx, win, analysis_panel):
        self.ctx = ctx
        self.win = win
        self.analysis_panel = analysis_panel
        self._ligands_loaded_for = None   # (component name, atom count) the list reflects

        self.analysis_panel.ligandSelectionChanged.connect(
            lambda resname: self.win._highlight_ligands([resname] if resname else []))
        self.analysis_panel.detectInteractionsRequested.connect(self._on_detect_interactions)
        self.analysis_panel.interactionSelectionChanged.connect(self._on_interaction_selected)
        self.analysis_panel.showDiagramRequested.connect(self._on_show_interaction_diagram)
        self.analysis_panel.exportInteractionsRequested.connect(self._on_export_interactions)

    def _autoload_ligands(self) -> None:
        """Populate the ligand list from the active structure. Called when the
        Analysis tab is shown and whenever the active structure changes --
        there is no manual "Scan for ligands" step. A no-op unless the
        Analysis tab is the visible one, and skips the rebuild (which would
        drop the user's current ligand selection) when the list already
        reflects the current structure."""
        tb = self.win.tool_tabbar
        if tb.tabText(tb.currentIndex()) != "Analysis":
            return
        comp = self.win._export_target()
        key = (comp.name, comp.universe.atoms.n_atoms) if comp is not None else None
        if key == self._ligands_loaded_for:
            return
        self._ligands_loaded_for = key
        if comp is None:
            self.analysis_panel.set_ligand_groups([])
            self.analysis_panel.set_status("")
            return
        self.win._scan_ligands_into(self.analysis_panel)

    def _interaction_line_spec(self, comp, x) -> Optional[dict]:
        """One interaction's viewer.set_interactions spec -- start/end are
        the mean position of each side's atoms (for a single-atom side
        that's just its own position; for a multi-atom side, e.g. a
        pi-stacking ring, the mean IS the geometrically correct ring
        centroid). Returns None if either side resolved to no atoms."""
        if not x.lig_atom_indices or not x.prot_atom_indices:
            return None
        lig_pos = comp.universe.atoms[x.lig_atom_indices].positions.mean(axis=0)
        prot_pos = comp.universe.atoms[x.prot_atom_indices].positions.mean(axis=0)
        color = _INTERACTION_COLORS.get(x.interaction_type, _DEFAULT_INTERACTION_COLOR)
        name = _INTERACTION_NAMES.get(x.interaction_type, x.interaction_type)
        dist = f", {x.distance:.1f} Å" if x.distance is not None else ""
        label = (f"{name}: {x.lig_resname} – "
                 f"{x.prot_resname}{x.prot_label or x.prot_resid}{dist}")
        return {"start": tuple(lig_pos.tolist()), "end": tuple(prot_pos.tolist()),
                "color": color, "label": label}

    def _all_interaction_specs(self, comp, result) -> list[dict]:
        return [s for x in result.interactions
               if (s := self._interaction_line_spec(comp, x)) is not None]

    def _draw_all_interactions(self, comp, result) -> None:
        self._set_interactions_rep(comp, result)

    def _set_interactions_rep(self, comp, result) -> None:
        """(Re-)draw comp's detected interactions, replacing any previous
        owner's -- only one structure's interactions are shown at a time,
        matching the single NGL shape set viewer.set_interactions maintains
        (same single-slot tradeoff as _set_pbc_box_rep).

        The single "Interactions" row in the Representations panel covers two
        things drawn together: the interaction *lines* (viewer.set_interactions,
        a shape slot) and the participating protein *residues* as
        element-coloured licorice (an ordinary atom rep emitted by
        session_controller._viewer_reps for this style). Toggling the row's
        checkbox or deleting it takes both."""
        self._clear_interactions_rep()
        specs = self._all_interaction_specs(comp, result)
        if not specs:
            return
        n_res = len(comp.universe.atoms[result.protein_atom_indices()].residues)
        e = RepEntry(self.win._new_rep_id(),
                    f"{result.resname} · {len(specs)} interaction(s), {n_res} residue(s)",
                    _INTERACTIONS_STYLE, "element", 1.0, True, {"resname": result.resname})
        self.ctx._reps.setdefault(comp.name, []).append(e)
        self.ctx._interactions_owner = comp.name
        self.ctx.viewer.set_interactions(specs)
        self.win._refresh_reps_ui()
        self.win._apply_structure_reps(comp.name)   # push the contact-residue licorice

    def _clear_interactions_rep(self) -> None:
        """Remove the "Interactions" representation (if any) from whichever
        structure owns it, and clear both the lines and the contact-residue
        licorice from the viewer."""
        owner = self.ctx._interactions_owner
        if owner is not None:
            self.ctx._reps[owner] = [
                e for e in self.ctx._reps.get(owner, [])
                if e.style != _INTERACTIONS_STYLE]
            self.ctx._interactions_owner = None
        self.ctx.viewer.clear_interactions()
        self.win._refresh_reps_ui()
        if owner is not None:
            self.win._apply_structure_reps(owner)

    def _on_detect_interactions(self, resname: str, types: list) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.analysis_panel.set_status("Select a structure first.")
            return
        if not resname:
            self.analysis_panel.set_status("Select a ligand first.")
            return
        result = INT.detect_interactions(comp.universe, resname, types)
        self.ctx._last_interaction_result = result
        if not result.ok:
            self.analysis_panel.set_status(f"Could not detect interactions: {result.error}")
            self.analysis_panel.clear_results()
            self._clear_interactions_rep()
            return
        self.analysis_panel.set_interactions(result.interactions)
        self._draw_all_interactions(comp, result)
        self.analysis_panel.set_status(
            f"Found {len(result.interactions)} interaction(s) for '{resname}'.")

    def _on_interaction_selected(self) -> None:
        """Highlight just the selected row's interaction line -- reverts to
        showing all of them if the selection is cleared. Same single-slot
        "most recent action wins" tradeoff _apply_highlight's docstring
        already documents for the PBC/docking box preview, applied here to
        the interaction-lines slot. Respects the Interactions representation's
        own visibility checkbox -- toggled off, browsing this list draws
        nothing either. Only redraws the existing overlay, never touches the
        representation entry itself (that would reshuffle/reselect the
        Representations panel on every row click)."""
        result = self.ctx._last_interaction_result
        comp = self.win._export_target()
        if result is None or not result.ok or comp is None:
            return
        rep = next((e for e in self.ctx._reps.get(comp.name, [])
                   if e.style == _INTERACTIONS_STYLE), None)
        if rep is not None and not rep.visible:
            return
        idx = self.analysis_panel.current_interaction_index()
        if idx is None or not (0 <= idx < len(result.interactions)):
            self.ctx.viewer.set_interactions(self._all_interaction_specs(comp, result))
            return
        spec = self._interaction_line_spec(comp, result.interactions[idx])
        if spec:
            self.ctx.viewer.set_interactions([spec])
        else:
            self.ctx.viewer.clear_interactions()

    def _on_show_interaction_diagram(self) -> None:
        result = self.ctx._last_interaction_result
        if result is None or not result.ok:
            self.analysis_panel.set_status("Detect interactions first.")
            return
        svg_display = build_interaction_diagram_svg(result, dark=True)
        svg_export = build_interaction_diagram_svg(result, dark=False)
        if svg_display is None or svg_export is None:
            self.analysis_panel.set_status("Could not build the interaction diagram.")
            return
        dlg = InteractionDiagramDialog(svg_display, svg_export,
                                       f"Interaction diagram — {result.resname}",
                                       result.resname, self.win)
        dlg.show()
        # non-modal -- keep a reference so Python doesn't GC the dialog out
        # from under Qt the moment this method returns.
        self.ctx._diagram_dialogs = self.ctx._diagram_dialogs + [dlg]

    def _on_export_interactions(self) -> None:
        result = self.ctx._last_interaction_result
        if result is None or not result.ok:
            self.analysis_panel.set_status("Detect interactions first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self.win, "Export interaction fingerprint", f"{result.resname}_interactions.json",
            "JSON (*.json);;CSV (*.csv)")
        if not path:
            return
        is_csv = path.lower().endswith(".csv")
        if not is_csv and not path.lower().endswith(".json"):
            path += ".json"
        export_fn = INT.export_interactions_csv if is_csv else INT.export_interactions_json
        res = export_fn(result, path)
        if not res.ok:
            QMessageBox.warning(self.win, "Export failed", res.error)
            return
        self.analysis_panel.set_status(
            f"Exported {res.n_interactions} interaction(s) to {res.path}.")

