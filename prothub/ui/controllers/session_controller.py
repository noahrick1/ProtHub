"""SessionController: the canonical model, undo/redo, viewer sync, picking,
representations, and the Structures/Trajectory/Selections/Representations
panels -- the foundational controller every other controller's not-yet-
extracted code still reaches into via ``win`` (the MainWindow instance)
for things it doesn't own yet (statusBar(), other panels, methods still
awaiting their own extraction). See ui/context.py for the shared
AppContext this and every future controller reads/writes.
"""
from __future__ import annotations

import os
import posixpath
import re
import shutil
import tempfile
from pathlib import Path
from typing import Dict, Optional, Set

import numpy as np

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import QApplication, QDialog, QInputDialog, QMessageBox

from ..context import AppContext
from ..file_dialogs import QFileDialog, TOPPAR
from .. import recent_items as RM
from ..pdb_id_dialog import PdbIdDialog
from ..recent_files_dialog import RecentFilesDialog
from prothub.core import align as AL
from prothub.core import artifacts as AK
from prothub.core import altlocs as ALT
from prothub.core import bonds as B
from prothub.core import labels as LBL
from prothub.core import solvent as SOL
from prothub.core import construct as CON
from prothub.core import pdb_header as PH
from prothub.core import rcsb_fetch as RCSB
from prothub.core import structure_report as SR
from prothub.core import clashes as CL
from prothub.core import commands as C
from prothub.core import io_pdb
from prothub.core import provenance as PROV
from prothub.core import selections as S
from prothub.core.assembly import Assembly, Component
from prothub.core.merge import build_merge_command, build_merge_from_selections
from prothub.core import transforms as T
from prothub.builds.charmm import backend as BK
from prothub.builds.charmm import psfbuilder as PB
from prothub.builds.charmm import patches as PA
from prothub.builds.charmm import protonation as PR
from prothub.builds.charmm import toppar as TP
from prothub.builds.charmm import toppar_download as TD
from prothub.core import metals as MET
from prothub.core import disulfides as DIS
from prothub.core import io_mol2 as IM
from prothub.core import trajectory as TR
from prothub.core import sim_log as SL
from prothub.viewer.representations import RepEntry, default_reps
from prothub.ui.background import run_blocking

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
_PBC_BOX_STYLE = "PBC box"
_INTERACTIONS_STYLE = "Interactions"


class SessionController:
    """Owns the canonical model (via ctx), the viewer, and the Structures/
    Trajectory/Selections/Representations panels. ``win`` is the MainWindow
    instance itself, used for statusBar()/QMessageBox parenting and for
    reaching not-yet-extracted panels/methods that still live there."""

    def __init__(self, ctx: AppContext, win, structure_panel, traj_panel,
                 selection_panel, rep_panel, pick_view):
        self.ctx = ctx
        self.win = win
        self.structure_panel = structure_panel
        self.traj_panel = traj_panel
        self.selection_panel = selection_panel
        self.rep_panel = rep_panel
        self.pick_view = pick_view

        self.structure_panel.currentChanged.connect(self._on_current_changed)
        self.structure_panel.visibilityToggled.connect(self._on_visibility)
        self.structure_panel.removeRequested.connect(self._on_remove)
        self.structure_panel.duplicateRequested.connect(self._on_duplicate)
        self.structure_panel.attachPsfRequested.connect(self._on_attach_psf)
        self.structure_panel.attachTrajectoryRequested.connect(self._on_attach_trajectory)
        self.structure_panel.focusRequested.connect(self.ctx.viewer.focus)

        self.traj_panel.attachRequested.connect(self._on_attach_trajectory)
        self.traj_panel.detachRequested.connect(self._on_detach_trajectory)
        self.traj_panel.playToggled.connect(self._on_traj_play_toggled)
        self.traj_panel.frameChanged.connect(self._on_traj_frame_changed)
        self.traj_panel.strideChanged.connect(self._on_traj_stride_changed)

        self.selection_panel.createRequested.connect(self._on_create_selection)
        self.selection_panel.activated.connect(self._on_activate_selection)
        self.selection_panel.deleteAtomsRequested.connect(self._on_delete_selection_atoms)
        self.selection_panel.removeRequested.connect(self._on_remove_selection)
        self.selection_panel.setValueRequested.connect(self._on_set_selection_value)
        self.selection_panel.mergeRequested.connect(self._on_merge_selections)

        self.rep_panel.addRequested.connect(self._on_rep_add)
        self.rep_panel.updateRequested.connect(self._on_rep_update)
        self.rep_panel.removeRequested.connect(self._on_rep_remove)
        self.rep_panel.visibilityToggled.connect(self._on_rep_visibility)

        self.ctx.viewer.atomPicked.connect(self._on_pick)
        self.ctx.viewer.ready.connect(lambda: self.win.statusBar().showMessage("Ready"))
        self.ctx.viewer.ready.connect(self._update_axes)

    def finish_startup(self) -> None:
        """Wires the undo/redo action state -- called by MainWindow once
        _make_actions() has run and undo_act/redo_act exist. Split out of
        __init__ because _make_panels() constructs this controller partway
        through its own work (other panels wired later in the same call,
        e.g. system_build_panel's ligandSelectionChanged, connect straight to this
        controller's _highlight_ligands and need it to already exist), but
        _make_actions() -- which this needs -- only runs after _make_panels()
        returns."""
        self.ctx.stack.on_change(self._update_undo_ui)
        self._update_undo_ui()

    def open_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self.win, "Open structure", str(EXAMPLES),
            "Structures (*.pdb *.ent *.cif *.gro *.mol2 *.sdf *.xyz);;All files (*)")
        if path and self._load_path(Path(path)) is not None:
            RM.add_recent("files", str(Path(path).resolve()))

    def open_recent_dialog(self) -> None:
        """'Recent…' toolbar button: pick a previously opened file from a list."""
        dlg = RecentFilesDialog(self.win)
        if dlg.exec() == QDialog.Accepted and dlg.selected_path():
            self.open_recent_file(dlg.selected_path())

    def open_recent_file(self, path_str: str) -> None:
        """A 'Open…'-button recent-files menu entry was picked -- reload it
        exactly like a fresh 'Open...' would, or drop it from the list (with
        a heads-up, not a silent no-op) if it's since been moved/deleted."""
        path = Path(path_str)
        if not path.exists():
            RM.remove_recent("files", path_str)
            QMessageBox.warning(self.win, "File not found",
                                 f"'{path}' no longer exists -- removed from Recent.")
            return
        if self._load_path(path) is not None:
            RM.add_recent("files", path_str)   # move back to the front

    def load_example(self, name: str) -> None:
        self._load_path(EXAMPLES / f"{name}.pdb")

    def load_from_pdb_id(self) -> None:
        """'Load from PDB ID...' toolbar action: prompts for the ID, then
        fetches and loads it via :meth:`fetch_and_load_pdb_id`."""
        dlg = PdbIdDialog(self.win)
        if dlg.exec() != QDialog.Accepted or not dlg.pdb_id():
            return
        self.fetch_and_load_pdb_id(RCSB.normalize_id(dlg.pdb_id()))

    def fetch_and_load_pdb_id(self, pdb_id: str) -> None:
        """Fetches the coordinate file straight from RCSB (falling back from
        legacy PDB to mmCIF when an entry has no legacy format) and loads it
        exactly like a local 'Open...' would, via the same _load_path. Also
        fetches and caches RCSB's SIFTS-derived UniProt alignment alongside
        it (see core/rcsb_fetch.py) -- not consumed yet, but this is what a
        later fusion-excised-loop gap-fill (docs/DEVELOPMENT_NOTES.md Phase
        6b) reads instead of re-parsing legacy DBREF text, and it works even
        for mmCIF-only entries that have no legacy DBREF at all.

        Shared by the toolbar action's own id prompt (:meth:`load_from_pdb_id`)
        and by picking an entry from its recent-ids menu -- fetch_entry's own
        on-disk cache (core/rcsb_fetch.py) makes the latter a local read, not
        a repeat network round trip.
        """
        self.win.statusBar().showMessage(f"Fetching {pdb_id} from RCSB…")
        res = run_blocking(self.win, RCSB.fetch_entry, pdb_id,
                label="Fetching the structure from the PDB…")
        if not res.ok:
            QMessageBox.critical(self.win, "Load from PDB ID failed", res.error)
            self.win.statusBar().showMessage(f"Could not fetch {pdb_id}.")
            return
        if res.warnings:
            # Shown separately (not just on the status bar) since _load_path
            # below immediately overwrites the status bar with its own
            # "Loaded ..." message -- these are worth more than a flash.
            QMessageBox.warning(self.win, f"Fetched {pdb_id} with warnings",
                                 "\n".join(res.warnings))
        if self._load_path(res.coord_path) is not None:
            RM.add_recent("pdb_ids", pdb_id)

    def _on_attach_psf(self, name: str = "") -> None:
        """'Attach PSF…' (Structures list right-click): tag `name` (or the
        currently selected structure) with an existing PSF + its paired PDB
        (e.g. one built outside this session), in place — no new structure is
        created, the PDB already loaded keeps being what's shown/edited. This
        is the counterpart to the auto-tagging Generate PSF/Solvate/Ionize
        already do for PSFs produced inside the app."""
        comp = self.ctx.asm.get(name) if name else self._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure to attach a PSF to.")
            return

        psf_str, _ = QFileDialog.getOpenFileName(
            self.win, "Attach PSF", str(EXAMPLES), "PSF (*.psf);;All files (*)")
        if not psf_str:
            return
        psf_path = Path(psf_str)
        guess_pdb = psf_path.with_suffix(".pdb")
        pdb_str, _ = QFileDialog.getOpenFileName(
            self.win, "Matching PDB",
            str(guess_pdb if guess_pdb.exists() else psf_path.parent),
            "PDB (*.pdb);;All files (*)", scope=None)
        if not pdb_str:
            return
        pdb_path = Path(pdb_str)

        check_u = io_pdb.load_psf_pdb_universe(psf_path, pdb_path)
        if check_u is None:
            QMessageBox.critical(self.win, "Attach PSF failed",
                f"Could not read {psf_path.name} together with {pdb_path.name}.")
            return
        matches = check_u.atoms.n_atoms == comp.n_atoms
        if not matches:
            QMessageBox.warning(self.win, "Attach PSF",
                f"'{psf_path.name}' has {check_u.atoms.n_atoms} atoms, but "
                f"'{comp.name}' has {comp.n_atoms} — attaching anyway, but "
                "this PSF may not actually match this structure.")

        comp.psf_path, comp.psf_pdb_path = psf_path, pdb_path
        adopted = self._adopt_psf_topology(comp, check_u) if matches else {}
        self._refresh_structure_panel()
        detail = ", ".join(f"{n} {term}" for term, n in adopted.items())
        self.win.statusBar().showMessage(
            f"Attached {psf_path.name} to '{comp.name}'"
            + (f" ({detail})." if detail else "."))

    def _adopt_psf_topology(self, comp, psf_universe) -> dict:
        """Copy a PSF's bonded topology onto the already-loaded structure.

        Attaching used to record only where the PSF lives, which is enough for
        anything that re-reads the file — minimization builds its system from
        the PSF itself — but not for anything reading the *structure*.
        Interaction detection found no bonds there and fell back to guessing
        them from interatomic distances, which mis-bonds hydrogens badly
        enough that the RDKit conversion refuses the molecule outright. The
        PSF is authoritative, so adopt it; coordinates, which are what the
        user sees and edits, are deliberately left alone.

        Clash detection is unaffected either way: it re-perceives bonds from
        coordinates by design (see clashes._bond_pairs) and never consults the
        ones stored here, so there is no cache to invalidate.
        """
        return B.adopt_topology(comp.universe, psf_universe)

    def _load_path(self, path: Path) -> Optional[Component]:
        """Returns the new :class:`Component` on success, or ``None`` (after
        showing the error) on failure -- callers that record load history
        (open_file/fetch_and_load_pdb_id) only do so once this confirms the
        file actually loaded."""
        try:
            comp = run_blocking(self.win, self.ctx.asm.create_component, path,
                                label=f"Reading {path.name}…")
        except Exception as exc:  # unreadable / unsupported file
            QMessageBox.critical(self.win, "Load failed", f"Could not read {path.name}:\n{exc}")
            return None
        self._run(C.AddComponent(self.ctx.asm, comp))
        self.structure_panel.select(comp.name)  # make the new structure active
        self.win.statusBar().showMessage(f"Loaded {comp.name}: {comp.summary()}")
        return comp

    # ============================================================== alignment

    def _on_attach_trajectory(self, name: str = "") -> None:
        comp = self.ctx.asm.get(name) if name else self._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure to attach a trajectory to.")
            return

        traj_str, _ = QFileDialog.getOpenFileName(
            self.win, "Attach trajectory", str(EXAMPLES),
            "Trajectory (*.dcd *.xtc *.trr);;All files (*)")
        if not traj_str:
            return

        # Open against a snapshot of the structure's *current* live state (not
        # comp.source, which may be stale or not exist for a merged/edited
        # component) so atom order/count checks reflect what's really loaded.
        fd, tmp_pdb = tempfile.mkstemp(suffix=".pdb")
        os.close(fd)
        try:
            Path(tmp_pdb).write_text(comp.to_pdb_string())
            res = TR.open_trajectory(tmp_pdb, traj_str, comp.n_atoms)
        finally:
            Path(tmp_pdb).unlink(missing_ok=True)

        if not res.ok:
            QMessageBox.critical(self.win, "Attach trajectory failed", res.error)
            return

        comp.trajectory = res.handle
        self.ctx._traj_frame[comp.name] = 0
        self._refresh_trajectory_panel()
        self.win.statusBar().showMessage(
            f"Attached {Path(traj_str).name} ({res.handle.n_frames} frames) to '{comp.name}'.")

    def _on_detach_trajectory(self) -> None:
        comp = self._export_target()
        if comp is None or comp.trajectory is None:
            return
        if self.ctx._traj_state is not None and self.ctx._traj_state["name"] == comp.name:
            self._stop_traj_playback()
        comp.trajectory.close()
        comp.trajectory = None
        self.ctx._traj_frame.pop(comp.name, None)
        # comp.universe's own positions were never touched by playback/scrub
        # (see module design note), but the *viewer* was repeatedly pushed
        # trajectory frames via update_coordinates -- without this, the 3D
        # view stays frozen on the last-shown frame after detaching even
        # though the underlying structure is already back to its real pose.
        if comp.name in self.ctx._loaded:
            self.ctx.viewer.update_coordinates(comp.name, comp.universe.atoms.positions)
        self._refresh_trajectory_panel()
        self.win.statusBar().showMessage(f"Detached trajectory from '{comp.name}'.")

    def _on_traj_play_toggled(self, playing: bool) -> None:
        comp = self._export_target()
        if comp is None or comp.trajectory is None:
            return
        if playing:
            self._start_traj_playback(comp)
        else:
            self._stop_traj_playback()

    def _start_traj_playback(self, comp) -> None:
        self._stop_traj_playback()
        self.ctx._traj_state = {"comp": comp, "name": comp.name,
                            "frame": self.ctx._traj_frame.get(comp.name, 0)}
        self.ctx._traj_timer = QTimer(self.win)
        self.ctx._traj_timer.timeout.connect(self._traj_tick)
        self.ctx._traj_timer.start(50)              # ~20 fps of displayed frames

    def _traj_tick(self) -> None:
        st = self.ctx._traj_state
        if st is None:
            self._stop_traj_playback(); return
        comp, name = st["comp"], st["name"]
        if self.ctx.asm.get(name) is not comp or comp.trajectory is None:
            self._stop_traj_playback(); return
        n_frames = comp.trajectory.n_frames
        frame = (st["frame"] + self.ctx._traj_stride) % n_frames
        st["frame"] = frame
        self.ctx._traj_frame[name] = frame
        self.ctx.viewer.update_coordinates(name, comp.trajectory.positions(frame))
        if self.ctx._current == name:
            # Just the slider + label -- the full panel refresh (attach state,
            # filename, button text) is invariant during playback and its
            # widget churn does not belong on a 20 fps tick.
            self.traj_panel.set_frame(frame, n_frames)

    def _stop_traj_playback(self) -> None:
        if self.ctx._traj_timer is not None:
            self.ctx._traj_timer.stop()
            self.ctx._traj_timer = None
        self.ctx._traj_state = None
        # Reflect "stopped" in the panel (Play button un-checked) if the
        # panel is currently showing the structure playback just stopped for.
        self._refresh_trajectory_panel()

    def _on_traj_frame_changed(self, frame: int) -> None:
        comp = self._export_target()
        if comp is None or comp.trajectory is None:
            return
        self.ctx._traj_frame[comp.name] = frame
        self.ctx.viewer.update_coordinates(comp.name, comp.trajectory.positions(frame))
        if self.ctx._traj_state is not None and self.ctx._traj_state["name"] == comp.name:
            self.ctx._traj_state["frame"] = frame
        # Keep the "Frame k / N" label in sync — set_state()'s setValue() is
        # signal-blocked, so this is safe to call even when this handler was
        # itself invoked from the slider's own valueChanged (mid-drag).
        self._refresh_trajectory_panel()

    def _on_traj_stride_changed(self, stride: int) -> None:
        self.ctx._traj_stride = max(1, int(stride))

    def _refresh_trajectory_panel(self) -> None:
        comp = self._export_target()
        if comp is None:
            self.traj_panel.set_state(has_structure=False, attached=False)
            return
        traj = comp.trajectory
        if traj is None:
            self.traj_panel.set_state(has_structure=True, attached=False)
            return
        playing = self.ctx._traj_state is not None and self.ctx._traj_state["name"] == comp.name
        self.traj_panel.set_state(
            has_structure=True, attached=True, filename=traj.path.name,
            n_frames=traj.n_frames, current_frame=self.ctx._traj_frame.get(comp.name, 0),
            playing=playing)

    def _attach_frames_as_trajectory(self, comp, frames, *, info_title: str,
                                     info_message: str) -> bool:
        """Write a list of coordinate frames (each ``(n_atoms, 3)`` in the
        component's own atom order) to a temp DCD and attach it as a scrubbable
        trajectory on ``comp`` -- shared by the conformer burst
        (system_build_controller) and the normal-mode ensemble
        (normal_modes_controller). A fresh topology PDB is written from the
        component's current state rather than trusting an attached PSF to still
        match. Shows ``info_message`` (a dialog on success, folded into the
        warning on failure). Returns whether the trajectory attached."""
        import MDAnalysis as mda
        if not frames:
            return False
        fd, tmp_pdb = tempfile.mkstemp(suffix=".pdb")
        os.close(fd)
        dcd_dir = Path(tempfile.mkdtemp(prefix="prothub_ensemble_"))
        dcd_path = dcd_dir / f"{comp.name}_ensemble.dcd"
        try:
            Path(tmp_pdb).write_text(comp.to_pdb_string())
            snap = comp.universe.copy()
            with mda.Writer(str(dcd_path), n_atoms=comp.n_atoms) as writer:
                for frame in frames:
                    snap.atoms.positions = frame
                    writer.write(snap.atoms)
            traj_res = TR.open_trajectory(tmp_pdb, dcd_path, comp.n_atoms)
        finally:
            Path(tmp_pdb).unlink(missing_ok=True)

        if not traj_res.ok:
            QMessageBox.warning(self.win, info_title,
                                f"{info_message}\n\nCould not attach the trajectory:\n{traj_res.error}")
            return False
        comp.trajectory = traj_res.handle
        self._refresh_trajectory_panel()
        self.win._on_traj_frame_changed(traj_res.handle.n_frames - 1)
        QMessageBox.information(self.win, info_title, info_message)
        return True

    # ================================================================= axes

    def _update_axes(self) -> None:
        self.ctx.viewer.set_axes(self.ctx._axes_on)

    def _merge(self, comps) -> None:
        comps = list(comps)
        if len(comps) < 2:
            self.win.statusBar().showMessage(
                "Check at least two structures in the Structures list to merge.")
            return
        cmd = build_merge_command(self.ctx.asm, comps)
        if cmd is None:
            return
        for c in comps:            # keep the originals, but hide them for a clean view
            c.visible = False
        self._run(cmd)
        self.structure_panel.select(cmd.component.name)
        self.win.statusBar().showMessage(
            f"Merged {len(comps)} → '{cmd.component.name}' "
            f"({cmd.component.n_atoms} atoms; originals kept, hidden)")

    def _on_merge_all(self) -> None:
        self._merge(self.ctx.asm.components)

    def _on_merge_selected(self) -> None:
        self._merge([c for c in self.ctx.asm.components if c.visible])

    def _export_target(self):
        """The structure to export/build a PSF for: the selected one."""
        comp = self.ctx.asm.get(self.ctx._current) if self.ctx._current else None
        if comp is None and len(self.ctx.asm.components) == 1:
            comp = self.ctx.asm.components[0]
        return comp

    def export_pdb(self, path, frame: Optional[int] = None) -> bool:
        """Write the currently selected structure to a clean PDB — plus its
        attached PSF (Generate PSF/Solvate/Ionize/'Attach PSF…'), if it has
        one, copied alongside with the same stem so the pair travels
        together. ``frame``, if given, exports a trajectory frame's
        coordinates instead of the structure's own — via a detached copy, so
        the live structure (and any in-progress playback) is never touched,
        even transiently."""
        comp = self._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure to export.")
            return False
        path = Path(path)
        remarks = PROV.build_provenance_remarks(comp.source, self._full_history_for(comp))
        def _write():
            if frame is not None and comp.trajectory is not None:
                snap = comp.universe.copy()
                snap.atoms.positions = comp.trajectory.positions(frame)
                io_pdb.write_pdb(snap, path, remarks=remarks)
            else:
                io_pdb.write_pdb(comp.universe, path, remarks=remarks)
            if comp.psf_path is not None:
                shutil.copy2(comp.psf_path, path.with_suffix(".psf"))
        try:
            run_blocking(self.win, _write, label="Writing the PDB…")
        except Exception as exc:
            QMessageBox.critical(self.win, "Export failed", str(exc))
            return False
        msg = f"Exported '{comp.name}'"
        if frame is not None:
            msg += f" (trajectory frame {frame})"
        msg += f" → {path}"
        if comp.psf_path is not None:
            msg += f" (+ {path.with_suffix('.psf').name})"
        self.win.statusBar().showMessage(msg)
        return True

    def _on_export_structure(self) -> None:
        comp = self._export_target()
        frame: Optional[int] = None
        default_name = "system.pdb"
        if comp is not None and comp.trajectory is not None:
            box = QMessageBox(self.win)
            box.setWindowTitle("Export structure")
            cur_frame = self.ctx._traj_frame.get(comp.name, 0)
            box.setText(
                f"'{comp.name}' has a trajectory attached (frame {cur_frame} / "
                f"{comp.trajectory.n_frames - 1} currently shown).\n\n"
                "Export the original structure, or the currently displayed frame?")
            orig_btn = box.addButton("Original structure", QMessageBox.ActionRole)
            frame_btn = box.addButton(f"Current frame ({cur_frame})", QMessageBox.ActionRole)
            box.addButton(QMessageBox.Cancel)
            box.exec()
            clicked = box.clickedButton()
            if clicked not in (orig_btn, frame_btn):
                return
            if clicked is frame_btn:
                frame = cur_frame
                default_name = f"system_frame{cur_frame:04d}.pdb"

        path, _ = QFileDialog.getSaveFileName(
            self.win, "Export structure", default_name, "PDB (*.pdb);;All files (*)")
        if not path:
            return
        if not path.lower().endswith(".pdb"):
            path += ".pdb"
        if not self.export_pdb(path, frame=frame):
            return
        pdb_path = Path(path)
        psf_path = pdb_path.with_suffix(".psf")
        msg = f"PDB: {pdb_path}"
        if psf_path.exists():
            msg += f"\nPSF: {psf_path}"
        QMessageBox.information(self.win, "Structure exported", msg)

    # ================================================================== PSF

    def _add_derived_component(self, source_comp, new_universe, new_name: str, text: str,
                                psf_path: Optional[Path] = None, pdb_path: Optional[Path] = None,
                                artifact: Optional[AK.Artifact] = None):
        """Add `new_universe` as a brand-new structure derived from
        `source_comp` (hides the source, like Merge does), selects it, and
        returns the new Component. Non-destructive — the source is kept, just
        hidden, and both remain fully independent/undoable. If `psf_path` is
        given (psfgen/solvate/ionize output), it's attached to the new
        component so the Structures panel can offer "load this PSF" later.
        `artifact` is the generic form (any kind, e.g. "amber") for a build
        backend whose output isn't a PSF -- additive alongside psf_path/
        pdb_path rather than replacing them, since every existing call site
        still uses those."""
        new_comp = Component(self.ctx.asm._unique_name(new_name), new_universe, source=source_comp.source)
        new_comp.psf_path = psf_path
        new_comp.psf_pdb_path = pdb_path
        if artifact is not None:
            new_comp.artifacts[artifact.kind] = artifact
        # Every rebuild downstream of a PSF inherits its renumbering, so the
        # map that translates it back travels with the derived structure too.
        new_comp.resid_map = dict(getattr(source_comp, "resid_map", {}) or {})
        # Freeze the source's own full history (its inherited prefix, plus
        # whatever was actually done to it) onto the new component -- see
        # Component.history_prefix and _full_history_for.
        new_comp.history_prefix = self._full_history_for(source_comp)
        source_comp.visible = False
        self._run(C.AddComponent(self.ctx.asm, new_comp, text))
        self.structure_panel.select(new_comp.name)
        return new_comp

    def _full_history_for(self, comp) -> list:
        """The ordered history of every command that shaped `comp`, plus
        whatever it inherited from being derived from an earlier component
        (see Component.history_prefix) -- unlike self.ctx.stack.history_for(
        comp.name) alone, this survives a Generate PSF/Solvate/Ionize step,
        which each create a new, separately-named component per the app's
        "add-as-new-structure" pattern."""
        return list(getattr(comp, "history_prefix", []) or []) + self.ctx.stack.history_for(comp.name)

    def _apply_highlight(self, comp, idx) -> None:
        """Highlight atom indices `idx` on `comp` in the viewer, or clear the
        highlight if `idx` is empty. Shared tail for every "selecting a row
        highlights it" list in the Structure-repair/System-building tabs — see
        _highlight_ligands/_highlight_mutation. Reuses the same per-structure
        highlight slot the Selections panel's named-selection highlight uses
        (see _reapply_highlight); whichever acted most recently wins, same
        deliberate single-slot tradeoff already made for the docking/PBC box
        preview."""
        if idx:
            self.ctx.viewer.set_highlight(comp.name, list(idx))
        else:
            self.ctx.viewer.clear_highlight(comp.name)

    def _highlight_ligands(self, resnames) -> None:
        """Highlight the given ligand resnames' atoms (first copy of each,
        same convention as DOCK.infer_docking_box/prepare_ligand_pdbqt) in
        the viewer. Shared by the Docking prep section's single-select ligand
        highlight and the System-building tab's multi-select Ligands -> CGenFF list."""
        comp = self._export_target()
        if comp is None:
            return
        idx = []
        for rn in resnames:
            sel = comp.universe.select_atoms(f"resname {rn}")
            if sel.n_atoms:
                idx.extend(sel.residues[0].atoms.indices.tolist())
        self._apply_highlight(comp, idx)

    def _highlight_identities(self, identities) -> None:
        """Highlight the union of (chain, resid) residues in `identities` in
        the viewer -- same chainID+resid selection convention as
        mutations._selection_for. Generalizes _highlight_mutation to more
        than one residue at once, e.g. both partners of a selected
        disulfide pair."""
        comp = self._export_target()
        if comp is None:
            return
        idx = []
        for chain, resid in identities:
            idx.extend(comp.universe.select_atoms(
                f"chainID {chain} and resid {resid}").indices.tolist())
        self._apply_highlight(comp, idx)

    def _highlight_mutation(self, identity) -> None:
        """Highlight the single (chain, resid) residue identified by
        `identity`, or clear the highlight if it's None. Used by the
        Structure-repair tab's engineered-mutation list and the
        System-building tab's protonation list to point out which single
        residue a selected row refers to."""
        self._highlight_identities([identity] if identity is not None else [])

    def _scan_ligands_into(self, panel) -> None:
        """Fill ``panel``'s ligand list from the selected structure. Driven
        automatically by AnalysisController._autoload_ligands. The
        System-building tab's Ligands → CGenFF list is populated the same
        way (IM.ligand_groups), via _refresh_coverage_displays, and Docking
        prep reads that same list rather than keeping a separate one."""
        comp = self._export_target()
        if comp is None:
            panel.set_status("Select a structure first.")
            return
        groups = IM.ligand_groups(comp.universe)
        panel.set_ligand_groups(groups)
        if groups:
            panel.set_status(f"Found {len(groups)} ligand type(s) in '{comp.name}'.")
        else:
            panel.set_status(f"No ligands found in '{comp.name}'.")

    def clear_all(self) -> None:
        for name in list(self.ctx._loaded):
            self.ctx.viewer.remove_structure(name)
        self.ctx.asm.components.clear()
        self.ctx._loaded.clear()
        self.ctx._reps.clear()
        self.ctx._rep_counter = 0
        self.ctx.viewer.clear_pbc_box()
        self.ctx._pbc_box_owner = None
        self.ctx.viewer.clear_interactions()
        self.ctx._interactions_owner = None
        self.ctx.store = SelectionStore()
        self.ctx.viewer.clear_all_highlights()
        self.ctx.viewer.clear_clashes()
        self.win.refinement_panel.clear_results()
        self.ctx.stack = UndoStack()
        self.ctx.stack.on_change(self._update_undo_ui)
        self.ctx._current = None
        self.ctx._active_sels = []
        self.ctx._pick_sets = {}
        self.ctx._pick_name = None
        self._sync_all()

    # ========================================================= edit/prune

    def _current_component(self):
        comp = self.ctx.asm.get(self.ctx._current) if self.ctx._current else None
        if comp is None:
            self.win.statusBar().showMessage("Select a structure first.")
        return comp

    def _run(self, cmd: C.Command) -> None:
        self.ctx.stack.push(cmd)
        self._refresh_after(cmd)

    def _undo(self) -> None:
        cmd = self.ctx.stack.undo()
        if cmd:
            self.win.statusBar().showMessage(f"Undid: {cmd.text}")
            self._refresh_after(cmd)

    def _redo(self) -> None:
        cmd = self.ctx.stack.redo()
        if cmd:
            self.win.statusBar().showMessage(f"Redid: {cmd.text}")
            self._refresh_after(cmd)

    def _refresh_after(self, cmd: C.Command) -> None:
        """Coordinate-only edits push coords (keeps view); others reload."""
        names = cmd.affected()
        if getattr(cmd, "coords_only", False) and all(n in self.ctx._loaded for n in names):
            for name in names:
                comp = self.ctx.asm.get(name)
                if comp is not None:
                    self.ctx.viewer.update_coordinates(name, comp.universe.atoms.positions)
            self._update_undo_ui()
        else:
            self._sync_all(force_reload=set(names))
        self.win._refresh_clashes()

    # ============================================================ viewer sync

    def _new_rep_id(self) -> str:
        self.ctx._rep_counter += 1
        return f"rep{self.ctx._rep_counter}"

    def _interactions_residue_rep(self, comp, entry) -> Optional[dict]:
        """The "Interactions" RepEntry also shows the protein residues that
        take part in a detected interaction, as element-coloured licorice --
        so they turn off and get removed together with the interaction lines
        (which are a separate viewer shape slot, viewer.set_interactions).
        Returns the NGL rep dict, or None when the row is hidden or there is
        nothing to show."""
        result = self.ctx._last_interaction_result
        if not entry.visible or result is None or not getattr(result, "ok", False):
            return None
        seed = result.protein_atom_indices()
        if not seed:
            return None
        try:
            idx = comp.universe.atoms[seed].residues.atoms.indices
        except (IndexError, KeyError):
            return None   # a structural edit since detection left the indices stale
        return {
            "type": "licorice",
            "sele": "@" + ",".join(str(int(i)) for i in idx),
            "color": entry.color if entry.color and entry.color != "—" else "element",
            "opacity": float(entry.opacity),
            "visible": True,
            "params": {"interactions": True},   # marks this as the contact-residue rep
        }

    def _viewer_reps(self, comp) -> list[dict]:
        """Evaluate a structure's RepEntry list into NGL ``@index`` reps."""
        out: list[dict] = []
        for e in self.ctx._reps.get(comp.name, []):
            if e.style == _PBC_BOX_STYLE:
                continue  # drawn via viewer.set_pbc_box, not an atom-selection rep
            if e.style == _INTERACTIONS_STYLE:
                rep = self._interactions_residue_rep(comp, e)
                if rep is not None:
                    out.append(rep)
                continue  # lines are drawn via viewer.set_interactions
            try:
                idx = comp.select_indices(e.selection)
            except Exception:
                continue                       # invalid selection: skip, keep row
            if idx.size == 0:
                continue                       # nothing to draw right now
            out.append({
                "type": e.style,
                "sele": "@" + ",".join(str(int(i)) for i in idx),
                "color": e.color,
                "opacity": float(e.opacity),
                "visible": bool(e.visible),
                "params": dict(e.params),
            })
        return out

    def _reps_for(self, name: str) -> list[dict]:
        comp = self.ctx.asm.get(name)
        return self._viewer_reps(comp) if comp else []

    def _apply_structure_reps(self, name: Optional[str]) -> None:
        """Push a structure's reps to NGL, then restore the highlight overlay."""
        comp = self.ctx.asm.get(name) if name else None
        if comp is None or name not in self.ctx._loaded:
            return
        self.ctx.viewer.set_representations(name, self._viewer_reps(comp))
        self._reapply_highlight()

    def _sync_all(self, force_reload: Set[str] = frozenset()) -> None:
        self.win._stop_min_stream()              # cancel any live minimization
        self.win._stop_conformer_stream()        # cancel any live conformer burst
        self.win._stop_mode_animation()          # cancel any live normal-mode animation
        self.win._refresh_membrane_preview()     # membrane slab tracks the active structure
        self._stop_traj_playback()           # a reload invalidates the JS-side component
        self.ctx.viewer.clear_markers()          # gap markers are a transient overlay
        model_names = set(self.ctx.asm.names())
        # Drop components no longer in the model.
        for name in list(self.ctx._loaded - model_names):
            self.ctx.viewer.remove_structure(name)
            self.ctx._loaded.discard(name)
            self.ctx._reps.pop(name, None)
            if self.ctx._pbc_box_owner == name:
                self.ctx.viewer.clear_pbc_box()
                self.ctx._pbc_box_owner = None
            if self.ctx._interactions_owner == name:
                self.ctx.viewer.clear_interactions()
                self.ctx._interactions_owner = None
        # Add or reload the rest.
        for c in self.ctx.asm.components:
            if c.name not in self.ctx._reps:
                self.ctx._reps[c.name] = default_reps(c.universe, self._new_rep_id)
            if c.name not in self.ctx._loaded or c.name in force_reload:
                first_time = c.name not in self.ctx._loaded
                if not first_time:
                    self.ctx.viewer.remove_structure(c.name)
                # Only frame the camera when a structure first appears; reloads
                # (prune/merge/transform) keep the user's current view.
                self.ctx.viewer.load_structure(c.name, c.to_pdb_string(), "pdb",
                                           self._reps_for(c.name), auto_view=first_time)
                self.ctx._loaded.add(c.name)
                if first_time:
                    # pre-load its Selections-panel entry with one selection
                    # per chain, so it starts populated rather than empty
                    for sel in S.auto_chain_selections(c):
                        if self.ctx.store.get(sel.name) is None:
                            self.ctx.store.add(sel)
            self.ctx.viewer.set_visibility(c.name, c.visible)
            CL.ensure_bonds(c)  # cache bond topology from clean geometry
        self._refresh_structure_panel()
        self._refresh_selection_ui()
        self._reapply_highlight()
        self._refresh_reps_ui()
        self._update_undo_ui()
        self.win.analysis_ctl._autoload_ligands()   # no-op unless the Analysis tab is showing
        self.win.normal_modes_ctl._refresh()

    def _refresh_structure_panel(self) -> None:
        items = [(c.name, c.summary(), c.visible, c.psf_path is not None)
                 for c in self.ctx.asm.components]
        self.structure_panel.set_components(items)

    def _update_undo_ui(self) -> None:
        cu, cr = self.ctx.stack.can_undo(), self.ctx.stack.can_redo()
        self.win.undo_act.setEnabled(cu)
        self.win.redo_act.setEnabled(cr)
        self.win.undo_act.setToolTip(f"Undo: {self.ctx.stack.undo_text()}" if cu else "Undo")
        self.win.redo_act.setToolTip(f"Redo: {self.ctx.stack.redo_text()}" if cr else "Redo")

    # ============================================================ callbacks

    def _on_current_changed(self, name: str) -> None:
        self.ctx._current = name or None
        self._refresh_reps_ui()
        self._refresh_trajectory_panel()
        # metal sites / protonation verdicts are tied to a specific universe;
        # drop them and refresh the residue-coverage report for the newly
        # selected structure.
        self.ctx._metal_universe_id = None
        self.win.system_build_panel.set_metal_sites([])
        self.ctx._protonation_universe_id = None
        self.win.system_build_panel.set_protonation_verdicts([])
        self.ctx._disulfide_universe_id = None
        self.win.system_build_panel.set_disulfide_pairs([])
        self.win._on_check_residues()
        self.win.analysis_ctl._autoload_ligands()   # no-op unless the Analysis tab is showing
        self.win.normal_modes_ctl._refresh()

    def _on_visibility(self, name: str, visible: bool) -> None:
        comp = self.ctx.asm.get(name)
        if comp:
            comp.visible = visible
            self.ctx.viewer.set_visibility(name, visible)
            if self.ctx._pbc_box_owner == name:
                box = next((e for e in self.ctx._reps.get(name, [])
                           if e.style == _PBC_BOX_STYLE), None)
                self.ctx.viewer.set_pbc_box_visible(visible and (box.visible if box else True))
            if self.ctx._interactions_owner == name:
                rep = next((e for e in self.ctx._reps.get(name, [])
                           if e.style == _INTERACTIONS_STYLE), None)
                if visible and (rep.visible if rep else True):
                    result = self.ctx._last_interaction_result
                    if result is not None and result.ok:
                        self.ctx.viewer.set_interactions(self.win._all_interaction_specs(comp, result))
                else:
                    self.ctx.viewer.clear_interactions()

    def _on_remove(self, name: str) -> None:
        comp = self.ctx.asm.get(name)
        if comp:
            self._run(C.RemoveComponent(self.ctx.asm, comp))

    def _on_duplicate(self, name: str) -> None:
        """Structures list right-click -> Duplicate: add an independent copy of
        the structure (its own universe + topology), selected. Attached
        artifacts (a PSF) and any playback trajectory are deliberately not
        carried -- the copy is a fresh editable universe, and a PSF whose
        on-disk coordinates then diverge from it is a trap; re-attach or
        regenerate on the copy if needed. Provenance (history + deposited-
        numbering map) is carried, same convention as a derived structure."""
        comp = self.ctx.asm.get(name)
        if comp is None:
            return
        new_comp = Component(self.ctx.asm._unique_name(comp.name),
                             comp.universe.copy(), source=comp.source)
        new_comp.resid_map = dict(getattr(comp, "resid_map", {}) or {})
        new_comp.history_prefix = self._full_history_for(comp)
        self._run(C.AddComponent(self.ctx.asm, new_comp, f"Duplicate '{comp.name}'"))
        self.structure_panel.select(new_comp.name)
        self.win.statusBar().showMessage(f"Duplicated '{comp.name}' as '{new_comp.name}'.")

    def _on_pick(self, info: dict) -> None:
        self.pick_view.setPlainText(self._describe_picked_atom(info))
        # Ctrl+click -> add atom; Shift+click -> add whole residue/ligand.
        if info.get("ctrlKey") or info.get("shiftKey"):
            self._pick_add(info, whole_residue=bool(info.get("shiftKey")))

    def _describe_picked_atom(self, info: dict) -> str:
        """Readout for the 'Picked atom' dock. The viewer's pick payload only
        carries a handful of fields; the rest (occupancy, B-factor, mass,
        segid, altloc, ...) are read back from the component's *live* Universe
        so they reflect later edits ('Set value…', Generate PSF). Falls back to
        the raw payload if the atom can't be resolved."""
        cname, idx = info.get("structure"), info.get("index")
        comp = self.ctx.asm.get(cname) if cname else None
        atom = None
        if comp is not None and idx is not None:
            try:
                atom = comp.universe.atoms[int(idx)]
            except Exception:
                atom = None
        if atom is None:
            return "\n".join(f"{k}: {v}" for k, v in info.items()
                             if k not in ("ctrlKey", "shiftKey"))

        def val(getter, fmt=None):
            try:
                v = getter()
            except Exception:
                return None
            if v is None or (isinstance(v, str) and not v.strip()):
                return None
            try:
                return fmt(v) if fmt else str(v)
            except Exception:
                return None

        resid = val(lambda: int(atom.resid))
        icode = val(lambda: atom.icode) or ""
        residue = f"{atom.resname} {resid}{icode}" if resid is not None else val(lambda: atom.resname)
        element = val(lambda: atom.element)
        atype = val(lambda: atom.type)
        chain = val(lambda: atom.chainID)
        segid = val(lambda: atom.segid)
        rows = [
            ("structure", comp.name),
            ("atom", val(lambda: atom.name)),
            ("element", element),
            ("type", atype if atype and atype != element else None),
            ("residue", residue),
            ("chainID", chain),
            ("segid", segid if segid and (not chain or segid != chain) else None),
            ("altLoc", val(lambda: atom.altLoc)),
            ("record", val(lambda: atom.record_type)),
            ("occupancy", val(lambda: float(atom.occupancy), lambda v: f"{v:.2f}")),
            ("B-factor (β)", val(lambda: float(atom.tempfactor), lambda v: f"{v:.2f}")),
            ("mass", val(lambda: float(atom.mass), lambda v: f"{v:.3f}")),
            ("charge", val(lambda: float(atom.charge), lambda v: f"{v:+.3f}")),
            ("serial", val(lambda: int(atom.id))),
            ("index", str(int(idx))),
            ("position", val(lambda: atom.position,
                             lambda p: f"{p[0]:.3f}, {p[1]:.3f}, {p[2]:.3f}")),
        ]
        return "\n".join(f"{k}: {v}" for k, v in rows if v is not None)

    def _pick_add(self, info: dict, whole_residue: bool) -> None:
        cname, idx = info.get("structure"), info.get("index")
        comp = self.ctx.asm.get(cname) if cname else None
        if comp is None or idx is None:
            return
        try:
            if whole_residue:
                indices = comp.universe.atoms[int(idx)].residue.atoms.indices
            else:
                indices = [int(idx)]
        except Exception:
            return
        s = self.ctx._pick_sets.setdefault(cname, set())
        new = {int(i) for i in indices}
        if new <= s:              # already fully present -> toggle off
            s -= new
        else:
            s |= new
        if not s:
            del self.ctx._pick_sets[cname]
        self._rebuild_pick_selection()

    def _rebuild_pick_selection(self) -> None:
        # Drop indices for components that no longer exist.
        for cn in list(self.ctx._pick_sets):
            if self.ctx.asm.get(cn) is None:
                del self.ctx._pick_sets[cn]
        members = {cn: "index " + " ".join(map(str, sorted(s)))
                   for cn, s in self.ctx._pick_sets.items() if s}
        if not members:
            if self.ctx._pick_name is not None:
                self.ctx.store.remove(self.ctx._pick_name)
            if self.ctx._pick_name in self.ctx._active_sels:
                self.ctx._active_sels.remove(self.ctx._pick_name)
            self.ctx._pick_name = None
            self._refresh_selection_ui()
            self._reapply_highlight()
            return
        new_name = self._pick_selection_name()
        if self.ctx._pick_name is not None and self.ctx._pick_name != new_name:
            self.ctx.store.remove(self.ctx._pick_name)
        self.ctx._pick_name = new_name
        self.ctx.store.add(S.NamedSelection(self.ctx._pick_name, members))
        self.ctx._active_sels = [self.ctx._pick_name]
        self._refresh_selection_ui()
        self.selection_panel.select(self.ctx._pick_name)
        self._reapply_highlight()
        n = sum(len(s) for s in self.ctx._pick_sets.values())
        self.win.statusBar().showMessage(f"'{self.ctx._pick_name}': {n} atoms")

    def _pick_selection_name(self) -> str:
        """The picked atoms' resname if they all belong to a single residue
        (across every component involved), else the generic "picked" -- so
        shift-clicking one residue tags the selection with something
        immediately meaningful, while a genuine multi-residue pick falls
        back to the neutral name."""
        resnames = set()
        for cn, idx_set in self.ctx._pick_sets.items():
            if not idx_set:
                continue
            comp = self.ctx.asm.get(cn)
            if comp is None:
                continue
            resnames.update(comp.universe.atoms[sorted(idx_set)].residues.resnames)
            if len(resnames) > 1:
                return "picked"
        if len(resnames) != 1:
            return "picked"
        resname = next(iter(resnames))
        # don't clobber an unrelated existing selection that happens to
        # share this resname as its own manually-chosen name
        if resname in self.ctx.store.names() and resname != self.ctx._pick_name:
            return self.ctx.store.unique_name(resname)
        return resname

    # ========================================================== selections
    @staticmethod

    def _auto_sel_name(expr: str) -> str:
        s = re.sub(r"[^A-Za-z0-9]+", "_", expr).strip("_")
        return s or "sel"

    def _on_create_selection(self, expr: str, scope_kind: str, name: str) -> None:
        if scope_kind == "current":
            if not self.ctx._current:
                self.win.statusBar().showMessage("Select a structure first.")
                return
            scope = f"current:{self.ctx._current}"
        else:
            scope = "all"
        uniq = self.ctx.store.unique_name(name or self._auto_sel_name(expr))
        try:
            sel = S.make_selection(self.ctx.asm, expr, scope, uniq)
        except Exception as exc:
            self.win.statusBar().showMessage(f"Bad selection: {exc}")
            return
        self.ctx.store.add(sel)
        self.ctx._active_sels = [uniq]
        self._refresh_selection_ui()
        self.selection_panel.select(uniq)
        self._reapply_highlight()
        self.win.statusBar().showMessage(f"Created '{uniq}' ({sel.count(self.ctx.asm)} atoms)")

    def _on_merge_selections(self, names: List[str]) -> None:
        """Selections panel context menu's "Merge selection" -- a **new
        structure** combining exactly the selected selections' atoms (not
        whole components), the same mechanism (and segid/chainID
        de-collision once more than one structure is involved) as the
        toolbar's "Merge all"/"Merge selected", just scoped to a selection
        instead of a whole structure. The originals -- selections and
        source structures alike -- are left exactly as they are (not even
        hidden, unlike a whole-structure merge: unselected atoms elsewhere
        in those structures are still probably wanted on screen)."""
        sels = [s for s in (self.ctx.store.get(n) for n in names) if s is not None]
        if len(sels) < 2:
            return
        cmd = build_merge_from_selections(self.ctx.asm, sels)
        if cmd is None:
            self.win.statusBar().showMessage("Selected selections matched no atoms to merge.")
            return
        self._run(cmd)
        self.structure_panel.select(cmd.component.name)
        self.win.statusBar().showMessage(
            f"Merged {len(sels)} selections → '{cmd.component.name}' ({cmd.component.n_atoms} atoms)")

    @staticmethod
    def _merge_selections(sels: List[S.NamedSelection]) -> S.NamedSelection:
        """Union several selections' atoms into one (component-wise OR of
        their expressions, via selections.union) -- the safe way to act on
        more than one at once: a single evaluate() against the *current*
        universe, rather than chaining independently-built commands that
        could clash if two selections share atoms on the same component."""
        merged = sels[0]
        for s in sels[1:]:
            merged = S.union(merged, s, "_multi_select_tmp")
        return merged

    def _on_activate_selection(self, names: List[str]) -> None:
        self.ctx._active_sels = list(names)
        self._reapply_highlight()
        sels = [s for s in (self.ctx.store.get(n) for n in names) if s is not None]
        if not sels:
            return
        label = f"'{names[0]}'" if len(sels) == 1 else f"{len(sels)} selections"
        self.win.statusBar().showMessage(f"{label}: {self._merge_selections(sels).count(self.ctx.asm)} atoms")

    def _on_delete_selection_atoms(self, names: List[str]) -> None:
        sels = [s for s in (self.ctx.store.get(n) for n in names) if s is not None]
        if not sels:
            return
        cmd = S.build_delete(self.ctx.asm, self._merge_selections(sels),
                              f"Delete '{names[0]}'" if len(sels) == 1 else f"Delete {len(sels)} selections")
        if cmd is None:
            self.win.statusBar().showMessage("Selection matched no atoms to delete.")
            return
        self._run(cmd)
        # the selections' own atoms are gone now, so leaving them in the
        # list would just be stale, always-empty entries.
        self._on_remove_selection(names)

    def _on_keep_only_selection(self, name: str) -> None:
        sel = self.ctx.store.get(name)
        if not sel:
            return
        cmd = S.build_keep_only(self.ctx.asm, sel, f"Keep only '{name}'")
        if cmd is None:
            self.win.statusBar().showMessage("Nothing to change.")
            return
        self._run(cmd)

    def _on_set_selection_value(self, names: List[str], attr: str, value) -> None:
        sels = [s for s in (self.ctx.store.get(n) for n in names) if s is not None]
        if not sels:
            return
        merged = self._merge_selections(sels)
        shown = f"{value:g}" if isinstance(value, (int, float)) else str(value)
        label = f"'{names[0]}'" if len(sels) == 1 else f"{len(sels)} selections"
        cmd = S.build_set_attribute(self.ctx.asm, merged, attr, value, f"Set {attr} = {shown} on {label}")
        if cmd is None:
            self.win.statusBar().showMessage("Selection matched no atoms to set.")
            return
        self._run(cmd)
        self.win.statusBar().showMessage(
            f"Set {attr} = {shown} on {label} ({merged.count(self.ctx.asm)} atoms).")

    def _on_remove_selection(self, names: List[str]) -> None:
        for name in names:
            self.ctx.store.remove(name)
            if name == self.ctx._pick_name:
                self.ctx._pick_sets.clear()
        self.ctx._active_sels = [n for n in self.ctx._active_sels if n not in names]
        self._reapply_highlight()
        self._refresh_selection_ui()

    def _refresh_selection_ui(self) -> None:
        self.ctx.store.prune_components(self.ctx.asm.names())
        self.ctx._active_sels = [n for n in self.ctx._active_sels if self.ctx.store.get(n) is not None]
        # Grouped by structure (one evaluate() per selection, not one per
        # structure it touches): a selection scoped to a single component
        # (including every auto chain selection) lands in just that group; a
        # scope="all" selection lands in every group it has a member in,
        # each time with that structure's own share of the atom count.
        evaluated = {n: self.ctx.store.get(n).evaluate(self.ctx.asm) for n in self.ctx.store.names()}
        groups = [(c.name, [(n, int(idx[c.name].size)) for n, idx in evaluated.items() if c.name in idx])
                  for c in self.ctx.asm.components]
        self.selection_panel.set_selections(groups)
        self.win.align_panel.set_selections(list(evaluated))

    def _reapply_highlight(self) -> None:
        self.ctx.viewer.clear_all_highlights()
        if not self.ctx._active_sels:
            return
        merged: Dict[str, np.ndarray] = {}
        for name in self.ctx._active_sels:
            sel = self.ctx.store.get(name)
            if not sel:
                continue
            for cname, idx in sel.evaluate(self.ctx.asm).items():
                merged[cname] = idx if cname not in merged else np.union1d(merged[cname], idx)
        for cname, idx in merged.items():
            self.ctx.viewer.set_highlight(cname, idx)

    # ============================================ representations (per structure)

    def _current_reps(self) -> list[RepEntry]:
        return self.ctx._reps.get(self.ctx._current, []) if self.ctx._current else []

    def _find_rep(self, rep_id: str) -> Optional[RepEntry]:
        return next((e for e in self._current_reps() if e.id == rep_id), None)

    def _refresh_reps_ui(self) -> None:
        entries = self._current_reps()
        self.rep_panel.set_reps(
            [(e.id, e.selection, e.style, e.color, e.opacity, e.visible)
             for e in entries])

    def _on_rep_add(self, selection: str, style: str,
                    color: str, opacity: float) -> None:
        if not self.ctx._current:
            self.win.statusBar().showMessage("Select a structure first.")
            return
        e = RepEntry(self._new_rep_id(), selection, style, color, opacity)
        self.ctx._reps.setdefault(self.ctx._current, []).append(e)
        self._apply_structure_reps(self.ctx._current)
        self._refresh_reps_ui()
        self.rep_panel.select_rep(e.id)
        self.win.statusBar().showMessage(f"Added {style} [{color}] · {selection}")

    def _on_rep_update(self, rep_id: str, selection: str, style: str,
                       color: str, opacity: float) -> None:
        e = self._find_rep(rep_id)
        if e is None or e.style in (_PBC_BOX_STYLE, _INTERACTIONS_STYLE):
            return  # not an editable atom-selection rep — only checkbox/delete apply
        e.selection, e.style, e.color, e.opacity = selection, style, color, opacity
        self._apply_structure_reps(self.ctx._current)
        # Update the row label in place — don't rebuild the list mid-edit.
        self.rep_panel.update_rep_row(rep_id, selection, style, color,
                                      opacity, e.visible)

    def _on_rep_remove(self, rep_id: str) -> None:
        if not self.ctx._current:
            return
        e = self._find_rep(rep_id)
        if e is not None and e.style == _PBC_BOX_STYLE:
            self.win._clear_pbc_box_rep()
            return
        if e is not None and e.style == _INTERACTIONS_STYLE:
            self.win._clear_interactions_rep()
            return
        self.ctx._reps[self.ctx._current] = [e for e in self._current_reps()
                                     if e.id != rep_id]
        self._apply_structure_reps(self.ctx._current)
        self._refresh_reps_ui()

    def _on_rep_visibility(self, rep_id: str, visible: bool) -> None:
        e = self._find_rep(rep_id)
        if e is None:
            return
        e.visible = visible
        if e.style == _PBC_BOX_STYLE:
            self.ctx.viewer.set_pbc_box_visible(visible)
            return
        if e.style == _INTERACTIONS_STYLE:
            if visible:
                result = self.ctx._last_interaction_result
                comp = self.ctx.asm.get(self.ctx._current) if self.ctx._current else None
                if result is not None and result.ok and comp is not None:
                    self.ctx.viewer.set_interactions(self.win._all_interaction_specs(comp, result))
            else:
                self.ctx.viewer.clear_interactions()
            self._apply_structure_reps(self.ctx._current)   # show/hide the contact-residue licorice
            return
        self._apply_structure_reps(self.ctx._current)

