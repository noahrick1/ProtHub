"""HpcController: staging, running, and tracking HPC/local jobs -- the Jobs
tab (jobs_panel) -- plus the PBC-box viewer preview it shares with System
building's Docking-box page (see _set_pbc_box_rep).

Every job kind (NAMD, Boltz-2, a generic Apptainer/Singularity container job
-- core.namd_jobkind/boltz2_jobkind/container_jobkind) now runs and is
tracked through the same generic machinery: _run_staged_job() is the one
stage+push+submit (remote) / stage+launch (local) path every kind's own
_on_run_*_job() method funnels into (only *building the project object*
differs between kinds), and status/pull are read generically via
core.job_status's status.json contract + JobOutputSpec output manifests --
see that module's docstring for why this replaced sim_log.py's own NAMD-
specific log-tailing/classification. The job-kind picker (core.hpc_jobkind,
jobs_panel.py's own "Job kind" combo) still decides which configuration
section is visible (see JobsPanel._scope_to_job_kinds) -- NAMD's own
structure/parameter/stage/box fields have no meaning for Boltz-2 or a
generic container job, and vice versa -- but that's the only place these
kinds still genuinely differ in this controller.
"""
from __future__ import annotations

import dataclasses
import os
import posixpath
import shutil
import tempfile
from pathlib import Path
from typing import Optional

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import QApplication, QMessageBox

from ..file_dialogs import QFileDialog, TOPPAR
from prothub.builds.charmm import toppar as TP
from prothub.core import commands as C
# Plain imports for each job kind's own project/spec classes -- none of
# these register anything by importing them (see
# container_jobkind.register()'s own docstring): registration happens once,
# explicitly, in hpc_engine.py (imported below as HE), in the exact order
# that determines the Jobs tab's job-kind picker's display order.
from prothub.core import boltz2_jobkind as B2
from prothub.core import container_jobkind as CJ
from prothub.core import gromacs_jobkind as GJ
from prothub.core import namd_jobkind as NJ
from prothub.core import sim_prepare as SP
from prothub.core import hpc as HPC
from prothub.core import hpc_engine as HE
from prothub.core.hpc_cluster import container_dir, run_leaf, run_relpath
from prothub.core import hpc_jobkind as JK
from prothub.core import hpc_local as HL
from prothub.core import hpc_workflow as HW
from prothub.core import image_pull as IP
from prothub.core import io_cif
from prothub.core import io_pdb
from prothub.core import job_status as JS
from prothub.core import trajectory as TR
from prothub.builds.gromacsprep import backend as GBK
from prothub.builds.gromacsprep import mdp as GMDP
from prothub.core.assembly import Assembly, Component
from prothub.core.hpc_project import StageSpec, validate_project
from prothub.viewer.representations import RepEntry
from prothub.ui.background import run_blocking, run_quietly


def _job_kind_options():
    """``[(key, label, tooltip, needs_container), ...]`` for the job-kind list, sourced
    from core.hpc_jobkind -- same "list it anyway, disabled, with the
    reason" convention as system_build_controller.py's own
    _build_target_options(). Generic over however many kinds are
    registered: a third kind needs only its own core.hpc_jobkind
    registration, not a change here."""
    options = []
    for key in JK.all_keys():
        kind = JK.get(key)
        available, reason = kind.available()
        label = kind.label if available else f"{kind.label} — unavailable"
        tooltip = kind.description if available else f"unavailable: {reason}"
        options.append((key, label, tooltip, bool(kind.image_ref)))
    return options


# How often a running download is re-checked. The check is silent, so this only decides how soon a
# finished download unlocks its row.
_CONTAINER_POLL_MS = 10_000

# Run statuses (as the Runs list shows them, lower-cased) meaning the job still needs its container image.
_ACTIVE_RUN_STATES = {"running", "pending", "configuring", "completing", "suspended", "requeued", "resizing"}


def _container_refs():
    """``{job-kind key: image ref}`` for every registered kind that runs in a curated, fixed container
    image (namd with a user-built image, boltz2, gromacs; the generic "container" kind declares none, its
    image being typed per project). These are the kinds whose row carries a Download button."""
    return {key: JK.get(key).image_ref for key in JK.all_keys() if JK.get(key).image_ref}


# Cache for "Load Structure" pulling a remote simulation's input/ PDB+PSF
# back locally -- gitignored, regenerated on demand (mirrors
# prothub.builds.charmm.toppar.EXTRACTED_PARAMS_DIR's own cache-not-source convention).
PULLED_JOBS_DIR = Path(__file__).resolve().parents[2] / "resources" / "pulled_sims"

# Same pseudo-representation-style sentinel main_window.py/session_controller.py
# each define locally -- see session_controller.py's own copy for why this
# stays a plain duplicated literal rather than a shared import.
_PBC_BOX_STYLE = "PBC box"


class HpcController:
    def __init__(self, ctx, win, jobs_panel):
        self.ctx = ctx
        self.win = win
        self.jobs_panel = jobs_panel
        # key -> {"proc", "dest"} for a locally-running container download (one per container, since
        # several can go at once). Owned here, not ctx: nothing else needs it.
        self._container_pulls: dict = {}
        # key -> image_pull.ContainerState from the last scan of the current resource's container
        # folder (empty until a scan has run for it).
        self._container_states: dict = {}
        # [(run, status text)] from the last Runs-list refresh: what the image-delete guard consults to
        # refuse while a job that runs from that image is still active.
        self._run_rows: list = []
        # Re-scans the folder while a download is running, so a finished one unlocks its row by itself.
        # The poll runs quietly (no wait cursor, no dialog, input stays live); only one is in flight.
        self._container_poll = QTimer(self.win)
        self._container_poll.setInterval(_CONTAINER_POLL_MS)
        self._container_poll.timeout.connect(self._poll_container_states)
        self._poll_in_flight = False
        self._last_scan_error = ""

        self.jobs_panel.useLastStructureRequested.connect(self._on_sim_use_last_structure)
        self.jobs_panel.useSelectedStructureRequested.connect(self._on_sim_use_selected_structure)
        self.jobs_panel.browseStructureRequested.connect(self._on_sim_browse_structure)
        self.jobs_panel.addParameterFilesRequested.connect(self._on_sim_add_parameter_files)
        self.jobs_panel.addParameterFolderRequested.connect(self._on_sim_add_parameter_folder)
        self.jobs_panel.removeParameterFileRequested.connect(self._on_sim_remove_parameter_file)
        self.jobs_panel.autoBoxRequested.connect(self._on_sim_auto_box)
        self.jobs_panel.drawBoxRequested.connect(self._on_sim_draw_box)
        self.jobs_panel.stageAddRequested.connect(self._on_sim_stage_add)
        self.jobs_panel.stageUpdateRequested.connect(self._on_sim_stage_update)
        self.jobs_panel.stageRemoveRequested.connect(self._on_sim_stage_remove)
        self.jobs_panel.stageMoveRequested.connect(self._on_sim_stage_move)
        self.jobs_panel.targetChanged.connect(self._on_refresh_sim_list)
        # Connecting (or switching resource / work dir) also means "which containers are already there?"
        self.jobs_panel.targetChanged.connect(self._refresh_container_states)
        self.jobs_panel.runSimulationRequested.connect(self._on_run_simulation)
        self.jobs_panel.loadStructureRequested.connect(self._on_load_sim_structure)
        self.jobs_panel.refreshSimStatusRequested.connect(self._on_refresh_sim_status)
        self.jobs_panel.pullSimRequested.connect(self._on_pull_sim)
        self.jobs_panel.deleteSimRequested.connect(self._on_delete_sim)
        self.jobs_panel.simSelectionChanged.connect(self._refresh_stage_log)
        self.jobs_panel.jobKindChanged.connect(self._on_job_kind_changed)
        self.jobs_panel.downloadContainerRequested.connect(self._on_download_container)
        self.jobs_panel.deleteContainerRequested.connect(self._on_delete_container)
        self.jobs_panel.refreshContainersRequested.connect(self._refresh_container_states)
        self.jobs_panel.boltz2UseCurrentStructureRequested.connect(self._on_boltz2_use_current_structure)
        self.jobs_panel.gromacsPrepareRequested.connect(self._on_gromacs_prepare)
        self.jobs_panel.exportNamdFolderRequested.connect(self._on_export_namd_folder)
        self.jobs_panel.gromacsDeleteBundleRequested.connect(self._on_gromacs_delete_bundle)
        self._refresh_gromacs_bundles()
        self.jobs_panel.set_ssh_available(HPC.have_ssh_backend())
        self.jobs_panel.set_job_kind_options(_job_kind_options(), "namd")
        # set_job_kind_options() sets the list's initial selection with its own
        # signals blocked (so this doesn't recurse into jobKindChanged at
        # construction time), which means nothing else establishes the
        # startup-correct visible/labeled state -- do that explicitly here,
        # through the exact same call every later switch uses, matching
        # SystemBuildController's own established precedent for the same
        # startup-signal-blocking gap.
        self._on_job_kind_changed("namd")
        self._restore_sim_settings()
        self._refresh_container_states()

    def _on_job_kind_changed(self, kind: str) -> None:
        """Toggle which configuration section(s) below actually apply for
        the selected job kind (JobsPanel.set_visible_for_job_kind -- NAMD's
        own Input Files/MD Settings/Simulation stages have no meaning for a
        generic container job, and vice versa) and the Run button's own
        verb, both sourced from the core.hpc_jobkind registry so a third
        kind needs no new branch here."""
        job_kind = JK.get(kind)
        self.jobs_panel.set_visible_for_job_kind(kind)
        self.jobs_panel.set_run_verb(job_kind.run_verb if job_kind else "Run")

    def close_resources(self) -> None:
        """Called from MainWindow.closeEvent -- a Qt override that must stay
        defined on the QMainWindow itself, so this is the one unavoidable
        forwarding call in this controller's wiring."""
        client = self.jobs_panel.resource_client()
        if client is not None:
            HPC.close(client)

    # =============================================== simulation setup (NAMD/HPC)
    def _restore_sim_settings(self) -> None:
        target_name = self.ctx._settings.value("sim/last_cluster_target", "")
        if target_name:
            self.jobs_panel.select_cluster_target(target_name)

    def _sim_set_structure(self, psf: Path, pdb: Path, comp: Optional[Component] = None) -> None:
        if comp is not None:
            # Re-export from the component's current Universe, not just reuse
            # the static file psfgen originally wrote: edits made after PSF
            # generation (e.g. "Set value…" in the Selections panel, for
            # FEP/constraints/fixed-atoms flags) only ever change
            # the live Universe, never that on-disk file, and this is the
            # one place a fresh copy needs to reach Simulation Setup from.
            try:
                io_pdb.write_pdb(comp.universe, pdb)
            except Exception:
                pass  # fall back to whatever's already on disk
        self.ctx._job_project.psf_path = psf
        self.ctx._job_project.pdb_path = pdb
        if not self.jobs_panel.sim_name_text():
            self.jobs_panel.set_sim_name(psf.stem)
        try:
            u = Assembly().load(pdb).universe
            n_atoms = u.atoms.n_atoms
            resnames = set(u.atoms.resnames)
        except Exception:
            n_atoms = 0
            resnames = None
        self.jobs_panel.set_structure(str(psf), str(pdb), n_atoms)

        if resnames is not None:
            # Re-scan is authoritative, like "Check loaded structure" in the
            # System-building tab — this replaces whatever was there before,
            # rather than merging, so switching structures doesn't leave stale
            # parameter files from a previous one behind.
            files, unmatched = TP.select_parameters(resnames)
            self.ctx._job_project.parameter_files = list(files)
            self.jobs_panel.set_parameter_files([p.name for p in files])
            matched = sorted(resnames - set(unmatched))
            self.jobs_panel.set_parameter_coverage(matched, unmatched)

    def _on_sim_use_selected_structure(self) -> None:
        """'Use selected structure' button, in the Simulations tab itself:
        push whichever structure is currently selected in the Structures
        panel's attached PSF/PDB straight into Simulations, exactly as if
        it had just been generated/browsed there."""
        comp = self.win._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure in the Structures panel first.")
            return
        if comp.psf_path is None or comp.psf_pdb_path is None:
            self.win.statusBar().showMessage(
                f"'{comp.name}' has no attached PSF — Generate PSF, or use 'Attach PSF…'.")
            return
        self.ctx._last_psf, self.ctx._last_pdb, self.ctx._last_comp = comp.psf_path, comp.psf_pdb_path, comp
        self._sim_set_structure(comp.psf_path, comp.psf_pdb_path, comp)
        self.win.statusBar().showMessage(f"Loaded '{comp.name}' PSF/PDB into Simulations.")

    def _on_sim_use_last_structure(self) -> None:
        if self.ctx._last_psf is None or self.ctx._last_pdb is None:
            self.win.statusBar().showMessage("Generate a PSF first (PSF tab).")
            return
        self._sim_set_structure(self.ctx._last_psf, self.ctx._last_pdb, self.ctx._last_comp)

    def _on_sim_browse_structure(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self.win, "Select PSF", "", "PSF (*.psf);;All files (*)")
        if not path:
            return
        psf = Path(path)
        pdb = psf.with_suffix(".pdb")
        if not pdb.exists():
            QMessageBox.warning(self.win, "Jobs",
                f"No matching PDB found next to {psf.name} (expected {pdb.name}).")
            return
        self._sim_set_structure(psf, pdb)

    def _on_sim_add_parameter_files(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self.win, "Add parameter files", "", "CHARMM parameters (*.prm);;All files (*)",
            scope=TOPPAR)
        if not paths:
            return
        existing = {p.resolve() for p in self.ctx._job_project.parameter_files}
        for p in paths:
            rp = Path(p)
            if rp.resolve() not in existing:
                self.ctx._job_project.parameter_files.append(rp)
                existing.add(rp.resolve())
        self.jobs_panel.set_parameter_files([p.name for p in self.ctx._job_project.parameter_files])

    def _on_sim_add_parameter_folder(self) -> None:
        d = QFileDialog.getExistingDirectory(self.win, "Add parameter folder (*.prm)", scope=TOPPAR)
        if not d:
            return
        existing = {p.resolve() for p in self.ctx._job_project.parameter_files}
        added = 0
        for rp in sorted(Path(d).glob("*.prm")):
            if rp.resolve() not in existing:
                self.ctx._job_project.parameter_files.append(rp)
                existing.add(rp.resolve())
                added += 1
        self.jobs_panel.set_parameter_files([p.name for p in self.ctx._job_project.parameter_files])
        self.win.statusBar().showMessage(f"Added {added} parameter file(s) from {d}.")

    def _on_sim_remove_parameter_file(self, index: int) -> None:
        if 0 <= index < len(self.ctx._job_project.parameter_files):
            del self.ctx._job_project.parameter_files[index]
            self.jobs_panel.set_parameter_files([p.name for p in self.ctx._job_project.parameter_files])

    def _on_sim_draw_box(self) -> None:
        """'Draw box' button: render a yellow wireframe box (the Simulation
        Setup box dimensions, centered on whichever structure is currently
        selected in the Structures panel — same source as 'Estimate from
        structure') in the 3D viewer, to help judge/adjust the periodic box
        size visually. The box is tracked as a pseudo-representation owned by
        that structure (see _PBC_BOX_STYLE), so it only appears in the
        Representations panel while its owning structure is selected, and can
        be hidden/deleted the same way as any other representation."""
        comp = self.win._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure to draw the box against.")
            return
        x, y, z = self.jobs_panel.box_dims()
        if x <= 0 or y <= 0 or z <= 0:
            self.win.statusBar().showMessage("Set box dimensions (all > 0) first.")
            self._clear_pbc_box_rep()
            return
        positions = comp.universe.atoms.positions
        center = tuple(((positions.max(axis=0) + positions.min(axis=0)) / 2).tolist())
        self._set_pbc_box_rep(comp, center, (x, y, z))
        self.win.statusBar().showMessage(f"Box drawn for '{comp.name}'.")

    def _set_pbc_box_rep(self, comp, center, dims,
                         color_name="yellow", color_rgb=(1.0, 0.85, 0.0)) -> None:
        """(Re-)draw the box owned by `comp`, replacing any previous owner's
        box — only one box is drawn at a time, matching the single NGL shape
        `set_pbc_box` maintains. Used for both the Waterbox page's periodic
        box preview (default yellow) and the Docking box page's Vina search
        box preview (cyan) — they share this one slot deliberately, since
        they're rarely wanted on screen at the same time and a second
        concurrent box would need its own NGL shape + owner-tracking."""
        self._clear_pbc_box_rep()
        e = RepEntry(self.win._new_rep_id(), f"{dims[0]:.0f}×{dims[1]:.0f}×{dims[2]:.0f} Å",
                    _PBC_BOX_STYLE, color_name, 1.0, True,
                    {"center": list(center), "dims": list(dims)})
        self.ctx._reps.setdefault(comp.name, []).append(e)
        self.ctx._pbc_box_owner = comp.name
        self.ctx.viewer.set_pbc_box(center, dims, color=color_rgb)
        self.win._refresh_reps_ui()

    def _clear_pbc_box_rep(self) -> None:
        """Remove the PBC-box pseudo-representation (if any) from whichever
        structure owns it, and clear it from the viewer."""
        if self.ctx._pbc_box_owner is not None:
            self.ctx._reps[self.ctx._pbc_box_owner] = [
                e for e in self.ctx._reps.get(self.ctx._pbc_box_owner, [])
                if e.style != _PBC_BOX_STYLE]
            self.ctx._pbc_box_owner = None
        self.ctx.viewer.clear_pbc_box()
        self.win._refresh_reps_ui()

    def _on_sim_auto_box(self) -> None:
        comp = self.win._export_target()
        if comp is None:
            self.win.statusBar().showMessage("Select a structure to estimate a box from.")
            return
        dims = HW.box_dims_from_universe(comp.universe, padding=10.0)
        self.jobs_panel.set_box_dims(*dims)
        self.win.statusBar().showMessage(
            "Box estimated from atom bounding box + 10 Å padding — review before staging.")

    def _refresh_sim_stages(self) -> None:
        rows = [(i, s.kind, s.inputtype, s.numsteps, s.overrides)
                for i, s in enumerate(self.ctx._job_project.stages)]
        self.jobs_panel.set_stages(rows)

    def _warn_if_fep_stage_has_no_alchemical_atoms(self, kind: str) -> None:
        """FEP/FEPmin read their alchemical region from the reference PDB's
        beta column (FEP_alchcol, default "B") — a stage added with nothing
        flagged there would run NAMD's alchemical machinery on an empty
        region. The beta column can also carry real crystallographic
        B-factors rather than a deliberate flag; those span every resname in
        the structure, while an intentional alchemical flag is normally
        confined to a single ligand/mutated-segment resname, so nonzero beta
        spread across more than one resname is flagged too. Advisory only
        (the user may be about to set beta right after, or these may be real
        B-factors they mean to overwrite), so this never blocks adding the
        stage."""
        if kind not in ("FEP", "FEPmin"):
            return
        pdb_path = self.ctx._job_project.pdb_path
        if pdb_path is None:
            return
        try:
            u = Assembly().load(pdb_path).universe
            flagged = u.select_atoms("prop tempfactor != 0") if hasattr(u.atoms, "tempfactors") else u.atoms[[]]
        except Exception:
            return  # can't read it here; Run Simulation's own checks will catch a real problem
        if flagged.n_atoms == 0:
            QMessageBox.warning(self.win, "FEP stage added",
                "This stage's reference PDB has no atoms flagged in the beta "
                "column — NAMD's alchemical region (FEP_alchcol) would be "
                "empty. Select the alchemical residues/ligand in the "
                "Selections panel and use 'Set value…' (Beta) before "
                "running this stage.")
            return
        resnames = sorted(set(flagged.resnames))
        if len(resnames) > 1:
            QMessageBox.warning(self.win, "FEP stage added",
                f"This stage's reference PDB has non-zero beta values across "
                f"{len(resnames)} residue types ({', '.join(resnames[:6])}"
                f"{', …' if len(resnames) > 6 else ''}). A NAMD alchemical "
                "region is normally a single ligand/residue type — if these "
                "are real crystallographic B-factors rather than a "
                "deliberate 'Set value…' beta flag, FEP_alchcol will "
                "pick up far more atoms than intended.")

    def _on_sim_stage_add(self, kind: str, inputtype: str, numsteps: int, overrides: dict) -> None:
        self.ctx._job_project.stages.append(
            StageSpec(kind=kind, inputtype=inputtype, numsteps=numsteps, overrides=dict(overrides)))
        self._refresh_sim_stages()
        self._warn_if_fep_stage_has_no_alchemical_atoms(kind)

    def _on_sim_stage_update(self, index: int, kind: str, inputtype: str,
                              numsteps: int, overrides: dict) -> None:
        if 0 <= index < len(self.ctx._job_project.stages):
            self.ctx._job_project.stages[index] = StageSpec(
                kind=kind, inputtype=inputtype, numsteps=numsteps, overrides=dict(overrides))
            self._refresh_sim_stages()
            self._warn_if_fep_stage_has_no_alchemical_atoms(kind)

    def _on_sim_stage_remove(self, index: int) -> None:
        if 0 <= index < len(self.ctx._job_project.stages):
            del self.ctx._job_project.stages[index]
            self._refresh_sim_stages()

    def _on_sim_stage_move(self, index: int, up: bool) -> None:
        stages = self.ctx._job_project.stages
        j = index - 1 if up else index + 1
        if 0 <= index < len(stages) and 0 <= j < len(stages):
            stages[index], stages[j] = stages[j], stages[index]
            self._refresh_sim_stages()

    def _on_run_simulation(self) -> None:
        """Dispatches on the selected job kind (JobsPanel.current_job_kind())
        -- each branch only builds that kind's own project object and
        validates it; _run_staged_job() below does the actual stage/run
        work identically for all three. A fourth kind needs its own branch
        here (explicit, never an unconditional trailing "else" that quietly
        reuses another kind's project/validation shape for something that
        isn't one -- same policy docs/DEVELOPMENT_NOTES.md already states for
        build targets)."""
        kind = self.jobs_panel.current_job_kind()
        if kind == "container":
            self._on_run_container_job()
        elif kind == "boltz2":
            self._on_run_boltz2_job()
        elif kind == "gromacs":
            self._on_run_gromacs_job()
        else:
            self._on_run_namd_job()

    def _run_staged_job(self, name: str, project, job_kind: str, target) -> None:
        """The one stage+push+submit (remote) / stage+launch (local) path
        every job kind's own _on_run_*_job() funnels into once it has built
        and validated its own project object -- HE.stage_project() is
        already fully generic over `job_kind` (see hpc_jobkind.StagePlan),
        so nothing below needs to know which kind this actually is. Every
        simulation/job lives at <target.work_dir>/<job kind>/<name>, so there's no
        separate "choose/generate a staging folder" step left for the user
        -- this builds it (via a temp dir for a remote target, since
        push_directory() needs a local source; directly in place for a
        local target, since that *is* the run directory) and runs it."""
        if not self._container_ready(job_kind):
            QMessageBox.warning(self.win, "Jobs",
                f"The {JK.get(job_kind).label} container is not on "
                f"{target.name if target is not None else 'the resource'} yet. "
                "Download it from the job-kind list first.")
            return
        if target is None:
            QMessageBox.warning(self.win, "Jobs", "Create or select a resource target first.")
            return
        if not target.work_dir:
            QMessageBox.warning(self.win, "Jobs",
                "Set a work directory on the resource target first (Edit… the target).")
            return

        # A run lives in its job kind's folder: <work_dir>/<job kind>/<name>. The kind folder is
        # created the first time a job of that kind is launched on the resource.
        run = run_relpath(job_kind, name)

        if target.is_local:
            kind_dir = Path(target.work_dir) / job_kind
            if not kind_dir.is_dir():
                kind_dir.mkdir(parents=True, exist_ok=True)
                self.jobs_panel.append_log(f"Created the {job_kind} folder {kind_dir}")
            dest = Path(target.work_dir) / run
            if dest.exists() and any(dest.iterdir()):
                if QMessageBox.question(self.win, "Jobs",
                        f"{dest} is not empty. Overwrite its contents?") != QMessageBox.Yes:
                    return
            if self.ctx._job_local_proc is not None and self.ctx._job_local_proc.poll() is None:
                QMessageBox.warning(self.win, "Jobs", "A local run is already in progress.")
                return

            stage_res = run_blocking(self.win, HE.stage_project, project, target, dest, job_kind=job_kind,
                    label="Preparing the job folder…")
            if not stage_res.ok:
                QMessageBox.critical(self.win, "Run failed", stage_res.error)
                self.jobs_panel.append_log(f"Run failed: {stage_res.error}")
                return

            # .relative_to(dest), not .name: NAMD's own cluster script lives
            # nested at "00_Common_Setup/<target>.sh" (a real subdirectory,
            # see namd_jobkind.py's StagePlan), while container/boltz2's own
            # convention is flat -- .relative_to() is correct either way,
            # .name alone would silently truncate NAMD's own nested path.
            res = HL.run_local(dest, str(stage_res.cluster_script_path.relative_to(dest)),
                                str(stage_res.workflow_path.relative_to(dest)))
            if not res.ok:
                QMessageBox.critical(self.win, "Run failed", res.error)
                self.jobs_panel.append_log(f"Local run failed to start: {res.error}")
                return

            self.ctx._job_local_proc = res.process
            self.ctx._job_local_log_path = res.log_path
            self.ctx._job_local_log_pos = 0
            self.ctx._job_local_dest = dest
            self.jobs_panel.append_log(f"Local run started (pid {res.process.pid}), logging to {res.log_path}")
            self.win.statusBar().showMessage("Local run started.")

            if self.ctx._job_local_timer is None:
                self.ctx._job_local_timer = QTimer(self.win)
                self.ctx._job_local_timer.timeout.connect(self._on_sim_local_tick)
            self.ctx._job_local_timer.start(2000)
            self._on_refresh_sim_list()
            return

        client = self.jobs_panel.resource_client()
        if client is None:
            QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
            return
        kind_dir = posixpath.join(target.work_dir, job_kind)
        ensured = run_blocking(self.win, HPC.ensure_remote_dir, client, kind_dir,
                               label="Checking the job-kind folder…")
        if not ensured.ok:
            QMessageBox.critical(self.win, "Run failed", f"Could not create {kind_dir}: {ensured.error}")
            self.jobs_panel.append_log(f"Could not create {kind_dir}: {ensured.error}")
            return
        if ensured.created:
            self.jobs_panel.append_log(f"Created the {job_kind} folder {target.host_alias}:{kind_dir}")
        remote_dir = posixpath.join(target.work_dir, run)
        existing = run_blocking(self.win, HPC.list_remote_dir, client, remote_dir,
                                label="Checking the remote folder…")
        if existing.ok and existing.entries:
            if QMessageBox.question(self.win, "Jobs",
                    f"{remote_dir} is not empty. Overwrite its contents?") != QMessageBox.Yes:
                return

        tmp = Path(tempfile.mkdtemp(prefix="prothub_run_"))

        def _stage_push_submit():
            # Stops at the first failure; the dialogs for it are shown below,
            # on the UI thread.
            stage_res = HE.stage_project(project, target, tmp, job_kind=job_kind)
            if not stage_res.ok:
                return stage_res, None, None
            push_res = HPC.push_directory(client, tmp, remote_dir)
            if not push_res.ok:
                return stage_res, push_res, None
            # .relative_to(tmp), not .name -- same reasoning as the local
            # branch above: push_directory() preserves relative structure,
            # so the pushed script's path relative to remote_dir is exactly
            # its path relative to tmp before the push.
            submit_res = HPC.submit_job(
                client, remote_dir, str(stage_res.cluster_script_path.relative_to(tmp)),
                str(stage_res.workflow_path.relative_to(tmp)))
            return stage_res, push_res, submit_res

        try:
            stage_res, push_res, submit_res = run_blocking(
                self.win, _stage_push_submit, label="Pushing the job to the cluster…")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        if not stage_res.ok:
            QMessageBox.critical(self.win, "Run failed", stage_res.error)
            self.jobs_panel.append_log(f"Run failed: {stage_res.error}")
            return
        if not push_res.ok:
            QMessageBox.critical(self.win, "Push failed", push_res.error)
            self.jobs_panel.append_log(f"Push failed: {push_res.error}")
            return
        if not submit_res.ok:
            QMessageBox.critical(self.win, "Submit failed", submit_res.error)
            self.jobs_panel.append_log(f"Submit failed: {submit_res.error}")
            return
        run_blocking(self.win, HPC.write_remote_text, client,
                     posixpath.join(remote_dir, ".prothub_job_id"), submit_res.job_id,
                     label="Recording the job ID…")
        self.jobs_panel.append_log(
            f"Pushed {push_res.n_files} file(s) and submitted batch job {submit_res.job_id} to "
            f"{target.host_alias}:{remote_dir}")
        self.win.statusBar().showMessage(f"Submitted batch job {submit_res.job_id}")
        self._on_refresh_sim_list()

    def _build_current_project(self):
        """Build (or, for NAMD, update in place) the currently-selected job
        kind's own project object from the panel's current field state --
        the one piece every _on_run_*_job method below and the Container-
        image section's live preview/pull actions both need, factored out
        so it isn't written four times over. Returns (project, job_kind_key).
        Deliberately still one explicit branch per kind, not a generic loop
        over the registry -- same "no unconditional trailing else" policy
        _on_run_simulation's own docstring already states, since each kind's
        project shape (a fresh dataclass vs. NAMD's persistent
        self.ctx._job_project) genuinely differs."""
        kind = self.jobs_panel.current_job_kind()
        target = self.jobs_panel.current_cluster_target()
        target_name = target.name if target is not None else ""
        if kind == "container":
            project = CJ.ContainerProject(
                name=self.jobs_panel.sim_name_text(),
                spec=CJ.ContainerJobSpec(image_ref=self.jobs_panel.container_image_ref(),
                                          command=self.jobs_panel.container_command_text()),
                cluster_target=target_name)
        elif kind == "gromacs":
            project = self._gromacs_project(target_name)
        elif kind == "boltz2":
            project = B2.Boltz2Project(
                name=self.jobs_panel.sim_name_text(), sequence=self.jobs_panel.boltz2_sequence_text(),
                template_path=self.jobs_panel.boltz2_template_path(), cluster_target=target_name)
        else:
            self.ctx._job_project.simname = self.jobs_panel.sim_name_text()
            self.ctx._job_project.box_dims = self.jobs_panel.box_dims()
            self.ctx._job_project.general_overrides = self.jobs_panel.general_overrides()
            self.ctx._job_project.cluster_target = target_name
            project = self.ctx._job_project
        return project, kind

    def _on_run_container_job(self) -> None:
        """The generic container job kind's own validate+run step -- no
        structure/parameter/stage config, just an image + command."""
        project, kind = self._build_current_project()
        problems = CJ.validate_project(project)
        if problems:
            QMessageBox.warning(self.win, "Jobs", "\n".join(problems))
            return
        self._run_staged_job(self.jobs_panel.sim_name_text(), project, kind,
                              self.jobs_panel.current_cluster_target())

    def _on_run_boltz2_job(self) -> None:
        """Boltz-2's own validate+run step -- sequence + optional template,
        no structure/parameter/stage config."""
        project, kind = self._build_current_project()
        problems = B2.validate_project(project)
        if problems:
            QMessageBox.warning(self.win, "Jobs", "\n".join(problems))
            return
        self._run_staged_job(self.jobs_panel.sim_name_text(), project, kind,
                              self.jobs_panel.current_cluster_target())

    def _on_boltz2_use_current_structure(self) -> None:
        """'Use current structure' next to the Boltz-2 template picker: write
        the selected structure's protein/nucleic chains to an mmCIF file and
        set it as the template, so a structure prepared in this session can
        condition its own prediction without a manual export + Browse round
        trip.

        Protein/nucleic only, and via a fresh Merge: Boltz-2 templates only
        ever condition polymer chains (its parser filters to them), while a
        non-standard ligand — routine in a CHARMM-prepped system — would fail
        Boltz-2's CCD lookup during template parsing and abort the whole run.
        """
        import MDAnalysis as mda

        comp = self.win._export_target()
        if comp is None:
            QMessageBox.warning(self.win, "Jobs",
                                "Select a structure in the Structures panel first.")
            return

        polymer = comp.universe.select_atoms("protein or nucleic")
        if polymer.n_atoms == 0:
            QMessageBox.warning(self.win, "Jobs",
                f"'{comp.name}' has no protein or nucleic-acid chains — a Boltz-2 "
                "template needs at least one.")
            return

        out_path = self._boltz2_template_dir() / "template.cif"
        def _write_template() -> str:
            try:
                io_cif.write_cif(mda.Merge(polymer), out_path)
            except Exception as exc:
                return str(exc)
            return ""
        error = run_blocking(self.win, _write_template, label="Exporting the template…")
        if error:
            QMessageBox.critical(self.win, "Export failed",
                                 f"Could not write the mmCIF template:\n{error}")
            return

        self.jobs_panel.set_boltz2_template(out_path, caption=f"{comp.name} (current structure)")
        self.win.statusBar().showMessage(
            f"Boltz-2 template set from '{comp.name}' ({polymer.n_atoms} atoms) → {out_path}")

    def _boltz2_template_dir(self) -> Path:
        """A session-lived scratch dir for 'Use current structure' template
        exports, created on first use and reused (each export overwrites the
        one file in it) — it must outlive this handler since staging only
        copies the file in when the job is actually run."""
        existing = getattr(self, "_boltz2_tmpl_dir", None)
        if existing is None or not existing.is_dir():
            existing = Path(tempfile.mkdtemp(prefix="prothub_boltz2_template_"))
            self._boltz2_tmpl_dir = existing
        return existing

    def _gromacs_project(self, target_name: str):
        """A GromacsProject from the prepared-input bundle selected in the
        GROMACS section. Unset paths (no bundle selected, or a bundle whose
        files were deleted) are left for GJ.validate_project() to report."""
        project = GJ.GromacsProject(simname=self.jobs_panel.sim_name_text(),
                                    cluster_target=target_name)
        bundle = SP.load_bundle(self.jobs_panel.gromacs_bundle_name())
        if bundle is not None:
            if "top" in bundle.paths:
                project.top_path = Path(bundle.paths["top"])
            if "gro" in bundle.paths:
                project.gro_path = Path(bundle.paths["gro"])
            # insertion order is run order -- JSON round-trips dict order
            project.mdp_paths = {k[len("mdp:"):]: Path(v) for k, v in bundle.paths.items()
                                 if k.startswith("mdp:")}
        return project

    def _on_run_gromacs_job(self) -> None:
        """GROMACS's own validate+run step -- a prepared input bundle, no
        per-run structure/parameter/stage config (that was fixed when the
        bundle was prepared)."""
        project, kind = self._build_current_project()
        problems = GJ.validate_project(project)
        if problems:
            QMessageBox.warning(self.win, "Jobs", "\n".join(problems))
            return
        self._run_staged_job(self.jobs_panel.sim_name_text(), project, kind,
                              self.jobs_panel.current_cluster_target())

    def _refresh_gromacs_bundles(self, select: str = "") -> None:
        items = []
        for b in SP.list_bundles():
            if b.engine != "gromacs":
                continue
            stages = [k[len("mdp:"):] for k in b.paths if k.startswith("mdp:")]
            note = (f"From {b.source_kind.upper()} build. Stages: {', '.join(stages) or 'none'}."
                    + (f" {len(b.warnings)} warning(s) -- see the log." if b.warnings else ""))
            items.append((b.name, note))
        self.jobs_panel.set_gromacs_bundles(items, select)

    def _on_gromacs_prepare(self, stage_kinds) -> None:
        """'Prepare from selected structure…': convert the selected
        structure's attached PSF (preferred) or AMBER prmtop/inpcrd artifact
        into GROMACS input and save it as a reusable bundle. Runs on the UI
        thread under a wait cursor, like the other build actions -- a very
        large system blocks for the duration of the conversion."""
        import re

        comp = self.win._export_target()
        if comp is None:
            QMessageBox.warning(self.win, "Jobs", "Select a structure in the Structures panel first.")
            return
        artifact = comp.artifacts.get("psf") or comp.artifacts.get("amber")
        if artifact is None:
            QMessageBox.warning(self.win, "Jobs",
                f"'{comp.name}' has no attached CHARMM PSF or AMBER build -- build one in "
                "System building first; GROMACS input is converted from it.")
            return
        if not stage_kinds:
            QMessageBox.warning(self.win, "Jobs", "Check at least one stage to generate.")
            return

        raw = self.jobs_panel.sim_name_text() or comp.name
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw).strip("_.") or "gromacs_input"
        if SP.load_bundle(name) is not None and QMessageBox.question(
                self.win, "Jobs",
                f"A prepared input named '{name}' already exists. Replace it?") != QMessageBox.Yes:
            return

        stages = [GMDP.GromacsStageSpec(kind=k, name=f"{i:02d}_{k}")
                  for i, k in enumerate(stage_kinds, start=1)]
        bundle = SP.SimInputBundle(name=name, engine="gromacs", source_kind=artifact.kind)
        box_dims = None
        if artifact.kind == "psf":
            box_dims = HW.box_dims_from_universe(comp.universe, padding=10.0)

        try:
            res = run_blocking(
                self.win, GBK.prepare_gromacs_input,
                artifact, bundle.bundle_dir(), stages=stages, box_dims=box_dims,
                universe=comp.universe, label="Converting to GROMACS input…")
        except Exception as exc:    # backend promises not to raise; belt-and-braces
            res = GBK.GromacsPrepResult(False, error=str(exc))

        if not res.ok:
            QMessageBox.critical(self.win, "GROMACS input failed", res.error)
            self.jobs_panel.append_log(f"GROMACS input failed: {res.error}")
            return

        bundle.paths = {"top": str(res.top_path), "gro": str(res.gro_path),
                        **{f"mdp:{k}": str(v) for k, v in res.mdp_paths.items()}}
        bundle.warnings = list(res.warnings)
        SP.save_bundle(bundle)
        self._refresh_gromacs_bundles(select=name)
        for w in res.warnings:
            self.jobs_panel.append_log(f"GROMACS input '{name}': {w}")
        self.win.statusBar().showMessage(
            f"Prepared GROMACS input '{name}' from {artifact.kind.upper()} "
            f"({len(res.mdp_paths)} stage(s), {len(res.warnings)} warning(s)).")

    def _on_gromacs_delete_bundle(self, name: str) -> None:
        if not name:
            return
        if QMessageBox.question(
                self.win, "Jobs",
                f"Delete prepared input '{name}' and its files?") != QMessageBox.Yes:
            return
        SP.delete_bundle(name)
        self._refresh_gromacs_bundles()

    def _on_export_namd_folder(self) -> None:
        """'Export folder…': stage the NAMD project as a ready-to-run folder
        (input/, parameters/, 02_Simulation_Setup/, <name>.sh, a Slurm script
        calling the user's own NAMD) and launch nothing -- for people running
        NAMD themselves. Needs no resource connection; with no resource
        selected the Slurm script is a generic template."""
        project, _kind = self._build_current_project()
        project = dataclasses.replace(project, bare_host=True)
        target = self.jobs_panel.current_cluster_target() or NJ.default_export_target()
        if not project.cluster_target:
            project.cluster_target = target.name   # the shared validator wants a name
        problems = NJ._validate(project)
        if problems:
            QMessageBox.warning(self.win, "Jobs", "\n".join(problems))
            return

        base = QFileDialog.getExistingDirectory(self.win, "Export simulation folder to…")
        if not base:
            return
        dest = Path(base) / project.simname
        if dest.exists() and any(dest.iterdir()):
            if QMessageBox.question(self.win, "Jobs",
                    f"{dest} is not empty. Overwrite its contents?") != QMessageBox.Yes:
                return

        res = run_blocking(self.win, HE.stage_project, project, target, dest, job_kind="namd",
                label="Preparing the job folder…")
        if not res.ok:
            QMessageBox.critical(self.win, "Export failed", res.error)
            self.jobs_panel.append_log(f"Export failed: {res.error}")
            return
        for w in res.warnings:
            self.jobs_panel.append_log(f"Export: {w}")
        self.jobs_panel.append_log(f"Exported NAMD folder to {dest}")
        self.win.statusBar().showMessage(f"Exported NAMD simulation folder to {dest}")

    def _on_run_namd_job(self) -> None:
        """NAMD's own validate+run step -- the multi-stage structure/
        parameter/box/stage config already held on self.ctx._job_project."""
        if not NJ.image_configured():
            QMessageBox.information(
                self.win, "Jobs",
                "ProtHub does not ship a NAMD container image, because NAMD is licensed "
                "software.\n\nUse \"Export folder…\" to write the prepared simulation folder "
                "and run it with your own NAMD, or build containers/namd/ yourself and set "
                "PROTHUB_NAMD_IMAGE to its reference.")
            return
        project, kind = self._build_current_project()
        problems = validate_project(project)
        if problems:
            QMessageBox.warning(self.win, "Jobs", "\n".join(problems))
            return
        self._run_staged_job(self.jobs_panel.sim_name_text(), project, kind,
                              self.jobs_panel.current_cluster_target())

    # ===================================================== container downloads
    # Lives on this controller, not a separate one -- a download is resource-specific, and reuses the
    # Resource section's one persistent connection (self.jobs_panel.resource_client()) like every other
    # action here rather than opening a second one.
    # ======================================================== containers
    # Each resource keeps its downloaded images in <work_dir>/containers/ (image_pull.py). The
    # job-kind list shows which are there; the scan below runs whenever the resource changes or connects.

    def _refresh_container_states(self) -> None:
        """List the current resource's container folder and show, per kind that runs in a container, whether
        its image is there. Unknown (no resource, not connected) leaves the kinds selectable but the Download
        buttons disabled, so work that needs no container (preparing GROMACS input) is not blocked."""
        refs = _container_refs()
        if not refs:
            return
        target = self.jobs_panel.current_cluster_target()
        if target is None:
            self._set_containers_unknown("Select a resource first.")
            return
        if not target.work_dir:
            self._set_containers_unknown("Set a work directory on the resource first: its container folder lives there.")
            return

        if target.is_local:
            active = self._active_local_pulls()
            scan = run_blocking(self.win, IP.scan_local, target, refs, active,
                                label="Checking the container folder…")
        else:
            client = self.jobs_panel.resource_client()
            if client is None:
                self._set_containers_unknown("Connect to the resource first.")
                return
            scan = run_blocking(self.win, IP.scan_remote, client, target, refs,
                                label="Checking the container folder…")
        self._apply_container_scan(target, scan)

    def _active_local_pulls(self) -> set:
        return {k for k, e in self._container_pulls.items() if e["proc"].poll() is None}

    def _poll_container_states(self) -> None:
        """The timer's check while a download runs. Same scan as :meth:`_refresh_container_states`, but
        silent: nothing is shown and input is not blocked, so a slow download is not a stream of busy
        dialogs. Skipped when the previous check has not returned; a result for a resource that is no
        longer the current one is dropped."""
        if self._poll_in_flight:
            return
        refs = _container_refs()
        target = self.jobs_panel.current_cluster_target()
        client = None if target is None or target.is_local else self.jobs_panel.resource_client()
        if (not refs or target is None or not target.work_dir
                or (not target.is_local and client is None)):
            self._refresh_container_states()        # nothing to scan: only updates the "unknown" display
            return
        self._poll_in_flight = True

        def done(scan):
            self._poll_in_flight = False
            current = self.jobs_panel.current_cluster_target()
            if current is None or (current.name, current.work_dir) != (target.name, target.work_dir):
                return
            self._apply_container_scan(target, scan)

        def failed(exc):
            self._poll_in_flight = False

        if target.is_local:
            run_quietly(IP.scan_local, target, refs, self._active_local_pulls(),
                        on_done=done, on_error=failed)
        else:
            run_quietly(IP.scan_remote, client, target, refs, on_done=done, on_error=failed)

    def _apply_container_scan(self, target, scan) -> None:
        """Show a finished scan: the job-kind list, a log line when a download finishes or fails, and
        whether the poll keeps running."""
        if scan.error:
            if scan.error != self._last_scan_error:        # once per distinct problem, not every poll
                self.jobs_panel.append_log(f"Could not read the container folder: {scan.error}")
            self._last_scan_error = scan.error
        else:
            self._last_scan_error = ""

        previous = self._container_states
        self._container_states = dict(scan.states)
        self.jobs_panel.set_container_states(
            {k: (v.state, IP.format_size(v.size) if v.state == IP.READY else v.detail)
             for k, v in scan.states.items()}, can_download=True,
            folder=container_dir(target))
        for key, st in scan.states.items():
            was = previous.get(key)
            if st.state == IP.READY and was is not None and was.state == IP.PULLING:
                label = JK.get(key).label
                self.jobs_panel.append_log(f"{label} container downloaded to {target.name}.")
                self.win.statusBar().showMessage(f"{label} container is ready on {target.name}.")
            elif st.state == IP.FAILED and was is not None and was.state == IP.PULLING:
                self.jobs_panel.append_log(f"{JK.get(key).label} container download failed: {st.detail}")
        self._update_container_poll()

    def _set_containers_unknown(self, reason: str) -> None:
        self._container_states = {}
        self.jobs_panel.set_container_states(None, can_download=False, unknown_reason=reason)
        self._container_poll.stop()

    def _update_container_poll(self) -> None:
        """Poll while any download is in flight; stop once none is."""
        if any(st.state == IP.PULLING for st in self._container_states.values()):
            if not self._container_poll.isActive():
                self._container_poll.start()
        else:
            self._container_poll.stop()

    def _container_ready(self, key: str) -> bool:
        """True if `key` needs no container, or its image is on the current resource (per the last scan)."""
        if key not in _container_refs():
            return True
        st = self._container_states.get(key)
        return st is not None and st.state == IP.READY

    def _on_delete_container(self, key: str) -> None:
        """Delete a downloaded image from the resource (its ``.sif`` and its download folder). Refused while
        a run of that job kind is still queued or running, since a job that has not started yet would
        find its image gone."""
        kind = JK.get(key)
        target = self.jobs_panel.current_cluster_target()
        if kind is None or not kind.image_ref or target is None:
            return
        busy = [run for run, status in self._run_rows
                if run.startswith(f"{key}/") and status.strip().lower() in _ACTIVE_RUN_STATES]
        if busy:
            QMessageBox.warning(self.win, "Delete container",
                f"The {kind.label} container is still needed by {', '.join(busy)}. "
                "Delete it once that run has finished or been cancelled.")
            return
        state = self._container_states.get(key)
        size = f" ({IP.format_size(state.size)})" if state is not None and state.size else ""
        where = (str(IP.local_container_dir(target)) if target.is_local
                 else f"{target.host_alias}:{container_dir(target)}")
        if QMessageBox.question(self.win, "Delete container",
                f"Delete the {kind.label} container{size} from {where}?\n\n"
                "It can be downloaded again later.") != QMessageBox.Yes:
            return
        client = None
        if not target.is_local:
            client = self.jobs_panel.resource_client()
            if client is None:
                QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
                return
        res = run_blocking(self.win, IP.delete_image, client, target, kind.image_ref,
                           label="Deleting the container…")
        if not res.ok:
            QMessageBox.critical(self.win, "Delete failed", res.error)
            self.jobs_panel.append_log(f"Could not delete the {kind.label} container: {res.error}")
            return
        self.jobs_panel.append_log(f"Deleted the {kind.label} container from {where}.")
        self._refresh_container_states()

    def _on_download_container(self, key: str) -> None:
        """A row's Download button: download that kind's image to the resource's container folder. On a
        cluster it is a small Slurm job (so it runs under the same partition/account a real job would); on
        the local machine a subprocess. Progress is picked up by the poll timer."""
        kind = JK.get(key)
        if kind is None or not kind.image_ref:
            return
        image_ref = kind.image_ref
        target = self.jobs_panel.current_cluster_target()
        if target is None:
            QMessageBox.warning(self.win, "Jobs", "Create or select a resource target first.")
            return
        if not target.work_dir:
            QMessageBox.warning(self.win, "Jobs",
                "Set a work directory on the resource first: its container folder lives there.")
            return

        if target.is_local:
            existing = self._container_pulls.get(key)
            if existing is not None and existing["proc"].poll() is None:
                QMessageBox.information(self.win, "Jobs", f"The {kind.label} container is already downloading.")
                return
            res = run_blocking(self.win, IP.local_submit, target, image_ref, label="Starting the download…")
            if not res.ok:
                QMessageBox.critical(self.win, "Download failed", res.error)
                return
            self._container_pulls[key] = {"proc": res.process, "dest": res.dest}
            self.jobs_panel.append_log(f"Downloading the {kind.label} container (pid {res.process.pid}) "
                                      f"to {IP.local_container_dir(target)}")
        else:
            client = self.jobs_panel.resource_client()
            if client is None:
                QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
                return
            res = run_blocking(self.win, IP.remote_submit, client, target, image_ref, label="Starting the download…")
            if not res.ok:
                QMessageBox.critical(self.win, "Download failed", res.error)
                return
            self.jobs_panel.append_log(f"Downloading the {kind.label} container to {target.name} "
                                      f"(job {res.job_id}, folder {res.remote_dir.rsplit('/', 1)[0]})")
        self._refresh_container_states()

    def _local_job_status_text(self, dest: Path) -> str:
        """"running" only while the panel is tracking a live process for
        this exact folder (this session); otherwise the container's own
        status.json (written by its own entrypoint throughout the run --
        see job_status.py) decides. Correct even after an app restart, since
        it reads what the container itself already reported rather than
        re-deriving a guess from raw log content the way this used to."""
        if (self.ctx._job_local_proc is not None and self.ctx._job_local_proc.poll() is None
                and self.ctx._job_local_dest == dest):
            return "running"
        status = JS.local_job_status(dest)
        return "no output yet" if status.state == "unknown" else status.state

    def _remote_job_status(self, client, target, name: str) -> Optional[HPC.JobStatusResult]:
        """The remote simulation's raw ``.prothub_job_id`` + squeue/sacct
        lookup (:func:`HPC.job_status`), or ``None`` if it was never
        submitted. Shared by the status-string display and the delete guard
        below, which both need to ask "is this job still active" rather than
        just a display string."""
        remote_dir = posixpath.join(target.work_dir, name)
        job_id = HPC.read_remote_text(client, posixpath.join(remote_dir, ".prothub_job_id"))
        if not job_id:
            return None
        return HPC.job_status(client, job_id.strip())

    def _remote_job_status_text(self, client, target, name: str) -> str:
        """Resolve one remote job's live status as a display string. Shared
        by the list-wide refresh (so a fresh connection already shows real
        states, not a "refresh for status" placeholder) and the per-row
        "Refresh status" button, so both report the exact same thing.

        The container's own status.json is authoritative the moment it
        exists (written by that container's own entrypoint, which -- unlike
        NAMD's old bare-host invocation -- determines its own success/
        failure directly, see job_status.py's module docstring) regardless
        of what Slurm itself currently reports; Slurm's own queue state only
        matters for what happens *before* that (PENDING while queued) or
        *instead* of it (CANCELLED/TIMEOUT/OUT_OF_MEMORY -- scheduler-level
        events the container's own tracker never got a chance to record)."""
        remote_dir = posixpath.join(target.work_dir, name)
        status = JS.remote_job_status(client, remote_dir)
        if status.state != "unknown":
            return status.state
        job = self._remote_job_status(client, target, name)
        if job is not None and job.ok:
            return job.state
        if job is not None and not job.ok:
            return f"status check failed: {job.error}"
        return "not submitted"

    def _refresh_stage_log(self, name: str) -> None:
        """Show the selected job's current state + progress message, from
        its own status.json (see job_status.py) -- a passive display
        refresh, not a user-initiated action, so no warning dialog if not
        connected, it just clears the panel."""
        if not name:
            self.jobs_panel.set_stage_log(None, "")
            return
        target = self.jobs_panel.current_cluster_target()
        if target is None:
            self.jobs_panel.set_stage_log(None, "")
            return

        if target.is_local:
            status = run_blocking(self.win, JS.local_job_status, Path(target.work_dir) / name,
                                  label="Reading the job status…")
        else:
            client = self.jobs_panel.resource_client()
            if client is None:
                self.jobs_panel.set_stage_log(None, "")
                return
            status = run_blocking(self.win, JS.remote_job_status, client,
                                  posixpath.join(target.work_dir, name),
                                  label="Reading the job status…")

        if status.state == "unknown":
            self.jobs_panel.set_stage_log(None, "", status.error)
        else:
            self.jobs_panel.set_stage_log(status.state, status.message, "" if status.ok else status.error)

    def _on_refresh_sim_list(self) -> None:
        target = self.jobs_panel.current_cluster_target()
        if target is None or not target.work_dir:
            self.jobs_panel.set_sim_runs([])
            return

        client = None
        if not target.is_local:
            client = self.jobs_panel.resource_client()
            if client is None:
                self.jobs_panel.set_sim_runs([])
                return

        def _gather():
            # One listing plus several SSH round trips *per entry*: the slowest
            # thing on this tab by far, so all of it runs on the worker. Only
            # plain data comes back; the widgets are updated below.
            rows: list = []
            error = ""
            # Runs live in <work_dir>/<job kind>/<name>. Only the job kinds' own folders are read,
            # and only those that exist: the container folder and anything else the user keeps in
            # the work directory is never taken for a run.
            if target.is_local:
                base = Path(target.work_dir)
                for kind in JK.all_keys():
                    kind_dir = base / kind
                    if not kind_dir.is_dir():
                        continue
                    for child in sorted(kind_dir.iterdir()):
                        if child.is_dir() and not child.name.startswith("."):
                            rows.append((run_relpath(kind, child.name), self._local_job_status_text(child)))
            else:
                listing = HPC.list_remote_dir(client, target.work_dir)
                if listing.ok:
                    present = {e.name for e in listing.entries if e.is_dir}
                    # Resolve every entry's real status up front (not a "refresh
                    # for status" placeholder) -- this runs right after Connect
                    # (via targetChanged), so the list is already accurate on
                    # login instead of needing a manual per-row refresh first.
                    for kind in JK.all_keys():
                        if kind not in present:
                            continue
                        inside = HPC.list_remote_dir(client, posixpath.join(target.work_dir, kind))
                        if not inside.ok:
                            error = f"Could not list {kind} runs: {inside.error}"
                            continue
                        for entry in inside.entries:
                            if entry.is_dir and not entry.name.startswith("."):
                                run = run_relpath(kind, entry.name)
                                rows.append((run, self._remote_job_status_text(client, target, run)))
                else:
                    error = f"Could not list simulations: {listing.error}"
            return rows, error

        rows, error = run_blocking(self.win, _gather, label="Reading the simulation list…")
        if error:
            self.jobs_panel.append_log(error)
        self._run_rows = list(rows)

        self.jobs_panel.set_sim_runs(rows)
        selected = self.jobs_panel.selected_sim_name()
        if selected:
            self._refresh_stage_log(selected)

    def _on_refresh_sim_status(self, name: str) -> None:
        target = self.jobs_panel.current_cluster_target()
        if target is None:
            return
        if target.is_local:
            status = self._local_job_status_text(Path(target.work_dir) / name)
            self.jobs_panel.update_sim_status(name, status)
            self._refresh_stage_log(name)
            return

        client = self.jobs_panel.resource_client()
        if client is None:
            QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
            return
        status = run_blocking(self.win, self._remote_job_status_text, client, target, name,
                              label="Reading the job status…")
        self.jobs_panel.update_sim_status(name, status)
        self.jobs_panel.append_log(f"{name}: {status}")
        self._refresh_stage_log(name)

    def _on_load_sim_structure(self, name: str) -> None:
        """Load a staged simulation's *input* PDB+PSF (the exact pair
        stage_project() copied alongside the job, original filenames kept —
        see hpc_engine.stage_project) into the Structures panel, as a fresh
        (non-derived) component -- same construction as _load_path(), since
        there's no existing "source" structure to derive this from."""
        target = self.jobs_panel.current_cluster_target()
        if target is None:
            return

        if target.is_local:
            input_dir = Path(target.work_dir) / name / "input"
        else:
            client = self.jobs_panel.resource_client()
            if client is None:
                QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
                return
            input_dir = PULLED_JOBS_DIR / target.name / name
            input_dir.mkdir(parents=True, exist_ok=True)
            remote_input_dir = posixpath.join(target.work_dir, name, "input")
            res = run_blocking(self.win, HPC.pull_directory, client, remote_input_dir, input_dir,
                    label="Downloading from the cluster…")
            if not res.ok:
                QMessageBox.critical(self.win, "Load structure failed", res.error)
                return

        psf_matches = sorted(input_dir.glob("*.psf"))
        pdb_matches = sorted(input_dir.glob("*.pdb"))
        if len(psf_matches) != 1 or len(pdb_matches) != 1:
            QMessageBox.critical(self.win, "Load structure failed",
                f"Expected exactly one PSF and one PDB in '{name}'s staged input, "
                f"found {len(psf_matches)} PSF(s) and {len(pdb_matches)} PDB(s).")
            return
        psf_path, pdb_path = psf_matches[0], pdb_matches[0]

        u = io_pdb.load_psf_pdb_universe(psf_path, pdb_path)
        if u is None:
            QMessageBox.critical(self.win, "Load structure failed",
                f"Could not read {psf_path.name} together with {pdb_path.name}.")
            return

        comp = Component(self.ctx.asm._unique_name(run_leaf(name)), u, source=pdb_path)
        comp.psf_path = psf_path
        comp.psf_pdb_path = pdb_path
        self.win._run(C.AddComponent(self.ctx.asm, comp, f"Load '{name}' input structure"))
        self.win.structure_panel.select(comp.name)
        self.win.statusBar().showMessage(f"Loaded '{name}' input structure: {comp.summary()}")

    def _on_pull_sim(self, name: str) -> None:
        target = self.jobs_panel.current_cluster_target()
        if target is None or target.is_local:
            QMessageBox.warning(self.win, "Jobs", "Select a (non-local) resource target first.")
            return
        client = self.jobs_panel.resource_client()
        if client is None:
            QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
            return
        dest = QFileDialog.getExistingDirectory(self.win, f"Choose a folder to save '{name}' into")
        if not dest:
            return

        remote_dir = posixpath.join(target.work_dir, name)
        res = run_blocking(self.win, HPC.pull_directory, client, remote_dir, Path(dest),
                label="Downloading from the cluster…")

        if not res.ok:
            QMessageBox.critical(self.win, "Pull failed", res.error)
            self.jobs_panel.append_log(f"Pull failed: {res.error}")
            return

        self.jobs_panel.append_log(f"Pulled {res.n_files} file(s), {res.n_bytes} bytes, to {dest}")
        self.win.statusBar().showMessage(f"Pulled '{name}' to {dest}")
        self._offer_load_pulled_sim(name, Path(dest))

    def _offer_load_pulled_sim(self, name: str, dest: Path) -> None:
        """After a full results pull, ask whether to load whatever this job
        kind declared as its own output (JobKind.outputs, see
        hpc_jobkind.py/job_status.py) into the Structures panel -- generic
        across every container-backed job kind, not NAMD-specific: which
        job kind produced `dest` is read back from the ".prothub_job_kind"
        marker hpc_engine.stage_project() writes into every staged
        directory (survives a pull unchanged, being an ordinary file under
        it), not guessed from directory contents or assumed from whatever
        happens to be selected in the picker right now. Silently does
        nothing if the job kind is unknown, declares no outputs, or none of
        its declared "structure" outputs were actually found (e.g. the user
        pointed "Pull results" at an unrelated remote directory, or the job
        hasn't produced its output yet) — a real Load Structure failure is
        worth a dialog, but silently skipping an *offer* to load isn't."""
        marker = dest / HE.JOB_KIND_MARKER
        job_kind = JK.get(marker.read_text().strip()) if marker.exists() else None
        if job_kind is None or not job_kind.outputs:
            return

        collected = JS.collect_outputs(job_kind, dest, name)
        structures = [c for c in collected if c.kind == "structure" and c.paths]
        if not structures:
            return
        struct_path = structures[0].paths[0]
        traj = next((c for c in collected if c.kind == "trajectory" and c.paths), None)

        if traj is not None:
            question = (f"Load the structure and trajectory ({len(traj.paths)} file(s)) "
                       f"from '{name}' into ProtHub?")
        else:
            question = f"Load the structure from '{name}' into ProtHub?"
        if QMessageBox.question(self.win, "Load pulled job", question) != QMessageBox.Yes:
            return

        try:
            u = Assembly().load(struct_path).universe
        except Exception as exc:
            QMessageBox.critical(self.win, "Load structure failed", f"Could not read {struct_path.name}: {exc}")
            return
        comp = Component(self.ctx.asm._unique_name(run_leaf(name)), u, source=struct_path)
        self.win._run(C.AddComponent(self.ctx.asm, comp, f"Load '{name}' pulled structure"))
        self.win.structure_panel.select(comp.name)

        if traj is None:
            self.win.statusBar().showMessage(f"Loaded '{name}' structure: {comp.summary()}")
            return

        fd, tmp_pdb = tempfile.mkstemp(suffix=".pdb")
        os.close(fd)
        try:
            Path(tmp_pdb).write_text(comp.to_pdb_string())
            traj_res = TR.open_trajectory_files(tmp_pdb, traj.paths, comp.n_atoms)
        finally:
            Path(tmp_pdb).unlink(missing_ok=True)

        if not traj_res.ok:
            QMessageBox.warning(self.win, "Trajectory not attached",
                f"Loaded the structure, but could not attach the trajectory:\n{traj_res.error}")
            self.win.statusBar().showMessage(f"Loaded '{name}' structure (no trajectory): {comp.summary()}")
            return

        comp.trajectory = traj_res.handle
        self.win._refresh_trajectory_panel()
        # Jump straight to the last frame so the viewer shows the
        # post-simulation structure, not the pre-run input coordinates the
        # component was just loaded with.
        self.win._on_traj_frame_changed(traj_res.handle.n_frames - 1)
        self.win.statusBar().showMessage(
            f"Loaded '{name}': {comp.summary()}, {traj_res.handle.n_frames} trajectory frame(s).")

    def _on_delete_sim(self, name: str) -> None:
        target = self.jobs_panel.current_cluster_target()
        if target is None:
            return
        if target.is_local:
            path = Path(target.work_dir) / name
            if self._local_job_status_text(path) == "running":
                QMessageBox.warning(self.win, "Delete simulation",
                    f"'{name}' is still running in this session. Stop it "
                    "before deleting — NAMD's own open output files can "
                    "leave the run directory undeletable while it's active.")
                return
            if QMessageBox.question(self.win, "Delete simulation",
                    f"Permanently delete {path}?") != QMessageBox.Yes:
                return
            try:
                shutil.rmtree(path)
            except FileNotFoundError:
                pass
            except OSError as exc:
                QMessageBox.critical(self.win, "Delete failed", str(exc))
                return
            self.jobs_panel.append_log(f"Deleted {path}")
        else:
            client = self.jobs_panel.resource_client()
            if client is None:
                QMessageBox.warning(self.win, "Jobs", "Connect to the resource first.")
                return
            job = run_blocking(self.win, self._remote_job_status, client, target, name,
                               label="Checking the job…")
            if job is not None and job.ok and not job.is_terminal:
                QMessageBox.warning(self.win, "Delete simulation",
                    f"'{name}'s job is still {job.state} on the cluster. "
                    "Cancel it first (or wait for it to finish), then "
                    "delete — NAMD's own open output files can leave the "
                    "run directory undeletable while the job is active.")
                return
            remote_dir = posixpath.join(target.work_dir, name)
            if QMessageBox.question(self.win, "Delete simulation",
                    f"Permanently delete {target.host_alias}:{remote_dir}?") != QMessageBox.Yes:
                return
            res = run_blocking(self.win, HPC.delete_remote_dir, client, remote_dir,
                               label="Deleting the remote folder…")
            if not res.ok and "not empty" in res.error.lower():
                # a job that just finished can leave NFS "silly-rename"
                # .nfsXXXX files behind from handles NAMD had open on the
                # compute node; those clear once the process's file
                # descriptors close, often within moments, so retrying once
                # commonly succeeds without bothering the user for it.
                res = run_blocking(self.win, HPC.delete_remote_dir, client, remote_dir,
                                   label="Deleting the remote folder…")
            if not res.ok:
                QMessageBox.critical(self.win, "Delete failed",
                    res.error + "\n\nIf this simulation's job only just "
                    "finished (or was cancelled), some of its files may "
                    "still be closing out on the compute node — waiting a "
                    "moment and trying again usually clears it.")
                self.jobs_panel.append_log(f"Delete failed: {res.error}")
                return
            self.jobs_panel.append_log(f"Deleted {target.host_alias}:{remote_dir}")
        self._on_refresh_sim_list()

    def _on_sim_local_tick(self) -> None:
        if self.ctx._job_local_log_path is not None and self.ctx._job_local_log_path.exists():
            with open(self.ctx._job_local_log_path, "r", errors="replace") as f:
                f.seek(self.ctx._job_local_log_pos)
                new_text = f.read()
                self.ctx._job_local_log_pos = f.tell()
            if new_text:
                self.jobs_panel.append_log(new_text.rstrip("\n"))

        dest = self.ctx._job_local_dest
        if dest is not None:
            # Only refresh the stage display when it is showing this local run. With a
            # remote simulation (or another run) selected, refreshing it here would
            # overwrite that selection's stage with the local run's, which is unknown
            # under a different target.
            target = self.jobs_panel.current_cluster_target()
            if (target is not None and target.is_local
                    and self.jobs_panel.selected_sim_name() in ("", dest.name)):
                self._refresh_stage_log(dest.name)

        proc = self.ctx._job_local_proc
        if proc is not None and proc.poll() is not None:
            self.ctx._job_local_timer.stop()
            code = proc.returncode
            status = "completed" if code == 0 else f"exited with code {code}"
            self.jobs_panel.append_log(f"Local run {status}.")
            self.win.statusBar().showMessage(f"Local NAMD run {status}.")
            # The run's own list is the local target's; with a remote target shown,
            # refreshing it would only trigger a pointless round of SSH calls.
            target = self.jobs_panel.current_cluster_target()
            if target is not None and target.is_local:
                self._on_refresh_sim_list()

