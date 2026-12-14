"""SystemBuildController's guest-section UI-wiring tests (offscreen): clash/global minimization, conformer bursts, solvate/ionize.

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_refinement.py
"""
import os, sys, tempfile, time, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault(
    "QTWEBENGINE_CHROMIUM_FLAGS",
    "--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu",
)
# The conda-env PyPI PySide6 wheel needs its bundled Qt plugin path set before
# the first PySide6 import (a no-op for a conda-forge PySide6):
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from _charmm36 import have_pool, POOL_SKIP
import numpy as np
from PySide6.QtCore import QCoreApplication, QSettings, Qt
from PySide6.QtWidgets import QApplication, QComboBox, QLineEdit
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
# Several phases drive the file dialogs, which remember the folder they last
# took a file from -- redirect the whole suite's QSettings into a temp dir so
# none of that lands in the developer's real ~/.config/ProtHub.
_SETTINGS_DIR = tempfile.mkdtemp()
for _fmt in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_fmt, QSettings.Scope.UserScope, _SETTINGS_DIR)
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()  # keep the JSON settings store out of ~/.config
from prothub.ui.main_window import MainWindow

app = QApplication(sys.argv)


def phase_clash_visibility():
    # Regression: _on_detect_clashes must exclude hidden components. Merge/
    # Solvate/Ionize/Generate-PSF all hide their source when adding a derived
    # structure at nearly the same coordinates — components are never
    # "bonded" across each other, so a hidden source left in would flag its
    # own near-total overlap with its visible successor as thousands of ghost
    # clashes (found via a real Generate-PSF run: 67 real clashes -> 5085
    # once the auto-hidden source got counted too).
    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.load_example("3PTB"); app.processEvents()   # "3PTB", "3PTB_2" — exact duplicate, same coords

    win._on_detect_clashes(); app.processEvents()
    n_both_visible = win.refinement_panel.list.count()
    assert n_both_visible > 1000, (
        "two exactly-overlapping copies should clash almost everywhere", n_both_visible)

    win.ctx.asm.get("3PTB_2").visible = False
    win._on_detect_clashes(); app.processEvents()
    n_one_hidden = win.refinement_panel.list.count()
    assert n_one_hidden < 5, (
        "hiding the duplicate should drop clashes back to a clean structure's baseline",
        n_one_hidden)
    print(f"CLASH VISIBILITY FILTER OK ({n_both_visible} -> {n_one_hidden} once duplicate hidden)")


def phase_clash_minimize():
    # Guard-clause messaging is OpenMM-free and always checked. The real
    # minimize-and-undo behavior needs OpenMM/PDBFixer (same dependency
    # test_rebuild.py's minimizer phase gates on) and VMD (to get a real
    # post-psfgen structure with genuine clashes to fix) — the actual AMBER
    # math (warmup, disulfide handling, clash-count improvement) is covered
    # Qt-free by tests/test_clash_minimize.py; this only verifies
    # MainWindow's own wiring: fresh re-detection scoped to the selected
    # structure, the live-stream/on_done plumbing, and the new
    # CoordinateSnapshot undo/redo round trip.
    win = MainWindow()
    win.refinement_panel.minimizeRequested.emit()   # no structure selected
    assert "Select a structure" in win.refinement_panel.status.text(), win.refinement_panel.status.text()

    from prothub.core import loop_minimize as LM
    if not LM.HAVE_OPENMM:
        print("SKIP: OpenMM/PDBFixer not found — clash minimize wiring unverified")
        print("CLASH MINIMIZE UI OK (skipped)")
        return
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real PSF first")
        print("CLASH MINIMIZE UI OK (skipped)")
        return
    if not have_pool():
        print(POOL_SKIP)
        print("CLASH MINIMIZE UI OK (skipped)")
        return

    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")

    # Regression check (history_prefix / _full_history_for): a step applied
    # BEFORE Generate PSF must still show up in the derived post-PSF
    # component's history afterward -- Generate PSF creates a brand-new
    # component under a new name, and the undo stack's own history_for() is
    # name-keyed, so without history_prefix carrying it forward explicitly
    # this edit would silently vanish from provenance the moment the PSF
    # step runs (see docs/DEVELOPMENT_NOTES.md §7).
    from prothub.core import commands as C
    win._run(C.EditComponent(win.ctx.asm.get("1UBQ"), win.ctx.asm.get("1UBQ").universe,
                             "Pre-PSF regression-test edit"))

    from PySide6.QtWidgets import QFileDialog, QMessageBox
    td = Path(tempfile.mkdtemp())
    out = td / "ubq_psf.psf"
    orig_save, orig_info, orig_question = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)   # confirm segments
    try:
        win._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.question = orig_question
    assert win.ctx.asm.names() == ["1UBQ", "1UBQ_psf"], win.ctx.asm.names()

    comp = win.ctx.asm.get("1UBQ_psf")
    # Generate PSF attaches the generated PSF/PDB pair to the new component,
    # so "Use selected structure" (in the Simulations tab) can pick it up
    # later.
    assert comp.psf_path is not None and comp.psf_pdb_path is not None, (
        "generated PSF/PDB must be attached to the derived component")
    assert win.ctx.asm.get("1UBQ").psf_path is None, (
        "the original (pre-PSF) component must not itself claim a PSF")

    win.structure_panel.select("1UBQ")
    win._on_sim_use_selected_structure()
    assert "no attached psf" in win.statusBar().currentMessage().lower(), (
        "the plain PDB-only structure must be rejected with a clear message")

    win.structure_panel.select("1UBQ_psf")
    win.jobs_panel.useSelectedStructureRequested.emit()
    assert win.ctx._job_project.psf_path == comp.psf_path
    assert win.ctx._job_project.pdb_path == comp.psf_pdb_path
    print("SIMULATION SETUP 'LOAD FROM SELECTED STRUCTURE' BUTTON OK")

    # "Attach PSF…" is the counterpart to the auto-tagging above: tag the
    # *currently selected* structure with a PSF/PDB pair that already exists
    # on disk (not generated this session), in place — no duplicate
    # structure. Attach to the still-PSF-less "1UBQ" using the pair Generate
    # PSF just wrote, as a stand-in for "a PSF built outside this session";
    # atom counts legitimately differ (psfgen added hydrogens), which should
    # only warn, not block.
    win.structure_panel.select("1UBQ")
    plain = win.ctx.asm.get("1UBQ")
    assert plain.psf_path is None
    open_calls = iter([(str(comp.psf_path), ""), (str(comp.psf_pdb_path), "")])
    orig_open, orig_warn = QFileDialog.getOpenFileName, QMessageBox.warning
    QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: next(open_calls))
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    try:
        win._on_attach_psf()
    finally:
        QFileDialog.getOpenFileName = orig_open
        QMessageBox.warning = orig_warn
    assert win.ctx.asm.names() == ["1UBQ", "1UBQ_psf"], (
        "attaching a PSF must not create a duplicate structure", win.ctx.asm.names())
    assert plain.psf_path == comp.psf_path and plain.psf_pdb_path == comp.psf_pdb_path
    assert plain.universe.atoms.n_atoms != comp.universe.atoms.n_atoms, (
        "sanity: this pair is deliberately atom-count-mismatched (raw PDB vs. psfgen'd)")
    print("ATTACH PSF (IN PLACE) UI OK")

    # "Export structure" (renamed from "Export PDB"): exporting a structure
    # with an attached PSF must also copy that PSF alongside, same stem.
    win.structure_panel.select("1UBQ_psf")
    export_dir = Path(tempfile.mkdtemp())
    export_pdb_path = export_dir / "exported.pdb"
    assert win.export_pdb(str(export_pdb_path)) is True
    assert export_pdb_path.exists()
    export_psf_path = export_dir / "exported.psf"
    assert export_psf_path.exists(), "attached PSF must be copied alongside on export"
    assert export_psf_path.read_bytes() == comp.psf_path.read_bytes()

    # provenance REMARK block: prothub's processing history for this
    # component (built via Generate PSF, above) should show up as REMARK 1
    # lines, ahead of the ATOM records.
    exported_text = export_pdb_path.read_text()
    exported_lines = exported_text.splitlines()
    atom_idx = next(i for i, l in enumerate(exported_lines) if l.startswith(("ATOM", "HETATM")))
    assert any(l.startswith("REMARK") for l in exported_lines[:atom_idx]), \
        "expected REMARK provenance lines ahead of ATOM records"
    assert any("Generate PSF" in l for l in exported_lines[:atom_idx]), \
        "expected the Generate PSF step in the exported provenance history"
    assert any("Pre-PSF regression-test edit" in l for l in exported_lines[:atom_idx]), \
        ("history from before Generate PSF must survive into the derived "
         "post-PSF component's provenance", exported_lines[:atom_idx])
    print("EXPORT PROVENANCE REMARKS UI OK")

    # Completion notification (mirrors "PSF generated"), driven through the
    # real button handler this time so the dialog-wiring itself is exercised.
    dialog_seen = {}
    btn_export_path = export_dir / "via_button.pdb"
    orig_save, orig_info = QFileDialog.getSaveFileName, QMessageBox.information
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(btn_export_path), ""))
    QMessageBox.information = staticmethod(
        lambda parent, title, msg: dialog_seen.update(title=title, msg=msg))
    try:
        win._on_export_structure()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
    assert dialog_seen.get("title") == "Structure exported", dialog_seen
    assert str(btn_export_path) in dialog_seen.get("msg", ""), dialog_seen
    assert str(btn_export_path.with_suffix(".psf")) in dialog_seen.get("msg", ""), (
        "notification must mention the co-exported PSF", dialog_seen)
    print("EXPORT STRUCTURE (+ ATTACHED PSF) UI OK")

    win.structure_panel.select("1UBQ_psf")
    win._on_detect_clashes(); app.processEvents()
    before_pos = comp.universe.atoms.positions.copy()

    # Runs to convergence inside the call -- one uninterrupted L-BFGS pass,
    # animated from its frame callback rather than driven by a timer.
    win._on_minimize_clashes(); app.processEvents()
    assert not win.ctx._min_busy, "the refinement should have finished before returning"

    after_pos = comp.universe.atoms.positions.copy()
    assert not (before_pos == after_pos).all(), "minimizing should have moved atoms"

    win._undo(); app.processEvents()
    assert (win.ctx.asm.get("1UBQ_psf").universe.atoms.positions == before_pos).all(), (
        "undo should restore the pre-minimize positions")
    win._redo(); app.processEvents()
    assert (win.ctx.asm.get("1UBQ_psf").universe.atoms.positions == after_pos).all(), (
        "redo should restore the post-minimize positions")
    print("CLASH MINIMIZE UI OK")

    # Global minimization must run unconditionally -- no clash needs to be
    # detected first (unlike _on_minimize_clashes above).
    win._clear_clashes_display()
    assert win.refinement_panel.list.count() == 0, "expected an empty clash list going in"
    before_pos2 = comp.universe.atoms.positions.copy()
    win._on_global_minimize(); app.processEvents()
    assert not win.ctx._min_busy, "the refinement should have finished before returning"
    after_pos2 = comp.universe.atoms.positions.copy()
    assert not (before_pos2 == after_pos2).all(), "global minimization should have moved atoms"
    win._undo(); app.processEvents()
    assert (win.ctx.asm.get("1UBQ_psf").universe.atoms.positions == before_pos2).all(), (
        "undo should restore the pre-global-minimize positions")
    print("GLOBAL MINIMIZATION UI OK (runs without any clash detected)")

    # Conformational ensemble ("conformer burst"): a real, tiny CHARMM+OBC2
    # MD burst producing a scrubbable trajectory + an RMSD summary. The
    # physics itself (implicit solvent, Kabsch-fit RMSD, pocket selection)
    # is covered Qt-free by tests/test_conformers.py; this only verifies
    # MainWindow's own wiring: the QTimer stream driving
    # ConformerBurst.step() (a fixed frame count, not a convergence check),
    # the DCD-write + trajectory-attach path, and undo/redo over the
    # resulting position change.
    before_pos3 = comp.universe.atoms.positions.copy()
    # The completion dialog (QMessageBox.information, with the RMSD summary)
    # fires from _attach_conformer_trajectory, called via on_done() from
    # INSIDE the tick loop below -- the stub must stay active for the whole
    # loop, not just the initial emit(), or the real modal dialog opens
    # headlessly with nothing to close it and the test hangs forever.
    orig_info2 = QMessageBox.information
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    try:
        win.refinement_panel.conformerBurstRequested.emit(2, 100, 5.0)   # tiny: 2 frames, 100 steps/frame
        app.processEvents()
        assert win.ctx._conformer_timer is not None, "conformer burst should start a live stream"
        t0 = time.time()
        while win.ctx._conformer_timer is not None and time.time() - t0 < 60:
            win._conformer_tick(); app.processEvents()
        assert win.ctx._conformer_timer is None, "the burst should have finished within 60s"
    finally:
        QMessageBox.information = orig_info2

    after_pos3 = comp.universe.atoms.positions.copy()
    assert not (before_pos3 == after_pos3).all(), "conformer burst should have moved atoms"
    assert comp.trajectory is not None and comp.trajectory.n_frames == 2, (
        "expected a 2-frame trajectory attached after the burst", comp.trajectory)

    win._undo(); app.processEvents()
    assert (win.ctx.asm.get("1UBQ_psf").universe.atoms.positions == before_pos3).all(), (
        "undo should restore the pre-burst positions")
    win._redo(); app.processEvents()
    assert (win.ctx.asm.get("1UBQ_psf").universe.atoms.positions == after_pos3).all(), (
        "redo should restore the post-burst positions")
    print("CONFORMER BURST UI OK")


def phase_solvent_environment():
    """The Geometry-refinement 'Solvent environment' selector: the combo drives
    ``solvent_environment()``, '+ membrane' enables the Membrane button and
    infers a plane, and 'Minimize whole structure' passes the right
    ``implicit_solvent`` / ``membrane`` kwargs through to the builder. No real
    OpenMM/VMD needed — the builder is monkeypatched to capture its call."""
    from pathlib import Path as _Path
    from PySide6.QtWidgets import QMessageBox
    from prothub.core import loop_minimize as LM
    from prothub.core import implicit_membrane as IMEM
    from prothub.ui.panels.refinement_panel import ENV_VACUUM, ENV_GB, ENV_MEMBRANE

    win = MainWindow()
    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")
    comp = win.ctx.asm.get("1UBQ")
    comp.psf_path = _Path("/nonexistent/fake.psf")   # get past the "needs a PSF" guard

    rp = win.refinement_panel
    assert rp.solvent_environment() == ENV_VACUUM
    assert not rp.membrane_btn.isEnabled()

    rp.solvent_env.setCurrentIndex(1); app.processEvents()
    assert rp.solvent_environment() == ENV_GB and not rp.membrane_btn.isEnabled()

    rp.solvent_env.setCurrentIndex(2); app.processEvents()
    assert rp.solvent_environment() == ENV_MEMBRANE and rp.membrane_btn.isEnabled()
    # 1UBQ has > 40 Cα, so infer_membrane returns a (low-confidence) plane
    assert win.ctx._membrane_model is not None
    assert win.ctx._membrane_model_for == ("1UBQ", comp.universe.atoms.n_atoms)
    assert rp.membrane_summary.text(), "membrane summary should be populated"

    captured = {}
    orig_build, orig_warn = LM.build_clash_minimizer, QMessageBox.warning
    LM.build_clash_minimizer = staticmethod(
        lambda *a, **k: captured.update(k) or None)
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    try:
        for idx, env, want_solvent, want_membrane in (
            (0, ENV_VACUUM, False, False), (1, ENV_GB, True, False),
            (2, ENV_MEMBRANE, True, True)):
            captured.clear()
            rp.solvent_env.setCurrentIndex(idx); app.processEvents()
            rp.globalMinimizeRequested.emit(); app.processEvents()
            assert captured.get("implicit_solvent", False) is want_solvent, (env, captured)
            assert (captured.get("membrane") is not None) is want_membrane, (env, captured)
    finally:
        LM.build_clash_minimizer, QMessageBox.warning = orig_build, orig_warn

    # membrane env but no plane for this structure -> warns, no build
    win.ctx._membrane_model_for = None
    warned = []
    LM.build_clash_minimizer = staticmethod(lambda *a, **k: warned.append("built") or None)
    QMessageBox.warning = staticmethod(lambda *a, **k: warned.append("warned"))
    try:
        rp.solvent_env.setCurrentIndex(2)
        win.ctx._membrane_model = None; win.ctx._membrane_model_for = None
        rp.globalMinimizeRequested.emit(); app.processEvents()
        assert warned == ["warned"], warned
    finally:
        LM.build_clash_minimizer, QMessageBox.warning = orig_build, orig_warn

    # the Membrane… dialog round-trips an edited plane onto the context
    from PySide6.QtWidgets import QDialog
    from prothub.ui import membrane_dialog as MD
    orig_exec = MD.MembraneDialog.exec

    def fake_exec(self):
        self._set_normal((1, 0, 0))
        self.half.setValue(18.0)
        return QDialog.DialogCode.Accepted
    MD.MembraneDialog.exec = fake_exec
    try:
        rp.editMembraneRequested.emit(); app.processEvents()
    finally:
        MD.MembraneDialog.exec = orig_exec
    m = win.ctx._membrane_model
    assert m is not None and abs(m.half_thickness - 18.0) < 1e-6
    assert abs(abs(float(m.normal[0])) - 1.0) < 1e-6, m.normal
    print("SOLVENT ENVIRONMENT (GB / membrane) WIRING OK")


def phase_solvate_ionize_wiring():
    # Guard-clause messaging is always checked, no external tool needed. The
    # core solvate/ionize math itself is covered (Qt-free) by
    # tests/test_residue_charge.py and tests/test_solvate.py (gated on gmx)
    # -- but *this* structure -- reading the currently selected structure's
    # live Universe, building a new Component, AddComponent-ing it, hiding
    # the source, and undo restoring the assembly -- only exists in
    # main_window's orchestration, so it can only be verified by actually
    # driving MainWindow. The new-structure part is gated on gmx being
    # installed (solvation only -- ionization alone needs no external tool
    # at all, since net charge now comes from confirmed state, not a PSF).
    #
    # Solvate and Neutralize are independent actions (separate signals,
    # separate handlers, separate undoable Components) -- Neutralize must
    # work standalone on an already-solvated structure, not only chained
    # right after this panel's own Solvate.
    from PySide6.QtWidgets import QMessageBox
    win = MainWindow()

    win.waterbox_panel.solvateRequested.emit(12.0)   # no structure selected
    assert "Select a structure" in win.waterbox_panel.status.text(), win.waterbox_panel.status.text()
    win.waterbox_panel.neutralizeRequested.emit()   # no structure selected
    assert "Select a structure" in win.waterbox_panel.status.text(), win.waterbox_panel.status.text()
    print("SOLVATE/IONIZE GUARD-CLAUSE WIRING OK")

    from prothub.core import solvate as SV
    if SV.find_gmx() is None:
        print("SKIP: gmx not found — solvate/ionize new-structure behavior unverified")
        print("SOLVATE/IONIZE NEW-STRUCTURE OK (skipped)")
        return

    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")
    orig = win.ctx.asm.get("1UBQ")

    # No PSF needed at all now -- Solvate/Neutralize work directly on the
    # selected structure's live Universe.
    win._on_solvate(6.0); app.processEvents()
    assert win.ctx.asm.names() == ["1UBQ", "1UBQ_solvated"], win.ctx.asm.names()
    assert orig.visible is False, "source should be hidden, like Merge does"
    assert orig.n_atoms == 660, "original must be untouched by solvate"
    assert win.ctx._current == "1UBQ_solvated", "the new structure should be auto-selected"
    solvated = win.ctx.asm.get("1UBQ_solvated")
    assert solvated.n_atoms > orig.n_atoms, "solvated copy should have added water"

    # Neutralize, run right after Solvate: the currently-selected/exported
    # target is now 1UBQ_solvated (auto-selected above), so this derives
    # from THAT, not from the original 1UBQ. 1UBQ is already net-neutral
    # (see test_residue_charge.py), so this adds 0 ions -- still exercises
    # the whole wiring (a new Component, undoable, auto-selected).
    win._on_neutralize(); app.processEvents()
    assert win.ctx.asm.names() == ["1UBQ", "1UBQ_solvated", "1UBQ_solvated_ionized"], win.ctx.asm.names()
    assert solvated.visible is False, "the solvated copy should be hidden, like Merge does"
    assert win.ctx._current == "1UBQ_solvated_ionized", "the new structure should be auto-selected"
    print("SOLVATE-THEN-NEUTRALIZE AS TWO INDEPENDENT UNDOABLE STEPS OK")

    win._undo(); app.processEvents()
    assert win.ctx.asm.names() == ["1UBQ", "1UBQ_solvated"], (
        "undo should remove only the neutralize step", win.ctx.asm.names())
    win._undo(); app.processEvents()
    assert win.ctx.asm.names() == ["1UBQ"], "undo should then remove the solvate step too"
    assert orig.n_atoms == 660

    # the actual motivating scenario: neutralizing a structure that's
    # already solvated, with no _on_solvate call immediately preceding it in
    # this run -- Neutralize must work from whatever's currently selected,
    # not from some transient state Solvate happened to leave behind. 3PTB
    # (Ca2+ -> nonzero net charge) is used since 1UBQ is neutral and would
    # need 0 ions either way -- not a useful check that ions actually got
    # added. 3PTB also carries a BEN ligand this flow never parameterizes,
    # so its charge is correctly unaccounted-for -- exercising the
    # warning dialog this leads to.
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_solvate(6.0); app.processEvents()   # produces "3PTB_solvated"

    win.structure_panel.select("1UBQ")          # deselect -- nothing carried forward implicitly
    win.structure_panel.select("3PTB_solvated")

    orig_warn = QMessageBox.warning
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    try:
        win._on_neutralize(); app.processEvents()
    finally:
        QMessageBox.warning = orig_warn
    assert win.ctx.asm.names() == ["1UBQ", "3PTB", "3PTB_solvated", "3PTB_solvated_ionized"], (
        "Neutralize must work on whatever is currently selected, independent "
        "of what immediately preceded it", win.ctx.asm.names())
    ionized_only = win.ctx.asm.get("3PTB_solvated_ionized")
    ion_resnames = set(ionized_only.universe.atoms.resnames) & {"SOD", "CLA"}
    assert ion_resnames, (
        "neutralizing a charged, already-solvated structure should add SOD/CLA ions",
        set(ionized_only.universe.atoms.resnames))
    print("NEUTRALIZE ON THE CURRENTLY SELECTED (ALREADY-SOLVATED) STRUCTURE OK")


def phase_set_beta_occupancy():
    """Selections panel's "Set value…" action set to Beta (FEP alchemical
    flags, and the same column-flag mechanism the NAMD engine also reuses
    for harmonic constraints/fixed atoms/pressure-control exclusion), the
    Simulation Setup re-export-on-pull fix that keeps those edits from going
    stale (psfgen itself always resets beta/occupancy to defaults, so this
    only matters post-PSF, and the static file psfgen wrote never reflects a
    later in-app edit unless re-exported), and the FEP-stage all-zero-beta
    hint."""
    import MDAnalysis as mda
    from PySide6.QtWidgets import QDialog, QFileDialog, QMessageBox
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real PSF first")
        print("SET VALUE (BETA) UI OK (skipped)")
        return

    win = MainWindow()
    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")

    td = Path(tempfile.mkdtemp())
    out = td / "1ubq_beta.psf"
    orig_save, orig_info, orig_warn, orig_question = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.warning,
        QMessageBox.question)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)   # confirm segments
    try:
        win._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.question = orig_question
    assert "1UBQ_psf" in win.ctx.asm.names(), win.ctx.asm.names()

    # FEP-stage hint fires on an all-zero-beta reference PDB, before any
    # beta edit has happened, once the fresh structure is pulled in.
    win.structure_panel.select("1UBQ_psf")
    win._on_sim_use_selected_structure(); app.processEvents()
    seen = []
    QMessageBox.warning = staticmethod(lambda *a, **k: seen.append(1))
    try:
        win._on_sim_stage_add("FEPmin", "minimized", 500, {})
    finally:
        QMessageBox.warning = orig_warn
    assert len(seen) == 1, "an all-zero-beta reference PDB should get a warning on an FEP-kind stage"
    seen_noop = []
    QMessageBox.warning = staticmethod(lambda *a, **k: seen_noop.append(1))
    try:
        win._on_sim_stage_add("minimize", "raw", 100, {})
    finally:
        QMessageBox.warning = orig_warn
    assert len(seen_noop) == 0, "non-FEP stage kinds should never trigger this hint"
    print("FEP STAGE ALL-ZERO-BETA HINT (WARNS) OK")

    # Drive the real Selections panel context menu + dialog, not just the handler.
    win._on_create_selection("resid 10-15", "current", "alch")
    app.processEvents()
    sp = win.selection_panel
    sp.select("alch")

    def leaf(name):
        for i in range(sp.tree.topLevelItemCount()):
            group = sp.tree.topLevelItem(i)
            for j in range(group.childCount()):
                if group.child(j).data(0, Qt.UserRole) == name:
                    return group.child(j)
        raise AssertionError(f"no leaf for {name}")

    orig_exec = QDialog.exec

    def fake_exec(self):
        self.attr.setCurrentIndex(0)        # Beta (B-factor)
        self.float_value.setValue(-1.0)
        return QDialog.Accepted
    QDialog.exec = fake_exec
    try:
        # _build_context_menu(), not _context_menu()'s own exec(): a real
        # popup blocks forever offscreen, with no reliable way to fake it
        # (unlike QDialog.exec, PySide6 does not route QMenu.exec(pos)
        # through a plain-Python override of the class attribute).
        menu = sp._build_context_menu(sp.tree.visualItemRect(leaf("alch")).center())
        next(a for a in menu.actions() if a.text() == "Set value…").trigger()
    finally:
        QDialog.exec = orig_exec
    app.processEvents()

    comp = win.ctx.asm.get("1UBQ_psf")
    n_alch = comp.universe.select_atoms("resid 10-15").n_atoms
    assert (comp.universe.atoms.tempfactors == -1.0).sum() == n_alch, (
        "'Set value…' (Beta) should flag exactly the highlighted selection")

    win._undo(); app.processEvents()
    u_undone = win.ctx.asm.get("1UBQ_psf").universe
    # undo restores the pre-edit universe, whose beta column holds real
    # per-atom values carried through from psfgen's output (crystallographic
    # B-factors -- see io_pdb.load_psf_pdb_universe) rather than the -1.0
    # sentinel set above, so the flagged count lands at zero either way.
    n_after_undo = (u_undone.atoms.tempfactors == -1.0).sum() if hasattr(u_undone.atoms, "tempfactors") else 0
    assert n_after_undo == 0, "undo should clear it"
    win._redo(); app.processEvents()
    assert (win.ctx.asm.get("1UBQ_psf").universe.atoms.tempfactors == -1.0).sum() == n_alch
    print("SELECTIONS PANEL 'SET VALUE…' (BETA) BUTTON OK")

    # Simulation Setup stays in sync: pulling the structure in again
    # re-exports from the live Universe, not the stale file psfgen wrote.
    win._on_sim_use_selected_structure(); app.processEvents()
    u_on_disk = mda.Universe(str(win.ctx._job_project.pdb_path))
    assert (u_on_disk.atoms.tempfactors == -1.0).sum() == n_alch, (
        "reference PDB pulled into Simulation Setup must reflect live beta edits")
    print("SIMULATION SETUP STAYS IN SYNC WITH LIVE BETA EDITS OK")

    # ... and once the beta column is a clean single-resname flag (real
    # crystallographic B-factors zeroed everywhere else, only one resname
    # -- 1UBQ's 7 LYS residues -- carrying the alchemical marker), the same
    # hint stays quiet. A flag spread across several resnames (resid 10-15
    # above spans GLY/ILE/LEU/LYS/THR) still reads as leftover B-factor
    # noise, not a deliberate one-target flag, which is what the earlier
    # "warns" check already exercised on the untouched, real-B-factor
    # structure.
    win._on_create_selection("all", "current", "clean_all")
    win._on_set_selection_value(["clean_all"], "beta", 0.0)
    win._on_create_selection("resname LYS", "current", "lys_flag")
    win._on_set_selection_value(["lys_flag"], "beta", -1.0)
    app.processEvents()
    win._on_sim_use_selected_structure(); app.processEvents()

    seen2 = []
    QMessageBox.warning = staticmethod(lambda *a, **k: seen2.append(1))
    try:
        win._on_sim_stage_add("FEP", "FEPmin", 1000, {})
    finally:
        QMessageBox.warning = orig_warn
    assert len(seen2) == 0, "no warning once the reference PDB has a clean, single-resname flag"
    print("FEP STAGE ALL-ZERO-BETA HINT (SILENT ONCE FLAGGED) OK")


phase_clash_visibility()
phase_clash_minimize()
phase_solvent_environment()
phase_solvate_ionize_wiring()
phase_set_beta_occupancy()
print("\nALL UI TESTS PASSED")
app.quit()
