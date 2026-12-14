"""GROMACS section of the Jobs tab (offscreen): scoping to the "gromacs" job
kind, "Prepare from selected structure…" (PSF artifact -> saved bundle), and
building/validating the run project from that bundle.

Prepared bundles live under prothub/resources/sim_inputs/ by default, so this
file redirects sim_prepare's paths into a temp dir before anything can write.
Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_gromacs.py
"""
import os, sys, tempfile, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault(
    "QTWEBENGINE_CHROMIUM_FLAGS",
    "--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu",
)
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtCore import QCoreApplication, QSettings, Qt
from PySide6.QtWidgets import QApplication, QMessageBox
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
_SETTINGS_DIR = tempfile.mkdtemp()
for _fmt in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_fmt, QSettings.Scope.UserScope, _SETTINGS_DIR)
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()
from prothub.ui.main_window import MainWindow, EXAMPLES
from prothub.core import hpc_cluster as HC
from prothub.core import sim_prepare as SP
from prothub.core import gromacs_jobkind as GJ
from prothub.core.artifacts import Artifact
from prothub.builds.charmm.psfbuilder import find_vmd
from _charmm36 import have_pool, POOL_SKIP

app = QApplication(sys.argv)


def _capture_boxes():
    """Replace the modal QMessageBox entry points; returns (log, restore)."""
    log = []
    orig = {n: getattr(QMessageBox, n) for n in ("warning", "critical", "question")}
    QMessageBox.warning = staticmethod(lambda *a, **k: log.append(("warning", a[2])))
    QMessageBox.critical = staticmethod(lambda *a, **k: log.append(("critical", a[2])))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)

    def restore():
        for n, f in orig.items():
            setattr(QMessageBox, n, f)
    return log, restore


def phase_gromacs_ui():
    orig_targets, orig_dir, orig_index = HC.TARGETS_PATH, SP.SIM_INPUTS_DIR, SP._INDEX_PATH
    tmp = Path(tempfile.mkdtemp())
    HC.TARGETS_PATH = tmp / "cluster_targets.json"
    SP.SIM_INPUTS_DIR = tmp / "sim_inputs"
    SP._INDEX_PATH = SP.SIM_INPUTS_DIR / "bundles.json"
    log, restore = _capture_boxes()
    try:
        win = MainWindow()
        jp = win.jobs_panel

        # --- scoping: the section shows for gromacs only, and the kind is selectable
        idx = jp.job_kind_combo.findData("gromacs")
        assert idx >= 0, "gromacs missing from the job-kind picker"
        jp.job_kind_combo.setCurrentIndex(idx)
        app.processEvents()
        assert jp.current_job_kind() == "gromacs"
        assert not jp.gromacs_section.isHidden()
        jp.job_kind_combo.setCurrentIndex(jp.job_kind_combo.findData("boltz2"))
        app.processEvents()
        assert jp.gromacs_section.isHidden(), "GROMACS section leaked into another job kind"
        jp.job_kind_combo.setCurrentIndex(idx)
        assert jp.gromacs_stage_kinds() == ["minimize", "nvt", "npt", "production"]
        assert "No prepared input" in jp.gromacs_bundle_label.text()

        # --- guards: nothing selected, then a structure with no PSF/AMBER artifact
        jp.gromacsPrepareRequested.emit(jp.gromacs_stage_kinds())
        assert log and "Select a structure" in log[-1][1], log
        win._load_path(EXAMPLES / "1UBQ.pdb")
        app.processEvents()
        n = len(log)
        jp.gromacsPrepareRequested.emit(jp.gromacs_stage_kinds())
        assert len(log) == n + 1 and "no attached CHARMM PSF" in log[-1][1], log[-1]
        assert SP.list_bundles() == []

        # --- run guard: with no bundle selected, validation names what's missing
        jp.set_sim_name("g1")
        problems = GJ.validate_project(win.hpc_ctl._gromacs_project("t"))
        assert any("Topology" in p for p in problems) and any("stages" in p for p in problems), problems

        # --- a real prepare needs a PSF, i.e. VMD; the rest below is gated on it
        if find_vmd() is None or not have_pool():
            print("SKIP: VMD or the CHARMM36 parameter pool not found -- real PSF -> GROMACS prepare unverified in the UI")
        else:
            from prothub.builds.charmm import psfbuilder as PB
            comp = win.ctx.asm.get(win.ctx._current)
            res = PB.generate_psf(comp.universe, tmp / "ubq.psf")
            assert res.ok, res.error
            comp.artifacts["psf"] = Artifact(
                kind="psf", paths={"psf": res.psf_path, "pdb": res.pdb_path})

            jp.gromacs_stage_checks["npt"].setChecked(False)
            jp.gromacs_stage_checks["production"].setChecked(False)
            jp.gromacsPrepareRequested.emit(jp.gromacs_stage_kinds())
            app.processEvents()
            bundles = SP.list_bundles()
            assert [b.name for b in bundles] == ["g1"], (bundles, log)
            b = bundles[0]
            assert b.engine == "gromacs" and b.source_kind == "psf"
            assert list(b.paths) == ["top", "gro", "mdp:01_minimize", "mdp:02_nvt"], b.paths
            assert all(Path(v).exists() for v in b.paths.values())
            assert jp.gromacs_bundle_name() == "g1"
            assert "01_minimize" in jp.gromacs_bundle_label.text()

            # the project the Run button would stage: ordered stages, no problems
            # except the (deliberately unset) resource target
            project = win.hpc_ctl._gromacs_project("t")
            assert list(project.mdp_paths) == ["01_minimize", "02_nvt"]
            assert project.top_path.name == "system.top" and project.gro_path.name == "system.gro"
            assert GJ.validate_project(project) == [], GJ.validate_project(project)

            # delete removes the index entry and the files
            bdir = b.bundle_dir()
            jp.gromacsDeleteBundleRequested.emit("g1")
            assert SP.list_bundles() == [] and not bdir.exists()
            assert jp.gromacs_bundle_name() == ""
        print("GROMACS UI OK")
    finally:
        restore()
        HC.TARGETS_PATH, SP.SIM_INPUTS_DIR, SP._INDEX_PATH = orig_targets, orig_dir, orig_index


phase_gromacs_ui()
print("\nALL GROMACS UI TESTS PASSED")
app.quit()
