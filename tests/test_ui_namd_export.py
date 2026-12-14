"""Jobs tab -> NAMD kind -> "Export folder…" (offscreen): stages the prepared
simulation folder for the user's own NAMD and launches nothing.
Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_namd_export.py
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
from prothub.ui.main_window import MainWindow
from prothub.ui.controllers import hpc_controller as HCTL
from prothub.core import hpc_cluster as HC
from prothub.core.hpc_project import StageSpec

app = QApplication(sys.argv)


def phase_namd_export():
    orig_targets = HC.TARGETS_PATH
    tmp = Path(tempfile.mkdtemp())
    HC.TARGETS_PATH = tmp / "cluster_targets.json"
    boxes = []
    orig_box = {n: getattr(QMessageBox, n) for n in ("warning", "critical", "question", "information")}
    QMessageBox.warning = staticmethod(lambda *a, **k: boxes.append(("warning", a[2])))
    QMessageBox.critical = staticmethod(lambda *a, **k: boxes.append(("critical", a[2])))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
    chosen = {"dir": ""}
    orig_dir = HCTL.QFileDialog.getExistingDirectory
    HCTL.QFileDialog.getExistingDirectory = staticmethod(lambda *a, **k: chosen["dir"])
    try:
        win = MainWindow()
        jp = win.jobs_panel

        jp.job_kind_combo.setCurrentIndex(jp.job_kind_combo.findData("namd"))
        app.processEvents()
        assert not jp.export_folder_btn.isHidden(), "Export button missing for the NAMD kind"
        jp.job_kind_combo.setCurrentIndex(jp.job_kind_combo.findData("gromacs"))
        app.processEvents()
        assert jp.export_folder_btn.isHidden(), "Export button leaked into another job kind"
        jp.job_kind_combo.setCurrentIndex(jp.job_kind_combo.findData("namd"))

        # incomplete project -> validation message, nothing written
        jp.set_sim_name("exp1")
        jp.exportNamdFolderRequested.emit()
        assert boxes and boxes[-1][0] == "warning", boxes
        n = len(boxes)

        src = Path(tempfile.mkdtemp())
        for name in ("m.psf", "m.pdb", "p.prm"):
            (src / name).write_text("x")
        proj = win.ctx._job_project
        proj.psf_path, proj.pdb_path, proj.parameter_files = src / "m.psf", src / "m.pdb", [src / "p.prm"]
        proj.stages = [StageSpec("minimize", "NONE", 100), StageSpec("NVT", "coordsonly", 100)]
        jp.set_box_dims(60, 60, 60)

        # dialog cancelled -> still nothing written
        chosen["dir"] = ""
        jp.exportNamdFolderRequested.emit()
        assert not (tmp / "exp1").exists()

        out_base = tmp / "exports"
        out_base.mkdir()
        chosen["dir"] = str(out_base)
        jp.exportNamdFolderRequested.emit()
        app.processEvents()
        dest = out_base / "exp1"
        assert len(boxes) == n, boxes[n:]
        for rel in ("input/m.psf", "input/m.pdb", "parameters/p.prm", "exp1.sh",
                    "00_Common_Setup/cluster.sh", "02_Simulation_Setup/00_generate_setup.sh"):
            assert (dest / rel).exists(), rel
        script = (dest / "00_Common_Setup/cluster.sh").read_text()
        assert "namd3" in script and "apptainer" not in script.lower(), script
        assert win.ctx._job_local_proc is None, "export must not launch anything"
        assert not win.ctx._job_project.bare_host, "export flag leaked into the session project"

        # Without a user-built image: NAMD isn't offered under Containers, and
        # Run explains why instead of trying to run an unpublished image.
        assert "namd" not in [o[0] for o in HCTL._container_options()], HCTL._container_options()
        assert win.jobs_panel.current_job_kind() == "namd"
        shown = []
        QMessageBox.information = staticmethod(lambda *a, **k: shown.append(a[2]))
        win.hpc_ctl._on_run_namd_job()
        assert shown and "Export folder" in shown[0] and "PROTHUB_NAMD_IMAGE" in shown[0], shown
        assert win.ctx._job_local_proc is None
        print("NAMD EXPORT UI OK")
    finally:
        HCTL.QFileDialog.getExistingDirectory = orig_dir
        for k, f in orig_box.items():
            setattr(QMessageBox, k, f)
        HC.TARGETS_PATH = orig_targets


phase_namd_export()
print("\nALL NAMD EXPORT UI TESTS PASSED")
app.quit()
