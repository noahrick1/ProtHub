"""The local-run timer must not overwrite the stage display of whatever else is selected.
Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_stage_tick.py
"""
import os, sys, tempfile, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QTWEBENGINE_CHROMIUM_FLAGS", "--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu")
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtCore import QCoreApplication, QSettings, Qt
from PySide6.QtWidgets import QApplication
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
_S = tempfile.mkdtemp()
for _f in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_f, QSettings.Scope.UserScope, _S)
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()
from prothub.ui.main_window import MainWindow
from prothub.core import hpc_cluster as HC

app = QApplication(sys.argv)


def phase_tick_only_refreshes_its_own_run():
    orig = HC.TARGETS_PATH
    HC.TARGETS_PATH = Path(tempfile.mkdtemp()) / "t.json"
    try:
        win = MainWindow(); jp = win.jobs_panel; ctl = win.hpc_ctl
        win.ctx._job_local_dest = Path(tempfile.mkdtemp()) / "my_local_run"
        win.ctx._job_local_log_path = None
        win.ctx._job_local_proc = None
        calls = []
        ctl._refresh_stage_log = lambda name: calls.append(name)

        local = HC.ClusterTarget(name="here", host_alias="", is_local=True, work_dir="/w")
        remote = HC.ClusterTarget(name="cluster", host_alias="c", is_local=False, work_dir="/w")

        def tick(target, selected):
            calls.clear()
            jp.current_cluster_target = lambda: target
            jp.selected_sim_name = lambda: selected
            ctl._on_sim_local_tick()
            return list(calls)

        assert tick(remote, "some_remote_sim") == [], "a remote selection must not be overwritten"
        assert tick(remote, "") == [], "a remote target has no local run to show"
        assert tick(local, "another_local_run") == [], "another run's stage must not be overwritten"
        assert tick(local, "my_local_run") == ["my_local_run"], "the tracked run's own display is refreshed"
        assert tick(local, "") == ["my_local_run"], "with nothing selected, show the running job's progress"
        assert tick(None, "") == []
        print("LOCAL-RUN TIMER ONLY REFRESHES ITS OWN STAGE DISPLAY OK")
    finally:
        HC.TARGETS_PATH = orig


phase_tick_only_refreshes_its_own_run()
print("\nALL STAGE TICK TESTS PASSED")
app.quit()
