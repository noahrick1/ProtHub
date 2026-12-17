"""The Jobs tab stays responsive while remote calls are slow: refreshing a container's
status and reading the simulation list (several SSH round trips per entry) must not
block the UI thread. Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_responsiveness.py
"""
import os, sys, tempfile, time, types, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault(
    "QTWEBENGINE_CHROMIUM_FLAGS",
    "--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu",
)
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtCore import QCoreApplication, QSettings, Qt, QTimer
from PySide6.QtWidgets import QApplication
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
_S = tempfile.mkdtemp()
for _fmt in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_fmt, QSettings.Scope.UserScope, _S)
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()
from prothub.ui.main_window import MainWindow
from prothub.ui.controllers import hpc_controller as HCTL
from prothub.core import hpc_cluster as HC

app = QApplication(sys.argv)


class Beat:
    """Records UI-thread heartbeat gaps while a slow call is in flight."""
    def __init__(self):
        self.t = []
        self.timer = QTimer(); self.timer.setInterval(20)
        self.timer.timeout.connect(lambda: self.t.append(time.monotonic()))

    def __enter__(self):
        self.timer.start(); self.t0 = time.monotonic(); return self

    def __exit__(self, *a):
        self.timer.stop(); self.elapsed = time.monotonic() - self.t0

    def max_gap(self):
        ts = [self.t0] + self.t + [self.t0 + self.elapsed]
        return max(b - a for a, b in zip(ts, ts[1:]))


def phase_responsive_jobs_tab():
    orig_targets = HC.TARGETS_PATH
    HC.TARGETS_PATH = Path(tempfile.mkdtemp()) / "t.json"
    try:
        win = MainWindow(); jp = win.jobs_panel; ctl = win.hpc_ctl
        target = HC.ClusterTarget(name="r", host_alias="remote", work_dir="/w", is_local=False)
        jp.current_cluster_target = lambda: target
        jp.resource_client = lambda: object()

        # -- checking the resource's container folder (runs on connect): a slow SSH listing
        applied = {}
        jp.set_container_states = lambda states, can_download=False, unknown_reason="", folder="": applied.update(
            states=states, can=can_download)

        def slow_scan(client, tgt, refs):
            time.sleep(1.5)
            return HCTL.IP.ScanResult(states={k: HCTL.IP.ContainerState(HCTL.IP.READY) for k in refs})
        orig = HCTL.IP.scan_remote
        HCTL.IP.scan_remote = slow_scan
        try:
            with Beat() as b:
                ctl._refresh_container_states()
        finally:
            HCTL.IP.scan_remote = orig
        assert applied.get("states", {}).get("boltz2") == ("ready", "0 B") and applied["can"], applied
        assert b.elapsed >= 1.4 and b.max_gap() < 0.3, (b.elapsed, b.max_gap())
        print(f"CONTAINER FOLDER CHECK STAYS RESPONSIVE OK (longest UI gap {b.max_gap() * 1000:.0f} ms over {b.elapsed:.1f}s)")

        # -- simulation list: a listing plus slow per-entry status lookups
        runs = {}
        jp.set_sim_runs = lambda rows: runs.__setitem__("rows", rows)
        jp.selected_sim_name = lambda: ""
        def listing(client, path):
            names = {"/w": ["namd"], "/w/namd": ["run1", "run2", "run3"]}.get(path, [])
            return types.SimpleNamespace(ok=True, error="",
                                         entries=[types.SimpleNamespace(name=n, is_dir=True) for n in names])
        orig_list = HCTL.HPC.list_remote_dir
        HCTL.HPC.list_remote_dir = listing

        def slow_text(client, tgt, name):
            time.sleep(0.5)
            return f"{name}-status"
        ctl._remote_job_status_text = slow_text
        try:
            with Beat() as b:
                ctl._on_refresh_sim_list()
        finally:
            HCTL.HPC.list_remote_dir = orig_list
        assert runs["rows"] == [(f"namd/run{i}", f"namd/run{i}-status") for i in (1, 2, 3)], runs
        assert b.elapsed >= 1.4 and b.max_gap() < 0.3, (b.elapsed, b.max_gap())
        print(f"SIMULATION LIST REFRESH STAYS RESPONSIVE OK (longest UI gap {b.max_gap() * 1000:.0f} ms over {b.elapsed:.1f}s)")
    finally:
        HC.TARGETS_PATH = orig_targets


phase_responsive_jobs_tab()
print("\nALL RESPONSIVENESS TESTS PASSED")
app.quit()
