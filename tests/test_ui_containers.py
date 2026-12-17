"""Jobs tab, end to end: connecting to a resource checks its container folder, kinds whose image is missing are
locked with a Download button, a download unlocks them, and the user's choice survives switching resources.

The real pieces run (the Connect handler, the targetChanged hook, image_pull.scan_remote, the controller and the
job-kind list); only the network is faked: a fake SSH client whose SFTP is a real temp directory standing in for
the resource's filesystem, and the Slurm submit. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_containers.py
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
from PySide6.QtWidgets import QApplication
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
_S = tempfile.mkdtemp()
for _f in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_f, QSettings.Scope.UserScope, _S)
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()
from prothub.ui.main_window import MainWindow
from prothub.core import hpc as HPC
from prothub.core import hpc_cluster as HC
from prothub.core import image_pull as IP
from prothub.core import container_jobkind as CJ
from prothub.core import gromacs_jobkind as GJ
from prothub.core import boltz2_jobkind as B2

app = QApplication(sys.argv)


class _Attr:
    def __init__(self, p: Path):
        st = p.stat()
        self.filename, self.st_mode, self.st_size = p.name, st.st_mode, st.st_size


class _SFTP:
    def __init__(self, root: Path): self.root = root
    def _p(self, path): return self.root / path.lstrip("/")
    def listdir_attr(self, path): return [_Attr(c) for c in self._p(path).iterdir()]   # raises if missing
    def normalize(self, path): return "/"
    def open(self, path, mode="r"): return open(self._p(path), "rb")      # read_remote_text decodes the bytes
    def close(self): pass


class _Stream:
    def __init__(self, text, code=0):
        self._d = text.encode(); self.channel = type("C", (), {"recv_exit_status": lambda s, c=code: c})()
    def read(self): return self._d


class _Client:
    """A resource: a real directory as its filesystem, and a canned Slurm state for `squeue`."""
    def __init__(self, root: Path): self.root, self.slurm_state, self.sacct_state = root, "RUNNING", ""
    def open_sftp(self): return _SFTP(self.root)
    def exec_command(self, cmd):
        out = f"{self.slurm_state}\n" if "squeue" in cmd else (f"{self.sacct_state}\n" if "sacct" in cmd else "")
        return None, _Stream(out), _Stream("")
    def close(self): pass


def phase_containers():
    orig_targets, orig_connect, orig_submit = HC.TARGETS_PATH, HPC.connect, IP.remote_submit
    HC.TARGETS_PATH = Path(tempfile.mkdtemp()) / "t.json"
    root = Path(tempfile.mkdtemp())
    client = _Client(root)
    g_sif = CJ.sif_name(GJ.GROMACS_IMAGE_REF)
    b_sif = CJ.sif_name(B2.BOLTZ2_IMAGE_REF)
    cdir = root / "data" / "work" / "containers"
    cdir.mkdir(parents=True)
    (cdir / g_sif).write_text("sif")                                   # this resource has GROMACS, not Boltz-2
    HPC.connect = lambda alias, *a, **k: HPC.ConnectResult(
        True, client=client, resolved=HPC.HostAlias(alias=alias, hostname="h", user="me", port=22))
    try:
        win = MainWindow(); jp = win.jobs_panel; kl = jp.job_kind_list; ctl = win.hpc_ctl
        HC.upsert_target(HC.ClusterTarget(name="cl", host_alias="cluster", work_dir="/data/work", pull_method="job"))
        HC.upsert_target(HC.ClusterTarget(name="other", host_alias="cluster", work_dir="/data/other", pull_method="job"))
        jp._refresh_target_combo()

        # --- not connected: nothing is known, so nothing is locked (work that needs no container still works)
        jp.select_cluster_target("cl"); app.processEvents()
        for k in ("gromacs", "boltz2"):
            i = kl.row_info(k)
            assert i["selectable"] and not i["grey"] and i["button_visible"] and not i["button_enabled"], (k, i)
        print("NOT CONNECTED: KINDS STAY SELECTABLE, DOWNLOAD DISABLED OK")

        # --- connecting checks the container folder: GROMACS is there, Boltz-2 is not
        jp._on_connect_resource(); app.processEvents()
        g, b = kl.row_info("gromacs"), kl.row_info("boltz2")
        assert g["selectable"] and not g["grey"], g
        assert g["button_visible"] and g["button_text"] == "Delete" and g["status"].endswith(" B"), g
        assert not b["selectable"] and b["grey"] and b["button_visible"] and b["button_enabled"], b
        assert "/data/work/containers" in kl.folder_label.text(), kl.folder_label.text()
        assert not jp.select_job_kind("boltz2")
        print("CONNECT SCANS THE CONTAINER FOLDER: PRESENT FREE, MISSING GREY + DOWNLOAD OK")

        # --- the user picks GROMACS; then a Download for Boltz-2 starts (Slurm job faked, files as a real
        #     submit would leave them) and the row shows it as downloading
        assert jp.select_job_kind("gromacs")

        def fake_submit(cl, target, image_ref):
            d = cl.root / "data" / "work" / "containers" / IP.pull_dirname(image_ref)
            d.mkdir(parents=True, exist_ok=True)
            (d / IP.PULL_JOB_ID_FILENAME).write_text("77")
            (d / "slurm-77.out").write_text("INFO: Fetching OCI image...\n")
            return IP.PullSubmitResult(True, job_id="77", remote_dir=str(d))
        IP.remote_submit = fake_submit
        kl._rows["boltz2"].button.click(); app.processEvents()
        b = kl.row_info("boltz2")
        assert not b["selectable"] and b["grey"] and b["status"] == "downloading…", b
        assert "Fetching OCI image" in b["tooltip"], b["tooltip"]
        assert ctl._container_poll.isActive(), "a running download must be polled"
        print("DOWNLOAD STARTS: ROW SHOWS PROGRESS FROM THE JOB'S LOG, POLLING ON OK")

        # --- the poll is silent while the download runs: no wait cursor, no busy dialog, input stays live,
        #     one check at a time, and the display is untouched until a result arrives
        import time
        from PySide6.QtWidgets import QApplication as _QA
        from prothub.ui import background as BG
        scans, dialogs = [], []
        real_scan, real_show = IP.scan_remote, BG._BusyDialog.show
        def slow_scan(*a, **k):
            scans.append(1); time.sleep(0.3)
            return real_scan(*a, **k)
        IP.scan_remote = slow_scan
        BG._BusyDialog.show = lambda self: dialogs.append(1)
        def pump(until, secs=8.0):
            t = time.time()
            while not until() and time.time() - t < secs:
                app.processEvents(); time.sleep(0.01)
            return until()
        try:
            (cdir / b_sif).write_text("sif")                           # the image is there now
            ctl._poll_container_states()                               # returns at once; scan runs behind
            assert _QA.overrideCursor() is None, "a poll must not show the wait cursor"
            assert ctl._poll_in_flight, "the check should be running in the background"
            assert kl.row_info("boltz2")["status"] == "downloading…", "display unchanged until the result"
            ctl._poll_container_states(); ctl._poll_container_states()   # ticks while one is in flight
            assert pump(lambda: not ctl._poll_in_flight), "poll never finished"
            assert len(scans) == 1, f"overlapping checks were started: {len(scans)}"
            assert not dialogs, "a poll must not open a busy dialog"
            assert kl.row_info("boltz2")["selectable"], "the finished download should have unlocked the kind"
            print("POLL IS SILENT: NO CURSOR, NO DIALOG, ONE CHECK AT A TIME, RESULT APPLIED OK")

            # a result that arrives after the user switched resource is dropped, not shown on the wrong one
            (cdir / b_sif).unlink()
            kl.set_container_states({"gromacs": ("ready", ""), "boltz2": ("pulling", "x")}, can_download=True)
            ctl._container_states = {"boltz2": IP.ContainerState(IP.PULLING, "x")}
            ctl._poll_container_states()
            jp.select_cluster_target("other"); app.processEvents()
            shown = kl.row_info("boltz2")["status"]
            assert pump(lambda: not ctl._poll_in_flight), "poll never finished"
            assert kl.row_info("boltz2")["status"] == shown, "a stale poll result changed another resource's display"
            jp.select_cluster_target("cl"); app.processEvents()
            jp._on_connect_resource(); app.processEvents()             # leaving a resource disconnects it
            print("A POLL RESULT FOR A RESOURCE YOU LEFT IS DROPPED OK")
            (cdir / b_sif).write_text("sif")
        finally:
            IP.scan_remote, BG._BusyDialog.show = real_scan, real_show

        # --- the download finishes (the image file appears): the next poll unlocks the kind and stops polling
        (cdir / b_sif).write_text("sif")
        ctl._refresh_container_states(); app.processEvents()
        b = kl.row_info("boltz2")
        assert b["selectable"] and not b["grey"] and b["button_text"] == "Delete" and b["status"] == "3 B", b
        assert not ctl._container_poll.isActive()
        assert jp.select_job_kind("boltz2")
        (cdir / b_sif).unlink()                                         # back to "missing" for the next steps
        shutil_pull = cdir / IP.pull_dirname(B2.BOLTZ2_IMAGE_REF)
        for f in shutil_pull.iterdir(): f.unlink()
        shutil_pull.rmdir()
        ctl._refresh_container_states(); app.processEvents()
        assert jp.select_job_kind("gromacs")
        print("DOWNLOAD FINISHES: KIND IS FREED, POLLING STOPS OK")

        # --- a failed download is shown as failed (retry offered), not as downloading forever
        IP.remote_submit = fake_submit
        kl._rows["boltz2"].button.click(); app.processEvents()
        client.slurm_state = "FAILED"
        ctl._refresh_container_states(); app.processEvents()
        b = kl.row_info("boltz2")
        assert not b["selectable"] and b["status"] == "failed" and b["button_text"] == "Retry", b
        assert not ctl._container_poll.isActive()
        print("FAILED DOWNLOAD: SHOWN AS FAILED WITH RETRY, POLLING STOPS OK")

        # --- a download that was cancelled but whose process will not die: squeue still lists it as COMPLETING
        #     while sacct has recorded it as cancelled. It must read as failed (Retry), not downloading forever.
        client.slurm_state, client.sacct_state = "RUNNING", ""
        ctl._refresh_container_states(); app.processEvents()
        assert kl.row_info("boltz2")["status"] == "downloading…"
        client.slurm_state, client.sacct_state = "COMPLETING", "CANCELLED by 57903"
        ctl._refresh_container_states(); app.processEvents()
        b = kl.row_info("boltz2")
        assert b["status"] == "failed" and b["button_text"] == "Retry" and b["button_enabled"], b
        assert not ctl._container_poll.isActive()
        # ...whereas a job that is merely finishing normally is still shown as running
        client.slurm_state, client.sacct_state = "COMPLETING", "COMPLETED"
        ctl._refresh_container_states(); app.processEvents()
        assert kl.row_info("boltz2")["status"] == "downloading…", kl.row_info("boltz2")
        client.slurm_state, client.sacct_state = "FAILED", ""
        ctl._refresh_container_states(); app.processEvents()
        print("CANCELLED BUT STUCK (COMPLETING): SHOWN AS FAILED WITH RETRY OK")

        # --- Delete on a downloaded image: refused while a run of that kind is active, nothing happens if the
        #     confirmation is declined, and once confirmed exactly that image is removed and the folder re-read.
        #     (Dialogs are mocked first: an offscreen modal dialog would hang the process.)
        from PySide6.QtWidgets import QMessageBox
        deleted, warned = [], []
        orig_delete, orig_question, orig_warning = IP.delete_image, QMessageBox.question, QMessageBox.warning
        IP.delete_image = lambda cl, tg, ref: (deleted.append((tg.name, ref)), IP.DeleteImageResult(True))[-1]
        QMessageBox.warning = staticmethod(lambda *a, **k: warned.append(a[2]))
        try:
            assert kl.row_info("gromacs")["button_text"] == "Delete"
            QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
            ctl._run_rows = [("gromacs/run1", "RUNNING"), ("namd/other", "RUNNING")]
            kl._rows["gromacs"].button.click(); app.processEvents()
            assert deleted == [] and len(warned) == 1 and "gromacs/run1" in warned[0] and "namd/other" not in warned[0], (
                deleted, warned)

            ctl._run_rows = [("gromacs/run1", "COMPLETED"), ("namd/other", "RUNNING")]
            QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)
            kl._rows["gromacs"].button.click(); app.processEvents()
            assert deleted == [], "declining the confirmation deletes nothing"

            QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
            kl._rows["gromacs"].button.click(); app.processEvents()
            assert deleted == [("cl", GJ.GROMACS_IMAGE_REF)], deleted
        finally:
            IP.delete_image, QMessageBox.question, QMessageBox.warning = orig_delete, orig_question, orig_warning
        print("DELETE A DOWNLOADED CONTAINER: GUARDED BY ACTIVE RUNS, CONFIRMED, EXACT IMAGE OK")

        # --- another resource with no container folder at all: everything missing, and no error
        logged = []
        jp.append_log = logged.append
        jp.select_cluster_target("other"); app.processEvents()
        jp._on_connect_resource(); app.processEvents()
        for k in ("gromacs", "boltz2"):
            i = kl.row_info(k)
            assert not i["selectable"] and i["grey"] and i["button_visible"], (k, i)
        assert not any("container folder" in m for m in logged), logged
        assert jp.current_job_kind() != "gromacs", "the selected kind must move off a locked one"
        print("RESOURCE WITHOUT A CONTAINER FOLDER: ALL MISSING, NO ERROR, SELECTION MOVES OFF OK")

        # --- back on the first resource: the user's own choice (GROMACS) returns
        jp.select_cluster_target("cl"); app.processEvents()
        jp._on_connect_resource(); app.processEvents()
        assert jp.current_job_kind() == "gromacs", jp.current_job_kind()
        print("SWITCHING BACK RESTORES THE USER'S CHOICE OK")

        # --- disconnecting forgets what was known
        jp._on_disconnect_resource(); app.processEvents()
        assert kl.row_info("boltz2")["selectable"] and not kl.row_info("boltz2")["button_enabled"]
        print("DISCONNECT: BACK TO UNKNOWN OK")
    finally:
        HC.TARGETS_PATH, HPC.connect, IP.remote_submit = orig_targets, orig_connect, orig_submit


phase_containers()
print("\nALL CONTAINER UI TESTS PASSED")
app.quit()
