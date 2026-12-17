"""JobKindList (Jobs tab): kinds whose container is not on the resource are grey and unselectable with a
Download button. Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_job_kind_list.py
"""
import os, sys, warnings
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtWidgets import QApplication
from prothub.ui.job_kind_list import JobKindList

app = QApplication(sys.argv)

KINDS = [  # key, label, tooltip, needs_container, available
    ("namd", "NAMD input folder", "export a NAMD folder", False, True),
    ("gromacs", "GROMACS", "run GROMACS", True, True),
    ("boltz2", "Boltz-2 prediction", "predict a structure", True, True),
    ("container", "Container job", "any image", False, True),
]


def make():
    w = JobKindList()
    w.set_kinds(KINDS, current="namd")
    return w


def main():
    w = make()
    seen = []
    w.kindChanged.connect(seen.append)
    downloads = []
    w.downloadRequested.connect(downloads.append)

    # --- before anything is known (no resource / not connected): all selectable, download disabled
    w.set_container_states(None, can_download=False, unknown_reason="Connect to a resource first.")
    for k in ("gromacs", "boltz2"):
        i = w.row_info(k)
        assert i["selectable"] and not i["grey"] and i["button_visible"] and not i["button_enabled"], (k, i)
    assert w._rows["gromacs"].button.toolTip() == "Connect to a resource first.", w._rows["gromacs"].button.toolTip()
    assert not w.row_info("namd")["button_visible"] and not w.row_info("container")["button_visible"]
    print("UNKNOWN RESOURCE: selectable, download disabled OK")

    # --- connected: gromacs present, boltz2 absent
    w.set_container_states({"gromacs": ("ready", "1.5 GB"), "boltz2": ("missing", "")}, can_download=True,
                           folder="/data/work/containers")
    g, b = w.row_info("gromacs"), w.row_info("boltz2")
    assert g["selectable"] and not g["grey"], g
    # a downloaded image shows its size and a Delete button
    assert g["status"] == "1.5 GB" and g["button_visible"] and g["button_text"] == "Delete" and g["button_enabled"], g
    assert w.folder_label.text() == "Container folder: /data/work/containers" and not w.folder_label.isHidden()
    deleted, downloaded_before = [], len(downloads)
    w.deleteRequested.connect(deleted.append)
    w._rows["gromacs"].button.click()
    assert deleted == ["gromacs"] and len(downloads) == downloaded_before, (deleted, downloads)
    assert not b["selectable"] and b["grey"] and b["button_visible"] and b["button_enabled"], b
    assert b["button_text"] == "Download"
    assert w.select("boltz2") is False and w.current_key() == "namd"
    assert w.select("gromacs") is True and w.current_key() == "gromacs"
    print("MISSING IS GREY + UNSELECTABLE WITH A DOWNLOAD BUTTON; READY IS FREE OK")

    # --- the Download button asks for that kind
    w.row_info("boltz2")
    w._rows["boltz2"].button.click()
    assert downloads == ["boltz2"], downloads
    print("DOWNLOAD BUTTON EMITS THE KIND OK")

    # --- downloading: grey, button replaced by progress text, detail in the tooltip
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("pulling", "Fetching OCI image")}, True)
    b = w.row_info("boltz2")
    assert not b["selectable"] and b["grey"] and not b["button_visible"] and b["status"] == "downloading…", b
    assert "Fetching OCI image" in b["tooltip"]
    print("DOWNLOADING SHOWS PROGRESS, STAYS LOCKED OK")

    # --- failed: locked, offers Retry, says why
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("failed", "timeout: slow")}, True)
    b = w.row_info("boltz2")
    assert not b["selectable"] and b["button_visible"] and b["button_text"] == "Retry" and b["status"] == "failed"
    assert "timeout: slow" in b["tooltip"]
    print("FAILED OFFERS RETRY WITH THE REASON OK")

    # --- download finished -> the kind is free
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("ready", "")}, True)
    assert w.row_info("boltz2")["selectable"] and not w.row_info("boltz2")["grey"]
    assert w.select("boltz2") and w.current_key() == "boltz2"
    print("DOWNLOADED KIND IS FREED OK")

    # --- the selected kind becomes unavailable (another resource): fall back to the first selectable kind
    seen.clear()
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("missing", "")}, True)
    assert w.current_key() == "namd", w.current_key()
    assert seen and seen[-1] == "namd", seen
    print("SELECTION FALLS BACK WHEN ITS CONTAINER IS NOT ON THE NEW RESOURCE OK")

    # --- the user's own choice comes back when a resource that has its container is selected again ...
    seen.clear()
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("ready", "")}, True)
    assert w.current_key() == "boltz2", w.current_key()
    assert seen and seen[-1] == "boltz2", seen
    # ... but a new explicit choice is never overridden by an older one
    assert w.select("container") and w.current_key() == "container"
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("missing", "")}, True)
    w.set_container_states({"gromacs": ("ready", ""), "boltz2": ("ready", "")}, True)
    assert w.current_key() == "container", w.current_key()
    print("USER'S CHOICE RETURNS WHEN SELECTABLE AGAIN, NEVER OVERRIDES A NEWER CHOICE OK")

    # --- a kind that is unavailable for another reason stays disabled whatever the resource has
    w2 = JobKindList()
    w2.set_kinds([("a", "A", "x", False, True), ("b", "B — unavailable", "unavailable: no tool", True, False)])
    w2.set_container_states({"b": ("ready", "")}, True)
    assert not w2.row_info("b")["selectable"] and w2.row_info("b")["grey"]
    print("UNAVAILABLE KIND STAYS DISABLED OK")

    # --- refresh
    got = []
    w.refreshRequested.connect(lambda: got.append(1))
    w.refresh_btn.click()
    assert got == [1]
    print("REFRESH BUTTON OK")
    print("\nALL JOB KIND LIST TESTS PASSED")


main()
app.quit()
