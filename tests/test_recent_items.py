"""Headless tests for the "recently opened" / "recently fetched" lists
(prothub.ui.recent_items), used by the Open… and Load from PDB ID… toolbar
buttons' dropdown history.
Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_recent_items.py
"""
import os
import tempfile
import warnings
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from prothub import viewer_boot as _vb
_vb.configure_qt_paths()

from PySide6.QtCore import QCoreApplication, QSettings

app = QCoreApplication([])
QCoreApplication.setOrganizationName("prothub")
QCoreApplication.setApplicationName("ProtHub")
_SETTINGS_DIR = tempfile.mkdtemp()
for _fmt in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_fmt, QSettings.Scope.UserScope, _SETTINGS_DIR)

from prothub.ui import recent_items as RM


def main():
    assert RM.recent("files") == [], "should start empty"

    RM.add_recent("files", "/a/one.pdb")
    RM.add_recent("files", "/b/two.pdb")
    RM.add_recent("files", "/c/three.pdb")
    assert RM.recent("files") == ["/c/three.pdb", "/b/two.pdb", "/a/one.pdb"], RM.recent("files")
    print("add_recent is newest-first: OK")

    RM.add_recent("files", "/a/one.pdb")   # re-opening an existing entry...
    assert RM.recent("files") == ["/a/one.pdb", "/c/three.pdb", "/b/two.pdb"], RM.recent("files")
    print("re-adding an existing entry moves it to the front, no duplicate: OK")

    for i in range(20):
        RM.add_recent("files", f"/many/{i}.pdb", limit=10)
    assert len(RM.recent("files")) == 10, RM.recent("files")
    assert RM.recent("files")[0] == "/many/19.pdb"
    print("list is capped at `limit`: OK")

    RM.remove_recent("files", "/many/19.pdb")
    assert "/many/19.pdb" not in RM.recent("files")
    print("remove_recent drops an entry: OK")

    # separate keys don't leak into each other
    assert RM.recent("pdb_ids") == []
    RM.add_recent("pdb_ids", "1MBO")
    RM.add_recent("pdb_ids", "3PTB")
    assert RM.recent("pdb_ids") == ["3PTB", "1MBO"]
    assert "1MBO" not in RM.recent("files") and "3PTB" not in RM.recent("files")
    print("separate keys are independent: OK")

    RM.clear_recent("pdb_ids")
    assert RM.recent("pdb_ids") == []
    assert RM.recent("files"), "clearing one key must not touch the other"
    print("clear_recent empties only its own key: OK")

    # --- every shape QSettings can hand back (histories from earlier versions) ---
    st = QSettings()
    st.setValue("recent/legacy", "1UBQ")                      # one-item list read back as a bare string
    assert RM.recent("legacy") == ["1UBQ"], RM.recent("legacy")
    st.setValue("recent/legacy", ["7NKZ", "7NJZ", "3QAK", "3", "Q", "A", "K"])   # real corrupted history
    assert RM.recent("legacy") == ["7NKZ", "7NJZ", "3QAK"], RM.recent("legacy")
    st.setValue("recent/legacy", None)                        # "@Invalid()" after the old clear
    assert RM.recent("legacy") == [], RM.recent("legacy")
    assert RM.add_recent("legacy", "4MDD") == ["4MDD"]        # ...and adding must work again
    st.setValue("recent/legacy", "")
    assert RM.recent("legacy") == []
    print("legacy/odd stored shapes are read safely and repaired: OK")

    # --- a list must survive a *different process* reading it, incl. one item / empty ---
    import json, subprocess, sys
    child = (
        "import sys, json\n"
        "from prothub import viewer_boot as v; v.configure_qt_paths()\n"
        "from PySide6.QtCore import QCoreApplication, QSettings\n"
        "app = QCoreApplication([])\n"
        "QCoreApplication.setOrganizationName('prothub'); QCoreApplication.setApplicationName('ProtHub')\n"
        "for f in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):\n"
        "    QSettings.setPath(f, QSettings.Scope.UserScope, sys.argv[1])\n"
        "from prothub.ui import recent_items as RM\n"
        "if sys.argv[2] == 'add': RM.add_recent('xproc', sys.argv[3])\n"
        "QSettings().sync()\n"
        "print(json.dumps(RM.recent('xproc')))\n")

    def in_new_process(*args):
        out = subprocess.run([sys.executable, "-c", child, _SETTINGS_DIR, *args], capture_output=True,
                             text=True, env={**os.environ, "QT_QPA_PLATFORM": "offscreen"})
        assert out.returncode == 0, out.stderr
        return json.loads(out.stdout.strip().splitlines()[-1])

    RM.clear_recent("xproc"); QSettings().sync()
    assert in_new_process("show") == []
    RM.add_recent("xproc", "1UBQ"); QSettings().sync()
    assert in_new_process("show") == ["1UBQ"], "a one-item history must not be split into characters"
    assert in_new_process("add", "3PTB") == ["3PTB", "1UBQ"]
    RM.clear_recent("xproc"); QSettings().sync()
    assert in_new_process("show") == [], "an emptied history must read back as empty, not raise"
    assert in_new_process("add", "4MDD") == ["4MDD"], "adding after a clear must work in a fresh process"
    print("history survives a restart (one item, empty, add-after-clear): OK")

    print("\nRECENT ITEMS OK")


if __name__ == "__main__":
    main()
