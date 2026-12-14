"""RecentFilesDialog (toolbar "Recent…"): recently opened files in a normal dialog.
Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_recent_files_dialog.py
"""
import os, sys, tempfile, warnings
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtCore import QCoreApplication, QSettings
from PySide6.QtWidgets import QApplication, QDialog, QDialogButtonBox

app = QApplication(sys.argv)
QCoreApplication.setOrganizationName("prothub"); QCoreApplication.setApplicationName("ProtHub")
_D = tempfile.mkdtemp()
for _f in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_f, QSettings.Scope.UserScope, _D)
from prothub.ui import recent_items as RM
from prothub.ui.recent_files_dialog import RecentFilesDialog


def open_enabled(d):
    return d.buttons.button(QDialogButtonBox.Open).isEnabled()


def main():
    RM.clear_recent("files")
    for p in ("/data/a/one.pdb", "/data/b/two.pdb", "/data/c/three.pdb"):
        RM.add_recent("files", p)

    d = RecentFilesDialog()
    texts = [d.list.item(i).text() for i in range(d.list.count())]
    assert [t.split()[0] for t in texts] == ["three.pdb", "two.pdb", "one.pdb"], texts
    assert "/data/c" in texts[0], "the folder must be shown next to the name"
    assert d.list.item(0).toolTip() == "/data/c/three.pdb"
    assert not d.list.isHidden() and d.empty_label.isHidden()
    assert d.selected_path() == "/data/c/three.pdb" and open_enabled(d), "newest entry preselected"
    print("LISTS RECENT FILES, NEWEST FIRST, NEWEST PRESELECTED OK")

    d.list.setCurrentRow(2)
    assert d.selected_path() == "/data/a/one.pdb"
    d.list.itemDoubleClicked.emit(d.list.item(2))
    assert d.result() == QDialog.Accepted
    print("DOUBLE-CLICK OPENS THE ROW OK")

    d2 = RecentFilesDialog(); d2.list.setCurrentRow(1); d2.buttons.button(QDialogButtonBox.Open).click()
    assert d2.result() == QDialog.Accepted and d2.selected_path() == "/data/b/two.pdb"
    print("OPEN BUTTON OK")

    d3 = RecentFilesDialog(); d3.clear_btn.click()
    assert d3.list.count() == 0 and not d3.empty_label.isHidden() and d3.list.isHidden()
    assert not open_enabled(d3) and RM.recent("files") == []
    d3.buttons.button(QDialogButtonBox.Open).click()
    assert d3.result() != QDialog.Accepted, "Open with nothing selected must not accept"
    print("CLEAR RECENT + EMPTY STATE OK")
    print("\nALL RECENT FILES DIALOG TESTS PASSED")


main()
app.quit()
