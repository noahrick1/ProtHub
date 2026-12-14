"""PdbIdDialog (Load from PDB ID…): recent IDs are listed inside the prompt itself.
Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_pdb_id_dialog.py
"""
import os, sys, tempfile, warnings
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtCore import QCoreApplication, QSettings, Qt
from PySide6.QtWidgets import QApplication, QDialog, QDialogButtonBox

app = QApplication(sys.argv)
QCoreApplication.setOrganizationName("prothub"); QCoreApplication.setApplicationName("ProtHub")
_D = tempfile.mkdtemp()
for _f in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_f, QSettings.Scope.UserScope, _D)
from prothub.ui import recent_items as RM
from prothub.ui.pdb_id_dialog import PdbIdDialog


def ok_enabled(d):
    return d.buttons.button(QDialogButtonBox.Ok).isEnabled()


def main():
    # --- with history: the IDs are listed and the list is shown
    RM.clear_recent("pdb_ids")
    for i in ("1UBQ", "3PTB", "7NKZ"):
        RM.add_recent("pdb_ids", i)
    d = PdbIdDialog()
    assert [d.recent_list.item(i).text() for i in range(d.recent_list.count())] == ["7NKZ", "3PTB", "1UBQ"]
    assert not d.recent_list.isHidden() and d.empty_label.isHidden() and not d.clear_btn.isHidden()
    assert not ok_enabled(d), "OK must be disabled until an ID is entered"
    print("LISTS THE RECENT IDS, OK DISABLED WHEN EMPTY OK")

    # --- a single click fills the field, which enables OK
    d.recent_list.setCurrentRow(1)
    assert d.pdb_id() == "3PTB" and ok_enabled(d)
    print("CLICKING A RECENT ID FILLS THE FIELD OK")

    # --- double-click / Enter on a row accepts with that ID
    d.recent_list.itemDoubleClicked.emit(d.recent_list.item(2))
    assert d.result() == QDialog.Accepted
    d2 = PdbIdDialog(); d2.recent_list.setCurrentRow(0); d2.recent_list.itemActivated.emit(d2.recent_list.item(0))
    assert d2.result() == QDialog.Accepted and d2.pdb_id() == "7NKZ"
    print("DOUBLE-CLICK / ENTER LOADS THE ROW OK")

    # --- typing works as before, Enter in the field accepts
    d3 = PdbIdDialog(); d3.edit.setText("  4mdd ")
    assert d3.pdb_id() == "4mdd" and ok_enabled(d3)
    d3.edit.returnPressed.emit()
    assert d3.result() == QDialog.Accepted
    print("TYPED ID + ENTER OK")

    # --- Clear recent empties the list AND the stored history
    d4 = PdbIdDialog(); d4.clear_btn.click()
    assert d4.recent_list.count() == 0 and not d4.empty_label.isHidden() and d4.recent_list.isHidden()
    assert RM.recent("pdb_ids") == [], RM.recent("pdb_ids")
    print("CLEAR RECENT OK")

    # --- no history at all: a clear message, no empty list box
    d5 = PdbIdDialog()
    assert not d5.empty_label.isHidden() and d5.recent_list.isHidden() and d5.recent_label.isHidden()
    print("EMPTY STATE OK")
    print("\nALL PDB ID DIALOG TESTS PASSED")


main()
app.quit()
