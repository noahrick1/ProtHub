"""Session/Transform controller UI-wiring tests (offscreen).

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_session.py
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
# Same idea for the plain-file config (viewer_boot's render-mode marker) --
# keep it out of the developer's real ~/.config/prothub/.
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()
os.environ.pop("PROTHUB_VIEWER_MODE", None)
from prothub.ui.main_window import MainWindow

app = QApplication(sys.argv)


def phase_m1():
    win = MainWindow()
    win.load_example("3PTB"); win.load_example("1UBQ")
    app.processEvents()
    assert win.ctx.asm.names() == ["3PTB", "1UBQ"], win.ctx.asm.names()
    assert win.ctx._loaded == {"3PTB", "1UBQ"}
    assert win.ctx._current == "1UBQ", "newly loaded should auto-select"

    win.structure_panel.select("3PTB")
    c = win.ctx.asm.get("3PTB"); n0 = c.n_atoms
    win._on_preset("water"); app.processEvents()
    assert c.n_atoms < n0
    win._undo(); app.processEvents(); assert c.n_atoms == n0
    win._redo(); app.processEvents(); assert c.n_atoms < n0

    win.structure_panel.select("1UBQ")
    nb = len(win.ctx._reps["1UBQ"])
    win._on_rep_add("protein", "surface", "blue", 0.5); app.processEvents()
    assert len(win.ctx._reps["1UBQ"]) == nb + 1
    win._on_remove("1UBQ"); app.processEvents()
    assert win.ctx.asm.names() == ["3PTB"]
    win._undo(); app.processEvents()
    assert "1UBQ" in win.ctx.asm.names()
    print("M1 UI WIRING OK")


def phase_load_from_pdb_id_wiring():
    """'Load from PDB ID...' toolbar action -- wiring only. Never actually
    triggered: that would open a blocking QInputDialog (hangs offscreen,
    same reason modal QMessageBoxes need mocking before failure paths) and
    hit the live network, neither of which belongs in this suite (see
    tests/test_rcsb_fetch.py for the network-fetch module's own, offline,
    fixture-based coverage). Just confirms the action exists, reaches
    SessionController.load_from_pdb_id via MainWindow.__getattr__ forwarding,
    and sits alongside "Open..." rather than being silently dropped."""
    from PySide6.QtGui import QAction
    win = MainWindow()
    actions = {a.text(): a for a in win.findChildren(QAction)}
    assert "Open…" in actions, sorted(actions)
    assert "Load from PDB ID…" in actions, sorted(actions)
    act = actions["Load from PDB ID…"]
    assert act.isEnabled()
    assert callable(win.load_from_pdb_id)
    assert win.load_from_pdb_id.__self__ is win.session_ctl, \
        "must forward to SessionController, not a stray method elsewhere"
    print("LOAD FROM PDB ID WIRING OK")


def phase_recent_items_wiring():
    """Open…/Load from PDB ID… keep a "most recently used" dropdown
    (prothub.ui.recent_items): confirms open_file/open_recent_file/
    fetch_and_load_pdb_id actually record and replay history, and that both
    toolbar buttons became split buttons with a menu that lists it. Mocks
    the file dialog and RCSB fetch -- never a blocking dialog or the live
    network, same reasoning as phase_load_from_pdb_id_wiring above."""
    from PySide6.QtGui import QAction
    from PySide6.QtWidgets import QFileDialog as RealQFD, QMessageBox, QToolBar, QToolButton
    from prothub.ui import recent_items as RM
    from prothub.ui.main_window import EXAMPLES
    from prothub.core import rcsb_fetch as RCSB

    RM.clear_recent("files")
    RM.clear_recent("pdb_ids")
    win = MainWindow()
    pdb_3ptb, pdb_1ubq = EXAMPLES / "3PTB.pdb", EXAMPLES / "1UBQ.pdb"

    orig_open = RealQFD.getOpenFileName
    orig_warn, orig_crit = QMessageBox.warning, QMessageBox.critical
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    QMessageBox.critical = staticmethod(lambda *a, **k: None)
    try:
        RealQFD.getOpenFileName = staticmethod(lambda *a, **k: (str(pdb_3ptb), ""))
        win.open_file(); app.processEvents()
        assert "3PTB" in win.ctx.asm.names()
        assert RM.recent("files") == [str(pdb_3ptb.resolve())], RM.recent("files")

        RealQFD.getOpenFileName = staticmethod(lambda *a, **k: (str(pdb_1ubq), ""))
        win.open_file(); app.processEvents()
        assert RM.recent("files") == [str(pdb_1ubq.resolve()), str(pdb_3ptb.resolve())]
        print("open_file records to recent/files, newest first: OK")

        # picking a recent entry (as the dropdown would) reloads it and
        # re-fronts it, without duplicating the entry
        before = len(win.ctx.asm.names())
        win.open_recent_file(str(pdb_3ptb.resolve())); app.processEvents()
        assert len(win.ctx.asm.names()) == before + 1, "should load another copy"
        assert RM.recent("files") == [str(pdb_3ptb.resolve()), str(pdb_1ubq.resolve())]
        print("picking a recent file reloads it and re-fronts it, no duplicate: OK")

        # a since-deleted recent entry is dropped, not silently kept forever
        missing = str(Path(tempfile.mkdtemp()) / "gone.pdb")
        RM.add_recent("files", missing)
        win.open_recent_file(missing)
        assert missing not in RM.recent("files")
        print("a missing recent file is pruned on pick: OK")

        # Load from PDB ID… -- RCSB.fetch_entry mocked to a real local
        # example, same dialog/network-free reasoning as open_file above
        orig_fetch = RCSB.fetch_entry
        RCSB.fetch_entry = lambda pdb_id, **k: RCSB.FetchResult(
            ok=True, pdb_id=pdb_id, coord_path=pdb_1ubq)
        try:
            win.fetch_and_load_pdb_id("1UBQ"); app.processEvents()
            assert RM.recent("pdb_ids") == ["1UBQ"], RM.recent("pdb_ids")
        finally:
            RCSB.fetch_entry = orig_fetch
        print("fetch_and_load_pdb_id records to recent/pdb_ids: OK")

        # The history is shown in dialogs, not in popup menus: on some Wayland sessions the
        # toolbar-button popup opened and took clicks but was never drawn. So: no menu on
        # either toolbar button, and the two dialogs are wired to the controller.
        from prothub.ui.controllers import session_controller as SC
        tb = win.findChild(QToolBar, "toolbar:Main")
        for act_text in ("Open…", "Recent…", "Load from PDB ID…"):
            act = next(a for a in tb.actions() if a.text() == act_text)
            assert tb.widgetForAction(act).menu() is None, f"{act_text} must not use a popup menu"
        print("toolbar Open…/Recent…/Load from PDB ID… are plain buttons (no popup menus): OK")

        class _StubDialog:
            """Stands in for a modal dialog: records construction and 'accepts' a fixed choice."""
            result_path = ""
            def __init__(self, parent=None): pass
            def exec(self): return SC.QDialog.Accepted
            def selected_path(self): return _StubDialog.result_path
            def pdb_id(self): return _StubDialog.result_path

        orig_rf, orig_pd = SC.RecentFilesDialog, SC.PdbIdDialog
        SC.RecentFilesDialog = SC.PdbIdDialog = _StubDialog
        try:
            # "Recent…" -> picks a file -> it is opened (and stays in history)
            before = len(win.ctx.asm.names())
            _StubDialog.result_path = str(pdb_1ubq.resolve())
            win.session_ctl.open_recent_dialog(); app.processEvents()
            assert len(win.ctx.asm.names()) == before + 1
            assert RM.recent("files")[0] == str(pdb_1ubq.resolve())
            # "Load from PDB ID…" -> the ID typed/picked in the dialog is fetched and loaded
            RM.clear_recent("pdb_ids")
            RCSB.fetch_entry = lambda pdb_id, **k: RCSB.FetchResult(ok=True, pdb_id=pdb_id, coord_path=pdb_1ubq)
            try:
                _StubDialog.result_path = "1ubq"
                win.load_from_pdb_id(); app.processEvents()
                assert RM.recent("pdb_ids") == ["1UBQ"], RM.recent("pdb_ids")
            finally:
                RCSB.fetch_entry = orig_fetch
        finally:
            SC.RecentFilesDialog, SC.PdbIdDialog = orig_rf, orig_pd
        print("Recent… and Load from PDB ID… open their dialogs and act on the choice: OK")
    finally:
        RealQFD.getOpenFileName = orig_open
        QMessageBox.warning, QMessageBox.critical = orig_warn, orig_crit
        RM.clear_recent("files")
        RM.clear_recent("pdb_ids")
    print("RECENT ITEMS WIRING OK")


def phase_structure_focus_button():
    """Each structure row has a per-row 'focus view' button (corner-bracket
    icon), wired to ViewerWidget.focus. Also checks that clicking anywhere
    else in the row (not on the checkbox/button) still selects it, since the
    row switched from a native checkable QListWidgetItem to a setItemWidget
    composite and that behaviour needs to survive the refactor."""
    from PySide6.QtCore import QPoint
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QToolButton
    from prothub.viewer.viewer_widget import ViewerWidget

    seen = []
    orig_focus = ViewerWidget.focus
    ViewerWidget.focus = lambda self, name: seen.append(name)
    try:
        win = MainWindow()
        win.load_example("3PTB"); win.load_example("1UBQ"); app.processEvents()
        sp = win.structure_panel

        def row_for(name):
            for i in range(sp.list.count()):
                it = sp.list.item(i)
                if it.data(Qt.UserRole) == name:
                    return it, sp.list.itemWidget(it)
            raise AssertionError(f"no row for {name}")

        _, row = row_for("3PTB")
        btn = row.findChild(QToolButton)
        btn.click()
        assert seen == ["3PTB"], seen

        _, row2 = row_for("1UBQ")
        btn2 = row2.findChild(QToolButton)
        btn2.click()
        assert seen == ["3PTB", "1UBQ"], seen

        # clicking the row background (not the checkbox/button) selects it
        sp.select("1UBQ")
        it3, row3 = row_for("3PTB")
        QTest.mouseClick(row3, Qt.LeftButton, Qt.NoModifier, QPoint(1, 1))
        app.processEvents()
        assert sp.current_name() == "3PTB", sp.current_name()
    finally:
        ViewerWidget.focus = orig_focus
    print("STRUCTURE FOCUS BUTTON UI OK")


def phase_structure_context_menu():
    """The Structures list has no standalone buttons any more -- Duplicate /
    Attach PSF… / Attach trajectory… / Delete live on a right-click menu.
    Checks the two new capabilities (Duplicate, Delete-via-removeRequested)
    end to end through the panel's signals."""
    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()

    # Duplicate -> an independent copy, selected.
    win.structure_panel.duplicateRequested.emit("3PTB")
    app.processEvents()
    assert win.ctx.asm.names() == ["3PTB", "3PTB_2"], win.ctx.asm.names()
    assert win.structure_panel.current_name() == "3PTB_2"
    orig, dupe = win.ctx.asm.get("3PTB"), win.ctx.asm.get("3PTB_2")
    assert orig.universe is not dupe.universe
    dupe.universe.atoms.positions = dupe.universe.atoms.positions + 5.0
    assert not np.allclose(orig.universe.atoms.positions,
                           dupe.universe.atoms.positions), "duplicate must be independent"

    # Delete (removeRequested) + undo.
    win.structure_panel.removeRequested.emit("3PTB_2")
    app.processEvents()
    assert win.ctx.asm.names() == ["3PTB"], win.ctx.asm.names()
    win._undo(); app.processEvents()
    assert "3PTB_2" in win.ctx.asm.names(), "undo should bring the structure back"

    # the old standalone button is gone
    assert not hasattr(win.structure_panel, "remove_btn")
    print("STRUCTURE CONTEXT MENU (duplicate / delete) OK")


def phase_m2():
    win = MainWindow()
    win.load_example("3PTB"); win.load_example("1UBQ")
    app.processEvents()
    win._on_create_selection("protein", "all", "prot")
    win.structure_panel.select("3PTB")
    win._on_create_selection("resname BEN", "current", "ben")
    app.processEvents()
    assert win.ctx.store.get("ben").count(win.ctx.asm) == 9

    win._on_activate_selection(["prot"]); app.processEvents()
    assert win.ctx._active_sels == ["prot"]

    win._on_create_selection("water", "all", "wat")
    n3, n1 = win.ctx.asm.get("3PTB").n_atoms, win.ctx.asm.get("1UBQ").n_atoms
    win._on_delete_selection_atoms(["wat"]); app.processEvents()
    assert win.ctx.asm.get("3PTB").n_atoms < n3 and win.ctx.asm.get("1UBQ").n_atoms < n1
    assert "wat" not in win.ctx.store.names(), "deleting a selection's atoms should drop it from the list too"
    win._undo(); app.processEvents()
    assert win.ctx.asm.get("3PTB").n_atoms == n3 and win.ctx.asm.get("1UBQ").n_atoms == n1

    win.structure_panel.select("3PTB")
    win._on_create_selection("protein", "current", "p3")
    win._on_keep_only_selection("p3"); app.processEvents()
    assert win.ctx.asm.names() == ["3PTB"]
    win._undo(); app.processEvents()
    assert set(win.ctx.asm.names()) == {"3PTB", "1UBQ"}
    print("M2 UI WIRING OK")


def phase_selection_panel_grouping():
    """Selections panel: one top-level, non-selectable group per loaded
    structure (new ones expanded), pre-loaded with per-chain selections
    (core.selections.auto_chain_selections); a selection scoped to "all"
    structures nests under every group it touches; collapsing a group
    survives the next unrelated refresh; removing a structure drops its
    group entirely."""
    win = MainWindow()
    win.load_example("3PTB"); win.load_example("4MDD"); app.processEvents()
    tree = win.selection_panel.tree

    def group_names():
        return [tree.topLevelItem(i).text(0) for i in range(tree.topLevelItemCount())]

    def group_item(group_text):
        # re-fetched fresh every time: set_selections() rebuilds the tree
        # from scratch on every refresh, so a QTreeWidgetItem held across
        # one is a dangling C++ object, not just a stale Python reference.
        return next(tree.topLevelItem(i) for i in range(tree.topLevelItemCount())
                    if tree.topLevelItem(i).text(0) == group_text)

    def children(group_text):
        g = group_item(group_text)
        return [g.child(j).data(0, Qt.UserRole) for j in range(g.childCount())]

    assert group_names() == ["3PTB", "4MDD"], group_names()
    assert children("3PTB") == ["3PTB: chain A"], children("3PTB")
    assert children("4MDD") == [f"4MDD: chain {c}" for c in "ABCD"], children("4MDD")
    print("auto per-chain selections pre-loaded, grouped by structure: OK")

    win.selection_panel.select("4MDD: chain B"); app.processEvents()
    assert win.ctx._active_sels == ["4MDD: chain B"]
    tree.setCurrentItem(group_item("4MDD")); app.processEvents()
    assert win.selection_panel.current_name() is None, \
        "a group header must not be selectable as a selection"
    print("picking a leaf activates it; a group header is never 'current': OK")

    # scope "current" -> only that structure's group; scope "all" -> every group
    win.structure_panel.select("3PTB")
    win._on_create_selection("resname BEN", "current", "ben"); app.processEvents()
    assert "ben" in children("3PTB") and "ben" not in children("4MDD")
    win._on_create_selection("protein", "all", "allprot"); app.processEvents()
    assert "allprot" in children("3PTB") and "allprot" in children("4MDD")
    print("new selections land under the right structure group(s): OK")

    # a collapsed group stays collapsed across an unrelated refresh
    tree.collapseItem(group_item("4MDD")); app.processEvents()
    win._on_visibility("3PTB", False); app.processEvents()
    assert not group_item("4MDD").isExpanded(), "collapsed group should survive a rebuild"
    win._on_visibility("3PTB", True); app.processEvents()
    print("a collapsed group survives an unrelated panel refresh: OK")

    # removing a structure removes its group (and its selections) entirely
    win._on_remove("4MDD"); app.processEvents()
    assert group_names() == ["3PTB"], group_names()
    print("removing a structure drops its whole group: OK")


def phase_selection_panel_multiselect():
    """Selections panel tree: Ctrl+click toggles one row, Shift+click
    selects a range -- like a file explorer (QAbstractItemView.
    ExtendedSelection) -- and the right-click menu's Delete atoms/Set
    value/Remove act on the whole multi-selection at once (as the union of
    their atoms, in one undoable command), not just a single row. Driven by
    real QTest mouse clicks with modifiers, not direct model calls, since
    the point is the click interaction itself."""
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QDialog

    win = MainWindow()
    win.load_example("4MDD"); app.processEvents()   # chains A, B, C, D
    sp = win.selection_panel
    tree = sp.tree
    comp = win.ctx.asm.get("4MDD")

    def group():
        return tree.topLevelItem(0)

    def leaf(name):
        g = group()
        return next(g.child(j) for j in range(g.childCount()) if g.child(j).data(0, Qt.UserRole) == name)

    def click(item, modifier=Qt.KeyboardModifier.NoModifier):
        QTest.mouseClick(tree.viewport(), Qt.MouseButton.LeftButton, modifier,
                          tree.visualItemRect(item).center())
        app.processEvents()

    def context_action(item, text):
        """Right-click `item` and pick the menu action named `text`, via
        _build_context_menu() (the row-selection side effect + menu
        contents) rather than _context_menu()'s own exec() -- a real popup
        blocks forever offscreen, with no reliable way to fake it (unlike
        QDialog.exec, PySide6 does not actually route QMenu.exec(pos)
        through a plain-Python override of the class attribute)."""
        menu = sp._build_context_menu(tree.visualItemRect(item).center())
        next(a for a in menu.actions() if a.text() == text).trigger()
        app.processEvents()

    click(leaf("4MDD: chain A"))
    assert sp.selected_names() == ["4MDD: chain A"]
    click(leaf("4MDD: chain C"), Qt.KeyboardModifier.ControlModifier)
    assert set(sp.selected_names()) == {"4MDD: chain A", "4MDD: chain C"}
    click(leaf("4MDD: chain A"), Qt.KeyboardModifier.ControlModifier)   # toggle back off
    assert sp.selected_names() == ["4MDD: chain C"]
    print("Ctrl+click adds/removes one row at a time: OK")

    click(leaf("4MDD: chain A"))   # plain click: anchor for the range below
    click(leaf("4MDD: chain D"), Qt.KeyboardModifier.ShiftModifier)
    all_chains = {f"4MDD: chain {c}" for c in "ABCD"}
    assert set(sp.selected_names()) == all_chains, sp.selected_names()
    assert set(win.ctx._active_sels) == all_chains, "ctx._active_sels should mirror the multi-selection"
    print("Shift+click selects a contiguous range: OK")

    # multi-selection survives an unrelated refresh (not just the single
    # "current" row -- the whole set the earlier rebuild logic restores)
    win._on_visibility("4MDD", False); app.processEvents()
    win._on_visibility("4MDD", True); app.processEvents()
    assert set(sp.selected_names()) == all_chains, sp.selected_names()
    print("multi-selection survives an unrelated panel refresh: OK")

    # right-clicking a row that's NOT already selected (file-explorer
    # convention) replaces the selection with just that row, so the menu
    # acts on it alone -- not on the whole 4-chain selection from above
    click(leaf("4MDD: chain A"))   # plain click: only A is selected now, not B
    assert "4MDD: chain B" not in sp.selected_names()
    context_action(leaf("4MDD: chain B"), "Remove selection")
    assert "4MDD: chain B" not in win.ctx.store.names()
    for c in "ACD":
        assert f"4MDD: chain {c}" in win.ctx.store.names(), \
            "right-clicking an unselected row must not act on the old selection too"
    print("right-click on an unselected row acts on that row alone: OK")

    # "Remove selection" only drops a NamedSelection record, not an
    # undoable Command -- win._undo() would undo the *structure load*
    # instead (the only real Command on this fresh window's stack so far).
    # Recreate chain B directly (it lands at the end of the group now, not
    # back between A and C, so re-select all 4 by Ctrl+click rather than a
    # position-dependent Shift+click range) for the bulk ops below.
    win._on_create_selection("chainID B", "current", "4MDD: chain B")
    app.processEvents()
    click(leaf("4MDD: chain A"))
    for c in "BCD":
        click(leaf(f"4MDD: chain {c}"), Qt.KeyboardModifier.ControlModifier)
    assert set(sp.selected_names()) == all_chains, sp.selected_names()

    # bulk Delete atoms: one undoable macro over the union of all 4 chains --
    # that's every atom in the structure, so (same as build_keep_only's own
    # "nothing survives" case, commands.prune_command) the structure is
    # dropped entirely rather than left as a degenerate 0-atom component.
    n_before = comp.n_atoms
    context_action(leaf("4MDD: chain D"), "Delete atoms")   # chain D is part of the selection
    assert win.ctx.asm.names() == [], "deleting every chain should drop the structure entirely"
    assert win.ctx.store.names() == [], "all 4 now-gone selections should be dropped too"
    win._undo(); app.processEvents()
    comp = win.ctx.asm.get("4MDD")
    assert comp is not None and comp.n_atoms == n_before, "undo should restore the bulk delete exactly"
    print("bulk Delete atoms covers the union in one undoable step: OK")

    # bulk Set value… on 2 of the 4 (re-fetch: undo rebuilt the tree)
    click(leaf("4MDD: chain A"))
    click(leaf("4MDD: chain B"), Qt.KeyboardModifier.ControlModifier)

    def fake_exec(self):
        self.attr.setCurrentIndex(0)   # Beta (B-factor)
        self.float_value.setValue(-1.0)
        return QDialog.DialogCode.Accepted
    orig_dlg_exec = QDialog.exec
    QDialog.exec = fake_exec
    try:
        context_action(leaf("4MDD: chain B"), "Set value…")   # chain B is part of the selection
    finally:
        QDialog.exec = orig_dlg_exec
    idx_a = comp.select_indices("chainID A")
    idx_b = comp.select_indices("chainID B")
    idx_c = comp.select_indices("chainID C")
    assert (comp.universe.atoms.tempfactors[idx_a] == -1.0).all()
    assert (comp.universe.atoms.tempfactors[idx_b] == -1.0).all()
    assert (comp.universe.atoms.tempfactors[idx_c] != -1.0).all(), "chain C was not selected"
    print("bulk Set value… applies to the union of the selected rows only: OK")

    # bulk Remove selection
    click(leaf("4MDD: chain A"))
    click(leaf("4MDD: chain B"), Qt.KeyboardModifier.ControlModifier)
    context_action(leaf("4MDD: chain A"), "Remove selection")   # chain A is part of the selection
    assert "4MDD: chain A" not in win.ctx.store.names()
    assert "4MDD: chain B" not in win.ctx.store.names()
    assert "4MDD: chain C" in win.ctx.store.names(), "only the selected rows should be removed"
    print("bulk Remove selection drops only the selected rows: OK")


def phase_selection_panel_merge():
    """Selections panel context menu's "Merge selection": always present,
    but only enabled with >= 2 rows selected (greyed out, with a tooltip
    explaining why, otherwise). Creates a **new structure** combining
    exactly the selected selections' atoms (even across different
    structures) -- the same mechanism (core.merge.build_merge_from_selections)
    as the toolbar's "Merge all"/"Merge selected", just scoped to a
    selection instead of a whole structure -- leaving the originals
    (selections and source structures alike) exactly as they were, not even
    hidden."""
    from PySide6.QtTest import QTest

    win = MainWindow()
    win.load_example("3PTB"); win.load_example("4MDD"); app.processEvents()
    sp = win.selection_panel
    tree = sp.tree

    def leaf(name):
        for i in range(tree.topLevelItemCount()):
            g = tree.topLevelItem(i)
            for j in range(g.childCount()):
                if g.child(j).data(0, Qt.UserRole) == name:
                    return g.child(j)
        raise AssertionError(name)

    def click(item, modifier=Qt.KeyboardModifier.NoModifier):
        QTest.mouseClick(tree.viewport(), Qt.MouseButton.LeftButton, modifier,
                          tree.visualItemRect(item).center())
        app.processEvents()

    click(leaf("3PTB: chain A"))
    menu1 = sp._build_context_menu(tree.visualItemRect(leaf("3PTB: chain A")).center())
    merge_act1 = next(a for a in menu1.actions() if a.text() == "Merge selection")
    assert not merge_act1.isEnabled(), "Merge should be greyed out with only one row selected"
    assert merge_act1.toolTip(), "a disabled Merge should still explain why via its tooltip"
    print("Merge selection is present but disabled with only one row selected: OK")

    click(leaf("3PTB: chain A"))
    click(leaf("4MDD: chain B"), Qt.KeyboardModifier.ControlModifier)
    menu2 = sp._build_context_menu(tree.visualItemRect(leaf("4MDD: chain B")).center())
    merge_act2 = next(a for a in menu2.actions() if a.text() == "Merge selection")
    assert merge_act2.isEnabled(), "Merge should be enabled with 2+ rows selected"

    before_structs = set(win.ctx.asm.names())
    n3 = win.ctx.asm.get("3PTB").select_indices("chainID A").size
    n4b = win.ctx.asm.get("4MDD").select_indices("chainID B").size
    merge_act2.trigger()
    app.processEvents()

    new_structs = set(win.ctx.asm.names()) - before_structs
    assert len(new_structs) == 1, new_structs
    new_name = next(iter(new_structs))
    new_comp = win.ctx.asm.get(new_name)
    assert new_comp.n_atoms == n3 + n4b, (new_comp.n_atoms, n3, n4b)
    print("Merge selection creates one new structure with the union of the selected atoms: OK")

    assert win.ctx.asm.get("3PTB").n_atoms == 1701 and win.ctx.asm.get("4MDD").n_atoms == 4141, \
        "source structures must be untouched"
    assert win.ctx.asm.get("3PTB").visible and win.ctx.asm.get("4MDD").visible, \
        "unlike a whole-structure merge, source structures are not hidden"
    assert "3PTB: chain A" in win.ctx.store.names() and "4MDD: chain B" in win.ctx.store.names(), \
        "the merged selections themselves must survive too"
    assert win.structure_panel.current_name() == new_name, "the new structure should become selected"
    print("source structures/selections untouched and visible; new structure selected: OK")

    # regression case this feature's testing uncovered: SelectionPanel.select()
    # must force ClearAndSelect explicitly -- plain setCurrentItem(item)'s own
    # default command follows whatever keyboard modifiers happen to still be
    # live (a QTest synthetic-event quirk after a Ctrl+click, not a real
    # click), so creating a selection right after a Ctrl multi-select must
    # still end up with just the new one selected, not added on top of it.
    click(leaf("3PTB: chain A"))
    click(leaf("4MDD: chain B"), Qt.KeyboardModifier.ControlModifier)
    win.structure_panel.select("3PTB")
    win._on_create_selection("protein", "current", "clearandselect_check")
    app.processEvents()
    assert sp.selected_names() == ["clearandselect_check"], sp.selected_names()
    print("SelectionPanel.select() forces ClearAndSelect despite a stale keyboard modifier: OK")


def phase_reps():
    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")

    # defaults are seeded from the structure's actual content
    reps = win.ctx._reps["3PTB"]
    assert any(e.selection == "protein" and e.style == "cartoon" for e in reps), \
        "protein should default to a cartoon rep"
    assert win._viewer_reps(win.ctx.asm.get("3PTB")), "default reps resolve to atoms"
    n0 = len(reps)

    # add a representation for the ligand
    win._on_rep_add("resname BEN", "licorice", "element", 1.0); app.processEvents()
    assert len(win.ctx._reps["3PTB"]) == n0 + 1
    rid = win.ctx._reps["3PTB"][-1].id

    # live-edit it (style/color/opacity/selection)
    win._on_rep_update(rid, "resname BEN", "spacefill", "magenta", 0.6)
    e = win._find_rep(rid)
    assert (e.style, e.color) == ("spacefill", "magenta") and abs(e.opacity - 0.6) < 1e-9

    # visibility toggle
    win._on_rep_visibility(rid, False); assert win._find_rep(rid).visible is False
    win._on_rep_visibility(rid, True);  assert win._find_rep(rid).visible is True

    # reps are keyed by selection string, so they survive a prune (re-evaluated)
    win._on_preset("water"); app.processEvents()
    assert len(win.ctx._reps["3PTB"]) == n0 + 1, "reps survive an edit"
    assert any(r["type"] == "spacefill" for r in win._viewer_reps(win.ctx.asm.get("3PTB"))), \
        "ligand rep still resolves after the prune"

    # delete
    win._on_rep_remove(rid); app.processEvents()
    assert win._find_rep(rid) is None and len(win.ctx._reps["3PTB"]) == n0

    # reps are per-structure
    win.load_example("1UBQ"); app.processEvents()
    assert "1UBQ" in win.ctx._reps and win.ctx._reps["1UBQ"] is not win.ctx._reps["3PTB"]
    print("REPRESENTATION UI OK")


def phase_m3():
    win = MainWindow()
    win.load_example("3PTB"); win.load_example("1UBQ")
    app.processEvents()
    n0 = len(win.ctx.asm.components)
    total = sum(c.n_atoms for c in win.ctx.asm.components)

    # non-destructive merge: adds a merged structure, keeps + hides the sources
    win._on_merge_all(); app.processEvents()
    assert len(win.ctx.asm.components) == n0 + 1, "merge-all should ADD a merged structure"
    merged = win.ctx.asm.components[-1]
    assert merged.n_atoms == total
    assert all(not c.visible for c in win.ctx.asm.components[:-1]), "sources should be hidden"
    assert win.ctx._current == merged.name, "merged should become the selected structure"

    # export targets the selected (merged) structure; check it's clean
    tmp = tempfile.mkstemp(suffix=".pdb")[1]
    assert win.export_pdb(tmp) is True
    text = open(tmp).read(); os.unlink(tmp)
    assert "COMPND" not in text, "exported PDB not clean"
    n = sum(l.startswith(("ATOM", "HETATM")) for l in text.splitlines())
    chains = {l[21] for l in text.splitlines() if l.startswith(("ATOM", "HETATM"))}
    assert n == total and len(chains) == 2, (n, chains)

    win._undo(); app.processEvents()
    assert len(win.ctx.asm.components) == n0 and set(win.ctx.asm.names()) == {"3PTB", "1UBQ"}, \
        "undo should remove only the merged copy"

    # Merge selected: only the checked (visible) structures are merged
    for c in win.ctx.asm.components:                      # re-show sources (merge hid them)
        c.visible = True
    win.load_example("1UBQ"); app.processEvents()     # 3PTB, 1UBQ, 1UBQ_2 (all checked)
    win.ctx.asm.get("1UBQ_2").visible = False             # uncheck 1UBQ_2
    win._on_merge_selected(); app.processEvents()
    m2 = win.ctx.asm.components[-1]
    assert m2.n_atoms == win.ctx.asm.get("3PTB").n_atoms + win.ctx.asm.get("1UBQ").n_atoms, \
        "merge selected should merge only the checked structures"
    print("M3 UI WIRING OK")


def phase_m4():
    win = MainWindow(); win.load_example("3PTB"); app.processEvents()
    assert win.transform_panel.target_kind() == "selection", "default target should be selection"
    win.structure_panel.select("3PTB")
    win._on_create_selection("resname BEN", "current", "ben")
    win._on_activate_selection(["ben"])
    comp = win.ctx.asm.get("3PTB")
    lig = comp.select_indices("resname BEN")

    # instrument the viewer to prove transforms push coords, not reload
    calls = {"update": 0, "load": 0}
    _u, _l = win.ctx.viewer.update_coordinates, win.ctx.viewer.load_structure
    win.ctx.viewer.update_coordinates = lambda *a, **k: (calls.__setitem__("update", calls["update"] + 1), _u(*a, **k))[1]
    win.ctx.viewer.load_structure = lambda *a, **k: (calls.__setitem__("load", calls["load"] + 1), _l(*a, **k))[1]

    # transform the highlighted selection
    win.transform_panel.target.setCurrentIndex(1)
    before = comp.universe.atoms[lig].positions.copy()
    win._on_translate(5.0, 0.0, 0.0); app.processEvents()
    assert np.allclose(comp.universe.atoms[lig].positions - before, [5, 0, 0]), \
        "selection translate failed"
    assert calls["update"] >= 1 and calls["load"] == 0, \
        f"transform must push coords, not reload: {calls}"
    print("transform uses coord-only update (no reload):", calls)
    win._undo(); app.processEvents()
    assert np.array_equal(comp.universe.atoms[lig].positions, before), "undo transform failed"

    # transform the whole current structure
    win.transform_panel.target.setCurrentIndex(0)
    allbefore = comp.universe.atoms.positions.copy()
    win._on_rotate("z", 90.0, "centroid"); app.processEvents()
    assert not np.allclose(comp.universe.atoms.positions, allbefore), "rotation had no effect"
    win._undo(); app.processEvents()
    assert np.allclose(comp.universe.atoms.positions, allbefore, atol=1e-4), "undo rotate failed"
    print("M4 UI WIRING OK")


def phase_pick():
    win = MainWindow(); win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    comp = win.ctx.asm.get("3PTB")

    def pick(idx, ctrl=False, shift=False):
        win._on_pick({"structure": "3PTB", "index": int(idx),
                      "ctrlKey": ctrl, "shiftKey": shift,
                      "resname": "X", "element": "C"})
        app.processEvents()

    # residue-named pick selections: while every picked atom belongs to a
    # single residue, the selection is named after that residue (not the
    # hardcoded "picked") -- confirmed with real residue membership, not
    # assumed from magic atom indices.
    res0, res1 = comp.universe.residues[0], comp.universe.residues[1]
    a0, a1 = int(res0.atoms.indices[0]), int(res0.atoms.indices[1])
    b0 = int(res1.atoms.indices[0])

    # the 'Picked atom' readout is resolved from the live Universe: a plain
    # click on a real crystal atom shows the columns the viewer payload never
    # carried (occupancy, B-factor, mass, position).
    pick(a0)
    readout = win.pick_view.toPlainText()
    for field in ("occupancy:", "B-factor", "mass:", "position:", f"residue: {res0.resname}"):
        assert field in readout, (field, readout)

    pick(a0, ctrl=True)
    assert win.ctx.store.get(res0.resname).count(win.ctx.asm) == 1, win.ctx.store.names()
    assert win.ctx._active_sels == [res0.resname] == [win.ctx._pick_name]

    pick(a1, ctrl=True)                                   # 2nd atom, same residue
    assert win.ctx.store.get(res0.resname).count(win.ctx.asm) == 2
    assert win.ctx._pick_name == res0.resname, "still one residue -> stays named after it"

    pick(a0, ctrl=True)                                   # toggle atom a0 off
    assert win.ctx.store.get(res0.resname).count(win.ctx.asm) == 1

    pick(b0, ctrl=True)                                   # atom from a 2nd, different residue
    assert win.ctx.store.get(res0.resname) is None, "old residue-named entry should be gone"
    assert win.ctx._pick_name == "picked", "two distinct residues -> falls back to 'picked'"
    assert win.ctx.store.get("picked").count(win.ctx.asm) == 2

    ben0 = int(comp.select_indices("resname BEN")[0])
    pick(ben0, shift=True)                                # add whole ligand (9) -> 3rd residue
    assert win.ctx._pick_name == "picked"
    assert win.ctx.store.get("picked").count(win.ctx.asm) == 2 + 9

    pick(b0, ctrl=True)                                   # drop the 2nd residue's atom
    pick(a1, ctrl=True)                                   # drop the last atom of the 1st residue
    assert win.ctx.store.get("picked") is None, "renamed away, old 'picked' entry should be gone"
    assert win.ctx._pick_name == "BEN", "back down to a single residue -> named after it again"
    assert win.ctx.store.get("BEN").count(win.ctx.asm) == 9

    pick(ben0, shift=True)                                # toggle the ligand off entirely
    assert win.ctx._pick_sets == {} and win.ctx._pick_name is None
    assert win.ctx.store.get("BEN") is None

    pick(a0, ctrl=True)
    n = win.ctx.store.get(res0.resname).count(win.ctx.asm)
    pick(20)                                              # plain click: no change
    assert win.ctx.store.get(res0.resname).count(win.ctx.asm) == n

    win._on_remove_selection([win.ctx._pick_name])
    assert win.ctx._pick_sets == {} and win.ctx.store.get(res0.resname) is None
    print("PICK-TO-SELECTION (RESIDUE-NAMED, FALLS BACK TO 'picked') OK")


def phase_m5():
    win = MainWindow(); win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_create_selection("protein or resname BEN", "current", "keep")
    win._on_keep_only_selection("keep"); app.processEvents()
    comp = win.ctx.asm.get("3PTB")

    calls = {"set": 0}
    _s = win.ctx.viewer.set_clashes
    win.ctx.viewer.set_clashes = lambda m, *a, **k: (calls.__setitem__("set", calls["set"] + 1), _s(m))[1]

    # clean structure detect -> updates display, ~no clashes
    win._on_detect_clashes(); app.processEvents()
    assert calls["set"] >= 1
    assert "clash" in win.refinement_panel.count.text().lower() or "No clashes" in win.refinement_panel.count.text()

    # overlay ligand on protein -> real clashes listed
    u = comp.universe
    ben = u.select_atoms("resname BEN"); prot = u.select_atoms("protein")
    ben.positions = prot.positions[:ben.n_atoms].copy()
    win._on_detect_clashes(); app.processEvents()
    assert win.refinement_panel.list.count() > 0, "clashes should be listed"

    # live mode re-detects on a transform
    win.refinement_panel.live.setChecked(True)          # triggers a detect
    before = calls["set"]
    win.transform_panel.target.setCurrentIndex(0)  # current structure
    win._on_translate(0.5, 0.0, 0.0); app.processEvents()
    assert calls["set"] > before, "live mode should re-detect after a move"
    print("M5 UI WIRING OK")


def phase_trajectory():
    """Attach a synthetic trajectory to a loaded structure, drive playback
    deterministically (ticking _traj_tick() directly — no real timer waits),
    scrub manually, detach, and
    exercise "Export structure…"'s "original vs. current frame" prompt.
    Throughout, the one invariant that matters most: comp.universe's own
    positions must never be touched by any of this — only pushed to the
    viewer / read into an export snapshot."""
    import numpy as np
    from MDAnalysis.coordinates.DCD import DCDWriter
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    import MDAnalysis as _mda

    win = MainWindow()
    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")
    comp = win.ctx.asm.get("1UBQ")
    n_atoms = comp.n_atoms
    orig_positions = comp.universe.atoms.positions.copy()

    win._refresh_trajectory_panel()
    assert win.traj_panel.info_label.text() == "No trajectory attached."

    # Build a synthetic DCD via a *copy* of the universe, not comp.universe
    # itself -- writing frames mutates whatever universe's positions are fed
    # to the writer, and comp.universe must stay untouched by test setup too.
    n_frames = 5
    frames = [np.full((n_atoms, 3), float(i), dtype=np.float32) for i in range(n_frames)]
    scratch = comp.universe.copy()
    td = Path(tempfile.mkdtemp())
    dcd_path = td / "traj.dcd"
    with DCDWriter(str(dcd_path), n_atoms=n_atoms) as w:
        for f in frames:
            scratch.atoms.positions = f
            w.write(scratch.atoms)
    assert (comp.universe.atoms.positions == orig_positions).all(), (
        "building the test fixture must not perturb the live structure")

    # -- Attach, via the real button handler (file dialog mocked) --
    orig_open = QFileDialog.getOpenFileName
    QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (str(dcd_path), ""))
    try:
        win._on_attach_trajectory()
    finally:
        QFileDialog.getOpenFileName = orig_open
    assert comp.trajectory is not None, "trajectory should now be attached"
    assert comp.trajectory.n_frames == n_frames
    assert f"{n_frames} frame" in win.traj_panel.info_label.text(), win.traj_panel.info_label.text()
    assert win.traj_panel.slider.maximum() == n_frames - 1

    # -- Deterministic playback: tick well past a full loop-around --
    pushed = []
    orig_update_coords = win.ctx.viewer.update_coordinates
    win.ctx.viewer.update_coordinates = lambda name, pos: pushed.append((name, np.asarray(pos).reshape(-1, 3)))
    try:
        win._on_traj_play_toggled(True)
        assert win.ctx._traj_timer is not None, "Play should start the live stream"
        expected_frame = 0
        for _ in range(n_frames * 2 + 1):
            win._traj_tick()
            expected_frame = (expected_frame + win.ctx._traj_stride) % n_frames
            assert win.ctx._traj_frame["1UBQ"] == expected_frame
            name, pos = pushed[-1]
            assert name == "1UBQ"
            assert np.allclose(pos, frames[expected_frame], atol=1e-2), (
                expected_frame, pos[0], frames[expected_frame][0])
        win._on_traj_play_toggled(False)
        assert win.ctx._traj_timer is None, "Pause should stop the live stream"

        # -- Manual scrub (no playback running) --
        pushed.clear()
        win._on_traj_frame_changed(2)
        assert win.ctx._traj_timer is None, "scrubbing must not start playback"
        assert win.ctx._traj_frame["1UBQ"] == 2
        name, pos = pushed[-1]
        assert np.allclose(pos, frames[2], atol=1e-2)
        # Regression: the panel's "Frame k / N" label/slider must reflect a
        # manual scrub too, not just playback ticks (caught by manual xcb
        # verification -- the label used to stay frozen on the last playback
        # frame since _on_traj_frame_changed never refreshed the panel).
        assert win.traj_panel.frame_label.text() == "Frame 2 / 4", win.traj_panel.frame_label.text()
        assert win.traj_panel.slider.value() == 2
    finally:
        win.ctx.viewer.update_coordinates = orig_update_coords

    assert (comp.universe.atoms.positions == orig_positions).all(), (
        "playback/scrub must never touch the live structure's own positions")

    # -- Export the current (scrubbed-to) frame --
    export_dir = Path(tempfile.mkdtemp())
    frame_export_path = export_dir / "frame2.pdb"
    assert win.export_pdb(str(frame_export_path), frame=2) is True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exported_u = _mda.Universe(str(frame_export_path))
    assert np.allclose(exported_u.atoms.positions, frames[2], atol=1e-1), (
        "exported frame must match the trajectory frame, not the original structure")
    assert (comp.universe.atoms.positions == orig_positions).all(), (
        "exporting a frame must not perturb the live structure (via .copy())")
    print("TRAJECTORY PLAYBACK + FRAME EXPORT UI OK")

    # -- "Export structure…"'s original/current-frame prompt --
    export_calls = []
    win.session_ctl.export_pdb = lambda path, frame=None: export_calls.append((path, frame)) or True

    def _fake_exec_click(substr_or_cancel):
        def _exec(self):
            if substr_or_cancel == "cancel":
                btn = self.button(QMessageBox.Cancel)
            else:
                btn = next(b for b in self.buttons() if substr_or_cancel in b.text())
            btn.click()
            return 0
        return _exec

    orig_save = QFileDialog.getSaveFileName
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(export_dir / "x.pdb"), ""))
    orig_exec = QMessageBox.exec
    orig_info = QMessageBox.information
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    try:
        # No trajectory attached (freshly loaded, separate structure) -> no prompt at all.
        win.load_example("1UBQ"); app.processEvents()
        win.structure_panel.select("1UBQ_2")
        win._on_export_structure()
        assert export_calls[-1][1] is None, "no trajectory attached -> plain export, no frame"

        win.structure_panel.select("1UBQ")
        assert comp.trajectory is not None

        QMessageBox.exec = _fake_exec_click("Original structure")
        win._on_export_structure()
        assert export_calls[-1] == (str(export_dir / "x.pdb"), None), export_calls[-1]

        QMessageBox.exec = _fake_exec_click("Current frame")
        win._on_export_structure()
        assert export_calls[-1] == (str(export_dir / "x.pdb"), 2), export_calls[-1]

        QMessageBox.exec = _fake_exec_click("cancel")
        n_before = len(export_calls)
        win._on_export_structure()
        assert len(export_calls) == n_before, "Cancel must not export anything"
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.exec = orig_exec
        QMessageBox.information = orig_info
    print("EXPORT STRUCTURE ORIGINAL/CURRENT-FRAME PROMPT UI OK")

    # -- Detach --
    # Regression: detaching must push the structure's real (untouched)
    # positions back to the viewer -- caught by manual xcb verification, the
    # 3D view used to stay frozen on the last-shown trajectory frame after
    # detach even though comp.universe itself was already back to normal.
    detach_pushed = []
    orig_update_coords2 = win.ctx.viewer.update_coordinates
    win.ctx.viewer.update_coordinates = lambda name, pos: detach_pushed.append((name, np.asarray(pos).reshape(-1, 3)))
    try:
        win._on_detach_trajectory()
    finally:
        win.ctx.viewer.update_coordinates = orig_update_coords2
    assert comp.trajectory is None
    assert "No trajectory attached." == win.traj_panel.info_label.text()
    assert detach_pushed and detach_pushed[-1][0] == "1UBQ"
    assert np.allclose(detach_pushed[-1][1], orig_positions, atol=1e-4), (
        "detach must revert the viewer to the structure's real positions")

    # -- Remove mid-playback must stop the timer cleanly, not crash --
    orig_open = QFileDialog.getOpenFileName
    QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (str(dcd_path), ""))
    try:
        win._on_attach_trajectory()
    finally:
        QFileDialog.getOpenFileName = orig_open
    win._on_traj_play_toggled(True)
    assert win.ctx._traj_timer is not None
    win._on_remove("1UBQ")
    win._traj_tick()
    assert win.ctx._traj_timer is None, "removing the playing structure must stop the stream"
    print("TRAJECTORY DETACH + REMOVE-MID-PLAYBACK UI OK")


def phase_m6():
    from prothub.core import transforms as _T, commands as _C
    win = MainWindow()
    win.load_example("3PTB"); win.load_example("3PTB"); app.processEvents()  # 3PTB, 3PTB_2
    assert win.ctx.asm.names() == ["3PTB", "3PTB_2"], win.ctx.asm.names()
    c1, c2 = win.ctx.asm.get("3PTB"), win.ctx.asm.get("3PTB_2")

    # displace the second copy
    M = _T.translation_matrix([10, -4, 6]) @ _T.rotation_matrix(_T.AXES["z"], 35.0, center=(0, 0, 0))
    win._run(_C.TransformCommand([(c2, np.arange(c2.n_atoms))], M, "displace")); app.processEvents()

    win.structure_panel.select("3PTB")
    win._on_create_selection("protein and name CA", "current", "ref")
    win.structure_panel.select("3PTB_2")
    win._on_create_selection("protein and name CA", "current", "mob")
    app.processEvents()

    ca1 = c1.universe.select_atoms("protein and name CA").positions.copy()
    win._on_align("ref", "mob", "structure", "order"); app.processEvents()
    ca2 = c2.universe.select_atoms("protein and name CA").positions
    assert np.allclose(ca1, ca2, atol=1e-2), "aligned structures should coincide"

    win._undo(); app.processEvents()
    assert not np.allclose(ca1, c2.universe.select_atoms("protein and name CA").positions, atol=0.1)
    print("M6 UI WIRING OK")


def phase_align_by_sequence():
    """Sequence-alignment mode: mobile and reference have DIFFERENT atom
    counts (a truncated selection vs the full protein), which the
    order-based mode above can't handle at all."""
    from prothub.core import transforms as _T, commands as _C
    win = MainWindow()
    win.load_example("3PTB"); win.load_example("3PTB"); app.processEvents()  # 3PTB, 3PTB_2
    c1, c2 = win.ctx.asm.get("3PTB"), win.ctx.asm.get("3PTB_2")

    M = _T.translation_matrix([-7, 15, 3]) @ _T.rotation_matrix(_T.AXES["y"], -25.0, center=(0, 0, 0))
    win._run(_C.TransformCommand([(c2, np.arange(c2.n_atoms))], M, "displace")); app.processEvents()

    win.structure_panel.select("3PTB")
    win._on_create_selection("protein and name CA", "current", "full_ref")
    win.structure_panel.select("3PTB_2")
    win._on_create_selection("protein and resid 16-150 and name CA", "current", "trunc_mob")
    app.processEvents()

    # order-based mode rejects the mismatched counts cleanly
    win._on_align("full_ref", "trunc_mob", "structure", "order"); app.processEvents()
    assert "Align:" in win.statusBar().currentMessage(), win.statusBar().currentMessage()

    win._on_align("full_ref", "trunc_mob", "structure", "sequence"); app.processEvents()
    assert "residues matched" in win.align_panel.rmsd.text(), win.align_panel.rmsd.text()
    assert np.allclose(
        c1.universe.atoms.positions, c2.universe.atoms.positions, atol=1e-2), \
        "sequence-based align should still coincide once corresponding residues are matched"
    print("ALIGN BY SEQUENCE UI OK")


def phase_settings_dialog():
    """The toolbar "Settings…" button opens SettingsDialog (no more menu bar).
    The dialog drives viewer_boot's render mode, ctx._axes_on, the tunables
    registry, and prothub.settings tool paths / scratch dir."""
    from PySide6.QtGui import QAction
    from PySide6.QtWidgets import QMessageBox
    from prothub import settings, viewer_boot
    from prothub.core import tunables as TUN
    from prothub.ui import theme as THEME
    from prothub.ui.settings_dialog import SettingsDialog

    os.environ.pop("PROTHUB_VIEWER_MODE", None)
    viewer_boot.set_viewer_render_mode("safe")
    win = MainWindow()
    assert hasattr(win, "settings_act")
    assert "Settings…" in {a.text() for a in win.findChildren(QAction)}
    assert not win.menuBar().actions(), "the Viewer menu bar is gone"
    assert not hasattr(win, "fast_render_act")

    dlg = SettingsDialog(win)
    assert [dlg._tabs.tabText(i) for i in range(dlg._tabs.count())] == [
        "General", "External tools", "3D viewer", "Structure prep", "Analysis & refinement"]
    assert set(dlg._widgets) == {t.key for t in TUN.REGISTRY}

    _orig = QMessageBox.information
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    try:
        dlg._widgets["clash.tolerance"].setValue(0.85)
        dlg._widgets["ui.font_size"].setValue(16)
        dlg._render_combo.setCurrentIndex(1)          # Fast
        dlg._axes_cb.setChecked(False)
        _scratch = tempfile.mkdtemp()
        dlg._scratch_edit.setText(_scratch)
        dlg._tool_edits["vmd"].setText("/no/such/vmd")
        dlg.apply()

        assert TUN.value("clash.tolerance") == 0.85
        assert settings.get("clash.tolerance") == 0.85
        assert viewer_boot.viewer_render_mode() == "fast"
        assert viewer_boot.marker_path().read_text().strip() == "fast"
        assert win.ctx._axes_on is False
        assert settings.scratch_dir() == _scratch
        assert settings.tool_path("vmd") == "/no/such/vmd"

        # Font size applies live (unlike the render mode above) -- no restart
        # prompt needed, the app's stylesheet is just rebuilt in place.
        assert TUN.value("ui.font_size") == 16
        assert "font-size: 16px;" in QApplication.instance().styleSheet()

        # PROTHUB_VIEWER_MODE still overrides the file
        os.environ["PROTHUB_VIEWER_MODE"] = "safe"
        assert viewer_boot.viewer_render_mode() == "safe"
        os.environ.pop("PROTHUB_VIEWER_MODE", None)

        dlg._restore_defaults()
        dlg.apply()
        assert TUN.value("clash.tolerance") == 0.6
        assert settings.get("clash.tolerance", "gone") == "gone"
        assert settings.tool_path("vmd") == ""
        assert TUN.value("ui.font_size") == 12
        assert "font-size: 12px;" in QApplication.instance().styleSheet()
    finally:
        QMessageBox.information = _orig
        os.environ.pop("PROTHUB_VIEWER_MODE", None)
        viewer_boot.set_viewer_render_mode("")
        settings.set_many({"scratch_dir": None, "tools": {"vmd": None}, "ui": {"font_size": None}})
        THEME.apply_theme(QApplication.instance())   # undo the live font-size change on any exit path

    # configure_qt_paths(): sets the wheel's plugin/QtWebEngine dirs only for a
    # self-contained PyPI PySide6, a no-op for a conda-installed one.
    import PySide6
    bundled = (Path(PySide6.__file__).parent / "Qt" / "libexec"
               / "QtWebEngineProcess").is_file()
    _before = os.environ.get("QT_PLUGIN_PATH")
    viewer_boot.configure_qt_paths()
    if bundled:
        assert "PySide6" in (os.environ.get("QT_PLUGIN_PATH") or "")
    else:
        assert os.environ.get("QT_PLUGIN_PATH") == _before
    print("SETTINGS DIALOG OK")


def phase_viewer_coord_guard():
    """A diverged minimization step must not reach NGL: it sizes buffers from
    the structure's extent, so such a frame makes it throw a RangeError per
    update, which reads as the viewer hanging rather than the physics failing."""
    v = MainWindow().ctx.viewer
    assert v.update_coordinates("x", np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]))
    assert not v.update_coordinates("x", np.array([[1.0, np.nan, 3.0], [4.0, 5.0, 6.0]]))
    assert not v.update_coordinates("x", np.array([[1.0, np.inf, 3.0], [4.0, 5.0, 6.0]]))
    assert not v.update_coordinates("x", np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.1e11]]))
    assert v.update_coordinates("x", np.zeros((0, 3))), "an empty frame is not a divergence"

    # Frames cross to the page as base64'd float32, not a JS number list --
    # check the queued call round-trips back to the coordinates given.
    import base64 as _b64
    import re as _re
    v.update_coordinates("y", np.array([[1.5, 2.5, 3.5], [4.0, 5.0, 6.0]]))
    _m = _re.search(r'updateCoordinates\("y", "([^"]*)"\)', v._pending[-1])
    assert _m, v._pending[-1]
    _got = np.frombuffer(_b64.b64decode(_m.group(1)), dtype="<f4").reshape(-1, 3)
    assert np.allclose(_got, [[1.5, 2.5, 3.5], [4.0, 5.0, 6.0]], atol=1e-4), _got
    print("VIEWER COORD GUARD OK")


def phase_dialog_dir():
    from PySide6.QtWidgets import QFileDialog as RealQFD
    from prothub.ui import file_dialogs as FD
    from prothub.ui.main_window import EXAMPLES

    settings = QSettings()
    for scope in (FD.FILES, FD.TOPPAR):
        settings.remove(f"paths/last_dir_{scope}")

    seen = []          # the dir the wrapper actually hands to Qt
    originals = (RealQFD.getOpenFileName, RealQFD.getSaveFileName,
                 RealQFD.getExistingDirectory)
    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            work = Path(tmpdir) / "work"; work.mkdir()
            pool = Path(tmpdir) / "toppar"; pool.mkdir()

            def fake_open(parent, caption, dir="", filter="", *a, **k):
                seen.append(dir)
                return str(work / "picked.pdb"), ""
            RealQFD.getOpenFileName = staticmethod(fake_open)

            # nothing remembered yet -> the call site's own dir is the fallback
            FD.QFileDialog.getOpenFileName(None, "Open", str(EXAMPLES), "f")
            assert seen[-1] == str(EXAMPLES), seen[-1]
            # ...and the folder just used now wins over that fallback
            FD.QFileDialog.getOpenFileName(None, "Open", str(EXAMPLES), "f")
            assert seen[-1] == str(work), seen[-1]
            # scope=None opts out: fallback honoured, nothing recorded
            FD.QFileDialog.getOpenFileName(None, "Open", str(EXAMPLES), "f", scope=None)
            assert seen[-1] == str(EXAMPLES), seen[-1]

            # a save dialog keeps its suggested filename, in the remembered folder
            def fake_save(parent, caption, dir="", filter="", *a, **k):
                seen.append(dir)
                return str(work / "out.psf"), ""
            RealQFD.getSaveFileName = staticmethod(fake_save)
            FD.QFileDialog.getSaveFileName(None, "Save", "3PTB.psf", "f")
            assert seen[-1] == str(work / "3PTB.psf"), seen[-1]

            def fake_dir(parent, caption, dir="", *a, **k):
                seen.append(dir)
                return str(pool)
            RealQFD.getExistingDirectory = staticmethod(fake_dir)
            FD.QFileDialog.getExistingDirectory(None, "Params", "", scope=FD.TOPPAR)
            FD.QFileDialog.getExistingDirectory(None, "Params", "", scope=FD.TOPPAR)
            assert seen[-1] == str(pool), \
                "getExistingDirectory should store the folder itself, not its parent"
            # the pool keeps its own memory: adding parameters must not drag
            # "Open structure" along with it
            FD.QFileDialog.getOpenFileName(None, "Open", str(EXAMPLES), "f")
            assert seen[-1] == str(work), seen[-1]

        # remembered folder deleted since -> fall back rather than opening the
        # dialog on a directory that no longer exists
        FD.QFileDialog.getOpenFileName(None, "Open", str(EXAMPLES), "f")
        assert seen[-1] == str(EXAMPLES), seen[-1]
    finally:
        (RealQFD.getOpenFileName, RealQFD.getSaveFileName,
         RealQFD.getExistingDirectory) = originals
    print("DIALOG DIR MEMORY OK")


phase_m1()
phase_load_from_pdb_id_wiring()
phase_recent_items_wiring()
phase_structure_focus_button()
phase_structure_context_menu()
phase_m2()
phase_selection_panel_grouping()
phase_selection_panel_multiselect()
phase_selection_panel_merge()
phase_reps()
phase_m3()
phase_m4()
phase_pick()
phase_m5()
phase_trajectory()
phase_m6()
phase_align_by_sequence()
phase_viewer_coord_guard()
phase_settings_dialog()
phase_dialog_dir()
print("\nALL UI TESTS PASSED")
app.quit()
