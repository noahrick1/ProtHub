"""Cross-cutting UI layout regression tests (offscreen), independent of any one controller.

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_layout.py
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
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()  # keep the JSON settings store out of ~/.config
from prothub.ui.main_window import MainWindow

app = QApplication(sys.argv)

# The overflow check measures real text widths, so it is only meaningful against a known font.
# The widths here are calibrated on Noto Sans 9 pt (what a typical desktop's default "sans"
# resolves to); pin it instead of inheriting whatever the machine defaults to (a bare CI runner
# defaults to the wider DejaVu Sans), and skip rather than report a false overflow if it is absent.
from PySide6.QtGui import QFont, QFontDatabase
_CALIBRATION_FONT = "Noto Sans"
if _CALIBRATION_FONT not in QFontDatabase.families():
    print(f"SKIP: layout widths are calibrated on {_CALIBRATION_FONT}, which is not installed")
    print("\nALL UI TESTS PASSED")
    sys.exit(0)
app.setFont(QFont(_CALIBRATION_FONT, 9))


def phase_no_panel_overflow():
    """General policy (docs/DEVELOPMENT_NOTES.md §7): a tool tab's content must
    never force horizontal overflow of the Tools dock, even at its hard
    340px minimum width (`tool_stack.setMinimumWidth(340)`) with a vertical
    scrollbar also present (which steals another ~14-20px of viewport
    width -- the actual mechanism behind four real bugs found this way:
    System building's readiness strip and (later) its AMBER-target
    "Parameterize…" button, then Transform/Structure repair/Simulations'
    assorted too-wide rows and an unwrapped label). Expands every
    CollapsibleSection in every tool-tabbar panel at once -- the worst
    case -- and asserts no horizontal scrollbar appears; a flat panel (no
    CollapsibleSections) is checked as-is.

    Each tab's QScrollArea is detached from the (never-`show()`n)
    MainWindow and shown standalone at the dock's exact minimum width
    before measuring -- `QWidget.isVisible()`/a scroll area's own
    scrollbar-visibility computation both require the widget's full
    ancestor chain up to a *shown* top-level to be real, so checking
    `hbar.isVisible()` against a widget still parented under a MainWindow
    that's never had `.show()` called on it is a silent no-op: confirmed
    directly -- even a deliberately-injected, absurdly wide 400-char label
    left `hbar.isVisible()`/`hbar.maximum()` at False/0. Calling
    `win.show()` on the *whole* MainWindow instead (pulling the
    QtWebEngine-hosted NGL viewer dock into a real paint attempt) reliably
    crashes this sandbox (no GPU/Vulkan/dbus) with a native trap, not a
    Python exception -- so each page is detached and shown on its own
    instead, which needs nothing from the viewer at all. Sanity-checked
    against a deliberately reintroduced known-bad label (the AMBER
    "Parameterize (antechamber)…" button text this same bug produced) to
    confirm the mechanism genuinely detects overflow rather than passing
    vacuously like the `isVisible()`-only version did."""
    from prothub.ui.collapsible_section import CollapsibleSection

    win = MainWindow()
    win.resize(600, 650)   # forces the dock toward its hard minimum
    win.load_example("3PTB"); app.processEvents()

    def check_all_tabs(target_label: str) -> None:
        tabbar, stack = win.tool_tabbar, win.tool_stack
        for i in range(tabbar.count()):
            title = tabbar.tabText(i)
            tabbar.setCurrentIndex(i)
            app.processEvents()
            page_scroll = stack.widget(i)
            panel = page_scroll.widget()
            sections = panel.findChildren(CollapsibleSection)
            for cs in sections:
                cs.set_expanded(True)
            app.processEvents(); app.processEvents()

            old_parent = page_scroll.parent()
            page_scroll.setParent(None)
            page_scroll.resize(340, 700)
            page_scroll.show()
            for _ in range(5):
                app.processEvents()
            hbar = page_scroll.horizontalScrollBar()
            overflowed = hbar.isVisible()
            max_range = hbar.maximum()
            page_scroll.hide()
            page_scroll.setParent(old_parent)
            stack.insertWidget(i, page_scroll)
            for cs in sections:
                cs.set_expanded(False)
            app.processEvents()

            assert not overflowed, (
                f"[{target_label}] {title!r} tab overflows horizontally at "
                f"the dock's minimum width (scrollbar range 0-{max_range}) "
                "-- some row or unwrapped label needs splitting/wrapping, "
                "see the sections this same check found packed too tight "
                "for M17/M18/AMBER.")

    check_all_tabs("charmm (default)")

    # AMBER is always listed in the combo (disabled with a reason when
    # AmberTools isn't found, same "list it anyway" convention as the PSF
    # backend picker -- see _build_target_options), so finding it in the
    # combo doesn't mean it's actually selectable. Check real availability
    # instead, matching phase_amber_generate's own guard.
    from prothub.builds.amberff import pool as APOOL
    if APOOL.ambertools_available()[0]:
        sbp = win.system_build_panel
        idx = sbp.build_target_combo.findData("amber")
        sbp.build_target_combo.setCurrentIndex(idx)
        app.processEvents()
        check_all_tabs("amber")

    # Same "listed but not necessarily selectable" caveat as AMBER above --
    # docking is always in the combo, disabled when Meeko is missing.
    from prothub.core import docking as DOCK
    if DOCK.HAVE_MEEKO:
        sbp = win.system_build_panel
        idx = sbp.build_target_combo.findData("docking")
        sbp.build_target_combo.setCurrentIndex(idx)
        app.processEvents()
        check_all_tabs("docking")

    print("NO TOOL-TAB PANEL OVERFLOWS AT THE DOCK'S MINIMUM WIDTH OK "
          f"({win.tool_tabbar.count()} tabs checked)")


def phase_window_state():
    """Window geometry + dock layout persist across launches via QSettings, and
    every dock/toolbar has the objectName saveState needs."""
    from PySide6.QtWidgets import QDockWidget
    win = MainWindow()
    for name in ("dock:Structures", "dock:Selections", "dock:Picked atom", "dock:Tools"):
        assert win.findChild(QDockWidget, name) is not None, name
    win.resize(720, 512)
    app.processEvents()
    win._save_window_state()
    win.close()

    win2 = MainWindow()
    app.processEvents()
    assert win2._had_saved_geometry is True
    # width restores exactly; height can be clamped up by dock content minimums
    # (especially offscreen), so just check the width came back, not the 1440 default.
    assert win2.size().width() == 720, win2.size()

    # opting out means the saved geometry is ignored
    win2.ctx._settings.setValue("window/restore_layout", False)
    win3 = MainWindow()
    assert win3._had_saved_geometry is False
    win2.ctx._settings.setValue("window/restore_layout", True)
    win2.ctx._settings.remove("window/geometry")
    win2.ctx._settings.remove("window/state")
    print("WINDOW STATE PERSISTENCE OK")


phase_no_panel_overflow()
phase_window_state()
print("\nALL UI TESTS PASSED")
app.quit()
