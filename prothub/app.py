"""ProtHub entry point.

Launched by ``run.sh``, the ``prothub`` command, and the desktop icon -- all of
which just pick an interpreter and run this. Every environment tweak lives here
or in :mod:`prothub.viewer_boot` so no launcher can forget it (DEVELOPMENT_NOTES
§4). ``prothub --doctor`` prints the resolved runtime and exits; ``prothub --version`` prints the version.
"""
from __future__ import annotations

import os
import sys

# --- pre-Qt environment ----------------------------------------------------
# Qt/Chromium read parts of the environment before any Qt object exists, so
# this runs ahead of the PySide6 imports below -- prothub.viewer_boot is
# stdlib-only for exactly that reason.
from prothub import viewer_boot

# When PySide6 is a PyPI wheel dropped into the conda env (environment.yml pins
# it that way for a Chromium version that still works on old GPUs), Qt needs its
# bundled plugin / QtWebEngine paths spelled out.
viewer_boot.configure_qt_paths()

# Point a conda-forge Chromium at the system D-Bus bus (used to be in run.sh).
viewer_boot.configure_dbus()

# Compositing mode. Default "safe" -> `--disable-gpu-compositing`: WebGL still
# renders on the GPU (true in both modes -- this only affects the final
# GPU-to-screen handoff step), only the final frame is composited on the CPU.
# Slower to rotate, but full GPU compositing can fail outright on some Linux
# graphics stacks -- Chromium's own GPU-feature detection decides Vulkan isn't
# usable, but a downstream part of its compositor pipeline still requests a
# Vulkan-interop-backed texture anyway ("Compositor returned null texture" /
# "Backend texture is not a Vulkan texture", repeating, 3D pane blank, no
# axes). Confirmed NOT simply a GPU-age signal (reproduces identically
# regardless of which GPU renders or which display protocol is in use, and
# isn't fixed by any Vulkan/ANGLE/Skia Chromium flag) -- more likely a kernel/
# driver/Chromium-version-dependent Vulkan interop gap. "fast" mode (no flag)
# is opt-in via the Settings dialog or PROTHUB_VIEWER_MODE=fast. An explicit
# QTWEBENGINE_CHROMIUM_FLAGS in the environment wins (the test suite sets it).
viewer_boot.apply_chromium_flags()

# In "fast" mode only: watch for that failure signature live and fall back to
# "safe" for the *next* launch if it fires, so a future driver/kernel/
# Chromium-version change that breaks it again degrades to a working (if
# slower) viewer instead of a silently blank one. No-op in "safe" mode.
viewer_boot.install_compositor_failure_watchdog()

if "--version" in sys.argv or "-V" in sys.argv:
    from importlib.metadata import PackageNotFoundError, version
    try:
        _v = version("prothub")
    except PackageNotFoundError:
        _v = "unknown (not installed as a package)"
    print(f"ProtHub {_v}")
    sys.exit(0)

if "--doctor" in sys.argv:
    from prothub import diagnostics
    print(diagnostics.report())
    sys.exit(0)

from pathlib import Path

from PySide6.QtCore import QCoreApplication, Qt
from PySide6.QtGui import QIcon
from PySide6.QtWidgets import QApplication

# Recommended for QtWebEngine widgets: share GL contexts across the app.
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)


def _check_viewer_fallback_notice(win) -> None:
    """One-time message if install_compositor_failure_watchdog() just
    fell back to "safe" mode during this very launch -- the fallback
    itself already took effect for next time; this only tells the user
    why *this* session's 3D pane may still be blank."""
    from PySide6.QtWidgets import QMessageBox

    if viewer_boot.consume_fallback_notice():
        QMessageBox.information(
            win, "3D viewer switched to compatibility mode",
            "GPU compositing failed to start the 3D viewer in this session. "
            "ProtHub has switched to its slower, more compatible rendering "
            "mode for future launches -- restart ProtHub now to see the 3D "
            "viewer in this session too.")


def main() -> int:
    from PySide6.QtCore import QTimer

    from prothub import diagnostics, settings
    from prothub.ui.main_window import MainWindow
    from prothub.ui.theme import apply_theme

    settings.apply_process_defaults()   # scratch/temp directory, if configured

    app = QApplication(sys.argv)
    app.setOrganizationName("ProtHub")
    app.setApplicationName("ProtHub")
    # Wayland matches a window to its prothub.desktop entry by app_id, which Qt
    # takes from the desktop-file name -- without it the taskbar shows a generic
    # icon. The window icon is the fallback where that match isn't made (X11).
    app.setDesktopFileName("prothub")
    app.setWindowIcon(QIcon(str(Path(__file__).resolve().parent / "resources" / "icon.svg")))
    apply_theme(app)
    diagnostics.log_startup_provenance()
    from prothub.ui import stall_watchdog
    app._stall_watchdog = stall_watchdog.install()   # logs the stack of any UI freeze >2s
    win = MainWindow()
    win.show() if getattr(win, "_had_saved_geometry", False) else win.showMaximized()
    QTimer.singleShot(5000, lambda: _check_viewer_fallback_notice(win))
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
