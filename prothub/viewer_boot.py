"""Viewer environment setup -- run once from ``prothub/app.py`` before any Qt
import, so stdlib only.

* :func:`configure_qt_paths` -- point Qt at a PyPI PySide6 wheel's bundled
  ``Qt/`` when it is installed into a conda env that also has conda's
  ``qt6-main`` (the shipped setup: ``environment.yml`` pins ``pyside6`` via
  pip to hold a Chromium version that works on old GPUs, see below).
* :func:`apply_chromium_flags` -- set ``QTWEBENGINE_CHROMIUM_FLAGS`` for the
  current render mode. The default is conservative ("safe":
  ``--disable-gpu-compositing`` -- GPU still renders WebGL, only the final
  frame is composited on the CPU) because full GPU compositing fails outright
  -- blank 3D pane, no axes -- on some Linux graphics stacks: a Mesa/DRM
  dma_buf gap, and an older GPU whose driver can't satisfy a newer Chromium's
  DMA-BUF buffer requests. "fast" mode (no flag) is opt-in via the Settings
  dialog, or a one-off ``PROTHUB_VIEWER_MODE=fast``.
* :func:`configure_dbus` -- point Chromium at the real system D-Bus socket
  (a conda-forge Chromium otherwise logs "Failed to connect to the bus" on
  every launch when the process was not ``conda activate``-d).
* :func:`install_compositor_failure_watchdog` -- in "fast" mode only,
  watches for the GPU-compositor failure signature live and falls back to
  "safe" for the next launch if it fires, so a driver/kernel/Chromium-
  version change that breaks full compositing again later degrades to a
  working viewer instead of a silently blank one.
* :func:`provenance` -- the runtime facts knowable before Qt loads, for the
  startup banner / ``prothub --doctor``.

Every launch (``run.sh``, the ``prothub`` command, the desktop icon) calls all
of these from ``prothub/app.py`` -- see docs/DEVELOPMENT_NOTES.md §4.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


def configure_qt_paths() -> None:
    """When PySide6 is a self-contained PyPI wheel, tell Qt where its bundled
    plugins / QtWebEngine helper live.

    ``environment.yml`` installs ``pyside6`` from PyPI (pinned to a version
    whose bundled Chromium still works on pre-2016 GPUs) rather than from
    conda-forge, but keeps conda's ``qt6-main`` for the X11/GL client
    libraries. Qt's prefix auto-detection then latches onto the conda env
    root instead of the wheel's ``PySide6/Qt/``, and the offscreen/xcb
    platform plugin and ``QtWebEngineProcess`` are not found. Set the paths
    explicitly. No-op for a conda-installed PySide6 (no bundled ``Qt/``), or
    when the layout isn't there.
    """
    try:
        import importlib.util
        spec = importlib.util.find_spec("PySide6")
        locs = list(spec.submodule_search_locations) if spec else []
    except Exception:
        locs = []
    if not locs:
        return
    qt = Path(locs[0]) / "Qt"
    if not (qt / "libexec" / "QtWebEngineProcess").is_file():
        return  # conda-style PySide6, or an unexpected layout -- leave Qt alone
    os.environ.setdefault("QT_PLUGIN_PATH", str(qt / "plugins"))
    os.environ.setdefault("QTWEBENGINEPROCESS_PATH",
                          str(qt / "libexec" / "QtWebEngineProcess"))
    os.environ.setdefault("QTWEBENGINE_RESOURCES_PATH", str(qt / "resources"))
    os.environ.setdefault("QTWEBENGINE_LOCALES_PATH",
                          str(qt / "translations" / "qtwebengine_locales"))

# Chromium flags per render mode. "safe" keeps GPU *rendering* (WebGL still
# runs on the GPU) but composites the final frame on the CPU -- slower to
# rotate, but it always reaches the screen. "fast" is stock Chromium.
_MODE_FLAGS = {
    "safe": "--disable-gpu-compositing",
    "fast": "",
}
_DEFAULT_MODE = "safe"


def marker_path() -> Path:
    """Location of the render-mode override file. Reads ``XDG_CONFIG_HOME`` on
    every call (not cached) so a test can redirect it. The file holds one
    word: ``fast`` or ``safe``."""
    base = os.environ.get("XDG_CONFIG_HOME") or (Path.home() / ".config")
    return Path(base) / "prothub" / "viewer_render_mode"


def viewer_render_mode() -> str:
    """``"fast"`` or ``"safe"``.

    ``PROTHUB_VIEWER_MODE`` in the environment wins over the marker file (so a
    one-off launch can force either); then the marker file; then the default.
    """
    env = (os.environ.get("PROTHUB_VIEWER_MODE") or "").strip().lower()
    if env in _MODE_FLAGS:
        return env
    try:
        val = marker_path().read_text().strip().lower()
        if val in _MODE_FLAGS:
            return val
    except OSError:
        pass
    return _DEFAULT_MODE


def set_viewer_render_mode(mode: str) -> None:
    """Persist ``"fast"`` / ``"safe"`` (anything else clears the override, so
    the default applies). Takes effect on the next launch."""
    path = marker_path()
    try:
        if mode in _MODE_FLAGS:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(mode + "\n")
        else:
            path.unlink(missing_ok=True)
    except OSError:
        pass


def apply_chromium_flags() -> None:
    """Set ``QTWEBENGINE_CHROMIUM_FLAGS`` for the current render mode, unless
    it is already set in the environment (an operator override, and what the
    test suite does). Call before importing any Qt WebEngine module."""
    flag = _MODE_FLAGS[viewer_render_mode()]
    if flag:
        os.environ.setdefault("QTWEBENGINE_CHROMIUM_FLAGS", flag)


# The known signature of "fast" mode's GPU-compositing failure mode on an
# affected system: Chromium's own GPU-feature detection decides Vulkan isn't
# usable (logged separately, not matched here) but a downstream part of its
# compositor pipeline still requests a Vulkan-interop-backed texture anyway
# -- confirmed empirically (this exact pair of lines, repeating, with the
# 3D pane staying blank -- no combination of Vulkan/ANGLE/Skia Chromium
# flags changes this). Not a GPU-age or driver-age signal by itself: the
# same two lines reproduced identically regardless of which GPU rendered
# (Intel iGPU default, or the discrete NVIDIA GPU via explicit PRIME
# offload) and regardless of display protocol (X11, or a native Wayland
# QPA platform with no XWayland involved at all).
_FAILURE_MARKERS = (b"Compositor returned null texture",
                    b"Backend texture is not a Vulkan texture")


def _buf_has_failure_marker(buf: bytes) -> bool:
    return any(m in buf for m in _FAILURE_MARKERS)


def notice_path() -> Path:
    """Flag file a UI check can poll shortly after startup to learn that
    :func:`install_compositor_failure_watchdog` just triggered a fallback
    *this* launch -- separate from :func:`marker_path`, which holds the
    ongoing mode choice itself, not a one-time event."""
    base = os.environ.get("XDG_CONFIG_HOME") or (Path.home() / ".config")
    return Path(base) / "prothub" / "viewer_fallback_notice"


def consume_fallback_notice() -> bool:
    """``True`` once, the first time this is called after a fallback was
    triggered this launch -- clears the flag so a later check (or the next
    launch) doesn't see a stale notice."""
    p = notice_path()
    try:
        if p.exists():
            p.unlink()
            return True
    except OSError:
        pass
    return False


def _on_compositor_failure_detected() -> None:
    """Shared by the real watchdog thread and tests: persist the "safe"
    fallback (Chromium flags can only be set before Qt starts, so this
    can't un-break the *current* session, only the next launch) and leave
    a one-time notice for the UI to surface."""
    set_viewer_render_mode("safe")
    try:
        notice_path().parent.mkdir(parents=True, exist_ok=True)
        notice_path().write_text("fast\n")
    except OSError:
        pass


# Kept alive deliberately (module-level, never joined/waited on): this is a
# fire-and-forget helper that exits on its own once this process's fd 2
# closes (its stdin read returns EOF). Dropping the only reference would
# make Python warn "subprocess is still running" on garbage collection.
_watchdog_proc: "subprocess.Popen | None" = None


def install_compositor_failure_watchdog() -> None:
    """No-op unless the current render mode is "fast". Otherwise, tees file
    descriptor 2 (stderr) through a *separate helper process* (not a
    thread in this process -- see below) for the rest of this process's
    life, watching for the known GPU-compositor failure signature above.
    Real, not hypothetical: this is what let this project's own debugging
    actually see it, since Chromium's GPU child process inherits fd 2 from
    this one. On the first match, falls back to "safe" for the *next*
    launch (see :func:`_on_compositor_failure_detected`) so a kernel/
    driver/Chromium-version change that breaks "fast" mode again in the
    future degrades to a working, if slower, viewer instead of presenting
    as a silently blank 3D pane -- while still preferring "fast"
    automatically the moment it next starts working (nothing here ever
    writes "fast" back; a user re-selects it from Settings when ready to
    try again). Everything read is still forwarded to the real stderr, so
    normal error visibility/logging is unaffected. Call once, before any
    Qt/WebEngine import, right after :func:`apply_chromium_flags`.

    A background *thread* here was the first attempt, and it is actively
    wrong, not just inelegant: confirmed directly against this project's
    own app (a real, reproduced hang, not a theoretical risk) that once
    QtWebEngine starts, this same process ``fork()``s several Chromium
    child processes (the zygote, the GPU process, each renderer) --
    ``fork()`` only clones the calling thread, so a second thread's lock
    held at that exact instant (CPython's own allocator/import locks
    included, not just anything this module holds) stays locked forever in
    every child that inherits it, and the whole app hangs silently rather
    than failing loudly. A genuinely separate OS process, spawned once
    here while this process is still single-threaded, has no such hazard
    -- nothing about it depends on this process's threads at all once it
    has started.
    """
    if viewer_render_mode() != "fast":
        return
    try:
        real_fd = os.dup(2)
        read_fd, write_fd = os.pipe()
        os.dup2(write_fd, 2)
        os.close(write_fd)
    except OSError:
        return

    script = (
        "import os\n"
        f"marker = {str(marker_path())!r}\n"
        f"notice = {str(notice_path())!r}\n"
        "markers = (b'Compositor returned null texture',\n"
        "           b'Backend texture is not a Vulkan texture')\n"
        "buf, matched = b'', False\n"
        "while True:\n"
        "    chunk = os.read(0, 4096)\n"
        "    if not chunk:\n"
        "        break\n"
        "    os.write(1, chunk)\n"
        "    if not matched:\n"
        "        buf = (buf + chunk)[-256:]\n"
        "        if any(m in buf for m in markers):\n"
        "            matched = True\n"
        "            os.makedirs(os.path.dirname(marker), exist_ok=True)\n"
        "            open(marker, 'w').write('safe\\n')\n"
        "            open(notice, 'w').write('fast\\n')\n"
    )
    global _watchdog_proc
    try:
        _watchdog_proc = subprocess.Popen(
            [sys.executable, "-c", script],
            stdin=read_fd, stdout=real_fd, stderr=subprocess.DEVNULL)
    except OSError:
        pass
    finally:
        os.close(read_fd)
        os.close(real_fd)


def configure_dbus() -> None:
    """Point Chromium at the real system D-Bus socket.

    A conda-forge Chromium expects conda's activation scripts to have set
    ``DBUS_SYSTEM_BUS_ADDRESS`` and started a bus under ``$CONDA_PREFIX``.
    Every ProtHub launcher execs an interpreter directly rather than running
    ``conda activate``, so that never happens and Chromium logs "Failed to
    connect to the bus" on every launch. Point it at the system bus instead
    (verified to silence that with no other effect); leave it unset if that
    socket isn't there so we don't invent a bad address. This used to live in
    ``run.sh``; it belongs on every path.
    """
    if os.environ.get("DBUS_SYSTEM_BUS_ADDRESS"):
        return
    sock = "/run/dbus/system_bus_socket"
    try:
        import stat
        if stat.S_ISSOCK(os.stat(sock).st_mode):
            os.environ["DBUS_SYSTEM_BUS_ADDRESS"] = f"unix:path={sock}"
    except OSError:
        pass


def _pyside6_is_bundled_wheel() -> bool:
    try:
        import importlib.util
        spec = importlib.util.find_spec("PySide6")
        locs = list(spec.submodule_search_locations) if spec else []
    except Exception:
        return False
    return bool(locs) and (Path(locs[0]) / "Qt" / "libexec" / "QtWebEngineProcess").is_file()


def provenance() -> dict:
    """Runtime facts knowable before Qt loads -- for the startup banner and
    ``prothub --doctor``."""
    import platform
    return {
        "executable": sys.executable,
        "python": platform.python_version(),
        "render_mode": viewer_render_mode(),
        "chromium_flags": os.environ.get("QTWEBENGINE_CHROMIUM_FLAGS", ""),
        "pyside6_kind": "PyPI wheel" if _pyside6_is_bundled_wheel() else "conda/system",
    }
