"""Headless tests for prothub.viewer_boot's GPU-compositor failure watchdog.

Redirects XDG_CONFIG_HOME to a throwaway tempdir at import time (same
convention as tests/test_ui_session.py's phase_settings_dialog) so this
never touches the user's real ~/.config/prothub/. Qt-free -- viewer_boot is
deliberately stdlib-only.
Run: .venv/bin/python tests/test_viewer_boot.py
"""
import os
import subprocess
import sys
import tempfile
import textwrap
import time
from pathlib import Path

os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp(prefix="prothub_test_viewer_boot_")

from prothub import viewer_boot as VB


def test_failure_marker_matching():
    assert VB._buf_has_failure_marker(b"...Compositor returned null texture...")
    assert VB._buf_has_failure_marker(b"...Backend texture is not a Vulkan texture...")
    assert not VB._buf_has_failure_marker(b"a perfectly ordinary log line")
    # a marker split across two chunks must still be caught by the caller's
    # sliding window (the matching function itself only sees what it's given).
    assert not VB._buf_has_failure_marker(b"Compositor retur")
    print("FAILURE MARKER MATCHING OK")


def test_notice_round_trip():
    assert not VB.consume_fallback_notice(), "no notice should exist yet"
    VB.notice_path().parent.mkdir(parents=True, exist_ok=True)
    VB.notice_path().write_text("fast\n")
    assert VB.consume_fallback_notice(), "notice should be seen once"
    assert not VB.notice_path().exists(), "consuming should clear it"
    assert not VB.consume_fallback_notice(), "a second check must not re-fire"
    print("NOTICE ROUND TRIP OK (fires once, clears itself)")


def test_on_failure_detected_persists_safe_and_notice():
    VB.set_viewer_render_mode("fast")
    assert VB.viewer_render_mode() == "fast"
    VB._on_compositor_failure_detected()
    assert VB.viewer_render_mode() == "safe", \
        "a detected failure must fall back to safe for the next launch"
    assert VB.consume_fallback_notice()
    VB.set_viewer_render_mode("")   # reset for later tests
    print("ON-FAILURE-DETECTED OK (persists safe mode + leaves a notice)")


def test_watchdog_noop_in_safe_mode():
    """install_compositor_failure_watchdog() must not touch fd 2 at all
    when not in "fast" mode -- confirmed by checking it doesn't install a
    thread (no observable side effect to assert against directly, so this
    just confirms it returns cleanly and leaves the render mode/notice
    untouched)."""
    VB.set_viewer_render_mode("safe")
    VB.install_compositor_failure_watchdog()
    time.sleep(0.2)
    assert VB.viewer_render_mode() == "safe"
    assert not VB.consume_fallback_notice()
    VB.set_viewer_render_mode("")
    print("WATCHDOG NO-OP IN SAFE MODE OK")


def test_watchdog_detects_real_fd2_failure():
    """End-to-end check of the actual fd-redirection mechanism (the fragile
    part), run in a throwaway subprocess rather than this test process's
    own stderr -- a dup2 mistake here must not risk corrupting this test
    run's own output. The child: sets "fast" mode, installs the watchdog,
    writes the real failure string directly to its own fd 2 (standing in
    for what a Chromium GPU child process would do, which is exactly how
    this gets observed for real -- inherited fd 2), then exits. The parent
    only checks the persisted marker/notice files afterward."""
    cfg = tempfile.mkdtemp(prefix="prothub_test_viewer_boot_subproc_")
    script = textwrap.dedent(f"""
        import os, sys, time
        os.environ["XDG_CONFIG_HOME"] = {cfg!r}
        sys.path.insert(0, {str(Path(__file__).resolve().parents[1])!r})
        from prothub import viewer_boot as VB
        VB.set_viewer_render_mode("fast")
        VB.install_compositor_failure_watchdog()
        os.write(2, b"garbage\\nCompositor returned null texture\\nmore garbage\\n")
        time.sleep(0.5)   # give the pump thread a moment to see it
    """)
    proc = subprocess.run([sys.executable, "-c", script], capture_output=True,
                          text=True, timeout=15)
    assert proc.returncode == 0, proc.stderr
    assert "Compositor returned null texture" in proc.stderr, (
        "the real failure line must still reach the real stderr (tee, not swallow)")

    orig = os.environ.get("XDG_CONFIG_HOME")
    os.environ["XDG_CONFIG_HOME"] = cfg
    try:
        assert VB.viewer_render_mode() == "safe", \
            "the subprocess's own detection should have persisted the fallback"
        assert VB.consume_fallback_notice()
    finally:
        if orig is None:
            os.environ.pop("XDG_CONFIG_HOME", None)
        else:
            os.environ["XDG_CONFIG_HOME"] = orig
    print("WATCHDOG REAL FD2 DETECTION OK (subprocess: tee preserves output, "
          "persists fallback)")


test_failure_marker_matching()
test_notice_round_trip()
test_on_failure_detected_persists_safe_and_notice()
test_watchdog_noop_in_safe_mode()
test_watchdog_detects_real_fd2_failure()
print("\nVIEWER BOOT WATCHDOG OK")
