"""Always-on diagnostic: when the UI thread stops responding, record where.

A frozen window ("ProtHub is not responding") is a UI-thread call that does not
return. A heartbeat timer on the UI thread proves it is alive; a daemon thread
watches the heartbeat and, if it goes quiet for longer than the threshold,
writes the UI thread's current stack to a log file -- the exact line it is
stuck in -- and notes how long the stall lasted once it recovers.

Calls made through :func:`prothub.ui.background.run_blocking` keep the event
loop (and so the heartbeat) running, so they never show up here; anything that
does is a call that still needs moving off the UI thread.
"""
from __future__ import annotations

import os
import sys
import threading
import time
import traceback
from datetime import datetime
from pathlib import Path
from typing import Optional

from PySide6.QtCore import QTimer

DEFAULT_THRESHOLD = 2.0     # seconds without a heartbeat before it counts as a stall
_BEAT_MS = 200


def default_log_path() -> Path:
    base = os.environ.get("XDG_STATE_HOME") or str(Path.home() / ".local" / "state")
    return Path(base) / "prothub" / "ui-stalls.log"


class StallWatchdog:
    def __init__(self, threshold: float = DEFAULT_THRESHOLD, log_path: Optional[Path] = None,
                 beat_ms: int = _BEAT_MS):
        self.threshold = threshold
        self.log_path = Path(log_path) if log_path else default_log_path()
        self._main_id = threading.get_ident()
        self._beat = time.monotonic()
        self._timer = QTimer()
        self._timer.setInterval(beat_ms)
        self._timer.timeout.connect(self._on_beat)
        self._stop = threading.Event()
        self._thread = threading.Thread(target=self._watch, name="prothub-stall-watchdog", daemon=True)

    def start(self) -> "StallWatchdog":
        self._beat = time.monotonic()
        self._timer.start()
        self._thread.start()
        return self

    def stop(self) -> None:
        self._stop.set()
        self._timer.stop()

    def _on_beat(self) -> None:
        self._beat = time.monotonic()

    def _write(self, text: str) -> None:
        try:
            self.log_path.parent.mkdir(parents=True, exist_ok=True)
            with open(self.log_path, "a", encoding="utf-8") as f:
                f.write(text)
        except OSError:
            pass    # a diagnostic must never be the thing that breaks the app

    def _watch(self) -> None:
        stalled_since: Optional[float] = None
        poll = max(0.05, min(0.5, self.threshold / 4))
        while not self._stop.wait(poll):
            quiet = time.monotonic() - self._beat
            if stalled_since is None and quiet > self.threshold:
                stalled_since = self._beat
                frame = sys._current_frames().get(self._main_id)
                stack = "".join(traceback.format_stack(frame)) if frame is not None else "(no frame)\n"
                self._write(f"\n=== {datetime.now():%Y-%m-%d %H:%M:%S} UI thread unresponsive "
                            f"for >{self.threshold:g}s; stuck at (most recent call last):\n{stack}")
                print(f"[prothub] UI thread unresponsive >{self.threshold:g}s -- stack written to "
                      f"{self.log_path}", file=sys.stderr)
            elif stalled_since is not None and quiet <= self.threshold:
                self._write(f"--- recovered after ~{time.monotonic() - stalled_since:.1f}s\n")
                stalled_since = None


def install(threshold: float = DEFAULT_THRESHOLD, log_path: Optional[Path] = None) -> StallWatchdog:
    """Start the watchdog. Call once, from the UI thread, after the QApplication exists."""
    return StallWatchdog(threshold, log_path).start()
