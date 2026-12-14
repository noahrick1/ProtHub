"""stall_watchdog: a frozen UI thread is logged with its stack; run_blocking is not a stall.
Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_stall_watchdog.py
"""
import os, sys, tempfile, time, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtWidgets import QApplication
from prothub.ui import background as BG
from prothub.ui import stall_watchdog as SW

app = QApplication(sys.argv)


def pump(seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        app.processEvents()
        time.sleep(0.01)


def deliberately_frozen_ui_call():
    time.sleep(1.2)          # a UI-thread call that does not return


log = Path(tempfile.mkdtemp()) / "stalls.log"
wd = SW.StallWatchdog(threshold=0.5, log_path=log, beat_ms=50).start()
pump(0.4)

# 1. a call that blocks the UI thread is reported, with the line it is stuck in
deliberately_frozen_ui_call()
pump(1.0)
text = log.read_text()
assert "UI thread unresponsive" in text, text
assert "deliberately_frozen_ui_call" in text and "time.sleep" in text, text
assert "recovered after" in text, text
print("STALL LOGGED WITH ITS STACK OK")

# 2. the same wait through run_blocking keeps the loop alive: nothing new is logged
before = log.read_text()
BG.run_blocking(None, time.sleep, 1.2)
pump(1.0)
assert log.read_text() == before, "run_blocking was reported as a UI stall"
print("RUN_BLOCKING NOT REPORTED OK")

# 3. a quiet, healthy UI writes nothing at all
wd.stop()
log2 = Path(tempfile.mkdtemp()) / "none.log"
wd2 = SW.StallWatchdog(threshold=0.5, log_path=log2, beat_ms=50).start()
pump(1.5)
wd2.stop()
assert not log2.exists(), "healthy UI should not log"
print("HEALTHY UI LOGS NOTHING OK")
print("\nALL STALL WATCHDOG TESTS PASSED")
app.quit()
