"""prothub.ui.background.run_blocking: slow calls run off the UI thread while the
event loop keeps running. Run: QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_background.py
"""
import os, sys, threading, time, warnings
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication
from prothub.ui import background as BG

app = QApplication(sys.argv)
MAIN = threading.get_ident()


def test_result_args_and_exception():
    assert BG.run_blocking(None, lambda a, b=0: a + b, 2, b=3) == 5
    assert BG.run_blocking(None, lambda: None) is None

    class Boom(ValueError):
        pass

    def fail():
        raise Boom("bad input")
    try:
        BG.run_blocking(None, fail)
    except Boom as e:
        assert str(e) == "bad input"
    else:
        raise AssertionError("exception from the worker was swallowed")
    assert QApplication.overrideCursor() is None, "wait cursor leaked after a failure"
    print("RESULT/ARGS/EXCEPTION OK")


def test_runs_off_ui_thread_and_ui_stays_alive():
    seen = {}
    ticks = []
    t = QTimer(); t.setInterval(20); t.timeout.connect(lambda: ticks.append(time.monotonic()))
    t.start()

    def slow():
        seen["thread"] = threading.get_ident()
        time.sleep(0.8)
        return "done"
    t0 = time.monotonic()
    assert BG.run_blocking(None, slow) == "done"
    elapsed = time.monotonic() - t0
    t.stop()
    assert seen["thread"] != MAIN, "fn ran on the UI thread"
    assert elapsed >= 0.75, elapsed
    assert len(ticks) >= 20, f"event loop starved during the call ({len(ticks)} ticks in {elapsed:.2f}s)"
    gaps = [b - a for a, b in zip(ticks, ticks[1:])]
    assert max(gaps) < 0.25, f"UI thread stalled for {max(gaps):.2f}s"
    assert QApplication.overrideCursor() is None
    print(f"UI STAYS ALIVE OK ({len(ticks)} ticks, longest gap {max(gaps) * 1000:.0f} ms)")


def test_busy_dialog_only_for_long_calls():
    seen = {"visible": False}
    probe = QTimer(); probe.setInterval(30)
    probe.timeout.connect(lambda: seen.__setitem__(
        "visible", seen["visible"] or any(isinstance(w, BG._BusyDialog) and w.isVisible()
                                          for w in QApplication.topLevelWidgets())))
    probe.start()
    BG.run_blocking(None, lambda: None)                   # quick: no dialog
    assert not seen["visible"], "busy dialog flashed for an instant call"
    BG.run_blocking(None, time.sleep, 1.0, label="Solvating…")   # long: dialog shows
    probe.stop()
    assert seen["visible"], "busy dialog never appeared for a 1 s call"
    app.processEvents()
    assert not any(isinstance(w, BG._BusyDialog) and w.isVisible() for w in QApplication.topLevelWidgets()), \
        "busy dialog left on screen"
    print("BUSY DIALOG OK (only for long calls, closed afterwards)")


def test_on_main_thread_and_nesting():
    where = {}

    def cb(x):
        where["cb"] = threading.get_ident()
        return x * 2

    wrapped = BG.on_main_thread(cb)

    def work():
        where["work"] = threading.get_ident()
        v = wrapped(21)                                   # hops to the UI thread and back
        inner = BG.run_blocking(None, lambda: threading.get_ident())   # nested: inline
        return v, inner == threading.get_ident()
    v, inline = BG.run_blocking(None, work)
    assert v == 42
    assert where["work"] != MAIN and where["cb"] == MAIN, where
    assert inline, "nested run_blocking should run inline, not start another thread"
    assert wrapped(5) == 10 and where["cb"] == MAIN        # plain call on the UI thread

    def cb_raises():
        raise KeyError("from callback")
    try:
        BG.run_blocking(None, lambda: BG.on_main_thread(cb_raises)())
    except KeyError:
        pass
    else:
        raise AssertionError("callback exception was lost")
    print("ON_MAIN_THREAD + NESTING OK")


def test_run_quietly():
    """A status poll: off the UI thread, no wait cursor and no dialog, input stays live, callbacks land on the
    UI thread, and it never overlaps a run_blocking call."""
    shown = []
    real_show = BG._BusyDialog.show
    BG._BusyDialog.show = lambda self: shown.append(1)
    seen = {}
    try:
        def work(x):
            seen["worker"] = threading.get_ident()
            time.sleep(0.6)                              # longer than the busy-dialog delay
            return x * 2
        done = []
        BG.run_quietly(work, 21, on_done=lambda r: (seen.update(cb=threading.get_ident()), done.append(r)))
        assert not done, "run_quietly must return before the work finishes"
        assert QApplication.overrideCursor() is None, "a quiet run must not set the wait cursor"
        t = time.monotonic()
        while not done and time.monotonic() - t < 5:
            assert QApplication.overrideCursor() is None
            app.processEvents(); time.sleep(0.01)
        assert done == [42], done
        assert seen["worker"] != MAIN and seen["cb"] == MAIN, "work off the UI thread, callback on it"
        assert not shown, "a quiet run must never show the busy dialog"

        errors = []
        BG.run_quietly(lambda: 1 / 0, on_done=lambda r: errors.append("done"),
                       on_error=lambda e: errors.append(type(e).__name__))
        t = time.monotonic()
        while not errors and time.monotonic() - t < 5:
            app.processEvents(); time.sleep(0.01)
        assert errors == ["ZeroDivisionError"], errors

        # a run_blocking issued while a quiet run holds the connection waits for it, and both finish
        order, started = [], threading.Event()

        def quiet():
            started.set()
            time.sleep(0.4)
            order.append("quiet")
        BG.run_quietly(quiet, on_done=lambda r: None)
        assert started.wait(5), "the quiet run never started"
        BG.run_blocking(None, lambda: order.append("blocking"))
        assert order == ["quiet", "blocking"], order
    finally:
        BG._BusyDialog.show = real_show
    print("RUN_QUIETLY OK")


test_result_args_and_exception()
test_runs_off_ui_thread_and_ui_stays_alive()
test_busy_dialog_only_for_long_calls()
test_on_main_thread_and_nesting()
test_run_quietly()
print("\nALL BACKGROUND TESTS PASSED")
app.quit()
