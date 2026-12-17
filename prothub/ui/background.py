"""Run a slow function off the UI thread without restructuring its caller.

A long call made directly from a slot (solvation, PSF writing, a minimizer
setup, an SSH connect, ...) freezes the Qt event loop; after a few seconds the
desktop declares the app "not responding" and offers to force-quit it.
:func:`run_blocking` keeps the call *synchronous for the caller* -- it returns
the result, or re-raises the exception, exactly like a plain call -- but runs
it on a worker thread while a local event loop keeps the window painting and
answering the compositor.

Rules for the function passed in:

* It must not touch Qt widgets or other ``QObject``s. Evaluate anything that
  reads a widget in the *arguments* (the call site, on the UI thread), not
  inside ``fn``.
* If it needs to show a dialog (a confirmation callback), wrap that callback in
  :func:`on_main_thread` so it executes on the UI thread.

While the call runs, user input (clicks, keys) is ignored, so a slot cannot
re-enter itself or start a second operation mid-way, and a small busy dialog
appears if it takes longer than a moment. A nested ``run_blocking`` (called
from inside a running one, e.g. from an :func:`on_main_thread` callback) just
runs inline.
"""
from __future__ import annotations

import threading
from typing import Any, Callable, Optional

from PySide6.QtCore import QCoreApplication, QEventLoop, QObject, Qt, QThread, Signal, Slot
from PySide6.QtWidgets import QApplication, QProgressDialog

# How long a call may run before the busy dialog is shown (ms). Short calls
# finish first, so quick operations never flash a window.
_DIALOG_DELAY_MS = 400

_active = False
_invoker: Optional["_MainInvoker"] = None

# Worker bodies run one at a time. A resource has a single SSH connection, and
# a background check must not overlap an action the user starts meanwhile.
_io_lock = threading.RLock()
_quiet_runs: set = set()


class _Worker(QThread):
    def __init__(self, fn: Callable, args: tuple, kwargs: dict, parent: Optional[QObject] = None):
        super().__init__(parent)
        self._fn, self._args, self._kwargs = fn, args, kwargs
        self.result: Any = None
        self.error: Optional[BaseException] = None

    def run(self) -> None:
        try:
            with _io_lock:
                self.result = self._fn(*self._args, **self._kwargs)
        except BaseException as exc:   # re-raised in the caller's thread
            self.error = exc


class _BusyDialog(QProgressDialog):
    """Indeterminate progress window that can't be dismissed: the operation it
    reports on cannot be cancelled."""

    def __init__(self, label: str, parent=None):
        super().__init__(label, "", 0, 0, parent)
        self.setCancelButton(None)
        self.setWindowTitle("ProtHub")
        self.setMinimumDuration(0)
        self.setAutoClose(False)
        self.setAutoReset(False)
        self.setWindowModality(Qt.WindowModality.NonModal)
        self.setWindowFlag(Qt.WindowType.WindowCloseButtonHint, False)
        self.setMinimumWidth(320)
        self._allow_close = False

    def reject(self) -> None:           # Esc
        pass

    def closeEvent(self, event) -> None:
        if self._allow_close:
            super().closeEvent(event)
        else:
            event.ignore()

    def finish(self) -> None:
        self._allow_close = True
        self.close()
        self.deleteLater()


class _MainInvoker(QObject):
    """Lives on the UI thread; lets a worker run a callable there and wait."""
    _call = Signal(object)

    def __init__(self):
        super().__init__()
        self._call.connect(self._run, Qt.ConnectionType.BlockingQueuedConnection)

    @Slot(object)
    def _run(self, box: dict) -> None:
        try:
            box["result"] = box["fn"](*box["args"], **box["kwargs"])
        except BaseException as exc:
            box["error"] = exc

    def invoke(self, fn: Callable, args: tuple, kwargs: dict) -> Any:
        box = {"fn": fn, "args": args, "kwargs": kwargs}
        self._call.emit(box)
        if "error" in box:
            raise box["error"]
        return box.get("result")


class _QuietRun(QObject):
    """One :func:`run_quietly` call: lives on the UI thread, so the worker's
    ``finished`` signal reaches :meth:`_deliver` there."""

    def __init__(self, fn: Callable, args: tuple, kwargs: dict,
                 on_done: Callable, on_error: Optional[Callable]):
        super().__init__()
        self._worker = _Worker(fn, args, kwargs)
        self._on_done, self._on_error = on_done, on_error
        self._worker.finished.connect(self._deliver)

    def start(self) -> None:
        _quiet_runs.add(self)
        self._worker.start()

    @Slot()
    def _deliver(self) -> None:
        worker = self._worker
        worker.wait()
        try:
            if worker.error is not None:
                if self._on_error is not None:
                    self._on_error(worker.error)
            else:
                self._on_done(worker.result)
        finally:
            _quiet_runs.discard(self)
            worker.deleteLater()
            self.deleteLater()


def run_quietly(fn: Callable, *args, on_done: Callable,
                on_error: Optional[Callable] = None, **kwargs) -> None:
    """Run ``fn(*args, **kwargs)`` on a worker thread for a check the user did
    not ask for (a periodic status poll): no wait cursor, no busy dialog, and
    input stays live. ``on_done(result)`` -- or ``on_error(exception)`` -- is
    called later on the UI thread, so it may touch widgets; ``fn`` must not
    (the rules for :func:`run_blocking` apply). Outside a running Qt
    application it runs inline."""
    app = QApplication.instance()
    if app is None or not _on_ui_thread():
        try:
            result = fn(*args, **kwargs)
        except BaseException as exc:
            if on_error is not None:
                on_error(exc)
            return
        on_done(result)
        return
    _QuietRun(fn, args, kwargs, on_done, on_error).start()


def _on_ui_thread() -> bool:
    app = QCoreApplication.instance()
    return app is not None and QThread.currentThread() is app.thread()


def on_main_thread(fn: Callable) -> Callable:
    """Wrap ``fn`` so that, when called from a worker thread, it runs on the UI
    thread and the worker waits for its result. Called on the UI thread it is
    a plain call. Use it for callbacks that open dialogs."""
    def wrapper(*args, **kwargs):
        if _on_ui_thread():
            return fn(*args, **kwargs)
        if _invoker is None:
            raise RuntimeError("on_main_thread callback used outside run_blocking")
        return _invoker.invoke(fn, args, kwargs)
    return wrapper


def run_blocking(parent, fn: Callable, *args, label: str = "Working…", **kwargs) -> Any:
    """Run ``fn(*args, **kwargs)`` on a worker thread and return its result
    (or raise its exception) once done, keeping the UI responsive meanwhile.
    ``label`` is the busy dialog's text; ``parent`` is the window it centres on."""
    global _active, _invoker
    app = QApplication.instance()
    if _active or app is None or not _on_ui_thread():
        return fn(*args, **kwargs)

    if _invoker is None:
        _invoker = _MainInvoker()
    worker = _Worker(fn, args, kwargs)
    loop = QEventLoop()
    worker.finished.connect(loop.quit)

    dialog = _BusyDialog(label, parent)
    from PySide6.QtCore import QTimer
    timer = QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(dialog.show)

    _active = True
    QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
    try:
        timer.start(_DIALOG_DELAY_MS)
        worker.start()
        loop.exec(QEventLoop.ProcessEventsFlag.ExcludeUserInputEvents)
        worker.wait()
    finally:
        timer.stop()
        dialog.finish()
        QApplication.restoreOverrideCursor()
        _active = False
        worker.deleteLater()

    if worker.error is not None:
        raise worker.error
    return worker.result
