"""QObject exposed to the NGL page over QWebChannel.

JavaScript calls the ``@Slot`` methods below; we re-emit each as a Qt signal so
the rest of the Python UI can connect to plain signals. The Python -> JS
direction is handled separately in :class:`ViewerWidget` via
``page().runJavaScript(...)``.
"""
from __future__ import annotations

import json

from PySide6.QtCore import QObject, Signal, Slot


class ViewerBridge(QObject):
    ready = Signal()
    atomPicked = Signal(dict)
    structureLoaded = Signal(str)
    jsError = Signal(str)
    jsLog = Signal(str)

    @Slot()
    def onReady(self) -> None:
        self.ready.emit()

    @Slot(str)
    def onPick(self, info_json: str) -> None:
        try:
            info = json.loads(info_json)
        except json.JSONDecodeError:
            info = {"raw": info_json}
        self.atomPicked.emit(info)

    @Slot(str)
    def onLoaded(self, name: str) -> None:
        self.structureLoaded.emit(name)

    @Slot(str)
    def onError(self, msg: str) -> None:
        self.jsError.emit(msg)

    @Slot(str)
    def log(self, msg: str) -> None:
        self.jsLog.emit(msg)
