"""File dialogs that remember the folder they were last used in.

Thin wrappers over QFileDialog's static helpers, exposed under the same names
so call sites read unchanged. Qt has no cross-call memory of its own: each
static helper builds a fresh dialog and opens it wherever ``dir`` says, which
is why passing a fixed path pins every visit to it.

``dir`` keeps its meaning here, but only as a *fallback* -- it is where the
dialog opens until a file has actually been chosen somewhere, and again if the
remembered folder is later deleted. A ``dir`` naming a file rather than a
folder keeps its filename and moves into the remembered folder, so a save
dialog still opens prefilled.

``scope`` splits the memory where one shared folder would be wrong: topology
and parameter files live in their own pool, and sending "Open structure" there
because parameters were added last is worse than not remembering at all.
``scope=None`` switches the memory off entirely, for dialogs that work out a
better start directory themselves (a PSF's sibling PDB, a configured work
directory) than the history could offer.
"""
from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Tuple

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QFileDialog as _Qt

FILES = "files"
TOPPAR = "toppar"


def _stored(scope: str) -> str:
    directory = QSettings().value(f"paths/last_dir_{scope}", "", type=str)
    return directory if directory and Path(directory).is_dir() else ""


def _store(scope: Optional[str], directory) -> None:
    if scope and directory:
        QSettings().setValue(f"paths/last_dir_{scope}", str(directory))


def _start(dir: str, scope: Optional[str]) -> str:
    if scope is None:
        return dir
    remembered = _stored(scope)
    if not remembered:
        return dir
    if dir and not Path(dir).is_dir():
        return str(Path(remembered) / Path(dir).name)
    return remembered


class QFileDialog:
    """Drop-in stand-in for the Qt class, covering the static helpers prothub
    uses. Anything else on QFileDialog (flags, the dialog class itself) should
    still be taken from PySide6 directly."""

    @staticmethod
    def getOpenFileName(parent=None, caption="", dir="", filter="", *args,
                        scope: Optional[str] = FILES, **kwargs) -> Tuple[str, str]:
        path, selected = _Qt.getOpenFileName(
            parent, caption, _start(dir, scope), filter, *args, **kwargs)
        if path:
            _store(scope, Path(path).parent)
        return path, selected

    @staticmethod
    def getOpenFileNames(parent=None, caption="", dir="", filter="", *args,
                         scope: Optional[str] = FILES, **kwargs) -> Tuple[List[str], str]:
        paths, selected = _Qt.getOpenFileNames(
            parent, caption, _start(dir, scope), filter, *args, **kwargs)
        if paths:
            _store(scope, Path(paths[0]).parent)
        return paths, selected

    @staticmethod
    def getSaveFileName(parent=None, caption="", dir="", filter="", *args,
                        scope: Optional[str] = FILES, **kwargs) -> Tuple[str, str]:
        path, selected = _Qt.getSaveFileName(
            parent, caption, _start(dir, scope), filter, *args, **kwargs)
        if path:
            _store(scope, Path(path).parent)
        return path, selected

    @staticmethod
    def getExistingDirectory(parent=None, caption="", dir="", *args,
                             scope: Optional[str] = FILES, **kwargs) -> str:
        directory = _Qt.getExistingDirectory(
            parent, caption, _start(dir, scope), *args, **kwargs)
        if directory:
            _store(scope, directory)          # the result is itself the folder
        return directory
