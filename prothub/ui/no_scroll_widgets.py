"""Combo/spin box variants that never respond to mouse-wheel scrolling.

Qt bakes wheel-scroll-changes-the-value into these widgets unconditionally —
there's no built-in flag to turn it off. Ignoring the wheel only while
unfocused wouldn't be enough: a combo/spin box easily keeps focus from an
earlier click while the user scrolls past it later on a long panel, so a
value could still change without the user noticing. The override here is
therefore unconditional: click still opens a combo box normally, the wheel
just never cycles its value. Use these in place of the plain Qt classes
wherever a combo/spin box is created.
"""
from __future__ import annotations

from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QSlider, QSpinBox


class NoScrollComboBox(QComboBox):
    def wheelEvent(self, event) -> None:
        event.ignore()


class NoScrollSpinBox(QSpinBox):
    def wheelEvent(self, event) -> None:
        event.ignore()


class NoScrollDoubleSpinBox(QDoubleSpinBox):
    def wheelEvent(self, event) -> None:
        event.ignore()


class NoScrollSlider(QSlider):
    def wheelEvent(self, event) -> None:
        event.ignore()
