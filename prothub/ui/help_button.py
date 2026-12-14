"""A small "?" button that shows an explanatory blurb on click, instead of a
paragraph of italic gray text permanently taking up panel space.

Click-to-show/click-away-to-dismiss comes for free from QMenu's own popup
behavior — a QWidgetAction wrapping a word-wrapped QLabel is the standard Qt
way to put arbitrary rich content in a menu, so no custom popup/event-filter
plumbing is needed here.
"""
from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QMenu, QToolButton, QWidgetAction


class HelpButton(QToolButton):
    def __init__(self, text: str, parent=None, width: int = 260):
        super().__init__(parent)
        self.setObjectName("helpButton")
        self.setText("?")
        self.setCursor(Qt.PointingHandCursor)
        self.setPopupMode(QToolButton.InstantPopup)

        menu = QMenu(self)
        self._label = QLabel(text)
        self._label.setWordWrap(True)
        self._label.setMaximumWidth(width)
        self._label.setContentsMargins(8, 6, 8, 6)
        action = QWidgetAction(menu)
        action.setDefaultWidget(self._label)
        menu.addAction(action)
        self.setMenu(menu)

    def set_help_text(self, text: str) -> None:
        """Replace the popup's explanatory text -- for a header whose
        meaning changes with app state (e.g. the build-target selector)
        rather than being fixed at construction time."""
        self._label.setText(text)
