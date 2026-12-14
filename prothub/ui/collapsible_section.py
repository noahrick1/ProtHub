"""A header button that toggles its content widget's visibility.

Shared across panels that want an accordion of independently
collapsible/expandable sections — e.g. prothub/ui/panels/jobs_panel.py's
Input Files/MD Settings/Simulation stages/Runs sections and
prothub/ui/panels/modeling_panel.py's Structure-repair tab.
"""
from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QSizePolicy, QToolButton, QVBoxLayout, QWidget


class CollapsibleSection(QWidget):
    """Each section is independent — not a mutually-exclusive accordion like
    QToolBox (which always keeps exactly one page open and can't be clicked
    closed) — clicking a header just toggles *that* section, so any
    combination can be expanded or collapsed at once. Starts collapsed by
    default (pass ``expanded=True`` for a section that should start open).
    """

    toggled = Signal(bool)   # emitted whenever the section expands/collapses,
                             # from a click or from set_expanded()

    def __init__(self, title: str, content: QWidget, expanded: bool = False, parent=None):
        super().__init__(parent)
        # Without this, the containing QVBoxLayout (no widget here asks for
        # a stretch factor of its own) distributes leftover vertical space
        # evenly across "Preferred"-policy children once the panel is taller
        # than its content -- e.g. every section collapsed, header-only, but
        # spread out to fill the whole dock instead of stacking tightly.
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)

        self._title = title
        self._badge = ""
        self._btn = QToolButton()
        self._btn.setObjectName("sectionHeader")
        self._btn.setCheckable(True)
        self._btn.setChecked(expanded)
        self._btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self._btn.toggled.connect(self._on_toggled)
        lay.addWidget(self._btn)

        self._content = content
        lay.addWidget(self._content)
        self._on_toggled(expanded)

    def _on_toggled(self, checked: bool) -> None:
        self._content.setVisible(checked)
        self._btn.setText(self._header_text(checked))
        self.toggled.emit(checked)

    def _header_text(self, checked: bool) -> str:
        arrow = "▾  " if checked else "▸  "
        return arrow + self._title + (f"   {self._badge}" if self._badge else "")

    def set_expanded(self, expanded: bool) -> None:
        """Programmatically open/close the section -- e.g. a readiness-strip
        chip jumping the user to the section it summarizes."""
        self._btn.setChecked(bool(expanded))

    def is_expanded(self) -> bool:
        return self._btn.isChecked()

    def set_badge(self, text: str) -> None:
        """A short status suffix appended to the header, staying visible
        whether the section is collapsed or expanded -- e.g. "2 need
        review" next to "Protonation (PropKa)". Pass "" to clear it."""
        self._badge = text or ""
        self._btn.setText(self._header_text(self._btn.isChecked()))

    def set_title(self, title: str) -> None:
        """Change the header text itself -- e.g. "Generate PSF" relabeling
        to "Generate topology" when the build target changes what the
        section actually does."""
        self._title = title
        self._btn.setText(self._header_text(self._btn.isChecked()))
