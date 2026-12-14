"""A pinned summary strip showing whether the chemistry-assignment scans
(coverage / protonation / disulfides / metals / resname aliases) are current
for the currently selected structure.

Surfaces the same id(universe) staleness checks
prothub.ui.main_window._gather_charmm_patches already makes at Generate-PSF time
-- proactively, so a stale scan is visible before the user commits to
building, not only after.
"""
from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QHBoxLayout, QToolButton, QVBoxLayout, QWidget

_COLORS = {
    "unknown": "#9aa0a6",
    "ok": "#7bd88f",
    "attention": "#ffb74d",
}

# Two rows, grouped the same way the System-building tab's own sections are
# (Topology & coverage / Chemistry assignment): five chips in one row needed
# 408px minimum -- just barely more than this narrow dock ever has once any
# section's own vertical scrollbar steals a few pixels of width, which was
# forcing a horizontal scrollbar on the WHOLE panel regardless of which
# section was open, since this strip is the one thing always visible.
_ROWS = (
    (("coverage", "Coverage"), ("aliases", "Aliases")),
    (("protonation", "Protonation"), ("disulfides", "Disulfides"), ("metals", "Metals")),
)
_CHIPS = tuple(chip for row in _ROWS for chip in row)


class ReadinessStrip(QWidget):
    """Five compact chips, one per chemistry-assignment scan, in two rows.
    Click a chip to jump to the section it summarizes. Three states only,
    matching the app's existing status-color vocabulary rather than
    inventing a new one: gray "not run yet" (protonation/disulfides/metals
    only -- coverage and aliases run automatically), green "current, nothing
    to review", amber for both "stale -- structure changed since this scan"
    and "scanned, but something needs review" (disambiguated by tooltip
    text only)."""

    chipClicked = Signal(str)   # key, e.g. "protonation"

    def __init__(self, parent=None):
        super().__init__(parent)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 4)
        outer.setSpacing(2)
        self._buttons: dict = {}
        self._state: dict = {}
        for row in _ROWS:
            lay = QHBoxLayout()
            lay.setSpacing(4)
            for key, _label in row:
                btn = QToolButton()
                btn.setObjectName("readinessChip")
                btn.setCursor(Qt.PointingHandCursor)
                btn.setAutoRaise(True)
                btn.clicked.connect(lambda _=False, k=key: self.chipClicked.emit(k))
                lay.addWidget(btn)
                self._buttons[key] = btn
            lay.addStretch(1)
            outer.addLayout(lay)
        for key, _label in _CHIPS:
            self.set_state(key, "unknown", "Not yet run for this structure.")

    def set_state(self, key: str, state: str, detail: str = "") -> None:
        btn = self._buttons.get(key)
        if btn is None:
            return
        color = _COLORS.get(state, _COLORS["unknown"])
        label = dict(_CHIPS)[key]
        btn.setText(f"● {label}")
        btn.setStyleSheet(f"QToolButton#readinessChip {{ color: {color}; }}")
        btn.setToolTip(detail or label)
        self._state[key] = (state, detail)

    def states(self) -> dict:
        """{key: (state, detail)} for whatever's currently shown."""
        return dict(self._state)
