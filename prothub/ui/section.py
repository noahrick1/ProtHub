"""Shared section-grouping widgets for the tool panels.

Three ways a panel separates its functionality, in decreasing visual weight:

* :func:`section_box` -- a titled, bordered ``QGroupBox`` (theme-styled). Use
  for a top-level functional group in a panel or tab: a set of controls that do
  one job, always visible. This is what the Transform tab uses throughout.
* :func:`hrule` -- a thin horizontal line. Use to separate sub-groups that are
  already inside a ``section_box`` or a
  :class:`~prothub.ui.collapsible_section.CollapsibleSection`, where another
  border would just be a box in a box.
* :class:`~prothub.ui.collapsible_section.CollapsibleSection` -- a bordered
  toggle header that hides its content. Use for long, optional or advanced
  sections.

:func:`hdr` is the old bare bold-label helper (previously copy-pasted into four
panels); kept for the handful of places a group needs only a label.
"""
from __future__ import annotations

import re

from PySide6.QtWidgets import (QFrame, QGroupBox, QHBoxLayout, QLabel,
                               QVBoxLayout, QWidget)

from prothub.ui.help_button import HelpButton
from prothub.ui.theme import ACCENT, BORDER

_HDR_CSS = f"color: {ACCENT}; font-weight: bold;"


def section_box(title: str, help_text: str | None = None) -> QGroupBox:
    """A titled, bordered group. Add controls with ``box.layout().addWidget(...)``
    / ``addLayout(...)`` (the layout is a ``QVBoxLayout``). With ``help_text`` a
    ``?`` button sits at the box's top-right, since a ``QGroupBox`` title can't
    host a widget of its own. ``title`` is plain text -- a literal ``&`` is
    escaped (Qt would otherwise read it as a mnemonic)."""
    box = QGroupBox(re.sub(r"&(?!&)", "&&", title))
    lay = QVBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(5)
    if help_text:
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addStretch(1)
        row.addWidget(HelpButton(help_text))
        lay.addLayout(row)
        lay.setSpacing(2)
    return box


def hrule() -> QFrame:
    """A thin horizontal divider for sub-groups inside an already-bordered
    container."""
    line = QFrame()
    line.setFrameShape(QFrame.HLine)
    line.setFrameShadow(QFrame.Plain)
    line.setFixedHeight(1)
    line.setStyleSheet(f"background: {BORDER}; border: none; margin: 5px 0;")
    return line


def hdr(text: str, help_text: str | None = None) -> QWidget:
    """A section label in the same accent/bold type as a :func:`section_box`
    title, so bare headings and boxed ones read as one visual language. Use
    :func:`section_box` where the group has real controls; use this for a bare
    heading whose group is otherwise bounded (e.g. by the collapsibles beneath
    it), or a sub-heading already inside a box."""
    if not help_text:
        lbl = QLabel(text)
        lbl.setStyleSheet(_HDR_CSS + " margin-top: 6px;")
        return lbl
    row = QWidget()
    rlay = QHBoxLayout(row)
    rlay.setContentsMargins(0, 6, 0, 0)
    rlay.setSpacing(6)
    lbl = QLabel(text)
    lbl.setStyleSheet(_HDR_CSS)
    rlay.addWidget(lbl)
    rlay.addWidget(HelpButton(help_text))
    rlay.addStretch(1)
    return row
