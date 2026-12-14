"""Dialog to review / override a membrane plane.

The controller infers a :class:`~prothub.core.implicit_membrane.MembraneModel`
from the structure (offline heuristic) and opens this to let the user confirm
or adjust it. "Re-infer" re-runs the heuristic; the viewer slab preview
updates live as fields change.

Generic over *why* the plane is wanted: the dialog itself only edits a
MembraneModel's geometry (normal, centre, half-thickness) and, optionally,
its GB-only fields (switch width, core dielectric) -- it has no dependency
on AppContext or any one feature's state. System-building's implicit-membrane
minimization (its default use) and Modeling's explicit membrane embedding
(prothub.ui.controllers.structure_repair_controller) both reuse this same
class rather than each keeping its own plane editor -- the latter passes
``show_dielectric=False`` since those two fields only mean anything for the
GB dielectric-slab model, not a real lipid patch.
"""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
)

from prothub.core.implicit_membrane import MembraneModel
from prothub.ui.no_scroll_widgets import NoScrollDoubleSpinBox


def _spin(lo, hi, step, val, decimals=2):
    w = NoScrollDoubleSpinBox()
    w.setRange(lo, hi)
    w.setSingleStep(step)
    w.setDecimals(decimals)
    w.setValue(val)
    return w


class MembraneDialog(QDialog):
    """Edits a MembraneModel in place. ``reinferRequested`` asks the controller
    to re-run the heuristic and re-open with a fresh model; the caller reads
    :meth:`model` after ``exec()`` returns ``Accepted``."""

    reinferRequested = Signal()
    previewChanged = Signal()          # any field moved — controller redraws the slab

    def __init__(self, model: MembraneModel, parent=None, title: str = "Implicit membrane",
                show_dielectric: bool = True):
        super().__init__(parent)
        self.setWindowTitle(title)
        self._show_dielectric = show_dielectric
        self._base_center = np.asarray(model.center, dtype=float)
        self._base_normal = model.normal / (np.linalg.norm(model.normal) or 1.0)
        self._base_switch_width = float(model.switch_width)
        self._base_core_dielectric = float(model.core_dielectric)

        lay = QVBoxLayout(self)

        if model.description:
            note = QLabel(model.description)
            note.setWordWrap(True)
            note.setStyleSheet("color: #9a9ea6; font-style: italic;")
            lay.addWidget(note)

        form = QFormLayout()
        self.nx = _spin(-1.0, 1.0, 0.05, float(self._base_normal[0]), 3)
        self.ny = _spin(-1.0, 1.0, 0.05, float(self._base_normal[1]), 3)
        self.nz = _spin(-1.0, 1.0, 0.05, float(self._base_normal[2]), 3)
        nrow = QHBoxLayout()
        for w in (self.nx, self.ny, self.nz):
            nrow.addWidget(w)
        for axis, vec in (("X", (1, 0, 0)), ("Y", (0, 1, 0)), ("Z", (0, 0, 1))):
            b = QPushButton(axis)
            b.setMaximumWidth(32)
            b.clicked.connect(lambda _=False, v=vec: self._set_normal(v))
            nrow.addWidget(b)
        form.addRow("Normal (x, y, z):", _wrap(nrow))

        self.offset = _spin(-40.0, 40.0, 1.0, 0.0, 1)
        form.addRow("Centre offset along normal (Å):", self.offset)
        self.half = _spin(8.0, 25.0, 0.5, float(model.half_thickness), 1)
        form.addRow("Core half-thickness (Å):", self.half)
        watched = [self.nx, self.ny, self.nz, self.offset, self.half]
        if show_dielectric:
            self.switch = _spin(0.5, 8.0, 0.5, self._base_switch_width, 1)
            form.addRow("Dielectric transition width (Å):", self.switch)
            self.core_eps = _spin(1.0, 20.0, 0.5, self._base_core_dielectric, 1)
            form.addRow("Core dielectric:", self.core_eps)
            watched += [self.switch, self.core_eps]
        lay.addLayout(form)

        for w in watched:
            w.valueChanged.connect(self.previewChanged)

        reinfer = QPushButton("Re-infer from structure")
        reinfer.clicked.connect(self.reinferRequested)
        lay.addWidget(reinfer)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)

    def _set_normal(self, vec) -> None:
        self.nx.setValue(float(vec[0]))
        self.ny.setValue(float(vec[1]))
        self.nz.setValue(float(vec[2]))

    def model(self) -> MembraneModel:
        n = np.array([self.nx.value(), self.ny.value(), self.nz.value()], dtype=float)
        if np.linalg.norm(n) < 1e-6:
            n = self._base_normal.copy()
        n = n / np.linalg.norm(n)
        center = self._base_center + n * float(self.offset.value())
        return MembraneModel(
            normal=n, center=center,
            half_thickness=float(self.half.value()),
            switch_width=float(self.switch.value()) if self._show_dielectric
                        else self._base_switch_width,
            core_dielectric=float(self.core_eps.value()) if self._show_dielectric
                           else self._base_core_dielectric,
            confidence=1.0,                     # user-confirmed
            description="set manually")


def _wrap(layout):
    from PySide6.QtWidgets import QWidget
    w = QWidget()
    w.setLayout(layout)
    return w
