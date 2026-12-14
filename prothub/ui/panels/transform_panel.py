"""Transform panel: move/rotate the current structure or highlighted selection."""
from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prothub.ui.no_scroll_widgets import NoScrollComboBox, NoScrollDoubleSpinBox


def _spin(minv, maxv, val, step, decimals=2):
    s = NoScrollDoubleSpinBox()
    s.setRange(minv, maxv)
    s.setValue(val)
    s.setSingleStep(step)
    s.setDecimals(decimals)
    return s


class TransformPanel(QWidget):
    translateRequested = Signal(float, float, float)
    rotateRequested = Signal(str, float, str)   # axis (x/y/z), angle_deg, center
    centerRequested = Signal()                  # translate center of mass to the origin
    orientRequested = Signal(str)               # long_axis (x/y/z)

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        # target
        trow = QHBoxLayout()
        trow.addWidget(QLabel("Target:"))
        self.target = NoScrollComboBox()
        self.target.addItems(["Current structure", "Highlighted selection"])
        self.target.setCurrentIndex(1)   # default to the highlighted selection
        trow.addWidget(self.target)
        lay.addLayout(trow)

        # translation — one column per axis (X | Y | Z)
        tg = QGroupBox("Translate (Å)")
        g = QGridLayout(tg)
        self.dx = _spin(-999, 999, 0.0, 0.5)
        self.dy = _spin(-999, 999, 0.0, 0.5)
        self.dz = _spin(-999, 999, 0.0, 0.5)
        cols = [("X", (1, 0, 0), self.dx), ("Y", (0, 1, 0), self.dy), ("Z", (0, 0, 1), self.dz)]
        for col, (name, vec, spin) in enumerate(cols):
            g.addWidget(QLabel(name), 0, col, alignment=Qt.AlignHCenter)
            g.addWidget(spin, 1, col)
            plus = QPushButton("+" + name)
            minus = QPushButton("−" + name)  # minus sign
            pv, mv = tuple(vec), tuple(-v for v in vec)
            plus.clicked.connect(lambda _=False, v=pv: self._nudge_translate(v))
            minus.clicked.connect(lambda _=False, v=mv: self._nudge_translate(v))
            g.addWidget(plus, 2, col)
            g.addWidget(minus, 3, col)
        apply_t = QPushButton("Apply translation")
        apply_t.clicked.connect(
            lambda: self.translateRequested.emit(self.dx.value(), self.dy.value(), self.dz.value()))
        g.addWidget(apply_t, 4, 0, 1, 3)
        g.addWidget(QLabel("nudge step"), 5, 0)
        self.tstep = _spin(0.1, 100, 1.0, 0.5)
        g.addWidget(self.tstep, 5, 1, 1, 2)
        center_btn = QPushButton("Center at origin (COM)")
        center_btn.setToolTip(
            "Translate the target so its mass-weighted center of mass sits "
            "at (0, 0, 0) — useful before defining a docking search box, "
            "among other things.")
        center_btn.clicked.connect(lambda: self.centerRequested.emit())
        g.addWidget(center_btn, 6, 0, 1, 3)
        lay.addWidget(tg)

        # rotation
        rg = QGroupBox("Rotate (°)")
        rv = QVBoxLayout(rg)
        rrow = QHBoxLayout()
        self.angle = _spin(-360, 360, 15.0, 5.0, decimals=1)
        self.axis = NoScrollComboBox(); self.axis.addItems(["X", "Y", "Z"])
        self.center = NoScrollComboBox(); self.center.addItems(["Centroid", "Origin"])
        rrow.addWidget(QLabel("angle")); rrow.addWidget(self.angle)
        rrow.addWidget(QLabel("axis")); rrow.addWidget(self.axis)
        rv.addLayout(rrow)
        crow = QHBoxLayout()
        crow.addWidget(QLabel("about")); crow.addWidget(self.center)
        rv.addLayout(crow)
        rbtns = QHBoxLayout()
        minus = QPushButton("Rotate −")
        plus = QPushButton("Rotate +")
        minus.clicked.connect(lambda: self._rotate(-1))
        plus.clicked.connect(lambda: self._rotate(+1))
        rbtns.addWidget(minus); rbtns.addWidget(plus)
        rv.addLayout(rbtns)
        lay.addWidget(rg)

        # orient to principal axes
        og = QGroupBox("Orient to principal axes")
        orow = QHBoxLayout(og)
        orow.addWidget(QLabel("Long axis along:"))
        self.orient_axis = NoScrollComboBox()
        self.orient_axis.addItems(["X", "Y", "Z"])
        self.orient_axis.setCurrentIndex(2)   # Z: matches membrane_embed.py's normal-along-+Z
        orow.addWidget(self.orient_axis)
        orient_btn = QPushButton("Orient")
        orient_btn.setToolTip(
            "Rotate the target about its own center so its principal axes of "
            "spread line up with X/Y/Z: the longest axis onto the one chosen "
            "here, the others onto the remaining two in x/y/z order — the "
            "PyMOL/VMD 'orient' convention, useful e.g. to stand a channel's "
            "pore or a transmembrane bundle's helix axis vertical before "
            "membrane placement.\n"
            "For a transmembrane bundle, a soluble domain or loop can skew "
            "the fit away from the actual membrane normal — set Target above "
            "to 'Highlighted selection' and select just the TM helices first "
            "to orient by their spread instead of the whole structure's.")
        orient_btn.clicked.connect(
            lambda: self.orientRequested.emit(self.orient_axis.currentText().lower()))
        orow.addWidget(orient_btn)
        lay.addWidget(og)

        self._body_layout = lay   # so add_align_section can insert before the trailing stretch
        lay.addStretch(1)

    def add_align_section(self, widget) -> None:
        """Add the given AlignPanel widget as a bottom section of this tab,
        inserted before the trailing stretch."""
        box = QGroupBox("Align")
        box_lay = QVBoxLayout(box)
        box_lay.setContentsMargins(6, 6, 6, 6)
        box_lay.addWidget(widget)
        self._body_layout.insertWidget(self._body_layout.count() - 1, box)

    # -- helpers -----------------------------------------------------------
    def target_kind(self) -> str:
        return "current" if self.target.currentIndex() == 0 else "selection"

    def _nudge_translate(self, vec):
        s = self.tstep.value()
        self.translateRequested.emit(vec[0] * s, vec[1] * s, vec[2] * s)

    def _rotate(self, sign):
        self.rotateRequested.emit(
            self.axis.currentText().lower(),
            sign * self.angle.value(),
            self.center.currentText().lower(),  # "centroid" | "origin"
        )
