"""Trajectory playback controls for the currently selected structure.

Plain-data-driven like the other side panels (:class:`set_state` rebuilds
from a snapshot MainWindow hands it; no two-way live binding) — MainWindow
owns the actual playback/frame state (see ``_traj_*`` in main_window.py) and
this panel just reflects it.
"""
from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prothub.ui.no_scroll_widgets import NoScrollSlider, NoScrollSpinBox


class TrajectoryPanel(QWidget):
    attachRequested = Signal()
    detachRequested = Signal()
    playToggled = Signal(bool)
    frameChanged = Signal(int)          # slider scrub, 0-based frame index
    strideChanged = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        # No "Trajectory" heading — the dock tab already says so. info_label is
        # the lead line ("No structure selected." / "Attached: …").
        self.info_label = QLabel("No structure selected.")
        self.info_label.setWordWrap(True)
        lay.addWidget(self.info_label)

        self.attach_btn = QPushButton("Attach trajectory…")
        self.attach_btn.clicked.connect(self.attachRequested)
        lay.addWidget(self.attach_btn)

        self.detach_btn = QPushButton("Detach trajectory")
        self.detach_btn.clicked.connect(self.detachRequested)
        self.detach_btn.hide()
        lay.addWidget(self.detach_btn)

        controls = QWidget()
        clay = QVBoxLayout(controls)
        clay.setContentsMargins(0, 0, 0, 0)

        row = QHBoxLayout()
        self.play_btn = QPushButton("Play")
        self.play_btn.setCheckable(True)
        self.play_btn.toggled.connect(self._on_play_toggled)
        row.addWidget(self.play_btn)
        self.frame_label = QLabel("Frame 0 / 0")
        row.addWidget(self.frame_label)
        row.addStretch(1)
        clay.addLayout(row)

        self.slider = NoScrollSlider(Qt.Horizontal)
        self.slider.setMinimum(0)
        self.slider.setMaximum(0)
        self.slider.valueChanged.connect(self._on_slider_moved)
        clay.addWidget(self.slider)

        stride_row = QHBoxLayout()
        stride_row.addWidget(QLabel("Stride (frames/tick):"))
        self.stride_spin = NoScrollSpinBox()
        self.stride_spin.setRange(1, 1000)
        self.stride_spin.setValue(1)
        self.stride_spin.valueChanged.connect(self.strideChanged)
        stride_row.addWidget(self.stride_spin)
        stride_row.addStretch(1)
        clay.addLayout(stride_row)

        lay.addWidget(controls)
        controls.hide()
        self._controls = controls
        lay.addStretch(1)

        self._has_structure = False

    # -- external state -----------------------------------------------------
    def set_state(self, has_structure: bool, attached: bool, filename: str = "",
                  n_frames: int = 0, current_frame: int = 0, playing: bool = False) -> None:
        self._has_structure = has_structure
        self.attach_btn.setEnabled(has_structure and not attached)
        self.attach_btn.setVisible(not attached)
        self.detach_btn.setVisible(attached)
        self._controls.setVisible(attached)

        if not has_structure:
            self.info_label.setText("No structure selected.")
        elif not attached:
            self.info_label.setText("No trajectory attached.")
        else:
            self.info_label.setText(f"Attached: {filename} — {n_frames} frame(s)")

        if attached:
            self.slider.blockSignals(True)
            self.slider.setMaximum(max(0, n_frames - 1))
            self.slider.setValue(current_frame)
            self.slider.blockSignals(False)
            self.frame_label.setText(f"Frame {current_frame} / {max(0, n_frames - 1)}")
            self.play_btn.blockSignals(True)
            self.play_btn.setChecked(playing)
            self.play_btn.setText("Pause" if playing else "Play")
            self.play_btn.blockSignals(False)

    def set_frame(self, current_frame: int, n_frames: int) -> None:
        """Lightweight per-frame update for playback: only the slider position
        and the frame label, skipping the full :meth:`set_state` widget rebuild
        that would otherwise run on every ~20 fps animation tick."""
        last = max(0, n_frames - 1)
        self.slider.blockSignals(True)
        self.slider.setValue(current_frame)
        self.slider.blockSignals(False)
        self.frame_label.setText(f"Frame {current_frame} / {last}")

    # -- internal signal glue ------------------------------------------------
    def _on_play_toggled(self, checked: bool) -> None:
        self.play_btn.setText("Pause" if checked else "Play")
        self.playToggled.emit(checked)

    def _on_slider_moved(self, value: int) -> None:
        self.frameChanged.emit(value)
