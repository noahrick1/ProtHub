"""Geometry refinement panel, in post-Generate-PSF workflow order:

  1. Clashes            -- detect steric overlaps (psfgen's guessed atoms)
  2. Minimize           -- clash-targeted / whole-structure / hydrogen-only
                            CHARMM minimization (one section: all three load
                            the real PSF the same way, they differ only in
                            which atoms are mobile)
  3. Conformational ensemble -- a CHARMM MD burst to check whether the single
                            static pose is representative

Hosted as a guest section inside the System-building tab (system_build_panel.py's
add_geometry_refinement_section) -- everything here needs a real generated
PSF (comp.psf_path), so it lives in the same tab Generate PSF does rather
than a separate pre-topology tab."""
from __future__ import annotations

from typing import List

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prothub.core import tunables as T
from prothub.ui.help_button import HelpButton
from prothub.ui.section import hdr, hrule
from prothub.ui.no_scroll_widgets import (
    NoScrollComboBox,
    NoScrollDoubleSpinBox,
    NoScrollSpinBox,
)

# solvent_environment() return values, also the keys the controller branches on
ENV_VACUUM = "vacuum"
ENV_GB = "gb"
ENV_MEMBRANE = "membrane"


class RefinementPanel(QWidget):
    detectRequested = Signal()
    liveToggled = Signal(bool)
    clearRequested = Signal()
    minimizeRequested = Signal()   # whole-structure minimization (target: the
                                    # selected structure's own clashing residues)
    globalMinimizeRequested = Signal()      # whole-structure minimization, unconditional --
                                             # same as minimizeRequested but without requiring
                                             # any clash to already be detected
    conformerBurstRequested = Signal(int, int, float)   # n_frames, steps_per_frame, pocket_cutoff
    optimizeHydrogensRequested = Signal()   # AMBER hydrogen-only reorientation (heavy atoms frozen)
    solventEnvironmentChanged = Signal(str)  # "vacuum" / "gb" / "membrane" — the controller
                                             # infers a membrane and draws the slab on "membrane"
    editMembraneRequested = Signal()         # opens the membrane-plane dialog

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        # The tab follows the real post-Generate-PSF sequence top to bottom:
        # diagnose the geometry (Clashes) -> fix it (Minimize) -> assess
        # whether the single static pose is representative (Conformational
        # ensemble). "Minimize whole structure" and "Optimize hydrogen
        # positions" are the same CHARMM minimization mechanism as "Minimize
        # clashing atoms" (all three load the real PSF via
        # loop_minimize._load_charmm_system), so they share one section
        # rather than bookending the tab -- what differs is only which atoms
        # are mobile, spelled out in each button's own help.

        # ---- Clashes ----------------------------------------------------
        lay.addWidget(self._header("Clashes"))

        row = QHBoxLayout()
        row.addWidget(QLabel("Overlap tolerance (Å):"))
        self.tol = NoScrollDoubleSpinBox()
        self.tol.setRange(0.0, 3.0)
        self.tol.setSingleStep(0.1)
        self.tol.setValue(T.value("clash.tolerance"))
        row.addWidget(self.tol)
        row.addStretch(1)
        lay.addLayout(row)

        brow = QHBoxLayout()
        self.detect_btn = QPushButton("Detect clashes")
        self.detect_btn.clicked.connect(self.detectRequested)
        self.clear_btn = QPushButton("Clear")
        self.clear_btn.clicked.connect(self.clearRequested)
        brow.addWidget(self.detect_btn)
        brow.addWidget(self.clear_btn)
        lay.addLayout(brow)

        self.live = QCheckBox("Live (re-check after every edit / move)")
        self.live.toggled.connect(self.liveToggled)
        lay.addWidget(self.live)

        self.count = QLabel("—")
        lay.addWidget(self.count)

        self.list = QListWidget()
        lay.addWidget(self.list)

        # ---- Solvent environment (feeds Minimize whole structure + the
        #      Conformational ensemble burst) --------------------------------
        lay.addWidget(hrule())
        lay.addWidget(self._header("Solvent environment",
            "Electrostatic environment for 'Minimize whole structure' and the "
            "Conformational ensemble burst below (not for the targeted 'Minimize "
            "clashing atoms' / 'Optimize hydrogen positions', where vacuum is "
            "fine).\n\n"
            "Vacuum is fastest but lets a large charged surface collapse inward "
            "over a whole-structure pass. Implicit solvent (Generalized Born) "
            "compensates for that. 'Implicit solvent + membrane' additionally "
            "treats a transmembrane region as a low-dielectric slab — the right "
            "environment for relaxing a GPCR, whose lipid-buried exterior plain "
            "GB over-solvates. GB adds roughly 2–4× the runtime of a vacuum pass."))

        self.solvent_env = NoScrollComboBox()
        self.solvent_env.addItem("Vacuum (fastest)", ENV_VACUUM)
        self.solvent_env.addItem("Implicit solvent (GB)", ENV_GB)
        self.solvent_env.addItem("Implicit solvent + membrane", ENV_MEMBRANE)
        self.solvent_env.currentIndexChanged.connect(self._on_solvent_env_changed)
        lay.addWidget(self.solvent_env)

        mrow = QHBoxLayout()
        self.membrane_btn = QPushButton("Membrane…")
        self.membrane_btn.setEnabled(False)
        self.membrane_btn.clicked.connect(self.editMembraneRequested)
        mrow.addWidget(self.membrane_btn)
        mrow.addStretch(1)
        lay.addLayout(mrow)

        self.membrane_summary = QLabel("")
        self.membrane_summary.setWordWrap(True)
        self.membrane_summary.setStyleSheet("color: #9a9ea6; font-style: italic;")
        self.membrane_summary.hide()
        lay.addWidget(self.membrane_summary)

        # ---- Minimize -------------------------------------------------
        lay.addWidget(hrule())
        lay.addWidget(self._header("Minimize"))

        self.minimize_btn = QPushButton("Minimize clashing atoms")
        self.minimize_btn.clicked.connect(self.minimizeRequested)
        lay.addLayout(self._button_row(self.minimize_btn,
            "Relax the selected structure with a short whole-structure "
            "CHARMM minimization (its real generated PSF + toppar "
            "parameters), targeted at wherever a clash is detected — most "
            "useful right after Generate PSF, where newly-guessed hydrogens "
            "(and, for a low-resolution structure, guessed heavy sidechain "
            "atoms) often land in bad positions. Minimizes the whole "
            "structure, not a local shell around each clash, so no new "
            "clashes appear at an artificial region boundary. Re-checks the "
            "structure fresh (independent of Detect clashes above) and does "
            "nothing if none are found. Moves heavy atoms — a real change to "
            "the resolved coordinates, though kept small and bounded."))

        self.minimize_whole_btn = QPushButton("Minimize whole structure")
        self.minimize_whole_btn.clicked.connect(self.globalMinimizeRequested)
        lay.addLayout(self._button_row(self.minimize_whole_btn,
            "The same CHARMM minimization as 'Minimize clashing atoms', run "
            "unconditionally — no clash needs to be detected first. A "
            "general pre-analysis relaxation pass, e.g. before detecting "
            "ligand interactions (Analysis tab), not only for cleaning up "
            "specific overlaps. Moves heavy atoms, same as above."))

        self.optimize_h_btn = QPushButton("Optimize hydrogen positions")
        self.optimize_h_btn.clicked.connect(self.optimizeHydrogensRequested)
        lay.addLayout(self._button_row(self.optimize_h_btn,
            "psfgen places every hydrogen (water H1/H2, polar sidechain H, "
            "etc.) from CHARMM's internal-coordinate table: correct bond "
            "length/angle, but an arbitrary rotation about the parent heavy "
            "atom, with no knowledge of nearby real H-bond "
            "donors/acceptors. This runs a short CHARMM minimization that "
            "freezes every heavy atom (protein, ligand, water oxygens — "
            "everything already resolved) exactly where it is and lets only "
            "the hydrogens relax, so they settle pointing at real nearby "
            "donors/acceptors — improving H-bond/water-bridge geometry for "
            "the Analysis tab's interaction profiler. Changes nothing that "
            "was experimentally resolved (safe to run any time after "
            "Generate PSF); best run last, once heavy atoms have settled."))

        # ---- Conformational ensemble ---------------------------------
        lay.addWidget(hrule())
        lay.addWidget(self._header("Conformational ensemble",
            "Runs a brief real CHARMM molecular-dynamics burst (its real "
            "generated PSF + toppar parameters, plus an OBC2 implicit-"
            "solvent term -- real dynamics, unlike the short minimizations "
            "above, needs some solvent treatment or exposed surface "
            "residues collapse) and saves periodic snapshots as a short "
            "trajectory you can scrub afterward. Run on an already-cleaned "
            "structure, not a raw one. Reports how much the ligand's "
            "pocket-lining residues (if a ligand is selected in the Ligands "
            "list above) or the whole backbone (otherwise) moved from the "
            "starting pose. A pose that barely moves is probably fine to "
            "use as-is; one that moves substantially is a sign the single "
            "static structure may not be representative, and the saved "
            "ensemble may be worth carrying forward instead."))

        # Two rows, not one -- three labeled spinboxes side by side (each
        # label plus field ~90-130px) added up to ~410px, wider than the
        # dock ever comfortably gets and the concrete cause of a horizontal
        # scrollbar appearing the moment this section opened.
        efrow = QHBoxLayout()
        efrow.addWidget(QLabel("Frames:"))
        self.ensemble_n_frames = NoScrollSpinBox()
        self.ensemble_n_frames.setRange(2, 200)
        self.ensemble_n_frames.setValue(T.value("conformers.frames"))
        efrow.addWidget(self.ensemble_n_frames)
        efrow.addWidget(QLabel("Steps/frame:"))
        self.ensemble_steps_per_frame = NoScrollSpinBox()
        self.ensemble_steps_per_frame.setRange(50, 100000)
        self.ensemble_steps_per_frame.setSingleStep(100)
        self.ensemble_steps_per_frame.setValue(T.value("conformers.steps_per_frame"))
        efrow.addWidget(self.ensemble_steps_per_frame)
        efrow.addStretch(1)
        lay.addLayout(efrow)

        efrow2 = QHBoxLayout()
        efrow2.addWidget(QLabel("Pocket cutoff (Å):"))
        self.ensemble_pocket_cutoff = NoScrollDoubleSpinBox()
        self.ensemble_pocket_cutoff.setRange(1.0, 20.0)
        self.ensemble_pocket_cutoff.setSingleStep(0.5)
        self.ensemble_pocket_cutoff.setValue(T.value("conformers.pocket_cutoff"))
        efrow2.addWidget(self.ensemble_pocket_cutoff)
        efrow2.addStretch(1)
        lay.addLayout(efrow2)

        erow = QHBoxLayout()
        self.conformer_burst_btn = QPushButton("Run conformer burst")
        self.conformer_burst_btn.clicked.connect(
            lambda: self.conformerBurstRequested.emit(
                self.ensemble_n_frames.value(), self.ensemble_steps_per_frame.value(),
                self.ensemble_pocket_cutoff.value()))
        erow.addWidget(self.conformer_burst_btn)
        lay.addLayout(erow)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        lay.addStretch(1)

    @staticmethod
    def _header(title: str, help_text: str = "") -> QWidget:
        """A section label in the shared accent/bold type. The panel is a
        page inside System building's "Geometry refinement" collapsible, so
        its three parts are separated by an :func:`hrule` rather than nested
        boxes (see the section module's docstring)."""
        return hdr(title, help_text or None)

    @staticmethod
    def _button_row(button: QPushButton, help_text: str) -> QHBoxLayout:
        """A full-width action button with its own ``?`` popup beside it."""
        hl = QHBoxLayout()
        hl.addWidget(button, 1)
        hl.addWidget(HelpButton(help_text))
        return hl

    def tolerance(self) -> float:
        return float(self.tol.value())

    # -- solvent environment ---------------------------------------------
    def _on_solvent_env_changed(self, *_) -> None:
        env = self.solvent_environment()
        is_mem = env == ENV_MEMBRANE
        self.membrane_btn.setEnabled(is_mem)
        self.membrane_summary.setVisible(is_mem)
        if is_mem and not self.membrane_summary.text():
            self.membrane_summary.setText("inferring membrane plane…")
        self.solventEnvironmentChanged.emit(env)

    def solvent_environment(self) -> str:
        """One of ``ENV_VACUUM`` / ``ENV_GB`` / ``ENV_MEMBRANE``."""
        return self.solvent_env.currentData()

    def set_membrane_summary(self, text: str) -> None:
        self.membrane_summary.setText(text or "membrane plane not set")

    def set_status(self, text: str) -> None:
        self.status.setText(text)

    def set_results(self, clashes: List[dict], n_total: int) -> None:
        if n_total == 0:
            self.count.setText("No clashes ✓")
        elif n_total > len(clashes):
            self.count.setText(f"{n_total} clashes (showing worst {len(clashes)})")
        else:
            self.count.setText(f"{n_total} clash(es)")
        self.list.clear()
        for c in clashes:
            self.list.addItem(f"{c['a']}  ↔  {c['b']}   (overlap {c['overlap']:.2f} Å)")

    def clear_results(self) -> None:
        self.count.setText("—")
        self.list.clear()
