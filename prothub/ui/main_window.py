"""Main window: canonical model + undo/redo + viewer + prune panels."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Set

import numpy as np

from PySide6.QtCore import QCoreApplication, Qt, QSettings
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QDialog,
    QDockWidget,
    QFrame,
    QLabel,
    QMainWindow,
    QMenu,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QStackedWidget,
    QTabBar,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from . import recent_items as RM
from .context import AppContext
from .controllers.analysis_controller import AnalysisController
from .controllers.normal_modes_controller import NormalModesController
from .controllers.hpc_controller import HpcController
from .controllers.session_controller import SessionController
from .controllers.structure_repair_controller import StructureRepairController
from .controllers.system_build_controller import SystemBuildController
from .controllers.transform_controller import TransformController
from prothub.core import align as AL
from prothub.core import altlocs as ALT
from prothub.core import bonds as B
from prothub.core import solvent as SOL
from prothub.core import construct as CON
from prothub.core import pdb_header as PH
from prothub.core import structure_report as SR
from prothub.core import selections as S
from prothub.core.merge import build_merge_command
from prothub.core import transforms as T
from prothub.core import interactions as INT
from prothub.builds.charmm import psfbuilder as PB
from prothub.core.history import UndoStack
from prothub.core.presets import PRESETS
from prothub.core.selections import SelectionStore
from prothub.ui.altloc_dialog import AltlocDialog
from prothub.ui.solvent_dialog import SolventDialog
from prothub.ui.panels.model_panels import StructurePanel
from prothub.ui.panels.align_panel import AlignPanel
from prothub.ui.panels.analysis_panel import AnalysisPanel
from prothub.ui.panels.refinement_panel import RefinementPanel
from prothub.ui.panels.system_build_panel import SystemBuildPanel
from prothub.ui.panels.modeling_panel import ModelingPanel
from prothub.ui.panels.representation_panel import RepresentationPanel
from prothub.ui.panels.selection_panel import SelectionPanel
from prothub.ui.panels.jobs_panel import JobsPanel
from prothub.ui.panels.trajectory_panel import TrajectoryPanel
from prothub.ui.panels.transform_panel import TransformPanel
from prothub.ui.panels.waterbox_panel import WaterboxPanel
from prothub.viewer.representations import default_reps
from prothub.viewer.viewer_widget import ViewerWidget
from prothub.ui.interaction_diagram_dialog import InteractionDiagramDialog

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
# Å. Past this a refinement has stopped producing a molecule -- the PDB writer
# refuses coordinates outside -1000..9999.999, and NGL sizes its buffers from
# the structure's extent -- so the frame is dropped rather than committed.
_MAX_STRUCTURE_COORD = 1.0e4


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("ProtHub")
        self.resize(1440, 900)

        # Defensive: QSettings needs an org/app name to have a home. app.py sets
        # these on QApplication too, but tests construct MainWindow() directly
        # without going through app.py's main() — set them here too (idempotent)
        # so QSettings() never falls back to an unset-name warning/location.
        QCoreApplication.setOrganizationName("ProtHub")
        QCoreApplication.setApplicationName("ProtHub")

        # -- shared state (model, undo stack, viewer, cross-controller session
        # state) -- see context.AppContext for the full field list --
        self.ctx = AppContext()
        self.ctx._axes_on = self.ctx._settings.value("viewer/show_axes", True, type=bool)
        # Every controller constructed below (in _make_panels) registers
        # itself here -- see __getattr__.
        self._controllers = []

        # -- viewer --
        self.ctx.viewer = ViewerWidget(self)
        self.setCentralWidget(self.ctx.viewer)

        self._make_panels()   # constructs session_ctl partway through, see there
        self._make_actions()
        self.session_ctl.finish_startup()   # needs undo_act/redo_act, just built above
        self._had_saved_geometry = False
        self._restore_window_state()
        self.statusBar().showMessage("Loading viewer…")

    # ================================================================= UI
    def _make_panels(self) -> None:
        # ===== Left docks: Structures (+ pick readout) and Selections =====
        self.structure_panel = StructurePanel()
        struct_dock = self._dock("Structures", self.structure_panel, Qt.LeftDockWidgetArea)

        self.traj_panel = TrajectoryPanel()
        traj_dock = self._dock("Trajectory", self.traj_panel, Qt.LeftDockWidgetArea)
        self.tabifyDockWidget(struct_dock, traj_dock)
        struct_dock.raise_()   # Structures selected by default, not Trajectory (the
                                # tabifyDockWidget call above would otherwise leave the
                                # second/last-added dock -- Trajectory -- on top)
        # Same as the Selections/Representations tabs below: the tab strip
        # already names each dock, so drop the per-dock title bar that would
        # repeat it right underneath.
        struct_dock.setTitleBarWidget(QWidget())
        traj_dock.setTitleBarWidget(QWidget())

        self.selection_panel = SelectionPanel()
        # Dock the panel directly (no outer scroll) so it stays fixed and only its
        # selection list scrolls.
        sel_dock = self._dock("Selections", self.selection_panel,
                              Qt.LeftDockWidgetArea, scroll=False)

        # Picked-atom readout pinned to the bottom of the left column
        self.pick_view = QPlainTextEdit()
        self.pick_view.setReadOnly(True)
        # ~16 lines (SessionController._describe_picked_atom's full row count,
        # when every optional field -- altLoc, record, segid, ...  -- happens
        # to be present at once) at the default font's 17px line spacing,
        # plus margins, comfortably fits in 300px without scrolling.
        self.pick_view.setMaximumHeight(300)
        self.pick_view.setMinimumWidth(255)
        pick_dock = QDockWidget("Picked atom", self)
        pick_dock.setObjectName("dock:Picked atom")
        pick_dock.setWidget(self.pick_view)
        self.splitDockWidget(sel_dock, pick_dock, Qt.Vertical)
        # splitDockWidget's own default split would otherwise leave this
        # dock far short of its 300px maximumHeight (Qt sizes new docks from
        # their sizeHint, not their max). A request past the ceiling clamps
        # to it; a request of exactly the ceiling does not. Only matters on
        # a first launch -- _restore_window_state() overrides it from then on.
        self.resizeDocks([pick_dock], [1000], Qt.Vertical)

        # Representations panel — its own dock, tabbed alongside Selections.
        self.rep_panel = RepresentationPanel()
        rep_dock = self._dock("Representations", self.rep_panel,
                              Qt.LeftDockWidgetArea, scroll=False)
        self.tabifyDockWidget(sel_dock, rep_dock)
        # Show the Selections/Representations tabs above their panel, not below.
        self.setTabPosition(Qt.LeftDockWidgetArea, QTabWidget.TabPosition.North)
        # The tab strip already names each dock, so hide the redundant per-dock
        # title bar that would otherwise repeat "Selections"/"Representations".
        sel_dock.setTitleBarWidget(QWidget())
        rep_dock.setTitleBarWidget(QWidget())
        sel_dock.raise_()

        # SessionController owns the canonical model, undo/redo, viewer sync,
        # picking, and the four panels just built above. Constructed here
        # (partway through _make_panels(), not after it returns) because the
        # tool panels built below wire some of their own signals straight to
        # this controller's methods (e.g. system_build_panel's ligandSelectionChanged
        # -> _highlight_ligands) and need it to already exist; its own
        # undo_act/redo_act wiring is finished later, once _make_actions()
        # has built those (see finish_startup(), called from __init__).
        self.session_ctl = SessionController(
            self.ctx, self, self.structure_panel, self.traj_panel,
            self.selection_panel, self.rep_panel, self.pick_view)
        self._controllers.append(self.session_ctl)

        # ===== Tool panels, shown one at a time in the right container =====
        self.transform_panel = TransformPanel()
        self.align_panel = AlignPanel()
        self.transform_panel.add_align_section(self.align_panel)   # Align is a section
                                                                    # of the Transform
                                                                    # tab, not its own tab
        self.transform_ctl = TransformController(
            self.ctx, self, self.transform_panel, self.align_panel)
        self._controllers.append(self.transform_ctl)

        self.refinement_panel = RefinementPanel()
        self.waterbox_panel = WaterboxPanel()

        self.modeling_panel = ModelingPanel()
        self.structure_repair_ctl = StructureRepairController(
            self.ctx, self, self.modeling_panel, self.waterbox_panel)
        self._controllers.append(self.structure_repair_ctl)

        self.system_build_panel = SystemBuildPanel()
        self.system_build_ctl = SystemBuildController(
            self.ctx, self, self.system_build_panel, self.refinement_panel)
        self._controllers.append(self.system_build_ctl)

        self.analysis_panel = AnalysisPanel(interaction_types=INT._DEFAULT_INTERACTIONS)
        self.analysis_ctl = AnalysisController(self.ctx, self, self.analysis_panel)
        self._controllers.append(self.analysis_ctl)
        self.normal_modes_ctl = NormalModesController(self.ctx, self, self.analysis_panel)
        self._controllers.append(self.normal_modes_ctl)

        self.jobs_panel = JobsPanel()
        self.hpc_ctl = HpcController(self.ctx, self, self.jobs_panel)
        self._controllers.append(self.hpc_ctl)

        # Right container (the "tool bar" the top tabs load into) + its tab selector.
        self.tool_stack = QStackedWidget()
        # Simulation Setup's General Settings fields need at least this much
        # room — e.g. GENERAL_tclbcscript's default path needs ~280px on its
        # own, and QFormLayout only stretches a field to whatever room the
        # row already has rather than growing the panel to fit long values.
        self.tool_stack.setMinimumWidth(340)
        self.tool_tabbar = QTabBar()
        self.tool_tabbar.setExpanding(False)
        self.tool_tabbar.setDrawBase(False)
        for title, panel in (("Transform", self.transform_panel),
                             ("Modeling", self.modeling_panel),
                             ("System building", self.system_build_panel),
                             ("Jobs", self.jobs_panel),
                             ("Analysis", self.analysis_panel)):
            self.tool_tabbar.addTab(title)
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setFrameShape(QFrame.NoFrame)
            scroll.setWidget(panel)
            self.tool_stack.addWidget(scroll)
        self.tool_tabbar.currentChanged.connect(self.tool_stack.setCurrentIndex)
        # The Analysis tab has no manual "scan for ligands" step -- it fills
        # its ligand list from the active structure whenever it's brought to
        # the front (the controller no-ops when its list is already current).
        self.tool_tabbar.currentChanged.connect(
            lambda _i: self.analysis_ctl._autoload_ligands())
        self.tool_tabbar.currentChanged.connect(
            lambda _i: self.normal_modes_ctl._refresh())
        # Same idea for the Modeling tab's Hydration and Membrane sections:
        # clear their stale markers/overlays whenever the outer tab changes
        # away, not just when the section itself is collapsed
        # (structure_repair_ctl also hooks each section's own toggled signal
        # directly for that).
        self.tool_tabbar.currentChanged.connect(
            lambda _i: self.structure_repair_ctl._on_hydration_section_toggled())
        self.tool_tabbar.currentChanged.connect(
            lambda _i: self.structure_repair_ctl._on_membrane_section_toggled())

        self.tool_dock = QDockWidget("Tools", self)
        self.tool_dock.setObjectName("dock:Tools")
        self.tool_dock.setWidget(self.tool_stack)
        self.addDockWidget(Qt.RightDockWidgetArea, self.tool_dock)
        self._refresh_pool_status()

    def _dock(self, title: str, widget: QWidget, area, scroll: bool = True) -> QDockWidget:
        # scroll=True wraps the panel so tall content scrolls instead of clipping.
        # scroll=False docks the panel directly (fixed), leaving any inner list to
        # scroll on its own.
        widget.setMinimumWidth(255)
        if scroll:
            content: QWidget = QScrollArea()
            content.setWidgetResizable(True)
            content.setFrameShape(QFrame.NoFrame)
            content.setWidget(widget)
        else:
            content = widget
        d = QDockWidget(title, self)
        d.setObjectName(f"dock:{title}")   # required for saveState / restoreState
        d.setWidget(content)
        self.addDockWidget(area, d)
        return d

    def _attach_recent_menu(self, tb, action, key: str, on_pick, noun: str, label=None) -> None:
        """Turns ``action``'s own toolbar button into a split button: the
        main part still triggers ``action`` itself (unchanged), and a
        dropdown arrow lists recently used ``key`` entries (recent_items.py,
        newest first), each re-opening it via ``on_pick(value)``, plus a
        "Clear recent" entry. Rebuilt every time it's opened so a load made
        since the last click shows up without needing a restart."""
        btn = tb.widgetForAction(action)
        btn.setPopupMode(QToolButton.MenuButtonPopup)
        menu = QMenu(btn)
        menu.setToolTipsVisible(True)

        def populate() -> None:
            menu.clear()
            items = RM.recent(key)
            if not items:
                placeholder = menu.addAction(f"(no recent {noun})")
                placeholder.setEnabled(False)
                return
            for item in items:
                entry = menu.addAction(label(item) if label else item)
                entry.setToolTip(item)
                entry.triggered.connect(lambda checked=False, v=item: on_pick(v))
            menu.addSeparator()
            clear_act = menu.addAction(f"Clear recent {noun}")
            clear_act.triggered.connect(lambda: RM.clear_recent(key))

        menu.aboutToShow.connect(populate)
        btn.setMenu(menu)

    def _make_actions(self) -> None:
        tb = self.addToolBar("Main")
        tb.setObjectName("toolbar:Main")
        tb.setMovable(False)

        open_act = QAction("Open…", self)
        open_act.setShortcut(QKeySequence.Open)
        open_act.triggered.connect(self.open_file)
        tb.addAction(open_act)
        self._attach_recent_menu(tb, open_act, "files", self.session_ctl.open_recent_file,
                                  "files", label=lambda v: Path(v).name)

        load_pdb_id_act = QAction("Load from PDB ID…", self)
        load_pdb_id_act.setToolTip(
            "Fetch a structure straight from RCSB by its 4-character PDB ID, "
            "alongside its SIFTS-derived UniProt alignment metadata (cached "
            "under ~/.config/prothub/rcsb_cache/) -- additive to loading a "
            "local file, never a requirement.")
        load_pdb_id_act.triggered.connect(self.load_from_pdb_id)
        tb.addAction(load_pdb_id_act)
        self._attach_recent_menu(tb, load_pdb_id_act, "pdb_ids",
                                  self.session_ctl.fetch_and_load_pdb_id, "PDB IDs")

        self.settings_act = QAction("Settings…", self)
        self.settings_act.setShortcut(QKeySequence.Preferences)   # Ctrl+, — unused elsewhere
        self.settings_act.setToolTip("Preferences: tools, viewer, algorithm defaults, layout.")
        self.settings_act.triggered.connect(self._open_settings)
        tb.addAction(self.settings_act)

        # "Attach PSF…" / "Attach trajectory…" are per-structure — right-click a
        # row in the Structures list (model_panels.StructurePanel._context_menu).

        clear_act = QAction("Clear all", self)
        clear_act.triggered.connect(self.clear_all)
        tb.addAction(clear_act)

        tb.addSeparator()
        self.undo_act = QAction("Undo", self)
        self.undo_act.setShortcut(QKeySequence.Undo)
        self.undo_act.triggered.connect(self._undo)
        tb.addAction(self.undo_act)
        self.redo_act = QAction("Redo", self)
        self.redo_act.setShortcut(QKeySequence.Redo)
        self.redo_act.triggered.connect(self._redo)
        tb.addAction(self.redo_act)

        tb.addSeparator()
        merge_act = QAction("Merge all", self)
        merge_act.setToolTip("Merge every loaded structure into a new one (originals kept)")
        merge_act.triggered.connect(self._on_merge_all)
        tb.addAction(merge_act)
        merge_sel_act = QAction("Merge selected", self)
        merge_sel_act.setToolTip("Merge the checked (visible) structures into a new one (originals kept)")
        merge_sel_act.triggered.connect(self._on_merge_selected)
        tb.addAction(merge_sel_act)
        # Generate PSF… lives in the System-building tab itself (system_build_panel's
        # own "Generate PSF…" button) — no separate toolbar action needed.

        # Pin "Export structure" to the toolbar's far right (top-right corner
        # of the window) via an expanding spacer, styled green so the app's
        # single "I'm done, get my files out" action stands out from the
        # rest of the toolbar.
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred)
        tb.addWidget(spacer)
        self.export_btn = QPushButton("Export structure…")
        self.export_btn.setToolTip(
            "Export the selected structure's PDB — plus its attached PSF, if "
            "it has one (from Generate PSF/Solvate/Ionize, or 'Attach PSF…').")
        self.export_btn.setShortcut(QKeySequence.Save)
        self.export_btn.setStyleSheet(
            "QPushButton { background-color: #2ea043; color: white; "
            "font-weight: bold; padding: 4px 10px; border-radius: 4px; } "
            "QPushButton:hover { background-color: #2c974b; } "
            "QPushButton:pressed { background-color: #298e46; }")
        self.export_btn.clicked.connect(self._on_export_structure)
        tb.addWidget(self.export_btn)

        # Second toolbar row: the tool selector tabs (load a tool into the right
        # panel). New tools are added as tabs in _make_panels.
        self.addToolBarBreak()
        tools_tb = self.addToolBar("Tools")
        tools_tb.setObjectName("toolbar:Tools")
        tools_tb.setMovable(False)
        tools_tb.addWidget(QLabel("  Tools: "))
        tools_tb.addWidget(self.tool_tabbar)
        self.tool_tabbar.currentChanged.connect(
            lambda i: self.tool_dock.setWindowTitle(self.tool_tabbar.tabText(i)))
        self.tool_dock.setWindowTitle(
            self.tool_tabbar.tabText(self.tool_tabbar.currentIndex()))

    def _open_settings(self) -> None:
        from prothub.ui.settings_dialog import SettingsDialog
        SettingsDialog(self).exec()

    # -- window geometry / dock layout ---------------------------------------
    def _restore_window_state(self) -> None:
        s = self.ctx._settings
        if not s.value("window/restore_layout", True, type=bool):
            return
        geo, st = s.value("window/geometry"), s.value("window/state")
        if geo and st:
            self.restoreGeometry(geo)
            self.restoreState(st)
            self._had_saved_geometry = True

    def _save_window_state(self) -> None:
        s = self.ctx._settings
        if s.value("window/restore_layout", True, type=bool):
            s.setValue("window/geometry", self.saveGeometry())
            s.setValue("window/state", self.saveState())

    def _apply_default_layout(self) -> None:
        self.ctx._settings.remove("window/geometry")
        self.ctx._settings.remove("window/state")
        self.resize(1440, 900)

    def __getattr__(self, name: str):
        """Forward to whichever extracted controller has this, for anything
        not found here directly.

        Transitional scaffolding for Phase 2's incremental controller
        extraction: each controller built so far (self._controllers, in
        construction order) owns real behavior that code not yet split into
        its own controller -- plus every external caller, including tests,
        which exercise many of these methods directly as a verification API
        -- still reaches through MainWindow. __getattr__ only ever runs when
        normal attribute lookup already failed, so this never shadows
        anything MainWindow (or a not-yet-extracted method living here)
        actually defines. Remove once every controller has been extracted
        and nothing outside the controllers themselves needs this path
        anymore.
        """
        for ctl in self.__dict__.get("_controllers", ()):
            if hasattr(ctl, name):
                return getattr(ctl, name)
        raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")

    def closeEvent(self, event) -> None:
        # Qt calls this on the QMainWindow itself, so it can't move into
        # HpcController the way every other handler in this file has --
        # see HpcController.close_resources for the actual logic.
        self._save_window_state()
        self.hpc_ctl.close_resources()
        super().closeEvent(event)
