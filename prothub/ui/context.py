"""Shared state every controller reads/writes -- a plain attribute bag, no
behavior of its own (mirrors Component/JobProject's own dataclass-not-
service style). Panels/actions/dock chrome stay owned by MainWindow itself
(each controller gets the ones it needs passed into its own constructor);
this holds only what's genuinely cross-cutting -- the canonical model, the
undo stack, the viewer, and per-session UI state that more than one
controller's methods touch.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Set

from PySide6.QtCore import QSettings

from prothub.core.assembly import Assembly, Component
from prothub.core.hpc_project import JobProject
from prothub.core.history import UndoStack
from prothub.core.selections import SelectionStore


class AppContext:
    def __init__(self):
        # -- canonical model / undo --
        self.asm = Assembly()
        self.stack = UndoStack()
        self.store = SelectionStore()
        self.viewer = None   # set once ViewerWidget exists (MainWindow.__init__)

        # -- session / selection / representation state --
        self._loaded: Set[str] = set()              # names currently in the viewer
        self._reps: Dict[str, list] = {}             # per-structure representations (RepEntry)
        self._rep_counter = 0
        self._current: Optional[str] = None
        self._pbc_box_owner: Optional[str] = None    # structure name owning the drawn PBC box, if any
        self._interactions_owner: Optional[str] = None  # structure owning the drawn interaction lines
        self._active_sels: List[str] = []            # highlighted selection name(s)
        self._pick_name: Optional[str] = None        # interactive click selection's current name
        self._pick_sets: Dict[str, set] = {}         # component -> {atom indices}
        self._axes_on = True                         # global coordinate axes gizmo
        self._diagram_dialogs: list = []              # open InteractionDiagramDialogs

        # -- normal-mode analysis (Analysis > Flexibility) state --
        self._nm_result = None                        # last normal_modes.NormalModeResult
        self._nm_result_for = None                    # (component name, atom count) it was computed for
        self._nm_transition = None                    # last normal_modes.TransitionResult
        self._nm_transition_ref: Optional[str] = None  # component name it was computed against
        self._nm_anim_timer = None                    # live mode-animation QTimer
        self._nm_anim_state: Optional[dict] = None
        self._nm_dialogs: list = []                   # open NmaAnalysisDialogs
        self._nm_mobility_backup: Optional[dict] = None  # colour-by-mobility restore state
        self._nm_last_frames = None                   # last generated ensemble, for "Save ensemble"

        # -- structure-repair / refinement state --
        self._clash_live = False                     # re-detect clashes on edits
        self._membrane_model = None                   # implicit_membrane.MembraneModel for the whole-
        self._membrane_model_for = None               # structure minimize / burst; (name, atom count)
        self._min_busy = False                        # a refinement is running
        self._min_cancel = False                      # cancellation requested
        self._conformer_timer = None                  # live conformer-burst animation (QTimer)
        self._conformer_state: Optional[dict] = None
        self._scan_gaps: list = []                     # last scan's Gap objects
        self._gap_points: dict = {}                    # gap identity -> marker position
        self._fusion_holes: list = []                   # last scan's construct.FusionHole objects

        # -- trajectory playback --
        self._traj_timer = None                        # trajectory playback animation (QTimer)
        self._traj_state: Optional[dict] = None
        self._traj_frame: Dict[str, int] = {}           # component name -> last-displayed frame
        self._traj_stride: int = 1

        # -- system-building (topology/chemistry) state --
        self._metal_universe_id: Optional[int] = None
        self._protonation_universe_id: Optional[int] = None
        self._disulfide_universe_id: Optional[int] = None
        self._alias_universe_id: Optional[int] = None
        self._resname_aliases: dict = {}
        self._pending_ambiguous: dict = {}   # short truncated name -> [candidate full names]

        # -- analysis state --
        self._last_interaction_result = None

        # -- simulation setup (NAMD/HPC) state --
        self._job_project = JobProject()
        self._last_psf: Optional[Path] = None
        self._last_pdb: Optional[Path] = None
        self._last_comp: Optional[Component] = None   # live source for _last_pdb, so
                                                        # _sim_set_structure can re-export
                                                        # current beta/occupancy edits
        self._job_local_proc = None                    # subprocess.Popen | None
        self._job_local_log_path: Optional[Path] = None
        self._job_local_log_pos: int = 0
        self._job_local_dest: Optional[Path] = None    # dir the tracked local run writes to
        self._job_local_timer = None                    # QTimer

        # QSettings needs an org/app name to have a home -- set on QApplication
        # too (app.py, and defensively in MainWindow.__init__ for tests that
        # construct MainWindow() directly), so this never falls back to an
        # unset-name warning/location.
        self._settings = QSettings()
