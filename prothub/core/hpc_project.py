"""Qt-free data model for a NAMD Simulation Setup project: an ordered list of
stages plus the project-level settings needed to render the workflow script
(see hpc_workflow.py).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from prothub.core.hpc_defaults import INPUT_TYPES, STAGE_KINDS


@dataclass
class StageSpec:
    """One simproc() stage call. `overrides` values are already shell-ready RHS
    text (e.g. '"on"' vs "4") — see hpc_defaults' widget_kind convention; this
    dataclass itself doesn't care how the text was produced."""
    kind: str
    inputtype: str
    numsteps: int
    overrides: Dict[str, str] = field(default_factory=dict)
    label: str = ""     # UI-only note, never emitted to the generated script


@dataclass
class JobProject:
    simname: str = ""
    psf_path: Optional[Path] = None
    pdb_path: Optional[Path] = None
    parameter_files: List[Path] = field(default_factory=list)
    box_dims: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    general_overrides: Dict[str, str] = field(default_factory=dict)
    stages: List[StageSpec] = field(default_factory=list)
    cluster_target: str = ""        # name of a saved ClusterTarget preset
    # True when the staged folder is only exported (never launched by ProtHub):
    # its cluster script then calls the user's own NAMD directly instead of
    # running inside the NAMD container image (see namd_jobkind._plan_stage).
    bare_host: bool = False


def stage_number(index: int) -> str:
    """Zero-padded two-digit stage number from list position: 0 -> '01'.
    Never stored on StageSpec itself, so reordering the stage list can't
    desync a stored number from the stage's actual position."""
    return f"{index + 1:02d}"


def validate_project(project: JobProject) -> List[str]:
    """Human-readable list of problems with `project` ([] means OK). Never
    raises — pure validation, used both by the UI (enable/disable buttons) and
    by hpc_workflow/hpc_engine as a guard before generating/staging anything."""
    problems: List[str] = []

    if not project.simname.strip():
        problems.append("Simulation name is not set.")

    if project.psf_path is None or project.pdb_path is None:
        problems.append("PSF and PDB files are not set.")
    elif not project.psf_path.exists():
        problems.append(f"PSF file does not exist: {project.psf_path}")
    elif not project.pdb_path.exists():
        problems.append(f"PDB file does not exist: {project.pdb_path}")
    elif project.psf_path.stem != project.pdb_path.stem:
        problems.append(
            "PSF and PDB must share the same filename stem (the generated "
            f"workflow script derives 'inputfiles' from one shared stem): "
            f"{project.psf_path.name} vs {project.pdb_path.name}"
        )

    if not project.parameter_files:
        problems.append("No parameter (.prm) files selected.")

    if not project.stages:
        problems.append("No simulation stages configured.")
    else:
        for i, stage in enumerate(project.stages):
            if stage.kind not in STAGE_KINDS:
                problems.append(f"Stage {i + 1}: unknown kind '{stage.kind}'.")
            if stage.inputtype not in INPUT_TYPES:
                problems.append(f"Stage {i + 1}: unknown inputtype '{stage.inputtype}'.")
            if stage.numsteps <= 0:
                problems.append(f"Stage {i + 1}: numsteps must be positive.")

    if not all(d > 0 for d in project.box_dims):
        problems.append("Box dimensions (xpbc/ypbc/zpbc) must all be positive.")

    if not project.cluster_target.strip():
        problems.append("No cluster target selected.")

    return problems
