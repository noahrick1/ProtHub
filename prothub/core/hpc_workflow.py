"""Renders the small NAMD "workflow" shell script from a JobProject. This is
pure string templating — no filesystem access, no NAMD .conf templating or
restart logic of its own. All of that lives in the vendored
02_Simulation_Setup/00_generate_setup.sh engine; this module's only job is
to emit the small per-project script that sources it.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Tuple

from prothub.core.hpc_project import JobProject, stage_number, validate_project
from prothub.core import presets as PRESETS

# Above this many bulk-solvent atoms, a structure is treated as an already-
# solvated system rather than a bare solute. Crystallographic waters rarely
# exceed a few hundred atoms even in heavily-hydrated PDB entries; an
# explicit-solvent box has thousands. 1500 (~500 TIP3 waters) sits safely
# between the two regimes.
_BULK_WATER_ATOMS = 1500


@dataclass
class WorkflowResult:
    ok: bool
    script_text: str = ""
    warnings: List[str] = field(default_factory=list)
    error: str = ""


def generate_workflow_script(project: JobProject) -> WorkflowResult:
    """Render the workflow .sh file content for `project`. Runs
    validate_project() first; never raises."""
    problems = validate_project(project)
    if problems:
        return WorkflowResult(False, error="; ".join(problems))

    lines: List[str] = []
    lines.append("#!/bin/bash")
    lines.append('MCDIR="../.."')
    lines.append("MAINDIR=$( pwd )")
    lines.append(f"simname={project.simname}")
    lines.append("")
    lines.append('pardir="../../parameters"')
    lines.append("")
    lines.append('paramslist=( "${pardir}/*.prm")')
    lines.append(f'inputfiles="../../input/{project.psf_path.stem}"')
    # The engine's own default_settings() sets FEP_pdb/FEP_psf/FEP_alchfile
    # from $inputfiles too, but it runs before this script is sourced (see
    # main()'s "default_settings; source $1" ordering), so $inputfiles is
    # still empty at that point and those three end up permanently stuck at
    # ".pdb"/".psf"/".pdb" -- re-set them here, now that inputfiles is known.
    lines.append('FEP_pdb="${inputfiles}.pdb"')
    lines.append('FEP_psf="${inputfiles}.psf"')
    lines.append('FEP_alchfile="${inputfiles}.pdb"')
    lines.append("")
    lines.append("")
    for key, value in project.general_overrides.items():
        lines.append(f"{key}={value}")
    xpbc, ypbc, zpbc = project.box_dims
    lines.append(f"xpbc={xpbc:g}")
    lines.append(f"ypbc={ypbc:g}")
    lines.append(f"zpbc={zpbc:g}")
    lines.append("")
    lines.append("")
    lines.append("#Bash procedure defining how the run is executed.")
    lines.append("simproc () {")
    for i, stage in enumerate(project.stages):
        for key, value in stage.overrides.items():
            lines.append(f"    {key}={value}")
        lines.append(
            f'    {stage.kind} "{stage_number(i)}" "{stage.inputtype}" {stage.numsteps}'
        )
        lines.append("")
    lines.append("}")
    lines.append("")

    return WorkflowResult(True, script_text="\n".join(lines))


def box_dims_from_universe(universe, padding: float = 0.0) -> Tuple[float, float, float]:
    """A convenience estimate for the optional "estimate from structure"
    button — box dimensions otherwise remain a manual field, since an
    automatic estimate can't be trusted for every possible input structure.
    Uses the bare atom-position bounding box, not universe.dimensions/CRYST1,
    since psfgen-built structures commonly carry a degenerate CRYST1.
    `padding` is added on each side of every axis — but only for a bare
    solute. If the structure already carries bulk solvent (an
    explicit-solvent box built by a solvation tool), its bounding box already
    *is* the intended box size, so padding on top of that would double-count
    the water shell and inflate the estimate."""
    positions = universe.atoms.positions
    extent = positions.max(axis=0) - positions.min(axis=0)
    if PRESETS.water_drop(universe).size > _BULK_WATER_ATOMS:
        return tuple(extent.tolist())
    x, y, z = (extent + 2 * padding).tolist()
    return (x, y, z)
