"""Generates a small bash loop chaining ``gmx grompp`` + ``gmx mdrun``
across a GROMACS project's stages, each stage's own ``.gro``/``.cpt``
feeding the next -- mirrors
:func:`prothub.core.hpc_workflow.generate_workflow_script`'s own per-stage-
chaining shape, but ``gmx``'s own CLI is already the complete tool here (no
vendored engine directory the way NAMD's ``00_generate_setup.sh`` needs).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional

from . import mdp as MDP


@dataclass
class WorkflowResult:
    ok: bool
    script: str = ""
    error: str = ""


def generate_gromacs_workflow(top_name: str, gro_name: str,
                              stages: List[MDP.GromacsStageSpec],
                              general_overrides: Optional[Dict[str, str]] = None) -> WorkflowResult:
    """Pure string templating -- no filesystem/subprocess access, same
    "generate the text, the caller writes/stages it" split as
    :func:`prothub.core.hpc_workflow.generate_workflow_script`.

    A stage's own ``.cpt`` is only passed on via ``-t`` to the *next* stage
    when that next stage's effective ``continuation`` value (see
    ``MDP.effective_mdp_values``) is ``"yes"`` -- standard GROMACS practice
    chains velocity/thermostat state from NVT into NPT and onward, but not
    from minimization into NVT (which generates fresh velocities,
    ``gen-vel = yes``) -- not a blanket "every stage after the first"
    rule, which would pass a checkpoint state that stage never asked to
    continue from. Never raises."""
    if not stages:
        return WorkflowResult(False, error="No simulation stages configured.")
    lines = ["#!/usr/bin/env bash", "set -euo pipefail", ""]
    prev_gro = gro_name
    prev_cpt = None
    for stage in stages:
        continues = MDP.effective_mdp_values(stage, general_overrides).get("continuation") == "yes"
        tpr = f"{stage.name}.tpr"
        grompp = (f"gmx grompp -f {stage.name}.mdp -c {prev_gro} -p {top_name} -o {tpr}"
                 + (f" -t {prev_cpt}" if continues and prev_cpt else ""))
        lines.append(grompp)
        lines.append(f"gmx mdrun -deffnm {stage.name}")
        lines.append("")
        prev_gro = f"{stage.name}.gro"
        prev_cpt = f"{stage.name}.cpt"
    return WorkflowResult(True, script="\n".join(lines) + "\n")
