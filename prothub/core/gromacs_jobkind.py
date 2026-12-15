"""GROMACS, as a container-backed HPC job kind -- shaped like
boltz2_jobkind.py (a real tool, its own project dataclass, fully
container-backed) rather than namd_jobkind.py's bind-mounted-vendor-tree
shape, since GROMACS needs no vendored engine directory at all: ``gmx``'s
own CLI inside the image is already the complete tool.

Consumes an already-prepared :mod:`prothub.builds.gromacsprep` output (a
``.top``/``.gro`` pair plus one ``.mdp`` per stage, typically loaded back
from a saved :class:`prothub.core.sim_prepare.SimInputBundle`) -- this
module owns nothing about *how* that pair was produced, only how to stage
and run it.

Multi-node MPI is explicitly out of scope for this first cut (a real
multi-node run needs a ``gmx_mpi`` build and a whole-container ``mpirun``
launch coordinated across nodes, neither of which this implements) --
:func:`_plan_stage` rejects a ``ClusterTarget`` with
``exec_style == "multi_node_mpi"`` outright, with a clear error, rather
than silently staging something that would run (at best) as an
uncoordinated single-node job. ``single_node`` (GROMACS's own thread-MPI,
its default for one node) and ``gpu`` are both supported, the same way
NAMD's own two non-MPI exec styles are.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from . import container_jobkind as CJ
from . import hpc_jobkind as JK

# Curated, pinned image ref -- never free-typed (see container_jobkind.py's
# own module docstring for why). One image, both a CPU-only and a CUDA-
# enabled gmx build baked in side by side (see containers/gromacs/Dockerfile)
# -- which one actually runs is an entrypoint.sh runtime switch
# (GROMACS_VARIANT, below), not a second image to pull/pin, mirroring
# namd_jobkind.NAMD_IMAGE_REF/NAMD_VARIANT exactly.
GROMACS_IMAGE_REF = "ghcr.io/noahrick1/prothub-gromacs:latest"


@dataclass
class GromacsProject:
    simname: str = ""
    top_path: Optional[Path] = None
    gro_path: Optional[Path] = None
    mdp_paths: Dict[str, Path] = field(default_factory=dict)   # stage name -> .mdp path, run order
    cluster_target: str = ""


def _available() -> Tuple[bool, str]:
    return True, ""  # container availability is a run-time concern (apptainer/singularity on
                      # the target), resolved inside the generated script itself, same as
                      # every other container-backed kind.


def validate_project(project: GromacsProject) -> List[str]:
    problems: List[str] = []
    if not project.simname.strip():
        problems.append("Simulation name is not set.")
    if project.top_path is None or project.gro_path is None:
        problems.append("Topology (.top) and coordinate (.gro) files are not set.")
    else:
        if not project.top_path.exists():
            problems.append(f"Topology file does not exist: {project.top_path}")
        if not project.gro_path.exists():
            problems.append(f"Coordinate file does not exist: {project.gro_path}")
    if not project.mdp_paths:
        problems.append("No simulation stages (.mdp files) configured.")
    else:
        for name, path in project.mdp_paths.items():
            if not path.exists():
                problems.append(f"Stage '{name}': .mdp file does not exist: {path}")
    if not project.cluster_target.strip():
        problems.append("No cluster target selected.")
    return problems


@dataclass
class _WorkflowResult:
    ok: bool
    script: str = ""
    error: str = ""


def _mdp_continuation(mdp_path: Path) -> bool:
    """Whether this stage's own rendered ``.mdp`` sets ``continuation = yes``
    -- read directly from the file on disk (the single source of truth for
    what this stage will actually run with), not re-derived from a
    :class:`prothub.builds.gromacsprep.mdp.GromacsStageSpec` object, which no
    longer exists by job-submission time: ``project.mdp_paths`` here are
    final, already-rendered files, typically loaded back from a saved
    ``SimInputBundle`` in a later session than the one that prepared them."""
    try:
        text = mdp_path.read_text()
    except OSError:
        return False
    for line in text.splitlines():
        stripped = line.strip()
        if "=" in stripped and stripped.split("=", 1)[0].strip().lower() == "continuation":
            return stripped.split("=", 1)[1].strip().lower() == "yes"
    return False


def _generate_workflow_script(project: GromacsProject) -> _WorkflowResult:
    """Chains ``gmx grompp`` + ``gmx mdrun`` across ``project.mdp_paths``'
    stages, in insertion order -- same per-stage ``-t`` checkpoint-chaining
    logic as :func:`prothub.builds.gromacsprep.workflow.generate_gromacs_workflow`
    (continue only when the *next* stage's own effective ``continuation``
    is ``yes``), just reading that flag back out of each already-rendered
    ``.mdp`` file (see :func:`_mdp_continuation`) instead of taking fresh
    ``GromacsStageSpec`` objects, which this layer never has. Never raises."""
    if not project.mdp_paths:
        return _WorkflowResult(False, error="No simulation stages configured.")
    lines = ["#!/usr/bin/env bash", "set -euo pipefail", ""]
    prev_gro = "system.gro"
    prev_cpt = None
    for name, mdp_path in project.mdp_paths.items():
        continues = _mdp_continuation(mdp_path)
        tpr = f"{name}.tpr"
        grompp = (f"gmx grompp -f {name}.mdp -c {prev_gro} -p system.top -o {tpr}"
                 + (f" -t {prev_cpt}" if continues and prev_cpt else ""))
        lines.append(grompp)
        lines.append(f"gmx mdrun -deffnm {name}")
        lines.append("")
        prev_gro = f"{name}.gro"
        prev_cpt = f"{name}.cpt"
    return _WorkflowResult(True, script="\n".join(lines) + "\n")


def _plan_stage(project: GromacsProject, target) -> JK.StagePlan:
    if target.exec_style == "multi_node_mpi":
        return JK.StagePlan(
            ok=False,
            error="GROMACS job kind does not support multi_node_mpi -- a real "
                  "multi-node run needs a gmx_mpi build and a whole-container "
                  "mpirun launch, neither of which this first cut implements. "
                  "Select a single_node or gpu cluster target instead.")

    workflow_res = _generate_workflow_script(project)
    if not workflow_res.ok:
        return JK.StagePlan(ok=False, error=workflow_res.error)

    workflow_relpath = f"{project.simname}_run.sh"
    cluster_relpath = f"{project.simname}.sh"

    copy_files: List[Tuple[Path, str]] = [
        (project.top_path, "system.top"),
        (project.gro_path, "system.gro"),
    ]
    warnings: List[str] = []
    seen = set()
    for name, path in project.mdp_paths.items():
        relname = f"{name}.mdp"
        if relname in seen:
            warnings.append(f"Duplicate stage name skipped: {name}")
            continue
        seen.add(relname)
        copy_files.append((path, relname))

    spec = CJ.ContainerJobSpec(
        image_ref=GROMACS_IMAGE_REF,
        command='/opt/gromacs/entrypoint.sh "$1"',
        env={"GROMACS_VARIANT": "cuda" if target.exec_style == "gpu" else "cpu"},
        use_sif=True,
    )
    return JK.StagePlan(
        warnings=warnings,
        copy_files=copy_files,
        generated_files={workflow_relpath: workflow_res.script},
        executable_relpaths=[workflow_relpath],
        cluster_script_relpath=cluster_relpath,
        cluster_invocation=CJ.invocation_for(spec),
        containerized=True,
        # Only request a GPU when the target's own exec_style actually asks
        # for one -- unlike Boltz-2 (which cannot run without one at all),
        # GROMACS runs perfectly well CPU-only on a single_node target.
        needs_gpu=(target.exec_style == "gpu"),
    )


def register() -> None:
    """Registers the "gromacs" JobKind -- called explicitly, in the desired
    picker order, by hpc_engine.py, not as a module-import side effect (see
    container_jobkind.register()'s own docstring for why: this module
    imports container_jobkind for ContainerJobSpec/invocation_for, and a
    bare top-level JK.register() call in *that* module would otherwise
    register "container" before this module gets the chance to register
    "gromacs", regardless of import order)."""
    JK.register(JK.JobKind(
        key="gromacs", label="GROMACS",
        description="Multi-stage GROMACS simulation (an already-prepared "
                    ".top/.gro pair plus one .mdp per stage) -- run locally "
                    "or staged to an HPC cluster, inside containers/gromacs's "
                    "image.",
        run_verb="Run simulation",
        available=_available,
        validate_project=validate_project,
        plan_stage=_plan_stage,
        outputs=[
            # GROMACS never changes topology, only coordinates -- the
            # unchanged input .gro still fully describes a pulled run's own
            # starting structure, same "input file doubles as the structure
            # output" convention as namd_jobkind's own "structure" output.
            JK.JobOutputSpec(key="structure", kind="structure", label="Input structure",
                             discover=JK.glob_output("system.gro")),
            JK.JobOutputSpec(key="trajectory", kind="trajectory", label="Trajectory",
                             discover=JK.glob_output("*.xtc")),
        ],
        image_ref=GROMACS_IMAGE_REF,
    ))
