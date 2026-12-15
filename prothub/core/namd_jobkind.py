"""NAMD, as a container-backed HPC job kind -- owns everything specific to
NAMD: the vendored engine tree, the workflow-script/cluster-script tail
generation, the directory layout (input/, parameters/, 02_Simulation_Setup/,
00_Common_Setup/) a staged NAMD project needs, and (new) the container image
its actual namd3 invocation now runs inside of. hpc_engine.py's generic
stager and hpc_cluster.generate_cluster_script's preamble never see any of
this directly -- they only consume the StagePlan built here.

**Now runs via container_jobkind.py, not a bare/module-loaded namd3.** Per
explicit user decision, NAMD gets no separate execution mechanism from any
other job kind -- "all jobs should be handled as independent containers and
these containers should also be able [to be] used for running jobs locally."
Concretely, this changes only the *tail* of what NAMD's own cluster script
runs (see _namd_invocation): the vendored 02_Simulation_Setup/ pipeline is
still bind-mounted into the staged directory exactly as before (copy_trees
below, unchanged) and still does exactly what it always did -- run
$namdexecution once per configured stage, restart-aware, into the same
nested work_dir/<name>/<name>/<NN>_<kind>/ layout. What changed is that this
whole pipeline now runs *inside* containers/namd's image (see NAMD_IMAGE_REF)
rather than assuming a module-loaded namd3 already on $PATH -- no more
per-cluster "does this site's Lmod tree even have NAMD" problem, the entire
reason a container mechanism was worth building for this in the first place.

The image itself vendors nothing but the namd3 binary + its runtime
dependencies and a small status.json-writing entrypoint (containers/namd/
entrypoint.sh) -- see that file and job_status.py's module docstring for the
status/output contract this now participates in, in place of the old
sim_log.py-based log-tailing this replaces.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import List, Tuple

from . import container_jobkind as CJ
from . import hpc_jobkind as JK
from . import sim_log as SL
from .hpc_project import JobProject, validate_project
from .hpc_workflow import generate_workflow_script

ENGINE_DIR = Path(__file__).resolve().parents[1] / "resources" / "namd_engine"
SIMULATION_SETUP_DIR = ENGINE_DIR / "02_Simulation_Setup"

# Curated, pinned image ref -- never free-typed (see container_jobkind.py's
# own module docstring for why). One image, both the CPU multicore and
# CUDA namd3 binaries baked in side by side (see containers/namd/Dockerfile)
# -- which one actually runs is an entrypoint.sh runtime switch (NAMD_VARIANT,
# below), not a second image to pull/pin, since the choice is already known
# precisely at script-generation time from exec_style.
# NAMD is registration-gated, so ProtHub publishes no NAMD image. Anyone with a
# NAMD license can build containers/namd/ themselves and point this at it.
NAMD_IMAGE_REF = os.environ.get("PROTHUB_NAMD_IMAGE") or "ghcr.io/noahrick1/prothub-namd:latest"


def image_configured() -> bool:
    """True only when the user supplied their own NAMD image
    (``PROTHUB_NAMD_IMAGE``). The default reference points at an image
    ProtHub does not publish, so without this NAMD jobs can be exported as a
    folder but not run, and the image is not offered under Containers."""
    return bool(os.environ.get("PROTHUB_NAMD_IMAGE"))

# Files the engine's FEP stages source at run time. They come from the NAMD
# distribution (not redistributable), so they are not part of the repository.
FEP_SCRIPT = SIMULATION_SETUP_DIR / "fep.tcl"
_FEP_STAGE_KINDS = ("FEPmin", "FEP")

_FEP_MISSING_HELP = (
    "FEP stages need fep.tcl, which ships with NAMD and is not included with ProtHub. "
    "Copy it from your NAMD distribution into 02_Simulation_Setup/")


def _has_fep_stage(project: JobProject) -> bool:
    return any(s.kind in _FEP_STAGE_KINDS for s in project.stages)


def _validate(project: JobProject) -> List[str]:
    """The shared project checks, plus: a run (not an export) with a FEP stage
    needs fep.tcl in the engine tree it stages -- fail here, not on the cluster."""
    problems = validate_project(project)
    if not project.bare_host and _has_fep_stage(project) and not FEP_SCRIPT.exists():
        problems.append(f"{_FEP_MISSING_HELP} (here: {SIMULATION_SETUP_DIR}).")
    return problems


def default_export_target():
    """A generic single-node Slurm target for exporting a folder with no
    resource selected -- placeholders the user edits in the exported script."""
    from .hpc_cluster import ClusterTarget
    return ClusterTarget(name="cluster", host_alias="", cpus_per_task=8, exec_style="single_node")



def _available() -> Tuple[bool, str]:
    return True, ""  # container availability is a run-time concern (apptainer/singularity on
                      # the target), resolved inside the generated script itself, same as
                      # container_jobkind's own generic kind -- nothing to check locally.


def _namd_invocation(exec_style: str, cpu_expr: str) -> str:
    """The cluster script's tail: run containers/namd's image with the
    entrypoint script that's baked into it (see that file), passing the
    workflow script's own path through as its one argument -- exactly the
    argument the old bare-host invocation passed to
    02_Simulation_Setup/00_generate_setup.sh directly. The per-exec-style
    NAMD invocation string itself is unchanged from before containerization
    (still ``namd3 +p<N>``/``+devices 0``/``mpirun namd3``); it now reaches
    the entrypoint via ``--env NAMDEXECUTION=...`` instead of being exported
    directly into the (now nonexistent, on the bare host) shell environment
    the old invocation ran in."""
    if exec_style == "multi_node_mpi":
        namdexecution = "mpirun namd3"
        variant = "cpu"
    elif exec_style == "gpu":
        namdexecution = f"namd3 +p{cpu_expr} +setcpuaffinity +devices 0"
        variant = "cuda"
    else:  # "single_node"
        namdexecution = f"namd3 +p{cpu_expr}"
        variant = "cpu"

    spec = CJ.ContainerJobSpec(
        image_ref=NAMD_IMAGE_REF,
        command='/opt/namd/entrypoint.sh "$1"',
        env={"NAMDEXECUTION": namdexecution, "NAMD_VARIANT": variant},
        use_sif=True,
    )
    return CJ.invocation_for(spec)(exec_style, cpu_expr)


def _bare_invocation(exec_style: str, cpu_expr: str) -> str:
    """The cluster script's tail for an exported folder: the user's own NAMD
    on the host (module-loaded or on PATH), no container. Same
    ``namdexecution`` strings as :func:`_namd_invocation`."""
    if exec_style == "multi_node_mpi":
        namdexecution = "mpirun namd3"
    elif exec_style == "gpu":
        namdexecution = f"namd3 +p{cpu_expr} +setcpuaffinity +devices 0"
    else:
        namdexecution = f"namd3 +p{cpu_expr}"
    return "\n".join([
        f'export namdexecution="{namdexecution}"',
        "source $1",
        "",
        'echo "Starting NAMD run."',
        "",
        "${MAINDIR}/02_Simulation_Setup/00_generate_setup.sh $1",
    ])


def _plan_stage(project: JobProject, target) -> JK.StagePlan:
    workflow_res = generate_workflow_script(project)
    if not workflow_res.ok:
        return JK.StagePlan(ok=False, error=workflow_res.error)

    workflow_relpath = f"{project.simname}.sh"
    cluster_relpath = f"00_Common_Setup/{target.name}.sh"

    copy_files: List[Tuple[Path, str]] = [
        (project.psf_path, f"input/{project.psf_path.name}"),
        (project.pdb_path, f"input/{project.pdb_path.name}"),
    ]
    warnings: List[str] = []
    seen = set()
    for p in project.parameter_files:
        if p.name in seen:
            warnings.append(f"Duplicate parameter filename skipped: {p.name}")
            continue
        seen.add(p.name)
        copy_files.append((p, f"parameters/{p.name}"))

    # Deliberately NOT containerized=True yet, even though namd3 itself now
    # runs inside NAMD_IMAGE_REF: the vendored 02_Simulation_Setup/ pipeline
    # this bind-mounts still runs on the host and the "gpu" exec style's real
    # --nv/--gres path is still unverified on hardware (see DEVELOPMENT_NOTES
    # M28). Dropping the host module block here is a separate, testable change.
    generated = {workflow_relpath: workflow_res.script_text}
    if _has_fep_stage(project) and not FEP_SCRIPT.exists():
        warnings.append(_FEP_MISSING_HELP + ".")
        generated["README_FEP.txt"] = _FEP_MISSING_HELP + ".\n"

    return JK.StagePlan(
        warnings=warnings,
        copy_trees=[(SIMULATION_SETUP_DIR, "02_Simulation_Setup")],
        copy_files=copy_files,
        generated_files=generated,
        executable_relpaths=[workflow_relpath, cluster_relpath],
        cluster_script_relpath=cluster_relpath,
        cluster_invocation=_bare_invocation if project.bare_host else _namd_invocation,
    )


def register() -> None:
    """Registers the "namd" JobKind -- called explicitly, in the desired
    picker order, by hpc_engine.py, not as a module-import side effect (see
    container_jobkind.register()'s own docstring for why: this module
    imports container_jobkind for ContainerJobSpec/invocation_for, and a
    bare top-level JK.register() call in *that* module would otherwise
    register "container" before this module gets the chance to register
    "namd", regardless of import order)."""
    JK.register(JK.JobKind(
        key="namd", label="NAMD",
        description="Multi-stage NAMD simulation (structure, parameters, box, "
                     "per-stage settings) -- run locally or staged to an HPC "
                     "cluster, inside containers/namd's image.",
        run_verb="Run simulation",
        available=_available,
        validate_project=_validate,
        plan_stage=_plan_stage,
        outputs=[
            # The final structure is the *input* PDB unchanged -- NAMD never
            # alters topology/atom count, only coordinates, so the same PDB
            # that went in still fully describes a pulled run's own last
            # frame; a generic loader (Assembly().load) can read it directly
            # with no NAMD-specific PSF+PDB pairing needed at pull time
            # (that pairing is still how "Load Structure" inspects a
            # *staged* run's own input, unchanged, see
            # hpc_controller._on_load_sim_structure -- a separate, NAMD-
            # specific convenience this outputs list has no bearing on).
            JK.JobOutputSpec(key="structure", kind="structure", label="Final structure",
                              discover=JK.glob_output("input/*.pdb")),
            JK.JobOutputSpec(key="trajectory", kind="trajectory", label="Trajectory",
                              discover=lambda run_dir, name: SL.discover_trajectory_files(run_dir / name)),
        ],
        # Only a user-supplied image is listed (and pullable) under Containers.
        image_ref=NAMD_IMAGE_REF if image_configured() else None,
    ))
