"""Reusable Apptainer/Singularity container-invocation building block for any
``JobKind`` (see hpc_jobkind.py) that runs its work inside a container image
on the cluster, rather than a vendored/module-loaded binary the way NAMD
does (namd_jobkind.py). A concrete tool-specific job kind -- a containerized
MD engine, virtual screening, Boltz structure prediction, ... -- builds its
own :class:`ContainerJobSpec` and uses :func:`invocation_for` for its own
``StagePlan.cluster_invocation``; this module has no opinion about which
tool it is or what its inputs/outputs look like, only about the one line
that actually runs the container. Mirrors ``namd_jobkind.py``'s own split
exactly: ``hpc_cluster.generate_cluster_script`` renders the job-kind-
agnostic ``#SBATCH``/module preamble, a per-kind callable renders the tail.

**Runtime command name is detected at job runtime, not assumed.** "Apptainer"
and "Singularity" are the same tool under two names (Apptainer is the
Linux-Foundation-hosted continuation of the original Singularity project),
but which binary name is actually on ``$PATH`` varies by site -- confirmed
directly, not assumed: a real spike against the University of Oldenburg's
Rosa cluster found `/usr/bin/singularity` (`singularity-ce 4.5.0`) with no
`apptainer` binary at all, while the Apptainer project's own docs default to
"apptainer" everywhere. Hardcoding either name would silently break on
whichever site uses the other, so the generated invocation line picks
whichever is actually present on the compute node at run time
(`command -v apptainer || command -v singularity`) rather than baking in one
name at script-generation time on the *local* machine, which has no way to
know what a remote compute node's ``$PATH`` looks like anyway.

**Spiked directly against Rosa before writing this module**: confirmed real
outbound network access to `ghcr.io` from both the login node and a real
compute node (submitted via `sbatch`, not just interactively), a real
`docker://ghcr.io/apptainer/lolcow` pull-and-run succeeding both ways, and
that the image cache under `$HOME` is shared between login and compute
nodes (a job reusing an already-pulled image sees an instant "Using cached
SIF image" rather than re-pulling).
"""
from __future__ import annotations

import re
import shlex
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Tuple

from . import hpc_jobkind as JK

def sanitize_image_ref(image_ref: str) -> str:
    """A safe file-name fragment for `image_ref`: every character that is not alphanumeric, '.', '-'
    or '_' becomes '_' (covers the '/' and ':' every real ref has: "ghcr.io/x/y:tag" ->
    "ghcr.io_x_y_tag")."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", image_ref)


def sif_name(image_ref: str) -> str:
    """The file a downloaded `image_ref` is stored as in the resource's container folder."""
    return f"{sanitize_image_ref(image_ref)}.sif"


_RUNTIME_DETECT = 'CONTAINER_RUNTIME=$(command -v apptainer || command -v singularity)'


@dataclass
class ContainerJobSpec:
    image_ref: str                                  # e.g. "ghcr.io/noahrick1/prothub-pmemd:2026.1"
    command: str                                     # the command run *inside* the container
    bind_paths: List[str] = field(default_factory=list)  # extra --bind host:container paths
    env: Dict[str, str] = field(default_factory=dict)    # --env KEY=VALUE passthrough (e.g. NAMD's
                                                          # own per-exec-style invocation string) --
                                                          # a real Apptainer/Singularity flag, not a
                                                          # ProtHub invention; keeps `command` a fixed,
                                                          # simple string baked into a job kind's own
                                                          # module rather than something that has to be
                                                          # assembled with shell-quoting per invocation.
    # True: run the image downloaded to the resource's container folder ($PROTHUB_CONTAINER_DIR,
    # defined by every generated cluster script) instead of pulling `docker://<ref>` at run time.
    # For the curated kinds, whose image the Jobs tab downloads ahead of time; the free-typed
    # generic container job has no download step and still pulls from the registry when it runs.
    use_sif: bool = False


def invocation_for(spec: ContainerJobSpec) -> Callable[[str, str], str]:
    """A ``StagePlan.cluster_invocation`` callable for `spec`. ``exec_style``/
    ``cpu_expr`` are accepted only for signature compatibility with every
    other job kind's own invocation callable (see
    ``hpc_cluster.generate_cluster_script``) -- unused here, since a
    container's own resource use is whatever the image does with the node
    it's scheduled on, not something this line itself controls."""
    # --nv: binds the host's NVIDIA driver/libraries/device nodes into the
    # container -- without it a CUDA-based image (Boltz-2's, NAMD's own cuda
    # variant) has no way to see a GPU at all, since Apptainer/Singularity
    # containers are otherwise isolated from the host driver stack. Passed
    # unconditionally rather than gated on exec_style/a GPU-request field:
    # confirmed (Apptainer's own docs) to be a safe no-op on a node with no
    # NVIDIA driver present -- it looks for driver files, doesn't find any,
    # and continues -- so every container job gets GPU access for free if
    # the node it lands on happens to have one, with no job-kind needing to
    # know in advance whether its tool wants one.
    parts = ['"$CONTAINER_RUNTIME" exec', '--nv']
    for k, v in spec.env.items():
        parts.append(f"--env {k}={shlex.quote(v)}")
    parts.extend(f"--bind {b}" for b in spec.bind_paths)
    if spec.use_sif:
        parts.append(f'"$PROTHUB_CONTAINER_DIR/{sif_name(spec.image_ref)}"')
    else:
        parts.append(f"docker://{spec.image_ref}")
    parts.append(spec.command)
    exec_line = " ".join(parts)

    def _invocation(exec_style: str, cpu_expr: str) -> str:
        return "\n".join([_RUNTIME_DETECT, exec_line])

    return _invocation


# A pull that has not finished in this long is stopped, not left holding its slot.
PULL_TIMEOUT_S = 3000

# How the pull stays out of the way of the machine it runs on. A pull is a one-off, low-priority task: it
# must not be able to wedge a node that is also running other people's work.
#   * Everything the runtime writes -- its blob cache, its build directory and its own "home" (so it never
#     touches ~/.singularity) -- is a private directory under $TMPDIR (node-local scratch under Slurm).
#     On a cluster whose home is on a shared parallel filesystem the default cache location can leave the
#     pull idle and impossible to kill, which in turn leaves the node unable to take new jobs.
#   * The image is built on that local disk and only copied to the shared folder once it is complete, so
#     the shared filesystem sees one sequential write, not a build.
#   * It runs at the lowest CPU priority and under a hard time limit (killed outright shortly after).
#   * The copy goes to a name unique to this job and is renamed into place, so overlapping pulls of the
#     same image cannot corrupt each other and a ``.sif`` that exists is always complete.
_PULL_LINES = (
    'mkdir -p "$PROTHUB_CONTAINER_DIR"',
    'PART="$SIF.part.${SLURM_JOB_ID:-$$}"',
    'PULL_SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/prothub-pull.XXXXXX") || exit 1',
    "trap 'rm -rf \"$PULL_SCRATCH\"; rm -f \"$PART\"' EXIT",
    'mkdir -p "$PULL_SCRATCH/home"',
)


def pull_invocation(image_ref: str) -> Callable[[str, str], str]:
    """A ``cluster_invocation`` callable (same shape as :func:`invocation_for`'s own) that downloads
    `image_ref` as ``$PROTHUB_CONTAINER_DIR/<name>.sif`` -- the file the Jobs tab looks for to decide
    whether a container is on the resource, and the one a job then runs. The ``.sif`` appears only once
    the pull succeeded and was copied in full (a failed or interrupted pull leaves none behind). See
    ``_PULL_LINES`` for how the pull is kept from interfering with the node it runs on."""
    name = sif_name(image_ref)
    lines = [
        _RUNTIME_DETECT,
        f'SIF="$PROTHUB_CONTAINER_DIR/{name}"',
        *_PULL_LINES,
        'if timeout --kill-after=60 ' + str(PULL_TIMEOUT_S) + ' env HOME="$PULL_SCRATCH/home" \\',
        '        SINGULARITY_CACHEDIR="$PULL_SCRATCH/cache" APPTAINER_CACHEDIR="$PULL_SCRATCH/cache" \\',
        '        SINGULARITY_TMPDIR="$PULL_SCRATCH" APPTAINER_TMPDIR="$PULL_SCRATCH" \\',
        f'        nice -n 19 "$CONTAINER_RUNTIME" pull --force "$PULL_SCRATCH/image.sif" docker://{image_ref} \\',
        '        && cp "$PULL_SCRATCH/image.sif" "$PART" && mv -f "$PART" "$SIF"; then',
        '    :',
        'else',
        '    echo "The container download did not complete." >&2',
        '    exit 1',
        'fi',
    ]

    def _invocation(exec_style: str, cpu_expr: str) -> str:
        return "\n".join(lines)

    return _invocation


def manifest_text(spec: ContainerJobSpec) -> str:
    """Human-readable summary of what a container job actually runs, written
    alongside the cluster script as that job's "generated file" -- every
    other job kind produces exactly one (NAMD's own workflow script), which
    ``hpc_engine.StageResult.workflow_path``/callers already expect to exist;
    a container job has no equivalent script to generate, so this fills that
    slot with something a human inspecting the staged directory can actually
    read, rather than leaving it empty as a special case in shared code."""
    lines = [f"image: {spec.image_ref}", f"command: {spec.command}"]
    if spec.env:
        lines.append("env:")
        lines.extend(f"  {k}={v}" for k, v in spec.env.items())
    if spec.bind_paths:
        lines.append("binds:")
        lines.extend(f"  {b}" for b in spec.bind_paths)
    return "\n".join(lines) + "\n"


@dataclass
class ContainerProject:
    """The minimal, generic ``kind="container"`` project: a name (mirrors
    ``JobProject.simname`` -- used for the generated file/remote subdir
    naming) plus the spec of what to actually run. A tool-specific job kind
    (docking, Boltz, ...) with its own real inputs to assemble is expected to
    define its own project dataclass and ``plan_stage`` -- built directly on
    :func:`invocation_for`/:func:`manifest_text`, not on this class -- the
    same way it would define its own everything else; this one exists so a
    plain "run this image with this command on this cluster" job needs no
    tool-specific module of its own at all.
    """
    name: str = ""
    spec: ContainerJobSpec = field(default_factory=lambda: ContainerJobSpec("", ""))
    cluster_target: str = ""        # name of a saved ClusterTarget preset


def _available() -> Tuple[bool, str]:
    return True, ""  # nothing to install locally -- apptainer/singularity runs remotely


def validate_project(project: ContainerProject) -> List[str]:
    problems: List[str] = []
    if not project.name.strip():
        problems.append("Job name is not set.")
    if not project.spec.image_ref.strip():
        problems.append("Container image is not set.")
    if not project.spec.command.strip():
        problems.append("Container command is not set.")
    if not project.cluster_target.strip():
        problems.append("No cluster target selected.")
    return problems


def _plan_stage(project: ContainerProject, target) -> JK.StagePlan:
    manifest_relpath = f"{project.name}.manifest.txt"
    cluster_relpath = f"{project.name}.sh"
    return JK.StagePlan(
        generated_files={manifest_relpath: manifest_text(project.spec)},
        executable_relpaths=[cluster_relpath],
        cluster_script_relpath=cluster_relpath,
        cluster_invocation=invocation_for(project.spec),
        # The image carries the software -- the target's host module list
        # (a NAMD-era artefact) has no bearing on it. Whether a GPU is
        # wanted is image-specific and unknown here, so that stays with the
        # target's own gpus field; --nv in the exec line is a safe no-op
        # without one.
        containerized=True,
    )


def register() -> None:
    """Registers the "container" JobKind -- called explicitly, in the
    desired picker order, by hpc_engine.py, rather than as a module-import
    side effect: namd_jobkind.py and boltz2_jobkind.py both import this
    module for ContainerJobSpec/invocation_for (their own containerized
    execution is built directly on it), so a bare top-level JK.register()
    call here would fire the moment either of *them* is imported --
    registering "container" first regardless of what order the actual
    caller imports namd/boltz2/container in. Calling this only from
    hpc_engine.py's own explicit, ordered sequence is what actually
    controls registration order now; plain re-importing this module for its
    classes/functions elsewhere has no registration side effect at all."""
    JK.register(JK.JobKind(
        key="container", label="Generic container job",
        description="Run an arbitrary Apptainer/Singularity image with a given "
                     "command on the connected resource -- for a tool that "
                     "isn't a dedicated job kind of its own (yet).",
        run_verb="Run container job",
        available=_available, validate_project=validate_project, plan_stage=_plan_stage,
        # image_ref deliberately left at its default (None): this kind's
        # image is arbitrary, typed per-project by the user (self.container_image
        # in jobs_panel.py), not a fixed thing to list in the Containers tab
        # alongside NAMD/Boltz-2's own curated, always-the-same images.
    ))
