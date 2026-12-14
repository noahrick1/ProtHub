"""Registry of pluggable "job kinds" -- what actually gets staged and run on
a cluster (or locally). hpc.py's SSH/SFTP/sbatch/squeue mechanics never need
to know what job they're pushing/running/polling; they only move a staged
directory and a cluster script around. NAMD, Boltz-2, and a generic
Apptainer/Singularity container job are the three registered kinds so far
(namd_jobkind.py, boltz2_jobkind.py, container_jobkind.py), each owning
everything specific to itself. This module only defines the shapes and the
lookup table.

``JobKind.outputs`` is the declared-output-manifest half of the container
status/pull contract (the status half lives in job_status.py): each entry is
a :class:`JobOutputSpec` naming one thing a finished run of this job kind is
expected to produce and how to find it inside a pulled run directory --
declared once, per job kind, at registration time, rather than sniffed out
after the fact. A job kind with no genuinely structured output (the generic
"container" kind, which has no idea what the image inside it produces)
simply declares none; ``outputs=[]`` is a normal, valid value, not an
oversight.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple


@dataclass
class StagePlan:
    """What a job kind needs materialized on disk (locally, before it's
    either run in place or pushed to a remote host) to actually run --
    opaque destination-relative paths, so the generic stager in
    hpc_engine.py never needs to know any job kind's own directory layout.

    ``ok``/``error`` follow this codebase's usual result-object convention
    (StageResult, WorkflowResult, PushResult, ...) rather than raising, so
    plan_stage can report a failure (e.g. a workflow-script template error)
    the same way every other build step here does.
    """
    ok: bool = True
    error: str = ""
    warnings: List[str] = field(default_factory=list)
    copy_trees: List[Tuple[Path, str]] = field(default_factory=list)    # (source_dir, dest_relpath)
    copy_files: List[Tuple[Path, str]] = field(default_factory=list)    # (source_file, dest_relpath)
    generated_files: Dict[str, str] = field(default_factory=dict)       # dest_relpath -> text
    executable_relpaths: List[str] = field(default_factory=list)        # chmod +x these after writing
    cluster_script_relpath: str = ""                                    # where the sbatch script goes
    # (exec_style, cpu_expr) -> the job-kind-specific tail of the cluster
    # script (what actually runs) -- see hpc_cluster.generate_cluster_script,
    # which handles only the job-kind-agnostic #SBATCH/module preamble and
    # calls this for the rest.
    cluster_invocation: Optional[Callable[[str, str], str]] = None
    # Cluster-script shaping, all read by hpc_cluster.generate_cluster_script.
    # ``containerized``: this job runs entirely inside its own image, so the
    # target's host module list (the software is in the image) and NAMD's
    # CPU-affinity env tweak don't apply and are omitted from the preamble.
    # ``needs_gpu``: this job always needs a GPU, so a ``--gres=gpu:1`` request
    # is emitted even when the target itself specifies no GPU count.
    # ``min_cpus``: floor on ``--cpus-per-task`` -- for a job that misbehaves
    # on a bare 1-CPU allocation (e.g. a PyTorch DataLoader with worker
    # subprocesses, or the reduced per-job memory a 1-CPU request gets under
    # a DefMemPerCPU scheduler). The target's own larger value still wins.
    containerized: bool = False
    needs_gpu: bool = False
    min_cpus: int = 0


@dataclass
class JobOutputSpec:
    """One declared thing a finished run of some ``JobKind`` is expected to
    produce, and how to find it inside a pulled run directory -- the
    "define the exact output from a job beforehand" half of the container
    status/pull contract (see the module docstring; job_status.py's
    ``collect_outputs`` is what actually walks these after a pull).

    ``kind`` drives what ProtHub offers to do with a found file, from a
    small fixed vocabulary (new job kinds pick one of these, they don't
    invent their own):
      - "structure": a single loadable coordinate file (PDB/mmCIF) -- offered
        for loading into the Structures panel as a fresh Component.
      - "trajectory": one or more trajectory files to chain together against
        an already-loaded structure's topology.
      - "file": copied back and left alone -- no further ProtHub-side
        interpretation (a confidence report, a score table, ...).

    ``discover`` finds the actual file(s) inside one pulled run directory
    (the callable, not a static path, because some job kinds have simple
    fixed-name output -- most do -- while others (NAMD's own multi-stage,
    restart-numbered trajectory) need real discovery logic; see
    :func:`glob_output` for the common fixed-pattern case). Takes
    ``(run_dir, job_name)`` -- most job kinds' own glob patterns don't need
    ``job_name`` at all, but NAMD's nested ``<name>/<name>/`` run-directory
    layout does. Returns ``[]`` if nothing matching exists yet (a normal
    state for a still-running or failed job, not an error)."""
    key: str
    kind: str                 # "structure" | "trajectory" | "file"
    label: str
    discover: Callable[[Path, str], List[Path]]


def glob_output(pattern: str) -> Callable[[Path, str], List[Path]]:
    """The common case for :class:`JobOutputSpec.discover`: every file under
    a pulled run directory matching a fixed glob ``pattern``, sorted for a
    deterministic order. ``job_name`` is accepted (for signature
    compatibility with the general ``discover`` shape) and ignored -- a
    fixed pattern relative to the run directory itself doesn't need it."""
    def _discover(run_dir: Path, job_name: str) -> List[Path]:
        return sorted(run_dir.glob(pattern))
    return _discover


@dataclass
class JobKind:
    key: str
    label: str                # picker text when available, e.g. "NAMD"
    description: str          # picker tooltip when available
    run_verb: str              # "Run simulation" / "Run container job" / ...
    available: Callable[[], Tuple[bool, str]]
    validate_project: Callable[[object], List[str]]
    plan_stage: Callable[[object, object], StagePlan]   # (project, ClusterTarget) -> StagePlan
    outputs: List[JobOutputSpec] = field(default_factory=list)
    # The fixed, curated container image this kind's own job always runs
    # inside (e.g. NAMD_IMAGE_REF) -- None means this kind has no single
    # offered image to list in the Jobs tab's "Containers" section, either
    # because it isn't container-backed at all or (the generic "container"
    # kind's own case) its image is arbitrary and typed per-project by the
    # user rather than a fixed thing ProtHub curates and offers. That
    # section (jobs_panel.py's set_container_options(), driven by
    # HpcController._container_options()/core.image_pull) iterates every
    # registered kind with image_ref set to build its list of pullable
    # containers, the same way `outputs` already lets job_status.py stay
    # generic over however many kinds are registered.
    image_ref: Optional[str] = None


_REGISTRY: Dict[str, JobKind] = {}


def register(kind: JobKind) -> None:
    _REGISTRY[kind.key] = kind


def get(key: str) -> Optional[JobKind]:
    return _REGISTRY.get(key)


def all_keys() -> List[str]:
    """Registration order -- also the Jobs tab's job-kind picker's display
    order (see core.build_targets.all_keys, the same idea for build
    targets)."""
    return list(_REGISTRY)
