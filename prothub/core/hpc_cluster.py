"""Cluster targets: a named, reusable, locally-saved preset describing how to
run NAMD on one specific HPC resource (host + Slurm resource request + resolved
module load order + NAMD invocation style).

The sbatch script is *generated* per project from a ClusterTarget rather than
hard-coded per cluster, so it stays resource agnostic instead of baking in a
personal Slurm --account or a fixed cluster list. The module list needed to
run NAMD on a given resource is discovered by SSHing in (see hpc.py's
list_available_modules and spider_module) rather than hand-copied.

Targets are stored under ~/.config/prothub/, never under prothub/resources/ or
anywhere git-tracked, since account/partition are the user's personal HPC
allocation details, not app source.
"""
from __future__ import annotations

import json
import posixpath
import shlex
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import List

TARGETS_PATH = Path.home() / ".config" / "prothub" / "cluster_targets.json"


@dataclass
class ClusterTarget:
    name: str
    host_alias: str
    account: str = ""
    partition: str = ""
    walltime: str = "1-00:00:00"
    nodes: int = 1
    ntasks_per_node: int = 1
    cpus_per_task: int = 1
    gpus: str = ""                       # e.g. "H100:1"; blank = no GPU request
    modules: List[str] = field(default_factory=list)      # resolved load order
    exec_style: str = "single_node"      # "single_node" | "multi_node_mpi" | "gpu"
    extra_sbatch_lines: List[str] = field(default_factory=list)
    is_local: bool = False               # run directly via subprocess, no SLURM/SSH;
                                          # host_alias/account/partition/walltime/nodes/
                                          # ntasks_per_node/gpus are meaningless when set
    identity_file: str = ""              # SSH private key override; blank = whatever
                                          # ~/.ssh/config resolves for host_alias
    work_dir: str = ""                   # base directory (local path if is_local, else a
                                          # remote path) all of this target's simulations
                                          # live under, one subfolder per simulation name
    pull_method: str = "login"           # how a container download runs on a remote resource:
                                          # "login" = detached on the login node over SSH (no
                                          # scheduler involved), "job" = a small Slurm job
    scanned_partitions: List[str] = field(default_factory=list)  # cached "Scan" result —
    scanned_modules: List[str] = field(default_factory=list)     # so reopening Resource
                                          # setup doesn't need to reconnect/rescan every
                                          # time; "Re-scan" refreshes both on demand


def load_targets(path: Path | None = None) -> List[ClusterTarget]:
    """[] if the file doesn't exist yet or can't be parsed. Never raises."""
    p = path or TARGETS_PATH
    if not p.exists():
        return []
    try:
        raw = json.loads(p.read_text())
    except (OSError, json.JSONDecodeError):
        return []
    targets = []
    for entry in raw:
        try:
            targets.append(ClusterTarget(**entry))
        except TypeError:
            continue    # skip malformed/outdated entries rather than failing the whole load
    return targets


def save_targets(targets: List[ClusterTarget], path: Path | None = None) -> None:
    p = path or TARGETS_PATH
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps([asdict(t) for t in targets], indent=2))


def upsert_target(target: ClusterTarget, path: Path | None = None) -> None:
    """Save `target`, replacing any existing entry with the same name."""
    targets = [t for t in load_targets(path) if t.name != target.name]
    targets.append(target)
    save_targets(targets, path)


# Where a resource keeps the container images ProtHub downloaded for it: one ``<name>.sif`` per
# image, under the target's work directory. A plain visible folder, so the images can be seen and
# deleted by hand; the Runs list ignores it because only job-kind folders are read as runs.
CONTAINER_DIR_NAME = "containers"


def container_dir(target: ClusterTarget) -> str:
    """The resource's container folder as a path (``<work_dir>/containers``)."""
    return posixpath.join(target.work_dir, CONTAINER_DIR_NAME)


def run_relpath(job_kind: str, name: str) -> str:
    """A run's folder relative to the work directory: ``<job kind>/<run name>``. Runs are grouped by
    the kind of job that produced them. This relative path is also how the Runs list and every
    handler identify a run, so ``<work_dir>/<run_relpath>`` is always its folder."""
    return posixpath.join(job_kind, name)


def run_leaf(run: str) -> str:
    """The run's own name, without its job-kind folder (``namd/test_equi`` -> ``test_equi``)."""
    return run.rsplit("/", 1)[-1]


def shell_path(path: str) -> str:
    """``path`` as one shell word for a generated script: quoted so spaces and metacharacters are
    safe, but a leading ``~`` still expands (inside quotes the shell would not do it)."""
    if path == "~" or path.startswith("~/"):
        rest = path[1:]
        for ch in ('\\', '"', "$", "`"):
            rest = rest.replace(ch, "\\" + ch)
        return f'"$HOME{rest}"'
    return shlex.quote(path)


def generate_cluster_script(target: ClusterTarget, cluster_invocation, *,
                            containerized: bool = False,
                            needs_gpu: bool = False,
                            min_cpus: int = 0) -> str:
    """Pure string templating (no I/O). Reproduces the #SBATCH / module-load
    preamble structure of sim_example's 00_Common_Setup/*.sh scripts
    exactly, parameterized by `target` instead of hand-written per cluster.
    This function only ever handles that job-kind-agnostic preamble; the
    tail -- what actually runs -- comes from ``cluster_invocation(exec_style,
    cpu_expr) -> str``, supplied by whichever job kind is being staged (see
    hpc_jobkind.StagePlan.cluster_invocation; NAMD's own is
    namd_jobkind._namd_invocation).

    ``containerized``/``needs_gpu``/``min_cpus`` come from the job kind's own
    StagePlan (defaults preserve the pre-containerization NAMD behaviour,
    which is also what every direct-call test relies on). ``containerized``
    drops the host software-environment block entirely -- ``module
    purge``/``module load`` of the target's own list, and NAMD's
    ``SLURM_CPU_BIND=none`` -- since a job running wholly inside its image
    needs none of it (the target's module list is a NAMD-era artefact, and
    rendering it into a Boltz-2 or generic container script just loads an
    unrelated NAMD module). ``needs_gpu`` forces a ``--gres`` request for a
    job that cannot run without a GPU even when the target specifies no GPU
    count of its own. ``min_cpus`` is a floor on ``--cpus-per-task`` for a
    job that will not tolerate a bare 1-CPU allocation.

    If target.is_local, this instead renders a scheduler-free variant: no
    #SBATCH/SLURM_CPU_BIND lines (there's no scheduler to read them), module
    lines only if any are configured, and the CPU count inlined as a literal
    (passed to ``cluster_invocation`` as ``cpu_expr``) since
    $SLURM_CPUS_PER_TASK is never set outside a Slurm job. The result is
    still a plain `bash script.sh workflow.sh` invocation either way —
    sim_example's own cluster scripts are already bash, submission via
    `sbatch` is what makes the #SBATCH lines matter."""
    lines: List[str] = ["#!/bin/bash"]

    if target.is_local:
        if target.modules and not containerized:
            lines.append("module purge")
            for m in target.modules:
                lines.append(f"module load {m}")
            lines.append("")
        cpu_expr = str(max(target.cpus_per_task, min_cpus))
    else:
        lines.append(f"#SBATCH --time={target.walltime}")
        if target.partition:
            lines.append(f"#SBATCH --partition={target.partition}")
        if target.account:
            lines.append(f"#SBATCH --account={target.account}")
        lines.append(f"#SBATCH --nodes={target.nodes}")
        lines.append(f"#SBATCH --ntasks-per-node={target.ntasks_per_node}")
        cpus = max(target.cpus_per_task, min_cpus)
        if cpus > 1:
            lines.append(f"#SBATCH --cpus-per-task={cpus}")
        gpu_spec = target.gpus or ("1" if needs_gpu else "")
        if gpu_spec:
            # --gres=gpu:<spec>, not the newer --gpus=<spec> -- confirmed
            # directly against Rosa's real Slurm: --gpus is rejected outright
            # ("Requested GRES option unsupported by configured SelectType
            # plugin") on a site whose SelectType plugin predates cons_tres,
            # while --gres=gpu:... is universally understood GRES syntax.
            # target.gpus's own value format ("H100:1", or a bare count like
            # "1") slots into either scheme identically -- only the flag name
            # differs.
            lines.append(f"#SBATCH --gres=gpu:{gpu_spec}")
        lines.extend(target.extra_sbatch_lines)
        lines.append("")
        if not containerized:
            lines.append("module purge")
            for m in target.modules:
                lines.append(f"module load {m}")
            lines.append("")
            lines.append("export SLURM_CPU_BIND=none")
            lines.append("")
        cpu_expr = "${SLURM_CPUS_PER_TASK}"

    if target.work_dir:
        # Container-backed job kinds run the image downloaded to this folder (see
        # container_jobkind.invocation_for); every script defines it so they can.
        lines.append(f"export PROTHUB_CONTAINER_DIR={shell_path(container_dir(target))}")
        lines.append("")

    lines.append(cluster_invocation(target.exec_style, cpu_expr))
    lines.append("")

    return "\n".join(lines)
