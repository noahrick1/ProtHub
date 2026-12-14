"""Explicit, trackable "pull this container image onto the cluster" step --
the Jobs tab's own answer to "initiate the download of the container" before
submitting a real job, so a first real run never silently absorbs a
multi-minute, invisible download (today's only pull path: the job's own
``apptainer exec docker://...`` line pulls lazily, on first use, inside the
submitted job itself, with no visibility into how long that takes).

Deliberately not a ``JobKind`` (core.hpc_jobkind): a pull has no user-facing
input beyond an image ref, produces no output of its own, and shouldn't
appear in the job-kind picker. Per explicit design decision, it also
introduces no new client-side concurrency -- ProtHub has none anywhere today
(every HPC action blocks the UI thread with a wait-cursor) -- instead the
pull is sent to the cluster as its own tiny unit of work and tracked exactly
the way a real job already is: a Slurm job + squeue/sacct for a remote
target, a local subprocess + poll for a local one.
``core.container_jobkind.pull_invocation`` supplies the one line it actually
runs; this module only builds/submits/pushes/reads that tiny unit of work.

Lives at ``<target.work_dir>/.prothub_image_cache/<sanitized image ref>/``, a
dot-prefixed sibling of real job folders -- the same "dot-prefixed means
ProtHub's own bookkeeping, not a job" convention ``.prothub_job_kind``/
``.prothub_job_id`` already establish for files *inside* one job's own
folder, extended one level up to this shared cache directory
(``HpcController._on_refresh_sim_list`` filters dot-prefixed entries out of
the visible Runs list for exactly this reason).
"""
from __future__ import annotations

import posixpath
import re
import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from . import container_jobkind as CJ
from . import hpc as HPC
from . import hpc_local as HL
from .hpc_cluster import ClusterTarget, generate_cluster_script

CACHE_DIR_NAME = ".prothub_image_cache"
PULL_JOB_ID_FILENAME = ".prothub_pull_job_id"
_SCRIPT_NAME = "pull.sh"


def sanitize_image_ref(image_ref: str) -> str:
    """A safe directory-name fragment for `image_ref` -- every character
    that isn't alphanumeric/./-/_ becomes '_' (covers the '/' and ':' every
    real image ref contains, e.g. "ghcr.io/x/y:tag" -> "ghcr.io_x_y_tag")."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", image_ref)


def _cache_relpath(image_ref: str) -> str:
    return posixpath.join(CACHE_DIR_NAME, sanitize_image_ref(image_ref))


def local_dest_for(target: ClusterTarget, image_ref: str) -> Path:
    """Where a local-mode pull for `image_ref` lives under `target.work_dir`
    -- exposed so a caller can check/tail a pull's status (local_log_tail)
    without having to submit one first."""
    return Path(target.work_dir) / _cache_relpath(image_ref)


@dataclass
class PullSubmitResult:
    ok: bool
    job_id: str = ""
    remote_dir: str = ""
    error: str = ""


def remote_submit(client, target: ClusterTarget, image_ref: str) -> PullSubmitResult:
    """Build, push, and submit a tiny one-line Slurm job that only pulls
    `image_ref` into this node's own Apptainer/Singularity cache -- the same
    #SBATCH preamble a real job on `target` would get (via
    generate_cluster_script), so the pull happens under the same
    partition/account/GPU-driver conditions the real job will run under, not
    assumed identical to the login node's. Mirrors
    HpcController._run_staged_job's own remote branch, minus everything
    StagePlan-specific that doesn't apply here (no input files, no generated
    workflow script). Never raises."""
    remote_dir = posixpath.join(target.work_dir, _cache_relpath(image_ref))
    script_text = generate_cluster_script(target, CJ.pull_invocation(image_ref))

    tmp = Path(tempfile.mkdtemp(prefix="prothub_pull_"))
    try:
        script_path = tmp / _SCRIPT_NAME
        script_path.write_text(script_text)
        script_path.chmod(0o755)

        push_res = HPC.push_directory(client, tmp, remote_dir)
        if not push_res.ok:
            return PullSubmitResult(False, error=push_res.error)

        # _SCRIPT_NAME passed twice: submit_job's own signature always takes
        # a (cluster_script, workflow_script) pair, but this pull's
        # invocation (CJ.pull_invocation) never references $1 -- same "the
        # second argument is unused but still required" shape boltz2's own
        # real invocation already has (its command embeds a fixed input
        # filename directly rather than reading $1 either).
        submit_res = HPC.submit_job(client, remote_dir, _SCRIPT_NAME, _SCRIPT_NAME)
        if not submit_res.ok:
            return PullSubmitResult(False, error=submit_res.error)

        HPC.write_remote_text(client, posixpath.join(remote_dir, PULL_JOB_ID_FILENAME), submit_res.job_id)
        return PullSubmitResult(True, job_id=submit_res.job_id, remote_dir=remote_dir)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


@dataclass
class PullStatus:
    ok: bool
    state: str = "not started"   # "not started" | a real Slurm state (PENDING/RUNNING/COMPLETED/...)
    detail: str = ""
    error: str = ""


def remote_status(client, target: ClusterTarget, image_ref: str) -> PullStatus:
    """The pull job's current Slurm state (squeue/sacct, via HPC.job_status
    -- unchanged, same as any real job) plus a tail of its own
    slurm-<id>.out for a human-readable detail line ("Fetching OCI
    image...", the real Apptainer output confirmed against Rosa this
    session) -- no bespoke status.json needed for a single opaque step.
    "not started" (ok=True) means this image was never submitted for a pull
    from this target, not an error."""
    remote_dir = posixpath.join(target.work_dir, _cache_relpath(image_ref))
    job_id = HPC.read_remote_text(client, posixpath.join(remote_dir, PULL_JOB_ID_FILENAME))
    if not job_id:
        return PullStatus(True, state="not started")
    job_id = job_id.strip()

    job = HPC.job_status(client, job_id)
    if not job.ok:
        return PullStatus(False, error=job.error)

    tail = HPC.read_remote_text(client, posixpath.join(remote_dir, f"slurm-{job_id}.out")) or ""
    lines = [line.strip() for line in tail.splitlines() if line.strip()]
    return PullStatus(True, state=job.state or "UNKNOWN", detail=lines[-1] if lines else "")


@dataclass
class LocalPullResult:
    ok: bool
    process: Optional[object] = None
    dest: Optional[Path] = None
    error: str = ""


def local_submit(target: ClusterTarget, image_ref: str) -> LocalPullResult:
    """Local-mode counterpart to remote_submit -- launches the same
    single-line pull script as a background subprocess via the existing
    hpc_local.run_local, tracked by the caller exactly like a local job but
    through its own separate state (HpcController's `_image_pull_proc`/
    `_image_pull_timer`, not the real-job ones -- see hpc_controller.py)."""
    dest = local_dest_for(target, image_ref)
    dest.mkdir(parents=True, exist_ok=True)
    script_text = generate_cluster_script(target, CJ.pull_invocation(image_ref))
    script_path = dest / _SCRIPT_NAME
    script_path.write_text(script_text)
    script_path.chmod(0o755)

    res = HL.run_local(dest, _SCRIPT_NAME, _SCRIPT_NAME)
    if not res.ok:
        return LocalPullResult(False, error=res.error)
    return LocalPullResult(True, process=res.process, dest=dest)


def local_log_tail(dest: Path) -> str:
    """Last non-empty line of a local pull's own log (hpc_local.run_local's
    "local_run.log") -- "" if the pull was never started from this target.
    Whether it's still running vs. finished is for the caller to track via
    its own subprocess handle (poll()/returncode), the same way
    HpcController._on_sim_local_tick already does for a real local job --
    a plain log tail can't distinguish "still going" from "finished" on its
    own the way a remote Slurm state can."""
    log_path = dest / "local_run.log"
    if not log_path.exists():
        return ""
    lines = [line.strip() for line in log_path.read_text(errors="replace").splitlines() if line.strip()]
    return lines[-1] if lines else ""
