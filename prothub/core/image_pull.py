"""Downloading a curated container image onto a resource, and finding out which ones are already there.

Each resource keeps its images in one folder, ``<work_dir>/.prothub_containers/`` (see
``hpc_cluster.container_dir``), one ``<name>.sif`` per image. The Jobs tab's job-kind list uses it two ways:

* **Which containers are present?** :func:`scan_remote` / :func:`scan_local` list that folder (one
  directory listing for a remote resource) and report each image as ready, missing, downloading or failed.
  The Jobs tab runs it whenever the resource changes or connects.
* **Download one.** :func:`remote_submit` / :func:`local_submit` send a one-line pull to the resource, the
  same way a real job is sent: a small Slurm job for a remote target (tracked with squeue/sacct, no
  client-side concurrency), a subprocess for a local one. ``container_jobkind.pull_invocation`` is the line
  it runs; it writes ``<name>.sif.part`` and renames it to ``<name>.sif`` only when the pull succeeded, so a
  ``.sif`` that exists is complete. The pull job's own script/log live in ``.pull_<name>/`` inside the
  container folder.

Jobs then run that file (``container_jobkind.invocation_for(spec)`` with ``spec.use_sif``), so a job never
pulls on first use.
"""
from __future__ import annotations

import posixpath
import shutil
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Optional, Set

from . import container_jobkind as CJ
from . import hpc as HPC
from . import hpc_local as HL
from .container_jobkind import sanitize_image_ref, sif_name   # re-exported: the image-file naming lives with the invocation
from .hpc_cluster import ClusterTarget, container_dir, generate_cluster_script

PULL_JOB_ID_FILENAME = ".prothub_pull_job_id"
_SCRIPT_NAME = "pull.sh"

# What a scan reports for one image.
READY = "ready"          # <name>.sif is in the container folder
MISSING = "missing"      # not downloaded
PULLING = "pulling"      # a download is in progress
FAILED = "failed"        # a download ran but produced no image (detail says why)

_ACTIVE_SLURM_STATES = {"PENDING", "CONFIGURING", "RUNNING", "COMPLETING", "SUSPENDED", "REQUEUED",
                        "RESIZING", "SIGNALING", "STAGE_OUT"}


def pull_dirname(image_ref: str) -> str:
    """The folder (inside the container folder) holding one image's pull job: script, job id, log."""
    return f".pull_{sanitize_image_ref(image_ref)}"


def local_container_dir(target: ClusterTarget) -> Path:
    return Path(container_dir(target))


def local_dest_for(target: ClusterTarget, image_ref: str) -> Path:
    """Where a local pull's script and log live -- exposed so a caller can tail its log
    (:func:`local_log_tail`) without having started one itself."""
    return local_container_dir(target) / pull_dirname(image_ref)


def local_image_path(target: ClusterTarget, image_ref: str) -> Path:
    return local_container_dir(target) / sif_name(image_ref)


@dataclass
class ContainerState:
    state: str = MISSING
    detail: str = ""


@dataclass
class ScanResult:
    states: Dict[str, ContainerState] = field(default_factory=dict)   # job-kind key -> state
    error: str = ""                                                    # the folder could not be read


@dataclass
class PullSubmitResult:
    ok: bool
    job_id: str = ""
    remote_dir: str = ""
    error: str = ""


def remote_submit(client, target: ClusterTarget, image_ref: str) -> PullSubmitResult:
    """Build, push and submit a one-line Slurm job that downloads `image_ref` into the resource's
    container folder. It gets the same #SBATCH preamble a real job on `target` would (via
    generate_cluster_script), so the pull runs under the same partition/account conditions, not
    assumed identical to the login node's. Never raises."""
    remote_dir = posixpath.join(container_dir(target), pull_dirname(image_ref))
    script_text = generate_cluster_script(target, CJ.pull_invocation(image_ref))

    tmp = Path(tempfile.mkdtemp(prefix="prothub_pull_"))
    try:
        script_path = tmp / _SCRIPT_NAME
        script_path.write_text(script_text)
        script_path.chmod(0o755)

        push_res = HPC.push_directory(client, tmp, remote_dir)
        if not push_res.ok:
            return PullSubmitResult(False, error=push_res.error)

        # _SCRIPT_NAME twice: submit_job always takes a (cluster_script, workflow_script) pair, but the
        # pull invocation never reads $1.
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
    """The pull job's Slurm state (squeue/sacct via HPC.job_status) plus the last line of its own
    ``slurm-<id>.out`` as a human-readable detail. "not started" (ok=True) means this image was never
    submitted for a pull from this target, not an error."""
    remote_dir = posixpath.join(container_dir(target), pull_dirname(image_ref))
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


def _state_from_pull(status: PullStatus) -> ContainerState:
    """A pull job whose image file is not there: still going, or what went wrong."""
    if not status.ok:
        return ContainerState(FAILED, f"could not read the download's status: {status.error}")
    state = status.state.upper()
    if state == "NOT STARTED":
        return ContainerState(MISSING)
    if state in _ACTIVE_SLURM_STATES:
        return ContainerState(PULLING, status.detail or status.state.lower())
    if state == "COMPLETED":
        return ContainerState(FAILED, "the download finished but wrote no image file"
                              + (f" ({status.detail})" if status.detail else ""))
    return ContainerState(FAILED, f"{status.state.lower()}" + (f": {status.detail}" if status.detail else ""))


def _folder_missing(error: str) -> bool:
    """A resource that never downloaded anything has no container folder yet: not an error."""
    low = error.lower()
    return "no such file" in low or "not found" in low or "does not exist" in low


def scan_remote(client, target: ClusterTarget, refs: Dict[str, str]) -> ScanResult:
    """Which of `refs` (job-kind key -> image ref) are on the resource: one listing of the container
    folder, plus a status read for an image whose download job exists but whose file does not.
    Never raises."""
    listing = HPC.list_remote_dir(client, container_dir(target))
    error = ""
    names = {}
    if listing.ok:
        names = {e.name: e for e in listing.entries}
    elif not _folder_missing(listing.error):
        error = listing.error

    result = ScanResult(error=error)
    for key, ref in refs.items():
        entry = names.get(sif_name(ref))
        if entry is not None and not entry.is_dir:
            result.states[key] = ContainerState(READY)
        elif pull_dirname(ref) in names and names[pull_dirname(ref)].is_dir:
            result.states[key] = _state_from_pull(remote_status(client, target, ref))
        else:
            result.states[key] = ContainerState(MISSING)
    return result


def scan_local(target: ClusterTarget, refs: Dict[str, str], active: Optional[Set[str]] = None) -> ScanResult:
    """Local-mode counterpart of :func:`scan_remote`. `active` is the set of keys whose local pull
    process is still running (the caller owns those handles). Never raises."""
    active = active or set()
    result = ScanResult()
    for key, ref in refs.items():
        if local_image_path(target, ref).is_file():
            result.states[key] = ContainerState(READY)
        elif key in active:
            result.states[key] = ContainerState(PULLING, local_log_tail(local_dest_for(target, ref)))
        elif (local_dest_for(target, ref) / "local_run.log").exists():
            tail = local_log_tail(local_dest_for(target, ref))
            result.states[key] = ContainerState(FAILED, tail or "the download did not finish")
        else:
            result.states[key] = ContainerState(MISSING)
    return result


@dataclass
class LocalPullResult:
    ok: bool
    process: Optional[object] = None
    dest: Optional[Path] = None
    error: str = ""


def local_submit(target: ClusterTarget, image_ref: str) -> LocalPullResult:
    """Local-mode counterpart to remote_submit: the same one-line pull as a background subprocess via
    hpc_local.run_local, tracked by the caller (HpcController) through its own handle."""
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
    """Last non-empty line of a local pull's log (hpc_local.run_local's "local_run.log"); "" if none.
    Whether it is still running is for the caller to say from its subprocess handle -- a log tail alone
    cannot tell "still going" from "finished"."""
    log_path = dest / "local_run.log"
    if not log_path.exists():
        return ""
    lines = [line.strip() for line in log_path.read_text(errors="replace").splitlines() if line.strip()]
    return lines[-1] if lines else ""
