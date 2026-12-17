"""Downloading a curated container image onto a resource, and finding out which ones are already there.

Each resource keeps its images in one visible folder, ``<work_dir>/containers/`` (see
``hpc_cluster.container_dir``), one ``<name>.sif`` per image, so they can be seen and deleted by hand. The Jobs tab's job-kind list uses it two ways:

* **Which containers are present?** :func:`scan_remote` / :func:`scan_local` list that folder (one
  directory listing for a remote resource) and report each image as ready, missing, downloading or failed.
  The Jobs tab runs it whenever the resource changes or connects.
* **Download one.** :func:`remote_submit` / :func:`local_submit` send a one-line pull to the resource: for a
  remote target, by default detached on its login node over SSH (tracked by pid and a log; no scheduler
  involved), or as a small Slurm job (``ClusterTarget.pull_method == "job"``, tracked with squeue/sacct);
  a subprocess for a local one. ``container_jobkind.pull_invocation`` is the line
  it runs; it writes ``<name>.sif.part`` and renames it to ``<name>.sif`` only when the pull succeeded, so a
  ``.sif`` that exists is complete. The download's own script/log live in ``<name>.download/`` beside the
  image.

Jobs then run that file (``container_jobkind.invocation_for(spec)`` with ``spec.use_sif``), so a job never
pulls on first use.
"""
from __future__ import annotations

import dataclasses
import posixpath
import shlex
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
PULL_PID_FILENAME = ".prothub_pull_pid"
PULL_LOG_FILENAME = "pull.log"
_SCRIPT_NAME = "pull.sh"

METHOD_LOGIN = "login"   # ClusterTarget.pull_method: detached on the login node over SSH
METHOD_JOB = "job"       # ClusterTarget.pull_method: a small Slurm job

# What a pull job asks the scheduler for. It is a one-off download, so it needs one CPU, no GPU and no
# software modules, and it must not hold a slot for the target's usual (often day-long) walltime if it
# stalls: the pull script itself gives up well inside this.
PULL_WALLTIME = "01:00:00"


def pull_target(target: ClusterTarget) -> ClusterTarget:
    """`target` reduced to what a download needs; its partition, account and extra #SBATCH lines are kept,
    since those are what the site requires of any job."""
    return dataclasses.replace(target, walltime=PULL_WALLTIME, nodes=1, ntasks_per_node=1,
                               cpus_per_task=1, gpus="")


def _pull_script(target: ClusterTarget, image_ref: str) -> str:
    return generate_cluster_script(pull_target(target), CJ.pull_invocation(image_ref), containerized=True)

# What a scan reports for one image.
READY = "ready"          # <name>.sif is in the container folder
MISSING = "missing"      # not downloaded
PULLING = "pulling"      # a download is in progress
FAILED = "failed"        # a download ran but produced no image (detail says why)

_ACTIVE_SLURM_STATES = {"PENDING", "CONFIGURING", "RUNNING", "COMPLETING", "SUSPENDED", "REQUEUED",
                        "RESIZING", "SIGNALING", "STAGE_OUT"}


def pull_dirname(image_ref: str) -> str:
    """The folder (inside the container folder) holding one image's download: script, job id, log."""
    return f"{sanitize_image_ref(image_ref)}.download"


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
    size: int = 0            # bytes, for a ready image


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


def _login_script(target: ClusterTarget, image_ref: str) -> str:
    """The same pull, as a plain script with no scheduler preamble: the scheduler-free rendering
    generate_cluster_script gives a local target (no #SBATCH lines, no modules), which still defines
    PROTHUB_CONTAINER_DIR."""
    plain = dataclasses.replace(target, is_local=True, modules=[], cpus_per_task=1)
    return generate_cluster_script(plain, CJ.pull_invocation(image_ref), containerized=True)


def _push_script(client, remote_dir: str, script_text: str) -> str:
    """Copy the pull script into `remote_dir`; "" on success, else the error."""
    tmp = Path(tempfile.mkdtemp(prefix="prothub_pull_"))
    try:
        script_path = tmp / _SCRIPT_NAME
        script_path.write_text(script_text)
        script_path.chmod(0o755)
        push_res = HPC.push_directory(client, tmp, remote_dir)
        return "" if push_res.ok else push_res.error
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def remote_submit(client, target: ClusterTarget, image_ref: str) -> PullSubmitResult:
    """Start the download of `image_ref` into the resource's container folder, by the method the
    target asks for (``target.pull_method``): detached on the login node over SSH (the default), or as a
    small Slurm job. Never raises."""
    if target.pull_method == METHOD_JOB:
        return _submit_job(client, target, image_ref)
    return _submit_login(client, target, image_ref)


def _submit_job(client, target: ClusterTarget, image_ref: str) -> PullSubmitResult:
    """Push and submit a one-line Slurm job. It gets the same #SBATCH preamble a real job on `target`
    would (via generate_cluster_script), so the pull runs under the partition/account conditions the
    site requires of any job."""
    remote_dir = posixpath.join(container_dir(target), pull_dirname(image_ref))
    error = _push_script(client, remote_dir, _pull_script(target, image_ref))
    if error:
        return PullSubmitResult(False, error=error)

    # _SCRIPT_NAME twice: submit_job always takes a (cluster_script, workflow_script) pair, but the
    # pull invocation never reads $1.
    submit_res = HPC.submit_job(client, remote_dir, _SCRIPT_NAME, _SCRIPT_NAME)
    if not submit_res.ok:
        return PullSubmitResult(False, error=submit_res.error)

    HPC.write_remote_text(client, posixpath.join(remote_dir, PULL_JOB_ID_FILENAME), submit_res.job_id)
    return PullSubmitResult(True, job_id=submit_res.job_id, remote_dir=remote_dir)


def _submit_login(client, target: ClusterTarget, image_ref: str) -> PullSubmitResult:
    """Push the script and start it on the login node, detached from the SSH session (``nohup`` +
    ``setsid``, all three standard streams redirected) so it outlives the connection and the command
    returns at once. The detached shell writes its own pid to ``.prothub_pull_pid`` before exec'ing the
    script, so the pid recorded is the one that is actually running it."""
    remote_dir = posixpath.join(container_dir(target), pull_dirname(image_ref))
    error = _push_script(client, remote_dir, _login_script(target, image_ref))
    if error:
        return PullSubmitResult(False, error=error)

    cmd = (f"cd {shlex.quote(remote_dir)} && rm -f {PULL_PID_FILENAME} {PULL_LOG_FILENAME} && "
           f"{{ nohup setsid bash -c 'echo $$ > {PULL_PID_FILENAME}; exec bash {_SCRIPT_NAME}' "
           f"> {PULL_LOG_FILENAME} 2>&1 < /dev/null & }} ; sleep 1; cat {PULL_PID_FILENAME}")
    try:
        _, stdout, stderr = client.exec_command(cmd)
        out = stdout.read().decode(errors="replace").strip()
        err = stderr.read().decode(errors="replace").strip()
    except Exception as exc:
        return PullSubmitResult(False, error=str(exc))
    pid = out.splitlines()[-1].strip() if out else ""
    if not pid.isdigit():
        return PullSubmitResult(False, error=err or "the download did not start on the login node")
    return PullSubmitResult(True, job_id=pid, remote_dir=remote_dir)


@dataclass
class PullStatus:
    ok: bool
    state: str = "not started"   # "not started" | a real Slurm state (PENDING/RUNNING/COMPLETED/...)
    detail: str = ""
    error: str = ""


def remote_status(client, target: ClusterTarget, image_ref: str) -> PullStatus:
    """How the download of `image_ref` is going, by the target's pull method, with the last line of its
    own log as a human-readable detail. "not started" (ok=True) means this image was never submitted for
    a pull from this target, not an error."""
    if target.pull_method == METHOD_JOB:
        return _status_job(client, target, image_ref)
    return _status_login(client, target, image_ref)


def _last_line(text: Optional[str]) -> str:
    lines = [line.strip() for line in (text or "").splitlines() if line.strip()]
    return lines[-1] if lines else ""


def _status_login(client, target: ClusterTarget, image_ref: str) -> PullStatus:
    """A login-node download: "RUNNING" while the recorded pid is still a ``pull.sh`` process, else
    "FAILED" (a pull that succeeded has its ``.sif``, which the scan reports before it ever asks here).
    The process is identified by its command line, not just its pid, so a recycled pid belonging to
    something else does not read as a download still going."""
    remote_dir = posixpath.join(container_dir(target), pull_dirname(image_ref))
    pid = (HPC.read_remote_text(client, posixpath.join(remote_dir, PULL_PID_FILENAME)) or "").strip()
    if not pid:
        return PullStatus(True, state="not started")
    if not pid.isdigit():
        return PullStatus(False, error=f"unreadable download pid: {pid!r}")

    try:
        _, stdout, _ = client.exec_command(f"ps -p {pid} -o args= 2>/dev/null")
        args = stdout.read().decode(errors="replace")
    except Exception as exc:
        return PullStatus(False, error=str(exc))
    detail = _last_line(HPC.read_remote_text(client, posixpath.join(remote_dir, PULL_LOG_FILENAME)))
    state = "RUNNING" if _SCRIPT_NAME in args else "FAILED"
    return PullStatus(True, state=state, detail=detail)


def _status_job(client, target: ClusterTarget, image_ref: str) -> PullStatus:
    """The pull job's Slurm state (squeue/sacct via HPC.job_status) plus the last line of its own
    ``slurm-<id>.out``."""
    remote_dir = posixpath.join(container_dir(target), pull_dirname(image_ref))
    job_id = HPC.read_remote_text(client, posixpath.join(remote_dir, PULL_JOB_ID_FILENAME))
    if not job_id:
        return PullStatus(True, state="not started")
    job_id = job_id.strip()

    job = HPC.job_status(client, job_id)
    if not job.ok:
        return PullStatus(False, error=job.error)
    if job.state.upper() == "COMPLETING":
        job.state = _ended_state(client, job_id) or job.state

    detail = _last_line(HPC.read_remote_text(client, posixpath.join(remote_dir, f"slurm-{job_id}.out")))
    return PullStatus(True, state=job.state or "UNKNOWN", detail=detail)


_ENDED_SLURM_STATES = ("CANCELLED", "FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "PREEMPTED",
                       "DEADLINE", "BOOT_FAIL")


def _ended_state(client, job_id: str) -> str:
    """How a job that squeue still lists as COMPLETING actually ended, per sacct; "" if it ended
    normally or sacct says nothing. A cancelled pull whose process will not die stays COMPLETING for as
    long as the node takes to give it up, and is not going to produce an image: it must read as failed,
    not as still downloading. Never raises."""
    try:
        _, stdout, _ = client.exec_command(
            f"sacct -j {shlex.quote(job_id)} -n -X -o State --parsable2 2>/dev/null")
        state = stdout.read().decode(errors="replace").strip().splitlines()[0].strip().upper()
    except Exception:
        return ""
    for ended in _ENDED_SLURM_STATES:
        if state.startswith(ended):                    # sacct writes e.g. "CANCELLED by 57903"
            return ended
    return ""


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
            result.states[key] = ContainerState(READY, size=entry.size)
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
            result.states[key] = ContainerState(READY, size=local_image_path(target, ref).stat().st_size)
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
    script_text = _pull_script(target, image_ref)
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


def format_size(n_bytes: int) -> str:
    """A byte count for people: ``1.5 GB``, ``420 MB``, ``0 B``."""
    size = float(n_bytes)
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if size < 1000 or unit == "TB":
            return f"{size:.0f} {unit}" if unit in ("B", "kB", "MB") else f"{size:.1f} {unit}"
        size /= 1000
    return f"{n_bytes} B"


@dataclass
class DeleteImageResult:
    ok: bool
    error: str = ""


def delete_image(client, target: ClusterTarget, image_ref: str) -> DeleteImageResult:
    """Remove a downloaded image from the resource: its ``.sif`` and its ``<name>.download`` folder, and
    nothing else in the container folder. `client` is None for a local target. Never raises."""
    if not target.work_dir:
        return DeleteImageResult(False, "The resource has no work directory set.")
    sif = posixpath.join(container_dir(target), sif_name(image_ref))
    folder = posixpath.join(container_dir(target), pull_dirname(image_ref))
    if target.is_local:
        try:
            Path(sif).unlink(missing_ok=True)
            if Path(folder).exists():
                shutil.rmtree(folder)
        except OSError as exc:
            return DeleteImageResult(False, str(exc))
        return DeleteImageResult(True)
    for path in (sif, folder):
        res = HPC.delete_remote_dir(client, path)
        if not res.ok:
            return DeleteImageResult(False, res.error)
    return DeleteImageResult(True)
