"""Generic container-native job status/output contract, shared by every
container-backed job kind (NAMD, Boltz-2, a generic container job -- see
core.hpc_jobkind.JobOutputSpec for the output-declaration half of this).

Supersedes sim_log.py's own NAMD-specific stage-log-tailing/classification
(classify_run/classify_stage_log/local_stage_tail): those exist to work
around a real problem with NAMD's *un*-containerized invocation -- the
engine's own ``$namdexecution ... || echo ...`` swallows NAMD's exit code, so
a batch script that ran NAMD into a FATAL ERROR partway through still exits 0,
leaving Slurm's own COMPLETED state untrustworthy and forcing the Python side
to re-derive a real verdict by tailing and grep'ing the actual NAMD log text.
Once a job kind's own container entrypoint determines success/failure itself
(with full, zero-network-latency access to whatever log files it produces)
and writes that verdict straight to status.json, there is nothing left for
the Python side to re-derive -- it only ever reads what the container already
decided. sim_log.py itself is kept only for discover_trajectory_files() and
the pure ordering helpers it depends on, still genuinely needed to locate a
pulled NAMD run's trajectory files in stage/restart order; its classification
functions are removed as this module's whole reason to exist.

**The contract**: every container-backed job kind's own entrypoint script
maintains a ``status.json`` file in its current working directory throughout
the job's run -- Apptainer/Singularity's default bind behavior already makes
that the same directory as the staged job directory, both locally and
remotely, so no extra ``--bind`` path is needed for this:

    {"state": "running"|"completed"|"failed", "message": "...", "updated_at": "<ISO8601>"}

``state`` is the only field this module branches on; ``message`` is a
job-kind-specific progress string shown to the user as-is ("Running
02_equil.", "Predicting structure (recycle 2/3)."); ``updated_at`` isn't
consumed by anything today but is there for a future staleness check.
"""
from __future__ import annotations

import json
import posixpath
from dataclasses import dataclass, field
from pathlib import Path
from typing import List

from . import hpc as HPC
from .hpc_jobkind import JobKind

STATUS_FILENAME = "status.json"
_VALID_STATES = frozenset({"running", "completed", "failed"})


@dataclass
class JobStatus:
    ok: bool                  # could the status file be read/parsed at all
    state: str = "unknown"    # "running" | "completed" | "failed" | "unknown"
    message: str = ""
    updated_at: str = ""
    error: str = ""

    @property
    def is_terminal(self) -> bool:
        return self.state in ("completed", "failed")


def parse_status(text: str) -> JobStatus:
    """Pure parse -- tolerant of malformed/unexpected content (an older or
    foreign directory, a job kind whose container hasn't started tracking
    yet). The tracker's own atomic write (write to a temp name, then rename)
    is what keeps a concurrent read from ever seeing a half-written file in
    the first place; this function doesn't need to guard against partial
    JSON itself, only against content that was never valid to begin with."""
    try:
        data = json.loads(text)
    except (json.JSONDecodeError, TypeError):
        return JobStatus(False, error="status.json is not valid JSON")
    state = data.get("state") if isinstance(data, dict) else None
    if state not in _VALID_STATES:
        return JobStatus(False, error=f"status.json has an unrecognized state: {state!r}")
    return JobStatus(True, state=state, message=str(data.get("message", "")),
                      updated_at=str(data.get("updated_at", "")))


def local_job_status(run_dir: Path) -> JobStatus:
    """``run_dir`` not existing, or having no status.json yet, both mean the
    job hasn't started writing status yet (queued, or simply not launched
    under this directory) -- reported as ``ok=True, state="unknown"``, not an
    error. Never raises."""
    path = run_dir / STATUS_FILENAME
    if not path.exists():
        return JobStatus(True, state="unknown")
    try:
        text = path.read_text()
    except OSError as exc:
        return JobStatus(False, error=str(exc))
    return parse_status(text)


def remote_job_status(client, remote_run_dir: str) -> JobStatus:
    """Remote counterpart to :func:`local_job_status`. A missing file (job
    not started yet, or an older/foreign directory) is ``state="unknown"``,
    not an error -- mirrors ``HPC.read_remote_text``'s own "None means doesn't
    exist or can't be read" convention. Never raises."""
    text = HPC.read_remote_text(client, posixpath.join(remote_run_dir, STATUS_FILENAME))
    if text is None:
        return JobStatus(True, state="unknown")
    return parse_status(text)


@dataclass
class CollectedOutput:
    key: str
    label: str
    kind: str
    paths: List[Path] = field(default_factory=list)


def collect_outputs(job_kind: JobKind, run_dir: Path, job_name: str) -> List[CollectedOutput]:
    """Resolve every :class:`~prothub.core.hpc_jobkind.JobOutputSpec` this
    job kind declares against an already-pulled-back local ``run_dir`` (a
    full recursive pull already happened via ``HPC.pull_directory`` or, for
    a local run, ``run_dir`` already *is* the run directory -- this is pure
    local filesystem discovery, no further network transfer). Entries whose
    ``discover`` finds nothing are still returned (``paths=[]``) rather than
    dropped, so a caller can distinguish "declared but not produced yet"
    from "this job kind declares nothing at all"."""
    return [CollectedOutput(spec.key, spec.label, spec.kind, spec.discover(run_dir, job_name))
            for spec in job_kind.outputs]
