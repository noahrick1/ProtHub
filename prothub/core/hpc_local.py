"""Local, no-SLURM job execution: run the same generated cluster + workflow
scripts that staging already produces (see hpc_engine.py), for whichever job
kind is selected, directly on this machine via subprocess instead of pushing
them to a cluster over SSH.

A simulation campaign can run for hours or days, so this launches
non-blockingly (Popen, not subprocess.run) and lets the caller poll
Popen.poll() / tail the log file — mirrors the local-tool-invocation pattern
already used for VMD in prothub/core/solvate.py, just backgrounded.
"""
from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


@dataclass
class LocalRunResult:
    ok: bool
    process: Optional[subprocess.Popen] = None
    log_path: Optional[Path] = None
    error: str = ""


def run_local(dest_dir: Path, cluster_script_name: str, workflow_script_name: str) -> LocalRunResult:
    """Launch `bash <cluster_script_name> <workflow_script_name>` in
    dest_dir, redirecting stdout+stderr to a log file in dest_dir. Never
    raises — a missing bash/NAMD binary surfaces as ok=False."""
    log_path = dest_dir / "local_run.log"
    try:
        log_file = open(log_path, "w")
        process = subprocess.Popen(
            ["bash", cluster_script_name, workflow_script_name],
            cwd=dest_dir, stdout=log_file, stderr=subprocess.STDOUT,
        )
    except OSError as exc:
        return LocalRunResult(False, error=str(exc))
    return LocalRunResult(True, process=process, log_path=log_path)
