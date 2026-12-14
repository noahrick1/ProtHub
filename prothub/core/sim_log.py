"""Trajectory-file discovery for a pulled-back NAMD run.

The vendored NAMD engine (``prothub/resources/namd_engine/02_Simulation_Setup/
00_generate_setup.sh``) nests one level deeper than the staged project root:
``main() { source $1; mkcd $simname; simproc; }`` — ``mkcd $simname`` makes
*another* directory named after the simulation, inside the already
simname-named staged folder. So for a simulation ``X`` staged at ``dest_dir``
(``work_dir/X`` locally, or the equivalent remote path), the actual per-stage
run directories are ``dest_dir/X/<NN>_<kind>/``, each holding that stage's
``<NN>_0<rep>.dcd`` trajectory output (the trailing rep count bumps on
restart — ``01_01.dcd``, ``01_02.dcd``, …).

This module used to also classify a run's overall completed/failed/in-progress
status by tailing and grep'ing each stage's own NAMD log text — that logic
(classify_run/classify_stage_log/local_stage_tail) is retired now that every
container-backed job kind's own entrypoint determines its own success/failure
and reports it directly via status.json (see job_status.py); there is nothing
left for the Python side to re-derive from raw log text. What's kept here is
purely about *finding trajectory output* after a pull, which status.json has
no reason to duplicate.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import List

_STAGE_DIR_RE = re.compile(r"^(\d+)_")
_DCD_FILE_RE = re.compile(r"^\d+_(\d+)\.dcd$")


def numbered_stage_dirs(names: List[str]) -> List[str]:
    """Every "<digits>_..." stage directory name, in ascending numeric (not
    lexicographic) order -- e.g. "02_NPT" after "01_minimize" even once
    there are 10+ stages."""
    numbered = [(int(m.group(1)), n) for n in names if (m := _STAGE_DIR_RE.match(n))]
    return [n for _i, n in sorted(numbered)]


def numbered_dcd_files(names: List[str]) -> List[str]:
    """Every "<NN>_<rep>.dcd" trajectory file in one stage directory, in
    ascending numeric rep order -- the engine's own restart numbering (always
    a literal "0" prefix + the raw rep integer) means "01_010.dcd" (rep 10)
    is lexicographically less than "01_09.dcd" (rep 9) despite being the
    newer file, so this sorts on the parsed integer, not the filename text."""
    numbered = [(int(m.group(1)), n) for n in names if (m := _DCD_FILE_RE.match(n))]
    return [n for _i, n in sorted(numbered)]


def discover_trajectory_files(run_dir: Path) -> List[Path]:
    """Every stage's ``.dcd`` output under ``run_dir`` (the doubly-nested
    ``work_dir/<name>/<name>`` run directory -- see module docstring), in
    chronological order: stage order first, then restart-rep order within a
    stage. A pulled multi-stage simulation's full trajectory is these files
    played back one after another (MDAnalysis's ChainReader, see
    :func:`prothub.core.trajectory.open_trajectory_files`).

    Returns ``[]`` if ``run_dir`` doesn't exist or no stage has produced any
    ``.dcd`` output yet -- a normal state for a queued/early simulation, not
    an error. Never raises."""
    try:
        if not run_dir.is_dir():
            return []
        stage_names = numbered_stage_dirs([p.name for p in run_dir.iterdir() if p.is_dir()])
    except OSError:
        return []
    files: List[Path] = []
    for stage in stage_names:
        stage_dir = run_dir / stage
        try:
            dcd_names = numbered_dcd_files([p.name for p in stage_dir.iterdir() if p.suffix == ".dcd"])
        except OSError:
            continue
        files.extend(stage_dir / n for n in dcd_names)
    return files
