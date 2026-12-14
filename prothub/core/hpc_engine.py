"""Local staging: assembles a runnable job directory from a project +
ClusterTarget, for whichever job kind is being staged (see hpc_jobkind.py;
NAMD, Boltz-2, GROMACS, and a generic Apptainer/Singularity container job
are the four that exist so far -- namd_jobkind.py, boltz2_jobkind.py,
gromacs_jobkind.py, container_jobkind.py). This module is entirely
job-kind-agnostic -- it materializes whatever StagePlan the chosen JobKind
builds (copy trees/files, write generated text, chmod executables, render
the cluster script) without knowing any of that plan's own directory
layout or any kind's own file formats.
"""
from __future__ import annotations

import shutil
import stat
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

from prothub.core import hpc_jobkind as JK
from prothub.core import namd_jobkind
from prothub.core import boltz2_jobkind
from prothub.core import gromacs_jobkind
from prothub.core import container_jobkind
from prothub.core.hpc_cluster import ClusterTarget, generate_cluster_script

# Explicit registration, in the desired order, rather than relying on
# import order as a side channel: JK.all_keys() returns registration order,
# which is also the Jobs tab's job-kind picker's display order -- NAMD
# should stay the picker's default/first entry, then Boltz-2 (a second
# curated, real tool), then GROMACS (a third), then the generic "container"
# kind last. A bare module-import side effect (each module's own
# JK.register() firing at import time) turned out not to be reliable here:
# namd_jobkind.py/boltz2_jobkind.py/gromacs_jobkind.py all import
# container_jobkind for its own ContainerJobSpec/invocation_for building
# blocks, which would silently register "container" first the moment *any*
# of them was imported, regardless of what order this file lists its own
# imports in (confirmed as a real bug, not a hypothetical one, via
# test_ui_hpc.py's own job-kind-order assertion). Each module now exposes
# its own register() function instead of calling JK.register() at module
# load time, so importing a module for its classes/functions has no
# registration side effect at all -- only these four explicit calls do.
namd_jobkind.register()
boltz2_jobkind.register()
gromacs_jobkind.register()
container_jobkind.register()

# Written into every staged job directory so a later pull can tell which
# JobKind produced it (job_status.collect_outputs needs the right JobKind's
# own `outputs` declarations to interpret a pulled run directory) without
# guessing from the directory's contents or trusting whatever job kind
# happens to be selected in the UI *at pull time*, which may have changed
# since the job was submitted.
JOB_KIND_MARKER = ".prothub_job_kind"

_EXECUTABLE = stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH


@dataclass
class StageResult:
    ok: bool
    dest_dir: Optional[Path] = None
    workflow_path: Optional[Path] = None
    cluster_script_path: Optional[Path] = None
    warnings: List[str] = field(default_factory=list)
    error: str = ""


def stage_project(project, target: ClusterTarget, dest_dir: Path,
                  job_kind: str = "namd") -> StageResult:
    """Assemble a runnable project directory at `dest_dir`. Never raises."""
    kind = JK.get(job_kind)
    if kind is None:
        return StageResult(False, error=f"unknown job kind {job_kind!r}")

    problems = kind.validate_project(project)
    if problems:
        return StageResult(False, error="; ".join(problems))

    plan = kind.plan_stage(project, target)
    if not plan.ok:
        return StageResult(False, error=plan.error)

    try:
        dest_dir.mkdir(parents=True, exist_ok=True)
        (dest_dir / JOB_KIND_MARKER).write_text(job_kind)

        for src, rel in plan.copy_trees:
            dest = dest_dir / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copytree(src, dest, dirs_exist_ok=True)

        for src, rel in plan.copy_files:
            dest = dest_dir / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest)

        for rel, text in plan.generated_files.items():
            dest = dest_dir / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(text)

        cluster_script_path = dest_dir / plan.cluster_script_relpath
        cluster_script_path.parent.mkdir(parents=True, exist_ok=True)
        cluster_script_path.write_text(generate_cluster_script(
            target, plan.cluster_invocation, containerized=plan.containerized,
            needs_gpu=plan.needs_gpu, min_cpus=plan.min_cpus))

        for rel in {*plan.executable_relpaths, plan.cluster_script_relpath}:
            (dest_dir / rel).chmod(_EXECUTABLE)
    except OSError as exc:
        return StageResult(False, error=str(exc))

    # generated_files has exactly one entry for every job kind so far (the
    # workflow script); this field has no actual reader today, kept only
    # for whatever a caller might want to report.
    first_generated = next(iter(plan.generated_files), None)
    workflow_path = (dest_dir / first_generated) if first_generated else None
    return StageResult(True, dest_dir=dest_dir, workflow_path=workflow_path,
                        cluster_script_path=cluster_script_path, warnings=plan.warnings)
