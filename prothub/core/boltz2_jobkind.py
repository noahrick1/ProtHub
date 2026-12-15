"""Boltz-2 structure prediction, as a container-backed HPC job kind -- the
second concrete pilot proving container_jobkind.py's abstraction handles a
genuinely different result shape than NAMD's own trajectory, not just "a
second MD engine" (see docs/DEVELOPMENT_NOTES.md's Jobs-tab phase).

Boltz's own code and weights are MIT-licensed (github.com/jwohlwend/boltz:
"can be freely used for both academic and commercial purposes"), unlike
NAMD -- containers/boltz2's image is fully self-contained, no bring-your-
own-binary step.

Scope, deliberately narrow for a first pilot: a single protein chain's
sequence, with an optional template structure to condition the prediction on
(Boltz-2's own real ``templates:`` YAML key -- see
https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md, fetched and
verified directly, not assumed). Whether Boltz-2 specifically ever becomes a
gap-fill backend (the template-conditioned-diffusion idea explored earlier
this session) is a separate, unresolved question noted in
docs/DEVELOPMENT_NOTES.md's Phase 6b -- this job kind is a standalone predictor,
not wired into gap-filling.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Tuple

from . import container_jobkind as CJ
from . import hpc_jobkind as JK

BOLTZ2_IMAGE_REF = "ghcr.io/noahrick1/prothub-boltz2:latest"

# Fixed input filename -- Boltz's own output path is keyed off the input
# file's stem (predictions/<stem>/<stem>_model_0.cif, see the module
# docstring's cited docs page), so keeping this one constant makes the
# output location predictable without needing a glob.
_INPUT_STEM = "job"
_INPUT_RELPATH = f"{_INPUT_STEM}.yaml"

# boltz predict's own default output layout, confirmed for real against a
# genuine run on Rosa (not the docs page cited in this module's own
# docstring, which turned out not to mention this wrapping directory):
# boltz_results_<input stem>/predictions/<input stem>/<input stem>_model_0.cif,
# not predictions/<stem>/... directly under the run directory as first
# assumed -- the first real pulled-back run's collect_outputs() came back
# empty for both declared outputs despite the files genuinely existing,
# which is what caught this.
_RESULTS_DIR = f"boltz_results_{_INPUT_STEM}"


@dataclass
class Boltz2Project:
    name: str = ""
    sequence: str = ""                          # one-letter amino acid codes, single chain
    template_path: Optional[Path] = None         # optional .cif to condition the prediction on
    cluster_target: str = ""


_VALID_AA = frozenset("ACDEFGHIKLMNPQRSTVWYXBZJUO")  # standard 20 + ambiguity/non-standard codes


def _available() -> Tuple[bool, str]:
    return True, ""  # container availability is a run-time concern, resolved inside the
                      # generated script itself -- same as every other container-backed kind.


def validate_project(project: Boltz2Project) -> List[str]:
    problems: List[str] = []
    if not project.name.strip():
        problems.append("Job name is not set.")
    seq = project.sequence.strip().upper()
    if not seq:
        problems.append("No sequence entered.")
    elif not set(seq) <= _VALID_AA:
        bad = sorted(set(seq) - _VALID_AA)
        problems.append(f"Sequence contains non-amino-acid character(s): {', '.join(bad)}")
    if project.template_path is not None:
        if not project.template_path.exists():
            problems.append(f"Template file does not exist: {project.template_path}")
        elif project.template_path.suffix.lower() != ".cif":
            problems.append("Template must be an mmCIF (.cif) file -- Boltz-2's own "
                             "templates: input only accepts CIF.")
    if not project.cluster_target.strip():
        problems.append("No cluster target selected.")
    return problems


def _input_yaml(project: Boltz2Project) -> str:
    lines = [
        "version: 1",
        "sequences:",
        "  - protein:",
        "      id: A",
        f"      sequence: {project.sequence.strip().upper()}",
    ]
    if project.template_path is not None:
        lines += [
            "templates:",
            f"  - cif: {project.template_path.name}",
            "    chain_id: A",
        ]
    return "\n".join(lines) + "\n"


def _plan_stage(project: Boltz2Project, target) -> JK.StagePlan:
    cluster_relpath = f"{project.name}.sh"
    copy_files: List[Tuple[Path, str]] = []
    if project.template_path is not None:
        copy_files.append((project.template_path, project.template_path.name))

    spec = CJ.ContainerJobSpec(
        image_ref=BOLTZ2_IMAGE_REF,
        command=f'/opt/boltz/entrypoint.sh "{_INPUT_RELPATH}"',
        use_sif=True,
    )
    return JK.StagePlan(
        copy_files=copy_files,
        generated_files={_INPUT_RELPATH: _input_yaml(project)},
        executable_relpaths=[cluster_relpath],
        cluster_script_relpath=cluster_relpath,
        cluster_invocation=CJ.invocation_for(spec),
        # Boltz-2 runs wholly inside its image and cannot run without a GPU
        # (PyTorch Lightning aborts with "No supported gpu backend found!"):
        # skip the target's NAMD-era host module list, and request a GPU even
        # if the target preset itself specifies no GPU count.
        containerized=True,
        needs_gpu=True,
        # boltz predict's DataLoader spawns worker subprocesses and PyTorch
        # itself warns a 1-CPU allocation "might get DataLoader running slow or
        # even freeze"; a 1-CPU request also gets minimal per-job memory under
        # a DefMemPerCPU scheduler. 8 is comfortably within any GPU node.
        min_cpus=8,
    )


def register() -> None:
    """Registers the "boltz2" JobKind -- called explicitly, in the desired
    picker order, by hpc_engine.py, not as a module-import side effect (see
    container_jobkind.register()'s own docstring for why: this module
    imports container_jobkind for ContainerJobSpec/invocation_for, and a
    bare top-level JK.register() call in *that* module would otherwise
    register "container" before this module gets the chance to register
    "boltz2", regardless of import order)."""
    JK.register(JK.JobKind(
        key="boltz2", label="Boltz-2",
        description="Predict a single protein chain's structure with Boltz-2, "
                     "optionally conditioned on a template structure -- run "
                     "locally or staged to an HPC cluster with a GPU.",
        run_verb="Run prediction",
        available=_available,
        validate_project=validate_project,
        plan_stage=_plan_stage,
        outputs=[
            JK.JobOutputSpec(
                key="structure", kind="structure", label="Predicted structure",
                discover=JK.glob_output(
                    f"{_RESULTS_DIR}/predictions/{_INPUT_STEM}/{_INPUT_STEM}_model_0.cif")),
            JK.JobOutputSpec(
                key="confidence", kind="file", label="Confidence report (JSON)",
                discover=JK.glob_output(
                    f"{_RESULTS_DIR}/predictions/{_INPUT_STEM}/confidence_{_INPUT_STEM}_model_0.json")),
        ],
        image_ref=BOLTZ2_IMAGE_REF,
    ))
