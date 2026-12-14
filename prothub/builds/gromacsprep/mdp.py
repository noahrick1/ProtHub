"""GROMACS ``.mdp`` (run-parameter) rendering -- the GROMACS analogue of
:mod:`prothub.core.hpc_defaults`'s NAMD ``GENERAL_*`` schema, same
``(var_name, label, default_rhs_text, widget_kind)`` shape (see
``MDP_FIELD_GROUPS`` below) so a future UI panel can point the existing
field-group builder loop (``jobs_panel.py``) at this schema the same way it
already does for NAMD's. Pure string templating -- no ``gmx`` call, no
subprocess; ``gmx grompp`` is what actually interprets the written file
(see ``workflow.py``).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

# Stages actually understood by this module's per-kind defaults below. A
# project is free to use any subset/order/repeat count -- nothing here
# enforces a fixed pipeline shape, matching core.hpc_project.StageSpec's own
# "kind is just a string, the caller decides the sequence" convention.
GROMACS_STAGE_KINDS = ["minimize", "nvt", "npt", "production"]


@dataclass
class GromacsStageSpec:
    """One ``gmx grompp``/``gmx mdrun`` stage. ``overrides`` values are
    already RHS text for the ``.mdp`` line (e.g. ``"md"`` or ``"0.002"``) --
    mirrors :class:`prothub.core.hpc_project.StageSpec`'s own split between a
    fixed per-kind default set and per-stage overrides."""
    kind: str
    name: str                                  # stage's own output basename, e.g. "02_nvt"
    overrides: Dict[str, str] = field(default_factory=dict)
    label: str = ""           # UI-only note, never emitted to the generated .mdp


# (var_name, label, default_rhs_text, widget_kind) -- widget_kind is
# "text"/"float"/"onoff", same tags as core.hpc_defaults.GENERAL_FIELD_GROUPS;
# "onoff" renders as .mdp's own yes/no spelling, not NAMD's on/off (a future
# UI builder reusing that loop would need its own _quote/_onoff_choices for
# this schema -- "yes"/"no" rather than "on"/"off" -- rather than sharing
# jobs_panel.py's verbatim).
MDP_FIELD_GROUPS: List[Tuple[str, List[Tuple[str, str, str, str]]]] = [
    ("Run control", [
        ("integrator", "Integrator", "md", "text"),
        ("dt", "Timestep (ps)", "0.002", "float"),
        ("nsteps", "Number of steps", "50000", "float"),
    ]),
    ("Output control", [
        ("nstxout", "Coord output freq (steps)", "0", "float"),
        ("nstvout", "Velocity output freq (steps)", "0", "float"),
        ("nstfout", "Force output freq (steps)", "0", "float"),
        ("nstxout-compressed", "Compressed coord freq (steps)", "5000", "float"),
        ("nstlog", "Log freq (steps)", "1000", "float"),
        ("nstenergy", "Energy output freq (steps)", "1000", "float"),
    ]),
    ("Neighbor searching", [
        ("cutoff-scheme", "Cutoff scheme", "Verlet", "text"),
        ("nstlist", "Neighbor list update freq", "20", "float"),
        ("rlist", "Neighbor list cutoff (nm)", "1.2", "float"),
        ("pbc", "Periodic boundary", "xyz", "text"),
    ]),
    ("Electrostatics & VdW", [
        ("coulombtype", "Coulomb type", "PME", "text"),
        ("rcoulomb", "Coulomb cutoff (nm)", "1.2", "float"),
        ("vdwtype", "VdW type", "Cut-off", "text"),
        ("rvdw", "VdW cutoff (nm)", "1.2", "float"),
        ("DispCorr", "Dispersion correction", "EnerPres", "text"),
    ]),
    ("Temperature coupling", [
        ("tcoupl", "Thermostat", "V-rescale", "text"),
        ("tc-grps", "Temperature-coupling groups", "System", "text"),
        ("tau-t", "Temperature time constant (ps)", "1.0", "float"),
        ("ref-t", "Reference temperature (K)", "300", "float"),
    ]),
    ("Pressure coupling", [
        ("pcoupl", "Barostat", "no", "text"),
        ("pcoupltype", "Pressure-coupling type", "isotropic", "text"),
        ("tau-p", "Pressure time constant (ps)", "5.0", "float"),
        ("ref-p", "Reference pressure (bar)", "1.0", "float"),
        ("compressibility", "Compressibility (bar^-1)", "4.5e-5", "float"),
    ]),
    ("Bonds & velocities", [
        ("constraints", "Constraints", "h-bonds", "text"),
        ("continuation", "Continuation from previous stage", "no", "onoff"),
        ("gen-vel", "Generate velocities", "yes", "onoff"),
        ("gen-temp", "Generation temperature (K)", "300", "float"),
        ("gen-seed", "Generation seed", "-1", "float"),
    ]),
]

# Per-stage-kind default overrides layered on top of MDP_FIELD_GROUPS' own
# defaults -- e.g. "minimize" doesn't integrate at all (integrator=steep,
# plus its own emtol/emstep knobs that don't apply to any other kind, so
# they aren't in MDP_FIELD_GROUPS itself -- see render_mdp's docstring) and
# has no meaningful temperature/pressure coupling.
_STAGE_KIND_DEFAULTS: Dict[str, Dict[str, str]] = {
    "minimize": {
        "integrator": "steep", "nsteps": "5000", "emtol": "10.0", "emstep": "0.01",
        "tcoupl": "no", "pcoupl": "no", "gen-vel": "no", "continuation": "no",
    },
    "nvt": {
        "nsteps": "50000", "tcoupl": "V-rescale", "pcoupl": "no",
        "gen-vel": "yes", "continuation": "no",
    },
    "npt": {
        "nsteps": "50000", "tcoupl": "V-rescale", "pcoupl": "C-rescale",
        "gen-vel": "no", "continuation": "yes",
    },
    "production": {
        "nsteps": "500000", "tcoupl": "V-rescale", "pcoupl": "C-rescale",
        "gen-vel": "no", "continuation": "yes",
    },
}


def _all_field_defaults() -> Dict[str, str]:
    return {key: default for _group, fields in MDP_FIELD_GROUPS
            for key, _label, default, _kind in fields}


def effective_mdp_values(stage: GromacsStageSpec,
                         general_overrides: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    """``MDP_FIELD_GROUPS``' own defaults, layered with this stage's kind-
    level defaults (``_STAGE_KIND_DEFAULTS``, which may introduce keys
    ``MDP_FIELD_GROUPS`` itself doesn't list, e.g. ``minimize``'s
    ``emtol``/``emstep``), then ``general_overrides`` (settings shared by
    every stage in the project), then ``stage.overrides`` (this one stage's
    own hand edits) -- same layering order as NAMD's ``GENERAL_*`` defaults
    + ``StageSpec.overrides``. Exposed separately from :func:`render_mdp` so
    a caller (``workflow.py``'s ``-t`` checkpoint decision, keyed off the
    effective ``continuation`` value) can read a stage's actual settings
    without re-deriving this layering itself."""
    values = _all_field_defaults()
    values.update(_STAGE_KIND_DEFAULTS.get(stage.kind, {}))
    if general_overrides:
        values.update(general_overrides)
    values.update(stage.overrides)
    return values


def render_mdp(stage: GromacsStageSpec, general_overrides: Optional[Dict[str, str]] = None) -> str:
    """Pure string templating over :func:`effective_mdp_values`. Never
    raises."""
    values = effective_mdp_values(stage, general_overrides)
    lines = [f"; {stage.name} -- generated by ProtHub, stage kind '{stage.kind}'", ""]
    for key, value in values.items():
        lines.append(f"{key:<24s} = {value}")
    return "\n".join(lines) + "\n"
