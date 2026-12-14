"""Registers the "gromacs" SimEngine (see :mod:`prothub.core.sim_engines`).
Import this module for its registration side effect -- same convention as
:mod:`prothub.builds.charmm.ui_target`/:mod:`prothub.builds.amberff.ui_target`
registering their own ``BuildTarget``.
"""
from __future__ import annotations

from prothub.core import sim_engines as SE

from . import mdp as MDP


def _gromacs_available() -> "tuple[bool, str]":
    from prothub.core.toolfind import find_binary
    path = find_binary("gmx")
    return (path is not None, "" if path else "gmx (GROMACS) not found on PATH.")


SE.register(SE.SimEngine(
    key="gromacs", label="GROMACS",
    description="Converts an already-built CHARMM PSF or AMBER prmtop/inpcrd "
                "into GROMACS's own .top/.gro input, plus one .mdp per "
                "simulation stage.",
    available=_gromacs_available,
    accepted_artifact_kinds=["psf", "amber"],
    prepare_verb="Prepare input",
    stage_kind_vocab=list(MDP.GROMACS_STAGE_KINDS)))
