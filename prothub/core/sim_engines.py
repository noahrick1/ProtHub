"""Registry of "simulation engines" -- which external MD engine (NAMD or
GROMACS) an already-parameterized build artifact (a CHARMM PSF or an AMBER
prmtop/inpcrd) is being turned into ready-to-run input for.

Mirrors :mod:`prothub.core.build_targets`'s ``BuildTarget`` shape exactly,
but one level downstream: ``build_targets`` governs structure
*parameterization* (CHARMM PSF vs AMBER prmtop/inpcrd); this registry
governs *simulation input preparation* from an already-parameterized
structure -- a separate, later step (see
:mod:`prothub.core.sim_prepare`, :mod:`prothub.builds.gromacsprep`, and
eventually ``prothub.builds.namdprep``). Deliberately data-only, same
policy as ``build_targets``: real behavior stays in each engine's own
``ui_engine.py``/``backend.py``, never here.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple


@dataclass
class SimEngine:
    key: str                               # "namd", "gromacs"
    label: str
    description: str
    available: Callable[[], Tuple[bool, str]]
    accepted_artifact_kinds: List[str] = field(default_factory=list)   # ["psf", "amber"]
    prepare_verb: str = "Prepare input"
    stage_kind_vocab: List[str] = field(default_factory=list)


_REGISTRY: Dict[str, SimEngine] = {}


def register(engine: SimEngine) -> None:
    _REGISTRY[engine.key] = engine


def get(key: str) -> Optional[SimEngine]:
    return _REGISTRY.get(key)


def all_keys() -> List[str]:
    """Registration order -- also any picker's display order."""
    return list(_REGISTRY)
