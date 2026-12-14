"""Registry of pluggable "build backends" -- interchangeable implementations
that produce a derived build artifact (a PSF, an AMBER prmtop/inpcrd, a
docking receptor PDBQT) from a Component's current universe.

GROMACS is not a build backend: nothing here ever parameterizes a
structure into a GROMACS-native topology -- GROMACS input is prepared by
*converting* an already-built PSF or AMBER prmtop/inpcrd, a separate,
later step with its own registry (see
:mod:`prothub.core.sim_engines`/:mod:`prothub.builds.gromacsprep`), not a
kind registered here.

Generalizes prothub.builds.charmm.backend's pattern -- the only "pick which
implementation runs" precedent that existed in the codebase before this --
from one output kind (PSF, with two backends: psfgen/openmm) to any number
of kinds, each with its own set of interchangeable backends.

Deliberately just a lookup table: plain data, no class hierarchy, and no
generic build()/validate() dispatcher here, because different kinds need
genuinely different build parameters and result shapes (a PSFResult isn't
an AmberResult) -- forcing them through one shared call signature is exactly
the trap prothub.core.docking's CHARMM-to-AMBER adapter shows the cost of.
Each kind keeps its own thin wrapper module (prothub.builds.charmm.backend is the
first, and stays one on top of this) that resolves which registered backend
to use via this registry, then calls and validates it in whatever way is
actually right for that kind -- this module only answers "what's
registered, and is it available."
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Tuple


@dataclass
class BuildBackend:
    kind: str              # "psf", "amber", "pdbqt-receptor"...
    key: str               # "psfgen", "openmm", "tleap"...
    label: str
    tooltip: str
    available: Callable[[], Tuple[bool, str]]
    build: Callable[..., object]
    validate: Optional[Callable[..., list]] = None


_REGISTRY: Dict[str, List[BuildBackend]] = defaultdict(list)


def register(backend: BuildBackend) -> None:
    _REGISTRY[backend.kind].append(backend)


def get(kind: str, key: str) -> Optional[BuildBackend]:
    return next((b for b in _REGISTRY.get(kind, []) if b.key == key), None)


def all_backends(kind: str) -> List[BuildBackend]:
    """Every backend registered for ``kind``, in registration order,
    regardless of availability -- for a picker that lists an unavailable
    option disabled with its reason rather than hiding it (a caller with a
    fixed, known set of keys, like psf/backend.py's psfgen/openmm pair, can
    just call ``get()`` per key instead; this is for a kind whose key set
    isn't fixed ahead of time)."""
    return list(_REGISTRY.get(kind, []))


def available_backends(kind: str) -> List[BuildBackend]:
    """Backends of ``kind`` that can actually run here, in registration
    (preference) order."""
    return [b for b in _REGISTRY.get(kind, []) if b.available()[0]]


def default_backend(kind: str) -> Optional[BuildBackend]:
    """First available backend of ``kind`` -- registration order is
    preference order -- or None if none are available."""
    avail = available_backends(kind)
    return avail[0] if avail else None
