"""Generic "attached derived build artifact" concept for a Component.

A Component can have zero or more build artifacts attached to it -- files
derived from its current atom set by some other tool (a CHARMM PSF today;
an AMBER prmtop/inpcrd or a docking receptor PDBQT later), kept alongside
the component so downstream tools (minimization, PDBQT export, HPC handoff)
can reuse them without rebuilding on every click.

The risk that creates: an edit after the artifact was built can change the
atom set out from under it. Each artifact kind registers a ``resync``
function describing how to keep its own attached files in lockstep with an
atom-removing edit (or, if that isn't possible, ``commands.EditComponent``
detaches it rather than carrying it forward silently stale). See
``prothub.builds.charmm.resync`` for the PSF kind's implementation, and
``commands.prune_command`` for where resync is actually invoked.

Each kind also registers a ``load`` function: given the artifact, produce
the live ``mda.Universe`` its files describe (or ``None`` on failure, never
raising) -- the sibling operation to ``resync``, for the moment right after
a fresh build rather than a later edit. This is what keeps the UI layer
generic over which build target actually ran: a caller that just built a
PSF or an AMBER prmtop/inpcrd constructs an ``Artifact`` and calls
``artifacts.get(artifact.kind).load(artifact)`` without needing to know
which loader that is -- the naming/format specifics of whatever tool
produced those files (CHARMM's HSD/TIP3, AMBER's HID/WAT, ...) live only
inside that kind's own ``load``/``resync`` pair, never in the caller.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Optional

import numpy as np


@dataclass
class Artifact:
    kind: str                    # registry key: "psf", "amber", "pdbqt-receptor"...
    # GROMACS input is deliberately not a kind here: it's prepared by
    # *converting* an already-built "psf"/"amber" artifact (see
    # prothub.core.sim_engines/prothub.builds.gromacsprep), not by
    # parameterizing a structure into its own resync-able artifact.
    paths: Dict[str, Path] = field(default_factory=dict)
    backend: str = ""


@dataclass
class ArtifactKind:
    key: str
    # (artifact, keep_indices, new_universe) -> resynced Artifact, or None if
    # the edit can't be reconciled (caller detaches instead).
    resync: Callable[[Artifact, np.ndarray, "object"], Optional[Artifact]]
    # artifact -> a live Universe built from its files, or None on failure
    # (never raises). Optional because a hypothetical artifact kind might
    # have nothing sensible to load back (e.g. a receptor PDBQT is a
    # docking-tool input, not itself a structure to reload).
    load: Optional[Callable[[Artifact], Optional["object"]]] = None


_REGISTRY: Dict[str, ArtifactKind] = {}


def register(kind: ArtifactKind) -> None:
    _REGISTRY[kind.key] = kind


def get(key: str) -> Optional[ArtifactKind]:
    return _REGISTRY.get(key)
