"""AmberTools presence, ``$AMBERHOME`` resolution, and the fixed leaprc
lines the tleap build backend sources.

Unlike CHARMM36's topology pool (:mod:`prothub.builds.charmm.toppar`), AmberTools
needs no download step and no three-layer merge of base/downloaded/user
files -- ff14SB and TIP3P water (plus the ion parameter sets that come
bundled with ``leaprc.water.tip3p``, see the module docstring context in
docs/DEVELOPMENT_NOTES.md) all ship inside the AmberTools install itself,
addressed by name (``source leaprc.protein.ff14SB``) rather than resolved
from a pool directory on disk. This module's whole job is: is AmberTools
here, and what is its ``$AMBERHOME``.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Optional, Tuple

from prothub.core.toolfind import find_binary

# Force-field leaprc lines this backend sources today -- fixed rather than
# user-selectable, mirroring psfbuilder's own fixed CHARMM36 base set. A
# second protein force field (ff19SB, say) or water model is future work,
# not a Phase 3 concern.
PROTEIN_LEAPRC = "leaprc.protein.ff14SB"
WATER_LEAPRC = "leaprc.water.tip3p"


def find_tleap() -> Optional[str]:
    return find_binary("tleap")


def find_antechamber() -> Optional[str]:
    return find_binary("antechamber")


def find_parmchk2() -> Optional[str]:
    return find_binary("parmchk2")


def amberhome_for(binary: str) -> Path:
    """Derive ``$AMBERHOME`` from a resolved tool path (``.../bin/tleap``
    -> ``...``).

    AmberTools' own tools consult ``$AMBERHOME`` at runtime (``antechamber``
    shells out to ``sqm`` by name) -- unlike VMD, whose ``find_vmd()``
    callers never need an equivalent env var -- so every AMBER subprocess
    call must set it explicitly rather than assume the environment already
    has it: a packaged, non-activated launch commonly won't (see
    ``find_vmd()``'s own docstring for the same scenario on the CHARMM
    side).
    """
    return Path(binary).resolve().parent.parent


def ambertools_available() -> Tuple[bool, str]:
    """``(available, reason)`` -- ``reason`` explains what's missing when not."""
    if find_tleap() is None:
        return False, "AmberTools not found — conda install -c conda-forge ambertools"
    return True, ""


def env_with_amberhome(base_env: Optional[dict] = None) -> dict:
    """A subprocess environment with ``$AMBERHOME`` set correctly for
    whichever ``tleap`` this process would actually invoke, derived the
    same bin -> prefix way :func:`find_binary` resolves paths.
    """
    env = dict(base_env if base_env is not None else os.environ)
    tleap = find_tleap()
    if tleap:
        env["AMBERHOME"] = str(amberhome_for(tleap))
    return env
