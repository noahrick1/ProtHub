"""Keep a component's attached AMBER prmtop/inpcrd in lockstep with
atom-removing edits -- the AMBER analogue of :mod:`prothub.builds.charmm.resync`.

tleap writes a prmtop/inpcrd pair in exactly the order of the working
universe it was built from (see
:func:`prothub.builds.amberff.backend.generate_amber`), so the same "ascending
keep-index subset, never reorders or adds atoms" guarantee
:mod:`prothub.core.commands`'s ``prune_command`` provides is exactly what
makes stripping the prmtop here safe without re-running tleap -- identical
reasoning to the PSF case, just with ParmEd's own ``.strip()`` operating on
both files of the pair instead of one PSF plus a companion PDB.
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Optional, Tuple

import numpy as np

from prothub.core import artifacts as AK
from . import backend as BACK


def strip_linked_amber(prmtop_path, inpcrd_path, keep_indices) -> Optional[Tuple[Path, Path]]:
    """Rebuild ``prmtop_path``/``inpcrd_path`` restricted to ``keep_indices``
    (ascending indices into the structure the pair currently matches).
    Returns the new ``(prmtop_path, inpcrd_path)`` pair on success, or None
    if it couldn't be done -- the caller should then detach the stale
    artifact rather than pair it with a mismatched export.
    """
    try:
        import parmed
        struct = parmed.load_file(str(prmtop_path), xyz=str(inpcrd_path))
    except Exception:
        return None

    n = len(struct.atoms)
    keep = np.asarray(keep_indices, dtype=int)
    if keep.size == 0 or keep.size > n or keep.max(initial=-1) >= n:
        return None
    remove = np.ones(n, dtype=bool)
    remove[keep] = False
    try:
        struct.strip(remove.tolist())
    except Exception:
        return None

    out_dir = Path(tempfile.mkdtemp(prefix="prothub_ambersync_"))
    new_prmtop = out_dir / "edited.prmtop"
    new_inpcrd = out_dir / "edited.inpcrd"
    try:
        struct.save(str(new_prmtop))
        struct.save(str(new_inpcrd))
    except Exception:
        return None
    return new_prmtop, new_inpcrd


def _resync_amber(artifact: AK.Artifact, keep_indices, new_universe) -> Optional[AK.Artifact]:
    prmtop_path = artifact.paths.get("prmtop")
    inpcrd_path = artifact.paths.get("inpcrd")
    if prmtop_path is None or inpcrd_path is None:
        return None
    synced = strip_linked_amber(prmtop_path, inpcrd_path, keep_indices)
    if synced is None:
        return None
    new_prmtop, new_inpcrd = synced
    return AK.Artifact(kind="amber", paths={"prmtop": new_prmtop, "inpcrd": new_inpcrd},
                       backend=artifact.backend)


def _load_amber(artifact: AK.Artifact):
    prmtop_path, inpcrd_path = artifact.paths.get("prmtop"), artifact.paths.get("inpcrd")
    if prmtop_path is None or inpcrd_path is None:
        return None
    return BACK.load_amber_universe(prmtop_path, inpcrd_path)


AK.register(AK.ArtifactKind(key="amber", resync=_resync_amber, load=_load_amber))
