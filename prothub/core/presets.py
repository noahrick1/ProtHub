"""Common "strip the redundant stuff" operations.

Each function takes an MDAnalysis ``Universe`` and returns the 0-based indices
of atoms to *drop*. The caller turns that into a reversible prune command.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np
import MDAnalysis as mda

# Residue names commonly used for crystallographic waters and monatomic ions
# (PDB + CHARMM conventions).
WATER_RESNAMES = ["HOH", "WAT", "SOL", "H2O", "TIP", "TIP3", "TIP4", "TIP5", "SPC"]
ION_RESNAMES = [
    "NA", "CL", "K", "CA", "MG", "ZN", "MN", "FE", "CU", "CO", "NI", "CD",
    "NA+", "CL-", "K+", "SOD", "CLA", "POT", "CAL", "MG2", "ZN2", "CES", "RUB",
    "BA", "SR", "LI", "RB", "CS", "BR", "IOD", "I",
]


def _safe_indices(u: mda.Universe, selection: str) -> np.ndarray:
    try:
        return u.select_atoms(selection).indices
    except Exception:
        return np.array([], dtype=int)


def water_drop(u: mda.Universe) -> np.ndarray:
    """Crystallographic / solvent waters."""
    idx = _safe_indices(u, "water")
    if idx.size:
        return idx
    return _safe_indices(u, "resname " + " ".join(WATER_RESNAMES))


def ion_drop(u: mda.Universe) -> np.ndarray:
    """Monatomic ions by residue name."""
    return _safe_indices(u, "resname " + " ".join(ION_RESNAMES))


def hydrogen_drop(u: mda.Universe) -> np.ndarray:
    """All hydrogens. Prefers the element column; falls back to naming."""
    if hasattr(u.atoms, "elements"):
        idx = _safe_indices(u, "element H")
        if idx.size:
            return idx
    # Fallback: names starting with H, or NH/2H style hydrogens.
    return _safe_indices(u, "name H* or name [123]H*")


def altloc_drop(u: mda.Universe) -> np.ndarray:
    """Alternate-location atoms beyond the highest-occupancy one per site."""
    atoms = u.atoms
    if not hasattr(atoms, "altLocs"):
        return np.array([], dtype=int)
    alt = np.asarray(atoms.altLocs)
    labelled = np.array([bool(a and a.strip()) for a in alt])
    if not labelled.any():
        return np.array([], dtype=int)

    occ = (np.asarray(atoms.occupancies)
           if hasattr(atoms, "occupancies") else np.ones(len(atoms)))
    segids = np.asarray(atoms.segids)
    resids = np.asarray(atoms.resids)
    names = np.asarray(atoms.names)

    groups: dict = defaultdict(list)
    for i in np.nonzero(labelled)[0]:
        groups[(segids[i], resids[i], names[i])].append(i)

    drop: list = []
    for idxs in groups.values():
        if len(idxs) <= 1:
            continue  # a lone labelled atom: keep it
        best = max(idxs, key=lambda i: occ[i])
        drop.extend(i for i in idxs if i != best)
    return np.array(sorted(drop), dtype=int)


def duplicate_drop(u: mda.Universe, tol: float = 0.05) -> np.ndarray:
    """Atoms overlapping another atom within ``tol`` Å (keeps the first)."""
    pos = u.atoms.positions
    if len(pos) < 2:
        return np.array([], dtype=int)
    try:
        from scipy.spatial import cKDTree
    except Exception:
        return np.array([], dtype=int)

    tree = cKDTree(pos)
    pairs = tree.query_pairs(r=tol, output_type="ndarray")
    if len(pairs) == 0:
        return np.array([], dtype=int)
    # Drop the higher index of each overlapping pair.
    return np.unique(pairs.max(axis=1)).astype(int)


# name -> (label, function). Order defines button order in the UI.
PRESETS = {
    "water": ("Strip waters", water_drop),
    "ions": ("Strip ions", ion_drop),
    "hydrogens": ("Strip hydrogens", hydrogen_drop),
    "altlocs": ("Resolve altlocs", altloc_drop),
    "duplicates": ("Drop duplicates", duplicate_drop),
}
