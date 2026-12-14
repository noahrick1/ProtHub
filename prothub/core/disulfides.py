"""Geometry-based detection of candidate disulfide bridges (Cys-Cys).

VMD's ``autopsf`` — the base pass every PSF already goes through (see
:mod:`prothub.builds.charmm.psfbuilder`) — auto-detects and auto-patches disulfides
unconditionally, using a hardcoded 3.0 Å SG-SG cutoff (``proc
::autopsf::find_ssbonds {{dist 3.0}}``, called unconditionally in batch mode).
This module doesn't add new patching behavior — it makes that automatic
behavior visible and overridable: detect the same candidates autopsf would
find, let the user confirm/exclude specific pairs, and
:func:`prothub.builds.charmm.psfbuilder.generate_psf`'s ``manage_disulfides`` flag
suppresses autopsf's own detector only when the user has actually done so.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List

import numpy as np
from scipy.spatial import cKDTree

# Must match VMD autopsf's own hardcoded find_ssbonds cutoff exactly, so this
# list is a truthful preview of what psfgen will do by default.
CUTOFF = 3.0
_LOWER = 1.5   # Å — reject degenerate/overlapping contacts (e.g. duplicate
               # altloc SG); real S-S is ~2.04-2.09 Å.


@dataclass
class DisulfidePair:
    index_a: int
    chain_a: str
    resid_a: int
    index_b: int
    chain_b: str
    resid_b: int
    distance: float
    include: bool = True   # default on: matches what already happens today
                           # automatically, so scanning without further edits
                           # changes nothing for anyone who doesn't touch a
                           # checkbox
    conflict: str = ""     # set by flag_metal_conflicts(); non-empty if
                           # either Cys is also a confirmed metal ligand

    def label(self) -> str:
        tag = f" — {self.conflict}" if self.conflict else ""
        a = f"CYS {self.resid_a}{self.chain_a and ' ' + self.chain_a}"
        b = f"CYS {self.resid_b}{self.chain_b and ' ' + self.chain_b}"
        return f"{a} – {b} ({self.distance:.2f} Å){tag}"


def _atom_view(u):
    """Vectorised per-atom fields with safe fallbacks for optional attributes."""
    ats = u.atoms
    n = len(ats)

    def col(attr, default):
        try:
            return list(getattr(ats, attr))
        except Exception:
            return [default] * n

    return {
        "resid": [int(x) for x in col("resids", 0)],
        "resname": [str(x).upper() for x in col("resnames", "")],
        "name": [str(x).strip() for x in col("names", "")],
        "chain": [str(x).strip() for x in col("chainIDs", "")],
    }


def detect_pairs(u) -> List[DisulfidePair]:
    """Candidate disulfide bridges: CYS SG atoms within ``CUTOFF`` of each
    other. Each Cys is greedily matched to its nearest still-unclaimed
    partner in ascending-distance order — this differs from autopsf's own
    tie-break (which walks SG atoms in atom-index order and takes the first
    higher-index neighbor within cutoff, not necessarily the closest) only
    when one Cys sits within range of two-plus others, a practically
    nonexistent case for real structures.
    """
    pos = np.asarray(u.atoms.positions, dtype=float)
    if len(pos) == 0:
        return []
    view = _atom_view(u)
    resid, resname = view["resid"], view["resname"]
    name, chain = view["name"], view["chain"]

    sg_idx = [i for i in range(len(pos)) if resname[i] == "CYS" and name[i] == "SG"]
    if len(sg_idx) < 2:
        return []
    sg_pos = pos[sg_idx]
    tree = cKDTree(sg_pos)
    raw_pairs = tree.query_pairs(r=CUTOFF, output_type="ndarray")

    candidates = []
    for a, b in raw_pairs:
        ia, ib = sg_idx[int(a)], sg_idx[int(b)]
        d = float(np.linalg.norm(pos[ia] - pos[ib]))
        if d < _LOWER:
            continue
        candidates.append((d, ia, ib))
    candidates.sort(key=lambda t: t[0])

    claimed: set = set()
    pairs: List[DisulfidePair] = []
    for d, ia, ib in candidates:
        if ia in claimed or ib in claimed:
            continue
        claimed.add(ia)
        claimed.add(ib)
        pairs.append(DisulfidePair(
            index_a=ia, chain_a=chain[ia], resid_a=resid[ia],
            index_b=ib, chain_b=chain[ib], resid_b=resid[ib], distance=d))
    pairs.sort(key=lambda p: (p.resid_a, p.resid_b))
    return pairs


def flag_metal_conflicts(pairs: List[DisulfidePair], metal_sites) -> List[DisulfidePair]:
    """Cross-check pairs against confirmed metal-coordinating residues — same
    contract as :func:`prothub.builds.charmm.protonation.flag_metal_conflicts`. A Cys
    that's both a confirmed metal ligand (its SG bonded to a metal, ``HG1``
    deleted) and a disulfide partner (SG-SG bonded, ``HG1`` also deleted) is
    chemically contradictory. Mutates ``pairs`` in place; returns the subset
    newly flagged (state transitioning from no-conflict to conflict) this
    call, for messaging. ``metal_sites``: :class:`prothub.core.metals.MetalSite`
    list.
    """
    ligand_residues = {
        (str(L.chain), int(L.resid))
        for site in metal_sites if site.include
        for L in site.ligands if L.include}
    newly: List[DisulfidePair] = []
    for p in pairs:
        was_conflict = bool(p.conflict)
        a_key, b_key = (p.chain_a, p.resid_a), (p.chain_b, p.resid_b)
        if a_key in ligand_residues or b_key in ligand_residues:
            which = f"CYS {p.resid_a}" if a_key in ligand_residues else f"CYS {p.resid_b}"
            p.conflict = (f"{which} also coordinates a metal site — can't be "
                          "both a metal ligand and a disulfide partner; "
                          "verify before confirming.")
            if not was_conflict:
                p.include = False    # safe default, only on first detection
                newly.append(p)
        else:
            p.conflict = ""
    return newly
