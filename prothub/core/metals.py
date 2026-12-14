"""Geometry-based detection of metal coordination.

A metal centre (Fe, Zn, Cu, Mn, …) is bonded to its protein/cofactor ligands
through *coordinate* bonds that a plain PDB never records and psfgen won't build
on its own — you have to tell it with a patch. Detecting the geometry is purely
mechanical: find each metal, then the N/O/S donor atoms sitting within a
metal-appropriate distance (excluding the metal's own residue, so a heme's four
pyrrole nitrogens — already in the HEME topology — aren't mistaken for external
ligands).

The *chemistry* (which His tautomer, whether a coordinating Cys is deprotonated)
is a judgement call, so every ligand carries a *suggested* deprotonation that the
UI presents for confirmation rather than applying blindly. Patch generation
(:mod:`prothub.builds.charmm.patches`) consumes the confirmed sites.

``Ligand.include`` and ``Ligand.bond`` are two deliberately separate questions,
not one: *is this atom really coordinating the metal* (``include`` — a
geometric/chemical fact, true regardless of what ProtHub does about it, and what
other checks like :func:`prothub.builds.charmm.protonation.flag_metal_conflicts` key off —
a coordinating Glu's carboxylate lone pair is donated to the metal whether or
not a topological bond is ever added for it) vs. *should an explicit bond
patch be applied for it* (``bond`` — a simulation-setup decision). The latter
defaults conservatively off: CHARMM36 has no generic bonded parameters for a
metal-donor bond, so applying one via the generic patch path builds a PSF NAMD
can't actually run — e.g. a calcium ion coordinated by a Glu carboxylate or a
water has no CHARMM36 bonded parameters for that contact. Only a
canonical heme's axial His has real parameters to bond against (CHARMM's
library PHEM patch) and defaults ``bond=True``; every other ligand defaults
``bond=False`` — detected, confirmed, and still available for conflict
cross-checks, but left nonbonded (charge + LJ only, the standard CHARMM36
treatment for a free ion) unless the user opts in with parameters of their
own to back it.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
from scipy.spatial import cKDTree

from .bonds import guess_elements

# Metals we treat as coordination centres. Transition/heavy metals are strong
# candidates; Mg/Ca are often catalytic but also appear as bulk ions, so they're
# included (detected) and left for the user to keep or drop.
COORDINATING_METALS = frozenset({
    "FE", "ZN", "CU", "MN", "CO", "NI", "MO", "W", "V", "CD", "MG", "CA",
})
# Donor atoms that ligate metals.
LIGATING_ELEMENTS = frozenset({"N", "O", "S", "SE", "P"})

# Per-metal maximum metal–donor distance (Å). Generous upper bounds; a hard lower
# bound removes coincident/degenerate contacts.
_CUTOFF = {
    "FE": 2.8, "ZN": 2.7, "CU": 2.7, "MN": 2.8, "CO": 2.7, "NI": 2.6,
    "MO": 2.9, "W": 2.9, "V": 2.8, "CD": 2.8, "MG": 2.6, "CA": 2.9,
}
from prothub.core import tunables as _t  # defaults editable in Settings → Structure prep
_CUTOFF_DEFAULT = _t.value("metal.donor_cutoff")
_LOWER = _t.value("metal.donor_lower")

HEME_RESNAMES = frozenset({"HEM", "HEME", "HEC", "HEA", "HEB", "HEO", "HDD",
                           "HAS", "HP5", "1FH", "2FH"})
# The subset of HEME_RESNAMES that CHARMM's own HEME topology + PHEM patch
# actually cover — non-canonical names (HDD/HEB/…) fall back to the generic,
# unparameterized bond path in prothub.builds.charmm.patches, same as any other metal.
# Shared with patches.py rather than duplicated so the two can't drift apart.
CANON_HEME_RESNAMES = frozenset({"HEME", "HEM", "HEC"})


@dataclass
class Ligand:
    index: int                  # atom index in the universe
    segid: str
    chain: str
    resid: int
    resname: str
    name: str                   # atom name (donor)
    element: str
    distance: float
    is_backbone: bool = False
    include: bool = True        # confirmed as a real coordinating ligand (drop
                                 # spurious detections) — independent of `bond` below
    bond: bool = False          # apply an explicit patch bond for this ligand;
                                 # dataclass-level default only, detect_sites() always
                                 # passes this explicitly (see module docstring)
    # suggested protonation change for the coordinating atom
    deprotonate: bool = False   # default toggle state for the UI
    delete_atom: Optional[str] = None   # H atom name to delete when deprotonating

    def label(self) -> str:
        tag = f" −{self.delete_atom}" if (self.deprotonate and self.delete_atom) else ""
        return (f"{self.resname} {self.resid}{self.chain and ' '+self.chain} "
                f"· {self.name} ({self.distance:.2f} Å){tag}")


@dataclass
class MetalSite:
    index: int
    segid: str
    chain: str
    resid: int
    resname: str
    name: str
    element: str
    ligands: List[Ligand] = field(default_factory=list)
    is_heme: bool = False
    include: bool = True        # default UI selection
    in_receptor: bool = True    # separate from `include` (confirmed real
                                 # coordination, for PSF patching) -- whether
                                 # this metal atom is carried into a receptor
                                 # PDBQT. A site can be a real coordination
                                 # contact without needing to be in a docking
                                 # receptor, or vice versa, so these are
                                 # independent decisions, not aliases.

    @property
    def coordination(self) -> int:
        return len(self.ligands)

    def label(self) -> str:
        kind = "heme Fe" if self.is_heme else self.element.title()
        return (f"{kind} — {self.resname} {self.resid}"
                f"{self.chain and ' '+self.chain} · {self.coordination} ligand(s)")


# ---------------------------------------------------------------------------
# suggested deprotonation for a coordinating donor
# ---------------------------------------------------------------------------
def _deprotonation(resname: str, atom: str):
    """(-> (default_on, H_atom_to_delete)) for a coordinating (resname, atom)."""
    r, a = resname.upper(), atom.upper()
    if r == "CYS" and a in ("SG",):
        return True, "HG1"          # CHARMM thiol H
    if r in ("HIS", "HSD", "HSE", "HSP"):
        if a == "NE2":
            return True, "HE2"      # NE2 coordinates -> deprotonate NE2 (keep HD1 -> HSD)
        if a == "ND1":
            return True, "HD1"      # ND1 coordinates -> deprotonate ND1 (keep HE2 -> HSE)
    if r in ("SER",) and a == "OG":
        return False, "HG1"
    if r in ("THR",) and a == "OG1":
        return False, "HG1"
    if r in ("TYR",) and a == "OH":
        return False, "HH"
    if r in ("LYS",) and a == "NZ":
        return False, "HZ1"
    return False, None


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
        "segid": [str(x).strip() for x in col("segids", "")],
        "chain": [str(x).strip() for x in col("chainIDs", "")],
    }


# ---------------------------------------------------------------------------
# detection
# ---------------------------------------------------------------------------
def detect_sites(u, extra_metals=None) -> List[MetalSite]:
    """Find metal centres and their coordinating N/O/S donors."""
    pos = np.asarray(u.atoms.positions, dtype=float)
    if len(pos) == 0:
        return []
    elements = guess_elements(u)
    metals = COORDINATING_METALS | {m.upper() for m in (extra_metals or ())}

    view = _atom_view(u)
    resid, resname = view["resid"], view["resname"]
    name, segid, chain = view["name"], view["segid"], view["chain"]

    metal_idx = [i for i, e in enumerate(elements) if e in metals]
    donor_idx = np.array([i for i, e in enumerate(elements)
                          if e in LIGATING_ELEMENTS and i not in set(metal_idx)])
    if not metal_idx or len(donor_idx) == 0:
        return []
    donor_tree = cKDTree(pos[donor_idx])

    sites: List[MetalSite] = []
    for mi in metal_idx:
        el = elements[mi]
        cut = _CUTOFF.get(el, _CUTOFF_DEFAULT)
        near = donor_tree.query_ball_point(pos[mi], r=cut)
        m_res_key = (segid[mi], chain[mi], resid[mi], resname[mi])

        # heme if the metal is Fe in a heme residue, or sits in a porphyrin
        # (>=3 in-residue N donors within bonding distance). Computed before
        # the ligand loop below since a ligand's own bonding default depends
        # on it (only a canonical-heme's axial His gets CHARMM's real PHEM
        # parameters; everything else has none — see Ligand.include below).
        in_res_n = sum(1 for i, e in enumerate(elements)
                       if e == "N" and (segid[i], chain[i], resid[i], resname[i]) == m_res_key
                       and float(np.linalg.norm(pos[mi] - pos[i])) < 2.6)
        is_heme = el == "FE" and (resname[mi] in HEME_RESNAMES or in_res_n >= 3)
        is_canon_heme = is_heme and resname[mi] in CANON_HEME_RESNAMES

        ligs: List[Ligand] = []
        for j in near:
            di = int(donor_idx[j])
            # skip donors from the metal's own residue (already in its topology)
            if (segid[di], chain[di], resid[di], resname[di]) == m_res_key:
                continue
            d = float(np.linalg.norm(pos[mi] - pos[di]))
            if d < _LOWER:
                continue
            atom = name[di]
            depro_on, del_h = _deprotonation(resname[di], atom)
            # CHARMM36 has no generic bonded parameters for a metal-donor
            # bond (that's what patches.py's "generic" path would create) --
            # standard practice treats a metal nonbonded (charge + LJ) unless
            # a specific published bonded model exists. The one case this
            # pool actually carries real parameters for is a canonical heme's
            # axial His (CHARMM's library PHEM patch) -- everything else
            # defaults bond=False so a PSF isn't silently built with a bond
            # NAMD can't find parameters for; the user can still opt in per
            # ligand if they have a matching parameter set. `include` (is
            # this really a coordinating ligand at all) stays True regardless
            # -- see module docstring on why these are separate questions.
            is_axial_his = (resname[di].upper() in ("HIS", "HSD", "HSE", "HSP")
                            and atom.upper() in ("NE2", "ND1"))
            default_bond = is_canon_heme and is_axial_his
            ligs.append(Ligand(
                index=di, segid=segid[di], chain=chain[di], resid=resid[di],
                resname=resname[di], name=atom, element=elements[di], distance=d,
                is_backbone=atom in ("N", "O", "OXT"),
                bond=default_bond,
                deprotonate=depro_on, delete_atom=del_h))
        ligs.sort(key=lambda L: L.distance)

        sites.append(MetalSite(
            index=mi, segid=segid[mi], chain=chain[mi], resid=resid[mi],
            resname=resname[mi], name=name[mi], element=el,
            ligands=ligs, is_heme=is_heme))
    return sites


def describe(sites: List[MetalSite]) -> str:
    if not sites:
        return "No metal coordination detected."
    out = []
    for s in sites:
        out.append(s.label())
        for L in s.ligands:
            out.append("    " + L.label())
    return "\n".join(out)
