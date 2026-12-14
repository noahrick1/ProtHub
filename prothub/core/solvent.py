"""Classification of crystallographic water and ions.

Water in a deposited structure is not one thing, and the difference decides
whether removing it is free or destructive:

* Water completing an ion's **first coordination shell** is part of the metal
  site, not solvent. Coordination spheres are mostly water -- a catalytic
  Mg(2+) is routinely five-sixths water-ligated -- so stripping "all water"
  from a structure whose metals are kept leaves a bare, under-coordinated
  charge sitting in the active site, with open coordination positions a
  docking search will happily fill with ligand atoms. That is a worse
  receptor than either keeping everything or deleting the metal too.
* Water touching the **ligand** is holo-specific: its position is defined by
  whichever compound was co-crystallised, so carrying it into docking shapes
  the pocket around the wrong molecule.
* Everything else is buried or bulk solvent, distinguished here by how
  enclosed it is, since a buried water is at least arguably structural while a
  surface one is interchangeable with bulk.

Ions are classified but never dropped by this module. Telling a catalytic
centre from a crystallisation additive (cadmium, mercury, buffer salt) is a
per-target judgement that geometry alone does not settle -- the coordination
counts reported here inform it rather than deciding it.

Only water *retention* is decided per category; which ions exist is taken as
given, because the shells are measured against whatever ions are present.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Set

import numpy as np
from scipy.spatial import cKDTree

from . import labels as LBL
from .bonds import guess_elements
from .presets import ION_RESNAMES, WATER_RESNAMES

# Å. First coordination shell: comfortably past a 2.0-2.4 Å metal-oxygen bond
# and short of the ~3.5 Å second shell, so it captures directly-ligated water
# without sweeping in the layer behind it.
from prothub.core import tunables as _t  # defaults editable in Settings → Structure prep
SHELL_A = _t.value("metal.shell_radius")

# Å. Ligand contact, the same cutoff prothub.core.interactions treats as an
# interaction distance.
LIGAND_CONTACT_A = _t.value("metal.ligand_contact")

# A water with at least this many protein heavy atoms inside BURIAL_RADIUS_A
# counts as buried rather than surface. A crude stand-in for buried solvent
# accessible area -- enough to separate a water in a pocket from one on the
# outside, not a substitute for a real SASA calculation.
BURIAL_RADIUS_A = _t.value("burial.radius")
BURIAL_NEIGHBOURS = _t.value("burial.neighbours")

CATEGORIES = ("metal_shell", "ligand", "buried", "surface")

# Which categories each preparation drops. A docking receptor keeps only what
# belongs to the receptor irrespective of ligand; an MD system keeps every
# water it was given, since a stripped buried site may never refill on
# reachable timescales and the ion would start wrongly coordinated.
PROFILES: Dict[str, Set[str]] = {
    "docking": {"ligand", "buried", "surface"},
    "md": set(),
}

_WATER_SET = {r.upper() for r in WATER_RESNAMES}
_ION_SET = {r.upper() for r in ION_RESNAMES}


@dataclass(frozen=True)
class IonSite:
    """One ion, with the coordination that distinguishes a functional centre
    from a loose additive. Reported only -- see the module docstring."""

    resname: str
    resid: int
    chain: str
    n_protein: int
    n_water: int
    dist_to_ligand: Optional[float]
    label: str = ""          # deposition numbering -- see prothub.core.labels

    def describe(self) -> str:
        where = ("no ligand" if self.dist_to_ligand is None
                 else f"{self.dist_to_ligand:.1f} Å from ligand")
        return (f"{self.resname} {self.label or self.resid} "
                f"(chain {self.chain or '?'}): "
                f"{self.n_protein} protein + {self.n_water} water, {where}")


@dataclass(frozen=True)
class SolventSurvey:
    """What the structure's water and ions are, per water residue."""

    water_resindices: np.ndarray        # residue index of each water
    categories: np.ndarray              # parallel array drawn from CATEGORIES
    ions: List[IonSite]
    ligand_resnames: List[str]          # what was treated as ligand

    def counts(self) -> Dict[str, int]:
        return {c: int((self.categories == c).sum()) for c in CATEGORIES}

    def describe(self) -> str:
        counts = self.counts()
        return ", ".join(f"{counts[c]} {c.replace('_', ' ')}" for c in CATEGORIES)


def _resname_upper(residue) -> str:
    return str(residue.resname).strip().upper()


def _chain_labels(universe) -> np.ndarray:
    """Per-atom chain identity, blank where the structure carries none.

    A universe built in memory has neither attribute, and reading either one
    raises rather than returning empty -- so both are tried before giving up.
    """
    for attr in ("chainIDs", "segids"):
        if hasattr(universe.atoms, attr):
            try:
                return np.asarray(getattr(universe.atoms, attr))
            except Exception:
                continue
    return np.array([""] * len(universe.atoms), dtype=object)


def _ion_atoms(universe, elements: np.ndarray):
    """Monatomic ions, by residue name and by being alone in their residue.

    Residue name alone is unreliable -- CHARMM renames Na to SOD, and a
    one-atom residue called CA is a calcium while a protein atom called CA is
    an alpha carbon -- so the residue must also be the ion by itself.
    """
    keep = []
    for res in universe.residues:
        if res.atoms.n_atoms != 1:
            continue
        if _resname_upper(res) in _ION_SET:
            keep.append(int(res.atoms[0].index))
    return np.array(sorted(keep), dtype=int)


def _ligand_indices(universe, ion_idx: np.ndarray, elements: np.ndarray,
                    ligand_selection: str = ""):
    """Heavy atoms of whatever counts as ligand.

    Defaults to every residue that is neither protein, water, nor an ion. On a
    membrane structure that can pick up a detergent or lipid; harmless for the
    decision this drives -- water near a detergent is dropped as bulk anyway --
    but the resnames are reported so a wrong pick is visible.
    """
    if ligand_selection:
        try:
            ag = universe.select_atoms(ligand_selection)
            return np.asarray(ag.indices, dtype=int), sorted(
                {str(r).strip() for r in ag.residues.resnames})
        except Exception:
            return np.array([], dtype=int), []

    try:
        protein = set(np.asarray(universe.select_atoms("protein").indices).tolist())
    except Exception:
        protein = set()
    ions = set(ion_idx.tolist())
    keep, names = [], set()
    for res in universe.residues:
        if _resname_upper(res) in _WATER_SET:
            continue
        idx = [int(i) for i in res.atoms.indices]
        if not idx or idx[0] in protein or idx[0] in ions:
            continue
        heavy = [i for i in idx if elements[i] != "H"]
        if not heavy:
            continue
        keep.extend(heavy)
        names.add(str(res.resname).strip())
    return np.array(sorted(keep), dtype=int), sorted(names)


def scan(universe, ligand_selection: str = "") -> SolventSurvey:
    """Classify every water in ``universe``; report its ions.

    ``ligand_selection`` overrides the default notion of ligand (see
    :func:`_ligand_indices`) for structures where the automatic choice picks a
    detergent or a crystallisation additive instead of the real compound.
    """
    atoms = universe.atoms
    if not len(atoms):
        return SolventSurvey(np.array([], dtype=int), np.array([], dtype=object), [], [])

    elements = guess_elements(universe)
    positions = np.asarray(atoms.positions, dtype=float)

    water_res = [res for res in universe.residues if _resname_upper(res) in _WATER_SET]
    ion_idx = _ion_atoms(universe, elements)
    lig_idx, lig_names = _ligand_indices(universe, ion_idx, elements, ligand_selection)

    ions = _describe_ions(universe, positions, elements, ion_idx, lig_idx, water_res)
    if not water_res:
        return SolventSurvey(np.array([], dtype=int), np.array([], dtype=object),
                             ions, lig_names)

    # One representative heavy atom per water: hydrogens are absent from most
    # deposited structures and add nothing to any of these distances.
    oxy = []
    for res in water_res:
        heavy = [int(i) for i in res.atoms.indices if elements[i] != "H"]
        oxy.append(heavy[0] if heavy else int(res.atoms[0].index))
    oxy = np.array(oxy, dtype=int)
    wpos = positions[oxy]

    in_shell = _within(wpos, positions[ion_idx], SHELL_A)
    near_lig = _within(wpos, positions[lig_idx], LIGAND_CONTACT_A)

    try:
        prot = universe.select_atoms("protein")
        prot_heavy = np.array([int(i) for i in prot.indices if elements[i] != "H"],
                              dtype=int)
    except Exception:
        prot_heavy = np.array([], dtype=int)
    if len(prot_heavy):
        tree = cKDTree(positions[prot_heavy])
        burial = np.array([len(tree.query_ball_point(x, BURIAL_RADIUS_A)) for x in wpos])
    else:
        burial = np.zeros(len(wpos), dtype=int)

    categories = np.where(
        in_shell, "metal_shell",
        np.where(near_lig, "ligand",
                 np.where(burial >= BURIAL_NEIGHBOURS, "buried", "surface")))

    return SolventSurvey(
        water_resindices=np.array([int(r.resindex) for r in water_res], dtype=int),
        categories=categories.astype(object),
        ions=ions,
        ligand_resnames=lig_names)


def _within(points: np.ndarray, targets: np.ndarray, cutoff: float) -> np.ndarray:
    """Boolean per point: is anything in ``targets`` within ``cutoff``."""
    if not len(points) or not len(targets):
        return np.zeros(len(points), dtype=bool)
    return cKDTree(targets).query(points)[0] <= cutoff


def _describe_ions(universe, positions, elements, ion_idx, lig_idx, water_res
                   ) -> List[IonSite]:
    if not len(ion_idx):
        return []
    try:
        prot = universe.select_atoms("protein")
        donors = np.array([int(i) for i in prot.indices
                           if elements[i] in ("N", "O", "S")], dtype=int)
    except Exception:
        donors = np.array([], dtype=int)
    wat_heavy = np.array([int(i) for res in water_res for i in res.atoms.indices
                          if elements[i] != "H"], dtype=int)

    chains = _chain_labels(universe)
    lig_tree = cKDTree(positions[lig_idx]) if len(lig_idx) else None

    out = []
    for i in ion_idx:
        p = positions[i]
        n_prot = (len(cKDTree(positions[donors]).query_ball_point(p, SHELL_A))
                  if len(donors) else 0)
        n_wat = (len(cKDTree(positions[wat_heavy]).query_ball_point(p, SHELL_A))
                 if len(wat_heavy) else 0)
        atom = universe.atoms[int(i)]
        out.append(IonSite(
            resname=str(atom.resname).strip(), resid=int(atom.resid),
            chain=str(chains[i]).strip(), n_protein=int(n_prot), n_water=int(n_wat),
            label=LBL.resid_label(atom),
            dist_to_ligand=(float(lig_tree.query(p)[0]) if lig_tree is not None else None)))
    return out


def indices_to_drop(universe, survey: SolventSurvey,
                    drop_categories: Sequence[str]) -> np.ndarray:
    """Atom indices of every water in ``drop_categories``.

    Whole residues, never a bare oxygen: a water stripped of its oxygen but
    still carrying hydrogens is a worse structure than either keeping or
    removing it outright.
    """
    drop_set = {str(c) for c in drop_categories}
    if not drop_set or not len(survey.water_resindices):
        return np.array([], dtype=int)

    by_resindex = {int(r): c for r, c in zip(survey.water_resindices, survey.categories)}
    drop: List[int] = []
    for res in universe.residues:
        category = by_resindex.get(int(res.resindex))
        if category is not None and category in drop_set:
            drop.extend(int(i) for i in res.atoms.indices)
    return np.array(sorted(drop), dtype=int)
