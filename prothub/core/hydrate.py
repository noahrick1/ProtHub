"""Prospective placement of buried, structurally-justified water molecules —
a geometry-only take on the Dowser idea.

A deposited structure resolves ordered water unevenly (a 3.5 Å cryo-EM map has
almost none; a 1.6 Å crystal has a full pocket), and a downstream step that
needs those waters — an implicit-solvent minimization whose flat membrane slab
treats an internal pocket as lipid, a docking receptor prepared across a panel
of targets — inherits that unevenness as an artefact.

:func:`find_buried_hydration_sites` finds the places a water is doing real work:
a protein hydrogen-bond donor or acceptor that is **buried** (walled in by
protein) and **unsatisfied** (no complementary partner within hydrogen-bond
range). It clusters nearby unsatisfied groups, places one bridging water per
cluster at the geometry that best satisfies them, and keeps it only if it makes
enough good contacts and does not clash. No cavity grid scan, no
interaction-energy criterion, no iterative re-placement — it targets the
high-precision case (a lone buried polar group with an empty coordination slot),
which is the one a binding pocket depends on.

:func:`add_sites` appends the chosen waters as oxygen-only ``HOH`` residues, to
be run **before Generate PSF** — psfgen then builds their hydrogens and segments
them exactly like crystallographic water. It is a coordinate-only edit, force
field agnostic, same as the rest of Modeling.

See ``docs/BURIED_HYDRATION.md`` for the full method write-up. Not a substitute for
Dowser/DowserX where a full internal-cavity survey is wanted.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

from prothub.core import bonds as _bonds
from prothub.core import labels as _labels
from prothub.core.clashes import _excluded_local
from prothub.core.solvent import BURIAL_NEIGHBOURS, BURIAL_RADIUS_A
from prothub.core.presets import WATER_RESNAMES

# --- hydrogen-bond donor / acceptor atoms of the standard residues -----------
# role: "D" donor, "A" acceptor, "DA" both. Backbone is checked first, then the
# side-chain table. Protonation/CHARMM variants normalise onto the base name.
_RESNAME_ALIASES = {
    "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "ASPP": "ASP", "ASH": "ASP", "GLUP": "GLU", "GLH": "GLU", "LSN": "LYS", "LYN": "LYS",
    "CYX": "CYS", "CYM": "CYS",
}
_BACKBONE = {"N": "D", "O": "A", "OT1": "A", "OT2": "A", "OXT": "A"}
_SIDECHAIN = {
    ("SER", "OG"): "DA", ("THR", "OG1"): "DA", ("TYR", "OH"): "DA",
    ("CYS", "SG"): "A",
    ("ASN", "OD1"): "A", ("ASN", "ND2"): "D",
    ("GLN", "OE1"): "A", ("GLN", "NE2"): "D",
    ("ASP", "OD1"): "A", ("ASP", "OD2"): "A",
    ("GLU", "OE1"): "A", ("GLU", "OE2"): "A",
    ("LYS", "NZ"): "D",
    ("ARG", "NE"): "D", ("ARG", "NH1"): "D", ("ARG", "NH2"): "D",
    ("HIS", "ND1"): "DA", ("HIS", "NE2"): "DA",
    ("TRP", "NE1"): "D",
}

# Distance defaults editable in Settings → Analysis & refinement (restart to apply).
from prothub.core import tunables as _t
_HB_MIN = _t.value("hydrate.hbond_min")   # Å — a hydrogen bond between two heavy atoms
_HB_MAX = _t.value("hydrate.hbond_max")
_HB_IDEAL = 2.8        # Å — target water-O ⋯ partner distance for placement
_GOOD_MIN = 2.4        # Å — a "good contact" the placed water makes
_GOOD_MAX = 3.4
_MIN_DIST_POLAR = 2.3  # Å — closer than this to a polar heavy atom is a clash
_MIN_DIST_OTHER = 2.7  # Å — closer than this to any other heavy atom is a clash
_DUP_DIST = 2.2        # Å — closer than this to an existing water O is a duplicate
_CLUSTER_DIST = _t.value("hydrate.cluster_dist")  # Å — unsatisfied polars within this share one water
_DEEP_BURIAL = _t.value("hydrate.deep_burial")    # neighbour count above which a single H-bond is enough

_WATER_SET = {r.upper() for r in WATER_RESNAMES}
_POLAR_ELEMENTS = {"N", "O", "S", "F"}


def _fibonacci_sphere(n: int = 48) -> np.ndarray:
    """`n` roughly-uniform unit vectors — trial directions for placing a water
    around a polar group."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.sin(phi) * np.cos(theta),
                            np.sin(phi) * np.sin(theta), np.cos(phi)])


_FIB_SPHERE = _fibonacci_sphere(48)


@dataclass
class HydrationSite:
    position: np.ndarray                          # proposed water O, Å
    partners: List[Tuple[str, float]]             # [(atom label, distance Å), ...]
    n_hbonds: int
    burial: int                                  # protein heavy-atom neighbours
    score: float
    description: str = ""


@dataclass
class HydrationResult:
    ok: bool
    sites: List[HydrationSite] = field(default_factory=list)
    region_description: str = ""
    error: str = ""


def _role(resname: str, atomname: str) -> Optional[str]:
    rn = _RESNAME_ALIASES.get(resname, resname)
    an = atomname.strip().upper()
    if an in _BACKBONE:
        return _BACKBONE[an]
    return _SIDECHAIN.get((rn, an))


def _complementary(role_a: str, role_b: str) -> bool:
    """Can a group of role_a hydrogen-bond a group of role_b? Water ('DA')
    pairs with anything."""
    return (("D" in role_a and "A" in role_b) or
            ("A" in role_a and "D" in role_b))


def _capacity(role: str, atomname: str) -> int:
    """How many hydrogen bonds a group can make before it counts as satisfied —
    a backbone carbonyl routinely accepts two, everything else one is enough
    to not need a water."""
    return 2 if atomname.strip().upper() in ("O", "OT1", "OT2", "OXT") else 1


def find_buried_hydration_sites(
        universe, *, region_selection: Optional[str] = None,
        min_hbonds: Optional[int] = None,
        burial_neighbours: Optional[int] = None) -> HydrationResult:
    """Ranked :class:`HydrationSite` list for ``universe`` — the buried,
    unsatisfied protein polar groups and one bridging water each.

    ``region_selection`` (an MDAnalysis selection of protein atoms) restricts
    candidate polar groups, e.g. to a binding pocket. ``min_hbonds`` is the
    number of good contacts a placed water must make (2 = a genuine bridge; a
    single contact is accepted only for a very deeply buried group). Both
    numeric arguments default to the Settings values when ``None``."""
    if min_hbonds is None:
        min_hbonds = int(_t.value("hydrate.min_hbonds"))
    if burial_neighbours is None:
        burial_neighbours = int(_t.value("hydrate.burial_neighbours"))
    if universe.atoms.n_atoms == 0:
        return HydrationResult(True, region_description="empty structure")
    try:
        prot = universe.select_atoms("protein")
    except Exception as exc:
        return HydrationResult(False, error=f"could not select protein: {exc}")
    if prot.n_atoms == 0:
        return HydrationResult(True, region_description="no protein")

    elements = _bonds.guess_elements(universe)
    positions = np.asarray(universe.atoms.positions, dtype=float)
    resnames = np.asarray(universe.atoms.resnames)
    names = np.asarray(universe.atoms.names)

    # every protein H-bond group + every existing water O, with its role.
    prot_set = set(int(i) for i in prot.indices)
    polar_idx: List[int] = []
    polar_role: List[str] = []
    for i in prot.indices:
        i = int(i)
        r = _role(str(resnames[i]), str(names[i]))
        if r is not None and elements[i] != "H":
            polar_idx.append(i)
            polar_role.append(r)
    water_o_idx = [int(a.index) for res in universe.residues
                   if str(res.resname).strip().upper() in _WATER_SET
                   for a in res.atoms
                   if elements[int(a.index)] != "H"]
    for i in water_o_idx:
        polar_idx.append(i)
        polar_role.append("DA")

    if not polar_idx:
        return HydrationResult(True, region_description="no polar groups")

    polar_idx_arr = np.array(polar_idx)
    polar_pos = positions[polar_idx_arr]
    polar_tree = cKDTree(polar_pos)

    # bonded-pair exclusion so a group's own covalent neighbour never counts
    # as its hydrogen-bond partner.
    bond_pairs = _bonds.perceive_bonds(universe, elements)
    excluded = _excluded_local(bond_pairs)

    # protein heavy atoms, for the burial proxy and the clash filter.
    prot_heavy_idx = np.array([int(i) for i in prot.indices if elements[i] != "H"])
    prot_heavy_pos = positions[prot_heavy_idx]
    prot_heavy_tree = cKDTree(prot_heavy_pos)
    heavy_idx = np.array([i for i in range(len(elements)) if elements[i] != "H"])
    heavy_pos = positions[heavy_idx]
    heavy_tree = cKDTree(heavy_pos)
    heavy_polar = np.array([elements[i] in _POLAR_ELEMENTS for i in heavy_idx])
    water_o_pos = positions[np.array(water_o_idx)] if water_o_idx else np.zeros((0, 3))

    region = None
    region_description = "whole protein"
    if region_selection:
        try:
            region = set(int(i) for i in universe.select_atoms(region_selection).indices)
            region_description = f"region: {region_selection}"
        except Exception as exc:
            return HydrationResult(False, error=f"bad region selection: {exc}")

    # --- unsatisfied buried protein polar groups -----------------------------
    unsat: List[int] = []            # index into polar_idx_arr
    for k, gi in enumerate(polar_idx_arr):
        gi = int(gi)
        if gi not in prot_set:
            continue
        if region is not None and gi not in region:
            continue
        role = polar_role[k]
        neigh = polar_tree.query_ball_point(positions[gi], _HB_MAX)
        satisfied = 0
        for j in neigh:
            pj = int(polar_idx_arr[j])
            if pj == gi:
                continue
            d = float(np.linalg.norm(positions[gi] - positions[pj]))
            if d < _HB_MIN:
                continue
            key = (min(gi, pj), max(gi, pj))
            if key in excluded:
                continue
            if _complementary(role, polar_role[j]):
                satisfied += 1
        if satisfied >= _capacity(role, str(names[gi])):
            continue
        burial = len(prot_heavy_tree.query_ball_point(positions[gi], BURIAL_RADIUS_A))
        if burial < burial_neighbours:
            continue
        unsat.append(k)

    if not unsat:
        return HydrationResult(True, region_description=region_description)

    # --- cluster them -------------------------------------------------------
    upos = polar_pos[unsat]
    parent = list(range(len(unsat)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    if len(unsat) > 1:
        for a, b in cKDTree(upos).query_pairs(_CLUSTER_DIST, output_type="ndarray"):
            parent[find(a)] = find(b)
    clusters = {}
    for i in range(len(unsat)):
        clusters.setdefault(find(i), []).append(i)

    # --- one water per cluster --------------------------------------------
    def _clashes(p: np.ndarray) -> bool:
        for h in heavy_tree.query_ball_point(p, _MIN_DIST_OTHER + 0.05):
            floor = _MIN_DIST_POLAR if heavy_polar[h] else _MIN_DIST_OTHER
            if float(np.linalg.norm(heavy_pos[h] - p)) < floor:
                return True
        if len(water_o_pos) and float(cKDTree(water_o_pos).query(p)[0]) < _DUP_DIST:
            return True
        return False

    sites: List[HydrationSite] = []
    for members in clusters.values():
        member_pos = upos[members]

        # Trial positions: the least-squares bridging optimum (well-posed for
        # ≥2 members) plus a Fibonacci ring at ideal distance around each
        # member — the ring finds an open direction for a lone group and an
        # unclashed bridge for a pair.
        trials: List[np.ndarray] = []
        if len(member_pos) >= 2:
            r = minimize(
                lambda p: float(np.sum((np.linalg.norm(member_pos - p, axis=1) - _HB_IDEAL) ** 2)),
                member_pos.mean(axis=0), method="Nelder-Mead")
            trials.append(np.asarray(r.x, dtype=float))
        for m in member_pos:
            trials.extend(m + _HB_IDEAL * _FIB_SPHERE)

        deepest = int(max(len(prot_heavy_tree.query_ball_point(m, BURIAL_RADIUS_A))
                          for m in member_pos))

        best = None  # (sort_key, position, partners)
        for p in trials:
            if _clashes(p):
                continue
            # contacts to the cluster's own previously-unsatisfied groups —
            # this is what justifies the water (not just any nearby polar atom).
            md = np.linalg.norm(member_pos - p, axis=1)
            n_own = int(np.sum((md >= _GOOD_MIN) & (md <= _GOOD_MAX)))
            if n_own < min_hbonds and not (n_own >= 1 and deepest >= _DEEP_BURIAL):
                continue
            partners: List[Tuple[str, float]] = []
            for j in polar_tree.query_ball_point(p, _GOOD_MAX):
                d = float(np.linalg.norm(polar_pos[j] - p))
                if _GOOD_MIN <= d <= _GOOD_MAX:
                    atom = universe.atoms[int(polar_idx_arr[j])]
                    partners.append((_labels.atom_label(atom), d))
            residual = float(np.sum((md - _HB_IDEAL) ** 2))
            key = (n_own, len(partners), -residual)
            if best is None or key > best[0]:
                best = (key, np.asarray(p, dtype=float), partners)
        if best is None:
            continue

        _key, p_star, partners = best
        n = len(partners)
        partners.sort(key=lambda t: t[1])
        seed_atom = universe.atoms[int(polar_idx_arr[unsat[members[0]]])]
        sites.append(HydrationSite(
            position=p_star,
            partners=partners,
            n_hbonds=n,
            burial=deepest,
            score=float(n + deepest / 10.0),
            description=(f"bridges {n} group(s) near "
                        f"{_labels.residue_label(seed_atom.residue)}")))

    # drop near-duplicate placements, keep the higher score
    sites.sort(key=lambda s: -s.score)
    kept: List[HydrationSite] = []
    for s in sites:
        if any(float(np.linalg.norm(s.position - k.position)) < _DUP_DIST for k in kept):
            continue
        kept.append(s)

    return HydrationResult(True, sites=kept, region_description=region_description)


def add_sites(universe, sites: List[HydrationSite]):
    """Return a new universe = ``universe`` plus one oxygen-only ``HOH``
    residue per site. Run before Generate PSF; psfgen adds the hydrogens."""
    import MDAnalysis as mda

    from prothub.core.residue_splice import _align_attrs

    keep = universe.copy()
    k = len(sites)
    if k == 0:
        return keep

    base = int(np.max(keep.atoms.resids)) if keep.atoms.n_atoms else 0
    w = mda.Universe.empty(
        k, n_residues=k, atom_resindex=np.arange(k),
        residue_segindex=np.zeros(k, dtype=int), trajectory=True)
    w.add_TopologyAttr("names", ["O"] * k)
    w.add_TopologyAttr("resnames", ["HOH"] * k)
    w.add_TopologyAttr("elements", ["O"] * k)
    w.add_TopologyAttr("resids", list(range(base + 1, base + 1 + k)))
    w.atoms.positions = np.array([s.position for s in sites], dtype=float)

    # chainID from the nearest protein atom (atom-level) so a later PSF build
    # groups each with that chain's waters; segid is a single placeholder — one
    # segment, re-assigned by psfgen anyway.
    prot = keep.select_atoms("protein")
    if prot.n_atoms and hasattr(prot.atoms, "chainIDs"):
        nn = cKDTree(prot.atoms.positions).query(w.atoms.positions)[1]
        src = np.asarray(prot.atoms.chainIDs)
        w.add_TopologyAttr("chainIDs", [str(src[i]) or "W" for i in nn])
    elif hasattr(keep.atoms, "chainIDs"):
        w.add_TopologyAttr("chainIDs", ["W"] * k)
    if hasattr(keep.atoms, "segids"):
        w.add_TopologyAttr("segids", ["W"])
    _align_attrs(keep, w)
    if hasattr(w.atoms, "record_types"):
        w.atoms.record_types = "HETATM"

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return mda.Merge(keep.atoms, w.atoms)


def added_water_selection(n_before: int, n_after: int) -> str:
    """MDAnalysis selection matching the residues :func:`add_sites` appended —
    the atoms past the original count."""
    if n_after <= n_before:
        return "index -1"          # matches nothing
    return f"index {n_before} to {n_after - 1}"
