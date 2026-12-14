"""Steric clash detection.

Flags atom pairs whose van-der-Waals spheres overlap by more than a tolerance,
excluding 1-2 (bonded) and 1-3 (geminal) neighbours. Uses a KD-tree so it scales
to large systems. Detection runs over *all* components together, so contacts
*between* structures (the whole point of assembling a system) are caught; only
intra-component bonded pairs are excluded (atoms in different components are
never bonded).
"""
from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np
from scipy.spatial import cKDTree

from prothub.core import bonds as _bonds
from prothub.core import labels as _labels

# Effective radii (Å) for clash detection. Non-metals use Bondi vdW radii;
# cations use ionic (Shannon) radii — their neutral vdW radii would flag normal
# metal coordination (~2.3 Å to carbonyl/carboxylate O) as severe clashes.
VDW_RADII = {
    "H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "B": 1.92, "SE": 1.90,
    # cations (ionic radii):
    "NA": 1.02, "K": 1.38, "MG": 0.86, "CA": 1.14, "ZN": 0.88, "FE": 0.92,
    "MN": 0.97, "CU": 0.87, "NI": 0.83, "CO": 0.89, "LI": 0.90, "CD": 1.09,
}
from prothub.core import tunables as _t  # defaults editable in Settings → Structure prep
DEFAULT_RADIUS = _t.value("clash.default_radius")

# Heavy atoms that can donate/accept a hydrogen bond: contacts between two of
# them are allowed to overlap by HBOND_ALLOWANCE more before counting as a
# clash (so salt bridges/polar contacts at ~2.6-3.0 Å are not flagged). The
# same allowance also applies to a *donor hydrogen* (one covalently bonded to
# one of these heavy atoms, e.g. a water H or backbone amide H) sitting close
# to an acceptor heavy atom — that is exactly the geometry of a normal,
# healthy H-bond (donor-H...acceptor at ~1.7-2.1 Å), not a steric problem, but
# is easy to miss since the *donor* atom in that pair is a hydrogen, not one
# of these heavy elements itself.
HBOND_ELEMENTS = {"N", "O", "S", "F"}
HBOND_ALLOWANCE = _t.value("clash.hbond_allowance")


def _elements(u) -> np.ndarray:
    return _bonds.guess_elements(u)


def _radii(elements: np.ndarray) -> np.ndarray:
    return np.array([VDW_RADII.get(e, DEFAULT_RADIUS) for e in elements])


def _bond_pairs(u, elements: np.ndarray) -> np.ndarray:
    """Distance-based bond topology from coordinates (ignores CONECT records).

    Delegates to :func:`prothub.core.bonds.perceive_bonds`, which is robust to
    unknown atom types (metals/cofactors) — unlike MDAnalysis' ``guess_bonds``,
    which raises on the first unrecognised element and would leave every bonded
    pair looking like a clash.
    """
    return _bonds.perceive_bonds(u, elements)


def _donor_hydrogens(bond_pairs: np.ndarray, elements: np.ndarray) -> np.ndarray:
    """True for H atoms covalently bonded to a polar heavy atom (N/O/S/F) —
    hydrogen-bond *donor* hydrogens, whose close approach to an acceptor is
    the normal H-bond geometry rather than a steric clash."""
    is_h = elements == "H"
    is_polar_heavy = np.array([e in HBOND_ELEMENTS for e in elements])
    donor = np.zeros(len(elements), dtype=bool)
    for a, b in bond_pairs:
        a, b = int(a), int(b)
        if is_h[a] and is_polar_heavy[b]:
            donor[a] = True
        if is_h[b] and is_polar_heavy[a]:
            donor[b] = True
    return donor


def _excluded_local(bond_pairs: np.ndarray, depth: int = 3) -> set:
    """Pairs within bond-graph distance <= ``depth`` (1-2, 1-3, 1-4) as
    {(a,b) with a<b}. BFS so rings (e.g. aromatic para atoms) are handled."""
    neigh: Dict[int, set] = defaultdict(set)
    for a, b in bond_pairs:
        a, b = int(a), int(b)
        neigh[a].add(b)
        neigh[b].add(a)
    excl = set()
    for start in neigh:
        visited = {start}
        frontier = {start}
        for _ in range(depth):
            nxt = set()
            for x in frontier:
                for y in neigh[x]:
                    if y not in visited:
                        visited.add(y)
                        nxt.add(y)
            frontier = nxt
        for y in visited:
            if y != start:
                excl.add((min(start, y), max(start, y)))
    return excl


def _component_data(c):
    """Cached (uid, excluded-local-pairs, radii, polar, donor_h) for a component.

    Keyed by ``id(universe)``: transforms mutate positions in place (same
    universe) so bonds are reused, while prunes swap in a new universe and
    recompute. This is what lets a ligand moved *into* a protein register as a
    clash — the bond topology is fixed from the clean geometry, not re-guessed
    on the overlapping coordinates (which would "bond" and hide the clash).
    """
    u = c.universe
    uid = id(u)
    cache = getattr(c, "_clash_cache", None)
    if cache is None or cache[0] != uid:
        el = _elements(u)
        bp = _bond_pairs(u, el)
        polar = np.array([e in HBOND_ELEMENTS for e in el])
        donor_h = _donor_hydrogens(bp, el)
        cache = (uid, _excluded_local(bp), _radii(el), polar, donor_h)
        c._clash_cache = cache
    return cache


def ensure_bonds(component) -> None:
    """Prime the bond cache from the component's current (clean) geometry."""
    _component_data(component)


def invalidate_bonds(component) -> None:
    """Force bond re-perception on the next clash check, even though the
    universe object itself hasn't changed (so ``id(universe)`` alone won't
    trigger it) — for a deliberate, in-place geometry fix like an energy
    minimization, where a badly-stretched bond moving back to a normal
    length should stop reading as a clash. Contrast the default caching
    behaviour (`_component_data`), which is deliberately *sticky* for
    transforms/drags: reusing bonds from the clean starting geometry is what
    keeps a dragged-in overlap visible as a clash instead of vanishing."""
    if hasattr(component, "_clash_cache"):
        component._clash_cache = None


def find_clashes(components, tolerance: float = 0.6, max_report: int = 3000):
    """Return (clashes, highlight_map, n_total).

    clashes: list of dicts (capped at ``max_report``) sorted by overlap desc.
    highlight_map: {component_name: np.array of local atom indices in a clash}.
    n_total: full number of clashes (may exceed len(clashes)).
    A clash is ``r_i + r_j - distance > tolerance`` for pairs beyond 1-4.
    """
    comps = [c for c in components if c.n_atoms > 0]
    if not comps:
        return [], {}, 0

    positions_parts, radii_parts, polar_parts, donor_h_parts = [], [], [], []
    starts, offset = [], 0
    excl: set = set()
    for c in comps:
        u = c.universe
        n = u.atoms.n_atoms
        _, excl_local, radii, polar, donor_h = _component_data(c)
        positions_parts.append(u.atoms.positions)
        radii_parts.append(radii)
        polar_parts.append(polar)
        donor_h_parts.append(donor_h)
        for a, b in excl_local:
            excl.add((a + offset, b + offset))
        starts.append(offset)
        offset += n

    positions = np.concatenate(positions_parts, axis=0)
    radii = np.concatenate(radii_parts)
    polar = np.concatenate(polar_parts)
    donor_h = np.concatenate(donor_h_parts)
    starts_arr = np.array(starts)

    if len(positions) < 2:
        return [], {}, 0

    tree = cKDTree(positions)
    pairs = tree.query_pairs(r=2.0 * float(radii.max()), output_type="ndarray")
    if len(pairs) == 0:
        return [], {}, 0

    a, b = pairs[:, 0], pairs[:, 1]
    dist = np.linalg.norm(positions[a] - positions[b], axis=1)
    overlap = radii[a] + radii[b] - dist
    # H-bond/salt-bridge tolerant: both heavy polar atoms (e.g. a salt bridge),
    # or a donor hydrogen sitting close to an acceptor heavy atom (the normal
    # geometry of an actual H-bond, ~1.7-2.1 Å — without this second case a
    # water/backbone donor H doing exactly what it should looks identical to a
    # steric clash, since the donor atom in that pair is the hydrogen, not one
    # of the heavy HBOND_ELEMENTS).
    hbond_pair = ((polar[a] & polar[b])
                 | (polar[a] & donor_h[b]) | (polar[b] & donor_h[a]))
    allowance = np.where(hbond_pair, HBOND_ALLOWANCE, 0.0)
    effective = overlap - allowance
    keep = effective > tolerance

    def to_local(g: int) -> Tuple:
        ci = int(np.searchsorted(starts_arr, g, side="right") - 1)
        return comps[ci], g - starts[ci]

    clashes: List[dict] = []
    hlmap: Dict[str, set] = defaultdict(set)
    n_total = 0
    order = np.argsort(-effective[keep])
    idx_a, idx_b = a[keep][order], b[keep][order]
    dd, oo = dist[keep][order], overlap[keep][order]
    for ga, gb, d, ov in zip(idx_a, idx_b, dd, oo):
        if (int(ga), int(gb)) in excl:
            continue
        n_total += 1
        ca, la = to_local(int(ga))
        cb, lb = to_local(int(gb))
        hlmap[ca.name].add(int(la))
        hlmap[cb.name].add(int(lb))
        if len(clashes) < max_report:
            aa = ca.universe.atoms[la]
            ab = cb.universe.atoms[lb]
            clashes.append({
                "a": f"{ca.name}:{_labels.atom_label(aa)}",
                "b": f"{cb.name}:{_labels.atom_label(ab)}",
                "dist": float(d), "overlap": float(ov),
                "comp_a": ca.name, "idx_a": int(la),
                "comp_b": cb.name, "idx_b": int(lb),
            })

    hl = {k: np.array(sorted(v), dtype=int) for k, v in hlmap.items()}
    return clashes, hl, n_total
