"""Distance-based bond perception from coordinates.

Why this exists: MDAnalysis' ``guess_bonds`` looks up a van-der-Waals radius for
every atom *type* and **raises** on the first unknown one (e.g. ``FE``). A single
such atom — common in real PDBs (metalloproteins, cofactors) — makes it throw,
leaving the structure with *no* bonds. The clash detector then has nothing to
exclude and flags every covalent bond as a clash. NGL avoids this by perceiving
bonds from distances in JS with a fallback radius, which is why its ball+stick
view still shows bonds. We do the same here: guess elements from names, then bond
by ``lower < d < fudge*(r_i + r_j)`` with a default radius for unknown elements,
so one odd atom never wipes out the topology.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

# vdW radii (Å) used ONLY for bond perception (not for clash overlap — that table
# lives in clashes.py and uses ionic radii for cations).
BOND_VDW = {
    "H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "B": 1.92, "SE": 1.90,
    "SI": 2.10,
}
# Defaults live in prothub.core.tunables (editable in Settings → Structure prep);
# a change takes effect on the next launch.
from prothub.core import tunables as _t

BOND_DEFAULT = _t.value("bonds.default_radius")  # unknown/metal: too small to bond at coordination dist.
BOND_FUDGE = _t.value("bonds.fudge")             # bond if d < BOND_FUDGE*(r_i+r_j)
BOND_LOWER = _t.value("bonds.lower")             # ignore coincident/degenerate atoms
DISULFIDE_MAX = _t.value("bonds.disulfide_max")  # S–S sits just past the fudge cutoff; add explicitly


def guess_elements(u) -> np.ndarray:
    """Per-atom element symbols (upper-case), robust to missing/blank elements."""
    els = None
    if hasattr(u.atoms, "elements"):
        els = [str(e).strip().upper() for e in u.atoms.elements]
        if not any(els):
            els = None
    if els is None or not all(els):
        # MDAnalysis.topology.guessers.guess_atom_element is deprecated (2.8.0,
        # removed in 3.0.0) in favor of the new Guessers API -- DefaultGuesser's
        # own guess_atom_element is a direct, non-deprecated replacement (same
        # atomname -> element signature, actually more robust: it iteratively
        # strips characters from both ends instead of just the first).
        from MDAnalysis.guesser.default_guesser import DefaultGuesser
        guesser = DefaultGuesser(None)
        names = u.atoms.names
        base = els if els is not None else [""] * len(names)
        els = [e or guesser.guess_atom_element(str(names[i])).upper()
               for i, e in enumerate(base)]
    return np.array(els)


def perceive_bonds(u, elements=None) -> np.ndarray:
    """Covalent bonds as a sorted, de-duplicated (n, 2) array of atom indices."""
    pos = np.asarray(u.atoms.positions, dtype=float)
    if len(pos) < 2:
        return np.empty((0, 2), dtype=int)
    if elements is None:
        elements = guess_elements(u)
    radii = np.array([BOND_VDW.get(e, BOND_DEFAULT) for e in elements])

    tree = cKDTree(pos)
    cand = tree.query_pairs(r=2.0 * float(radii.max()) * BOND_FUDGE,
                            output_type="ndarray")
    if len(cand):
        a, b = cand[:, 0], cand[:, 1]
        d = np.linalg.norm(pos[a] - pos[b], axis=1)
        thresh = (radii[a] + radii[b]) * BOND_FUDGE
        # hydrogen forms exactly one covalent bond in this codebase's domain
        # (no H2 in proteins/ligands/waters) -- two H atoms sitting close
        # enough to pass the distance cutoff are a real, non-rare case (a
        # donor/acceptor H-bond geometry, not a bond) that BOND_FUDGE alone
        # doesn't distinguish from a genuine X-H covalent bond, so exclude
        # H-H pairs outright rather than tightening the cutoff for everyone.
        not_hh = ~((elements[a] == "H") & (elements[b] == "H"))
        bonds = cand[(d > BOND_LOWER) & (d < thresh) & not_hh]
    else:
        bonds = np.empty((0, 2), dtype=int)

    s_idx = np.where(elements == "S")[0]
    if len(s_idx) >= 2:
        ss = cKDTree(pos[s_idx]).query_pairs(r=DISULFIDE_MAX, output_type="ndarray")
        if len(ss):
            extra = np.column_stack([s_idx[ss[:, 0]], s_idx[ss[:, 1]]])
            bonds = np.vstack([bonds, extra]) if len(bonds) else extra

    if not len(bonds):
        return np.empty((0, 2), dtype=int)
    bonds = np.unique(np.sort(bonds, axis=1), axis=0)
    return _cap_hydrogen_valence(bonds, pos, elements).astype(int)


# The bonded terms a CHARMM PSF carries that MDAnalysis represents on a
# universe. CMAP cross-terms are absent because MDAnalysis' PSF parser does
# not read that section at all -- see adopt_topology.
_TOPOLOGY_TERMS = ("bonds", "angles", "dihedrals", "impropers")


def adopt_topology(universe, source) -> dict:
    """Replace ``universe``'s bonded topology with ``source``'s, term by term.

    Returns ``{term: count}`` for whatever was adopted (e.g. ``{"bonds": 6617,
    "angles": 11512, ...}``), empty if ``source`` carries no topology at all.

    For pairing a structure with a topology file describing the same atoms,
    where only the file is authoritative about connectivity. Anything already
    there -- CONECT records, or bonds perceived from geometry -- is dropped
    first, since a real topology outranks both. Coordinates are untouched:
    the point is to keep the loaded structure exactly as it is and give it
    the topology it was missing.

    Every term is carried rather than bonds alone, so the structure stops
    depending on the file it was paired with: what is needed to write the pair
    back out lives on the universe itself, and anything later reading angles
    or dihedrals finds them present.

    One limit that a round trip cannot recover: MDAnalysis' PSF parser does
    not read the CMAP section, so those cross-terms are already gone by the
    time ``source`` exists here. A PSF regenerated from a universe alone is
    therefore missing CHARMM's backbone correction, and the original file
    remains the only complete copy.

    Atom correspondence is positional and unchecked, so callers must confirm
    the two agree on atom count and ordering first.
    """
    adopted = {}
    for term in _TOPOLOGY_TERMS:
        count = _adopt_term(universe, source, term)
        if count:
            adopted[term] = count
    return adopted


def _adopt_term(universe, source, term: str) -> int:
    """Copy one bonded term across, replacing whatever was there. 0 if
    ``source`` has no such section."""
    try:
        indices = getattr(source, term).indices
    except Exception:
        return 0
    if not len(indices):
        return 0
    try:
        existing = getattr(universe, term)
        if len(existing):
            getattr(universe, f"delete_{term}")(existing)
    except Exception:
        pass                                # attribute absent -- nothing to clear
    getattr(universe, f"add_{term}")(indices)
    return int(len(indices))


def _cap_hydrogen_valence(bonds, pos, elements) -> np.ndarray:
    """Drop all but the shortest bond of any hydrogen given more than one.

    Excluding H-H pairs (above) does not cover the commoner case: a hydrogen
    *bond* puts a donor H roughly 1.6-2.0 Å from an acceptor N/O, which the
    distance rule reads as covalent because the real X-H bond it competes
    with is only ~1.0 Å. The consequence is not one wrong bond but a failed
    analysis -- RDKit refuses a hydrogen with two bonds outright ("Explicit
    valence for atom H, 2, is greater than permitted"), so conversion for
    interaction detection raises instead of returning a molecule.

    Each bond here holds at most one hydrogen (H-H pairs are already gone),
    so hydrogens can be resolved independently, in any order.
    """
    is_h = elements == "H"
    degree = np.bincount(bonds.ravel(), minlength=len(elements))
    crowded = np.where(is_h & (degree > 1))[0]
    if not len(crowded):
        return bonds
    lengths = np.linalg.norm(pos[bonds[:, 0]] - pos[bonds[:, 1]], axis=1)
    keep = np.ones(len(bonds), dtype=bool)
    for h in crowded:
        rows = np.where((bonds == h).any(axis=1))[0]
        keep[rows] = False
        keep[rows[np.argmin(lengths[rows])]] = True
    return bonds[keep]
