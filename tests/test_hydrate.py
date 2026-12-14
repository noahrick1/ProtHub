"""Headless tests for buried-hydration site detection (prothub.core.hydrate).

Qt-free, numpy + scipy only — always runs.
Run: .venv/bin/python tests/test_hydrate.py
"""
import io
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from prothub.core import hydrate as HY
from prothub.core.solvent import BURIAL_NEIGHBOURS

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _cage(n_wall, acceptors, donor=None):
    """A void packed around by `n_wall` nonpolar CB atoms in a 3.5–6 Å shell
    that is open toward +y (so a single buried group has an unambiguous
    direction into the cavity), holding the given lone acceptor 'OD1' atoms
    (each its own ASP residue) near the centre and optionally one donor 'NZ'."""
    rng = np.random.default_rng(0)
    dirs = []
    while len(dirs) < n_wall:
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        if v[1] < 0.35:                       # leave the +y cap clear
            dirs.append(v)
    wall = [v * r for v, r in zip(dirs, rng.uniform(3.5, 6.0, n_wall))]
    coords = list(wall) + [np.asarray(a, float) for a in acceptors]
    resnames = ["ALA"] * n_wall + ["ASP"] * len(acceptors)
    names = ["CB"] * n_wall + ["OD1"] * len(acceptors)
    elements = ["C"] * n_wall + ["O"] * len(acceptors)
    if donor is not None:
        coords.append(np.asarray(donor, float))
        resnames.append("LYS"); names.append("NZ"); elements.append("N")
    n = len(coords)
    u = mda.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n),
                           residue_segindex=np.zeros(n, int), trajectory=True)
    u.add_TopologyAttr("names", names)
    u.add_TopologyAttr("resnames", resnames)
    u.add_TopologyAttr("resids", list(range(1, n + 1)))
    u.add_TopologyAttr("elements", elements)
    u.atoms.positions = np.array(coords, dtype=float)
    return u


def _sites(u, **kw):
    kw.setdefault("burial_neighbours", 8)
    return HY.find_buried_hydration_sites(u, **kw).sites


def test_synthetic():
    # two buried unsatisfied acceptors 3.8 Å apart -> one bridging water
    u = _cage(30, [(-1.9, 0, 0), (1.9, 0, 0)])
    sites = _sites(u)
    assert len(sites) == 1, [s.description for s in sites]
    s = sites[0]
    d = np.linalg.norm(u.select_atoms("name OD1").positions - s.position, axis=1)
    assert s.n_hbonds == 2 and np.all((d >= 2.4) & (d <= 3.4)), (s.n_hbonds, d)
    assert s.burial >= 8
    print(f"buried unsatisfied pair -> 1 bridging water at {d.round(2)} Å OK")

    # not buried: same acceptors, a sparse wall -> nothing
    assert _sites(_cage(4, [(-1.9, 0, 0), (1.9, 0, 0)])) == []
    print("surface (sparse wall) -> no site OK")

    # already satisfied: a donor 2.8 Å from each acceptor -> nothing
    assert _sites(_cage(30, [(-1.9, 0, 0), (1.9, 0, 0)], donor=(0.0, 2.1, 0.0))) == []
    print("satisfied pair (donor bridges) -> no site OK")

    # a single buried acceptor: rejected at the default min_hbonds=2, kept at 1
    u4 = _cage(30, [(0.0, 0.0, 0.0)])
    assert _sites(u4, min_hbonds=2) == []
    got = _sites(u4, min_hbonds=1)
    assert len(got) == 1 and got[0].n_hbonds == 1, [(x.n_hbonds, x.description) for x in got]
    print("single contact: rejected at min_hbonds=2, kept at 1 OK")

    # determinism
    a = _sites(_cage(30, [(-1.9, 0, 0), (1.9, 0, 0)]))[0].position
    b = _sites(_cage(30, [(-1.9, 0, 0), (1.9, 0, 0)]))[0].position
    assert np.allclose(a, b)
    print("deterministic OK")


def test_real():
    for name, min_expected in (("1UBQ", 1), ("3PTB", 1)):
        u = mda.Universe(str(D / f"{name}.pdb"))
        res = HY.find_buried_hydration_sites(u)
        assert res.ok and len(res.sites) >= min_expected, (name, len(res.sites))
        heavy = u.select_atoms("not element H") if hasattr(u.atoms, "elements") else u.atoms
        for s in res.sites:
            assert s.burial >= BURIAL_NEIGHBOURS
            assert s.n_hbonds >= 2 or s.burial >= 20
            dmin = float(np.min(np.linalg.norm(heavy.positions - s.position, axis=1)))
            assert dmin >= 2.2, (name, s.description, dmin)   # no severe clash

        n_before = u.atoms.n_atoms
        merged = HY.add_sites(u, res.sites)
        added = merged.select_atoms(HY.added_water_selection(n_before, merged.atoms.n_atoms))
        assert added.n_atoms == len(res.sites)
        assert set(added.resnames) == {"HOH"} and set(added.names) == {"O"}
        assert len(set(added.resids)) == added.n_atoms, "resids must be unique"
        assert merged.select_atoms("resname HOH").n_residues == \
            u.select_atoms("resname HOH").n_residues + len(res.sites)

        from prothub.core.io_pdb import universe_to_pdb_string
        rt = mda.Universe(io.StringIO(universe_to_pdb_string(merged)), format="PDB")
        assert rt.atoms.n_atoms == merged.atoms.n_atoms
        print(f"{name}: {len(res.sites)} buried site(s), add_sites + round-trip OK "
              f"(top: {res.sites[0].description})")

    # region focus is a real, smaller subset
    u = mda.Universe(str(D / "3PTB.pdb"))
    whole = len(HY.find_buried_hydration_sites(u).sites)
    pocket = len(HY.find_buried_hydration_sites(
        u, region_selection="byres (around 8 (resname BEN))").sites)
    assert pocket <= whole
    print(f"region focus: {pocket} pocket site(s) of {whole} OK")


def test_guards():
    assert HY.find_buried_hydration_sites(mda.Universe.empty(0)).ok
    u = mda.Universe(str(D / "3PTB.pdb"))
    assert HY.find_buried_hydration_sites(u, region_selection="resname ZZZ9").sites == []
    bad = HY.find_buried_hydration_sites(u, region_selection="not not not")
    assert not bad.ok and bad.error
    assert HY.add_sites(u, []).atoms.n_atoms == u.atoms.n_atoms
    print("guards OK")


def main():
    test_synthetic()
    test_real()
    test_guards()
    print("\nHYDRATE OK")


if __name__ == "__main__":
    main()
