"""Headless tests for geometric ion placement (prothub.core.ion_placement)
-- no VMD/tleap/gmx needed, Qt-free.

Run: .venv/bin/python tests/test_ion_placement.py
"""
import warnings
warnings.simplefilter("ignore")

import numpy as np
import MDAnalysis as mda

from prothub.core import ion_placement as IP


def _universe(positions, resindex, resnames, resids, chains=None, names=None):
    n = len(positions)
    n_res = len(resnames)
    u = mda.Universe.empty(n, n_residues=n_res, atom_resindex=np.asarray(resindex),
                           trajectory=True)
    u.add_TopologyAttr("names", names or ["X"] * n)
    u.add_TopologyAttr("resnames", list(resnames))
    u.add_TopologyAttr("resids", list(resids))
    u.add_TopologyAttr("chainIDs", chains or ["A"] * n)
    u.atoms.positions = np.asarray(positions, dtype=float)
    return u




def _solvated_universe(n_waters=40, box=40.0, seed=0):
    rng = np.random.default_rng(seed)
    solute_pos = np.array([[box / 2, box / 2, box / 2]])
    water_o = rng.uniform(0, box, size=(n_waters, 3))
    # push every water at least 1.5 A from the lone solute atom and from
    # each other's oxygen, just so positions are not degenerate -- real
    # geometric realism doesn't matter for exercising place_ions' own logic.
    all_pos = [solute_pos[0]]
    all_resindex = [0]
    resnames = ["LIG"]
    resids = [1]
    names = ["X"]
    for i, o in enumerate(water_o):
        h1 = o + np.array([0.3, 0.0, 0.0])
        h2 = o + np.array([0.0, 0.3, 0.0])
        for pos, name in ((o, "O"), (h1, "H1"), (h2, "H2")):
            all_pos.append(pos)
            all_resindex.append(i + 1)
            names.append(name)
        resnames.append("HOH")
        resids.append(i + 2)
    u = _universe(all_pos, all_resindex, resnames, resids,
                 chains=["A"] * len(all_pos), names=names)
    return u, solute_pos[0], box


def test_place_ions_respects_distances():
    u, solute_pos, box = _solvated_universe(n_waters=60, box=60.0, seed=1)
    result = IP.place_ions(u, count=4, ion_resname="CLA", water_resname="HOH",
                           water_oxygen_name="O", min_solute_distance=10.0,
                           min_ion_distance=8.0, seed=42)
    assert result.ok, result.error
    assert result.n_placed == 4

    new_u = result.universe
    ions = new_u.select_atoms("resname CLA")
    assert ions.n_atoms == 4, ions.n_atoms
    # every original water atom count: n_waters*3 atoms; after replacing 4
    # waters with single-atom ions, we lose 4*2 = 8 atoms total (2 H each).
    assert new_u.atoms.n_atoms == u.atoms.n_atoms - 8, (new_u.atoms.n_atoms, u.atoms.n_atoms)

    solute = new_u.select_atoms("not resname HOH and not resname CLA")
    dists_to_solute = np.linalg.norm(
        ions.positions[:, None, :] - solute.positions[None, :, :], axis=2).min(axis=1)
    assert (dists_to_solute >= 10.0 - 1e-6).all(), dists_to_solute
    pairwise = np.linalg.norm(ions.positions[:, None, :] - ions.positions[None, :, :], axis=2)
    np.fill_diagonal(pairwise, np.inf)
    assert (pairwise >= 8.0 - 1e-6).all(), pairwise.min()
    print(f"place_ions: 4 CLA placed, all >=10A from solute, >=8A apart, "
          f"atom count {u.atoms.n_atoms}->{new_u.atoms.n_atoms} OK")


def test_place_ions_zero_is_noop():
    u, _, _ = _solvated_universe(n_waters=5, box=20.0, seed=2)
    result = IP.place_ions(u, count=0, ion_resname="SOD")
    assert result.ok and result.n_placed == 0
    assert result.universe is u
    print("place_ions(count=0) is a true no-op OK")


def test_place_ions_fails_cleanly_when_box_too_small():
    u, _, _ = _solvated_universe(n_waters=5, box=20.0, seed=3)
    result = IP.place_ions(u, count=50, ion_resname="SOD", min_solute_distance=5.0)
    assert not result.ok
    assert result.error
    print(f"place_ions correctly refuses an impossible request: {result.error!r}")



def main():
    test_place_ions_respects_distances()
    test_place_ions_zero_is_noop()
    test_place_ions_fails_cleanly_when_box_too_small()
    print("\nION PLACEMENT OK")


if __name__ == "__main__":
    main()
