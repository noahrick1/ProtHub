"""psfbuilder._renumber_fragmented_hetero: autopsf opens a new segment at every
resid that is not the previous one + 1, so a membrane whose lipid types are
interleaved in file order must be numbered as ONE contiguous run (numbering
each lipid type separately still leaves a gap at every change of type -- that
built 110 segments for a one-protein membrane system). Qt-free, no VMD."""
import warnings
warnings.simplefilter("ignore")

import numpy as np
import MDAnalysis as mda

from prothub.builds.charmm import psfbuilder as PB


def _system(resnames, chains, resids):
    n = len(resnames)
    u = mda.Universe.empty(n, n_residues=n, n_segments=1, atom_resindex=np.arange(n),
                           residue_segindex=np.zeros(n, dtype=int), trajectory=True)
    u.add_TopologyAttr("names", ["C1"] * n)
    u.add_TopologyAttr("resnames", resnames)
    u.add_TopologyAttr("resids", resids)
    u.add_TopologyAttr("chainIDs", chains)
    u.add_TopologyAttr("segids", ["X"])
    u.atoms.positions = np.zeros((n, 3))
    return u


def _gaps(resids):
    return sum(1 for a, b in zip(resids, resids[1:]) if b != a + 1)


def test_interleaved_lipids_become_one_run():
    types = ["POPC", "CHL1", "POPE", "CHL1", "POPC", "SSM"] * 20
    prot = ["ALA"] * 5
    u = _system(prot + types, ["A"] * 5 + ["M"] * len(types),
                list(range(1, 6)) + [2 * i + 1 for i in range(len(types))])
    out, warns = PB._renumber_fragmented_hetero(u)
    lip = out.residues[5:]
    assert _gaps(list(lip.resids)) == 0, list(lip.resids)[:12]
    assert min(lip.resids) == 2 * len(types), "must start above every existing resid"
    assert list(out.residues[:5].resids) == [1, 2, 3, 4, 5], "protein untouched"
    assert list(lip.resnames) == types, "atoms/residue order unchanged"
    assert len(warns) == 1 and "interleaved" in warns[0], warns
    print("interleaved lipid types are renumbered as one contiguous run OK")


def test_already_contiguous_untouched():
    types = ["POPC", "CHL1", "POPE"] * 5
    u = _system(types, ["M"] * 15, list(range(1, 16)))
    out, warns = PB._renumber_fragmented_hetero(u)
    assert out is u and warns == []
    print("an already-contiguous membrane is left alone OK")


def test_chains_numbered_separately_and_water_per_resname():
    resnames = ["POPC", "CHL1"] * 4 + ["TIP3"] * 3 + ["TIP3"] * 2
    chains = ["M"] * 8 + ["W"] * 5
    resids = [1, 5, 2, 9, 3, 7, 4, 8] + [10, 11, 13, 14, 20]
    u = _system(resnames, chains, resids)
    out, _ = PB._renumber_fragmented_hetero(u)
    r = list(out.residues.resids)
    assert _gaps(r[:8]) == 0, r[:8]
    assert _gaps(sorted(r[8:])) == 0, r[8:]
    assert len(set(r)) == len(r), "every renumbered residue stays unique"
    print("chains numbered separately; water numbered per resname OK")


def test_alias_pass_residues_leave_the_run():
    """Residues built in the alias pass never reach autopsf; left inside the
    numbering run they would leave a gap in it at every one of them."""
    types = ["POPC", "ZZ00", "POPE", "ZZ00", "POPC", "CHL1"] * 10
    u = _system(types, ["M"] * len(types), [2 * i + 1 for i in range(len(types))])
    out, _ = PB._renumber_fragmented_hetero(u, {"ZZ00"})
    resnames = np.asarray(out.residues.resnames)
    resids = np.asarray(out.residues.resids)
    assert _gaps([int(r) for r in resids[resnames != "ZZ00"]]) == 0
    assert list(resids[resnames == "ZZ00"]) == [2 * i + 1 for i in range(len(types)) if types[i] == "ZZ00"], \
        "aliased residues keep their own numbers"
    print("alias-pass residues are left out of autopsf's numbering run OK")


if __name__ == "__main__":
    test_interleaved_lipids_become_one_run()
    test_already_contiguous_untouched()
    test_chains_numbered_separately_and_water_per_resname()
    test_alias_pass_residues_leave_the_run()
    print("\nHETERO RENUMBER OK")
