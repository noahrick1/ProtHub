"""patches.build_glycolipid_patches: a glycolipid's sugar and ceramide are two
CHARMM residues joined only by the CERA/CERB patch. The structure carries the
link as geometry (sugar O1 at bond distance from the ceramide's C1S, ceramide
without its own O1); built without the patch psfgen invents an O1/HO1 on the
ceramide and nothing bonds the pair. Qt-free, no VMD."""
import warnings
warnings.simplefilter("ignore")

import numpy as np
import MDAnalysis as mda

from prothub.builds.charmm import patches as PA


def _universe(residues, coords):
    """residues: [(resname, [atom names])]; coords: one (x, y, z) per atom."""
    resnames, names, resindex = [], [], []
    for i, (rn, atoms) in enumerate(residues):
        resnames.append(rn)
        for a in atoms:
            names.append(a)
            resindex.append(i)
    n = len(names)
    u = mda.Universe.empty(n, n_residues=len(residues), n_segments=1,
                           atom_resindex=np.array(resindex),
                           residue_segindex=np.zeros(len(residues), dtype=int), trajectory=True)
    u.add_TopologyAttr("names", names)
    u.add_TopologyAttr("resnames", resnames)
    u.add_TopologyAttr("resids", list(range(1, len(residues) + 1)))
    u.add_TopologyAttr("segids", ["X"])
    u.atoms.positions = np.array(coords, dtype=float)
    return u


SUGARS = frozenset({"BGAL", "AGLC"})
CER = ["C1S", "NF"]


def test_beta_sugar_gets_cerb():
    u = _universe([("BGAL", ["C1", "O1"]), ("CER160", CER)],
                  [(0, 0, 0), (1.4, 0, 0), (2.8, 0, 0), (2.8, 5, 0)])
    ps = PA.build_glycolipid_patches(u, SUGARS)
    assert [c.name for c in ps.calls] == ["CERB"], ps.calls
    call = ps.calls[0]
    assert call.named and not call.no_regenerate
    assert u.atoms[call.slots[0]].name == "O1" and u.atoms[call.slots[0]].resname == "BGAL"
    assert u.atoms[call.slots[1]].name == "C1S" and u.atoms[call.slots[1]].resname == "CER160"
    print("a beta sugar next to a ceramide gets CERB (slot 1 sugar O1, slot 2 ceramide C1S) OK")


def test_alpha_sugar_gets_cera():
    u = _universe([("AGLC", ["C1", "O1"]), ("CER160", CER)],
                  [(0, 0, 0), (1.4, 0, 0), (2.8, 0, 0), (2.8, 5, 0)])
    assert [c.name for c in PA.build_glycolipid_patches(u, SUGARS).calls] == ["CERA"]
    print("an alpha sugar gets CERA OK")


def test_not_linked_means_no_patch():
    far = _universe([("BGAL", ["C1", "O1"]), ("CER160", CER)],
                    [(0, 0, 0), (1.4, 0, 0), (30, 0, 0), (30, 5, 0)])
    assert not PA.build_glycolipid_patches(far, SUGARS).calls, "too far apart"
    plain = _universe([("BGAL", ["C1", "O1"]), ("CER160", ["C1S", "O1", "NF"])],
                      [(0, 0, 0), (1.4, 0, 0), (2.8, 0, 0), (2.8, 0.1, 0), (2.8, 5, 0)])
    assert not PA.build_glycolipid_patches(plain, SUGARS).calls, "a ceramide with its own O1 is not glycosylated"
    other = _universe([("BGAL", ["C1", "O1"]), ("POPC", ["C1S", "N"])],
                      [(0, 0, 0), (1.4, 0, 0), (2.8, 0, 0), (2.8, 5, 0)])
    assert not PA.build_glycolipid_patches(other, SUGARS).calls, "only ceramides are linked"
    print("distant, already-complete and non-ceramide pairs get no patch OK")


def test_standin_name_is_resolved():
    u = _universe([("BGAL", ["C1", "O1"]), ("ZZ00", CER)],
                  [(0, 0, 0), (1.4, 0, 0), (2.8, 0, 0), (2.8, 5, 0)])
    real = lambda r: {"ZZ00": "CER160"}.get(str(r.resname).strip().upper(), str(r.resname).strip().upper())
    assert [c.name for c in PA.build_glycolipid_patches(u, SUGARS, real_resname=real).calls] == ["CERB"]
    assert not PA.build_glycolipid_patches(u, SUGARS).calls, "stand-in alone doesn't read as a ceramide"
    print("a stand-in residue name is read as the ceramide it stands for OK")


if __name__ == "__main__":
    test_beta_sugar_gets_cerb()
    test_alpha_sugar_gets_cera()
    test_not_linked_means_no_patch()
    test_standin_name_is_resolved()
    print("\nGLYCOLIPID PATCH OK")
