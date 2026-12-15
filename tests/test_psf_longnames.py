"""psfbuilder._alias_long_resnames: a residue name wider than the PDB's
4-character column must reach psfgen under a unique, recognisable 4-character
stand-in -- never as its truncation, which can be a different real residue
(CER160 -> CER1, a longer ceramide) or collide with a sibling (PAIPE/PAIPG ->
PAIP). Qt-free, no VMD."""
import warnings
warnings.simplefilter("ignore")

import numpy as np
import MDAnalysis as mda

from prothub.builds.charmm import psfbuilder as PB
from prothub.builds.charmm import toppar


def _universe(resnames):
    n = len(resnames)
    u = mda.Universe.empty(n, n_residues=n, n_segments=1, atom_resindex=np.arange(n),
                           residue_segindex=np.zeros(n, dtype=int), trajectory=True)
    u.add_TopologyAttr("names", ["C1"] * n)
    u.add_TopologyAttr("resnames", resnames)
    u.add_TopologyAttr("resids", list(range(1, n + 1)))
    u.add_TopologyAttr("segids", ["X"])
    u.atoms.positions = np.zeros((n, 3))
    return u


def test_stand_ins_are_unique_and_traceable():
    u = _universe(["CER160", "POPC", "PAIPE", "PAIPG", "CER160", "ALA"])
    out, aliases, warns = PB._alias_long_resnames(u)
    names = list(out.residues.resnames)
    assert all(len(n) <= 4 for n in names), names
    assert names[1] == "POPC" and names[5] == "ALA", "short names untouched"
    assert names[0] == names[4], "same real name -> same stand-in"
    assert len({names[0], names[2], names[3]}) == 3, "PAIPE and PAIPG must stay distinct"
    assert aliases[names[0]] == "CER160" and aliases[names[2]] == "PAIPE" \
        and aliases[names[3]] == "PAIPG"
    assert names[0].startswith("CER") and names[2].startswith("PAI"), names
    assert len(warns) == 3 and any("CER160" in w and names[0] in w for w in warns), warns
    assert list(u.residues.resnames)[0] == "CER160", "input universe not modified"
    print("long names get unique stand-ins that keep their leading letters OK")


def test_stand_in_never_lands_on_a_real_residue():
    known = toppar.known_residues()
    u = _universe(["CER160", "LINPI", "ABCDEF"])
    out, aliases, _ = PB._alias_long_resnames(u)
    for tok in aliases:
        assert tok not in known, f"stand-in {tok} is a residue the pool defines"
    if "CER1" in known:
        assert "CER1" not in aliases, "CER160 must not be truncated onto the real CER1"
    # a structure that already uses the obvious token forces the next one
    u2 = _universe(["CER160", "CER0"])
    out2, al2, _ = PB._alias_long_resnames(u2)
    assert "CER0" not in al2 and list(out2.residues.resnames)[1] == "CER0"
    print("stand-ins avoid pool residues and names already in the structure OK")


def test_nothing_to_do():
    u = _universe(["POPC", "CHL1", "ALA"])
    out, aliases, warns = PB._alias_long_resnames(u)
    assert out is u and aliases == {} and warns == []
    print("structures with only short names are untouched OK")


if __name__ == "__main__":
    test_stand_ins_are_unique_and_traceable()
    test_stand_in_never_lands_on_a_real_residue()
    test_nothing_to_do()
    print("\nPSF LONG RESNAMES OK")
