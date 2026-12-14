"""Headless tests for named selections, set algebra, multi-component prune.

Qt-free. Run: .venv/bin/python tests/test_selections.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np

from prothub.core.assembly import Assembly
from prothub.core.history import UndoStack
from prothub.core import selections as S

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    asm = Assembly(); stack = UndoStack()
    c3 = asm.load(D / "3PTB.pdb")
    c1 = asm.load(D / "1UBQ.pdb")
    print("loaded:", asm.names(), "| 3PTB", c3.n_atoms, "| 1UBQ", c1.n_atoms)

    prot = S.make_selection(asm, "protein", "all", "prot")
    assert set(prot.members) == {"3PTB", "1UBQ"}
    ben = S.make_selection(asm, "resname BEN", "current:3PTB", "ben")
    assert ben.component_names() == ["3PTB"] and ben.count(asm) == 9
    print("prot(all):", prot.count(asm), "| ben:", ben.count(asm))

    p3 = c3.select_indices("protein").size
    uni = S.union(prot, ben, "u")
    assert uni.evaluate(asm)["3PTB"].size == p3 + 9
    inter = S.intersection(prot, ben, "i")
    assert set(inter.members) == {"3PTB"} and inter.count(asm) == 0
    diff = S.difference(prot, ben, "d")
    assert diff.evaluate(asm)["3PTB"].size == p3
    print(f"algebra: union={uni.count(asm)} intersection={inter.count(asm)} "
          f"difference(3PTB)={diff.evaluate(asm)['3PTB'].size}")

    # custom keyword selections (prothub.core.mda_selections): ligands/ions/lipids
    assert c3.select_indices("ligands").size == 9, "ligands should match BEN"
    assert c3.select_indices("ligand").size == 9, "singular alias works"
    assert c3.select_indices("ions").size == 1, "ions should match the Ca2+"
    assert c3.select_indices("lipids").size == 0
    assert c3.select_indices("ligands or ions").size == 10, "keywords compose"
    # BEN is a ligand, not water/ion → waters are not swept into 'ligands'
    assert c3.select_indices("ligands").size < c3.select_indices("not protein").size
    # 'resname CA' stays a resname VALUE (Ca2+), not shadowed by the ion keyword
    assert c3.select_indices("resname CA").size == 1
    print("custom keywords ligands/ions/lipids: OK")

    # multi-component delete (undoable macro)
    water = S.make_selection(asm, "water", "all", "water")
    n3, n1 = c3.n_atoms, c1.n_atoms
    stack.push(S.build_delete(asm, water, "Delete waters"))
    assert c3.n_atoms < n3 and c1.n_atoms < n1
    stack.undo()
    assert c3.n_atoms == n3 and c1.n_atoms == n1, "macro undo failed"
    print("multi-component delete + undo restores both: OK")

    # keep-only a 3PTB-only selection removes 1UBQ entirely
    sel3 = S.make_selection(asm, "protein", "current:3PTB", "just3")
    stack.push(S.build_keep_only(asm, sel3, "Keep only 3PTB protein"))
    assert asm.names() == ["3PTB"] and asm.get("3PTB").n_atoms == p3
    stack.undo()
    assert asm.names() == ["3PTB", "1UBQ"] and asm.get("1UBQ").n_atoms == n1
    print("cross-structure keep-only + undo: OK")

    # set beta/occupancy for a selection (FEP alchemical flags, constraints,
    # fixed atoms, pressure-control exclusion all reuse this same mechanism).
    # 3PTB.pdb is a real crystal structure with genuine, nonzero B-factors/
    # occupancies already loaded -- so the check is "only the selected atoms
    # changed", not "everything else is 0" (which would only hold post-PSF).
    lig_idx = asm.get("3PTB").select_indices("resname BEN")
    beta_before = asm.get("3PTB").universe.atoms.tempfactors.copy()
    lig = S.make_selection(asm, "resname BEN", "current:3PTB", "lig")
    cmd = S.build_set_scalar_column(asm, lig, "beta", -1.0, "Set beta")
    assert cmd is not None
    stack.push(cmd)
    u3 = asm.get("3PTB").universe
    assert (u3.atoms.tempfactors[lig_idx] == -1.0).all(), "BEN's atoms should all be flagged -1.0"
    mask = np.ones(u3.atoms.n_atoms, dtype=bool); mask[lig_idx] = False
    assert (u3.atoms.tempfactors[mask] == beta_before[mask]).all(), "unselected atoms must be untouched"
    stack.undo()
    assert (asm.get("3PTB").universe.atoms.tempfactors == beta_before).all(), "undo should restore exactly"
    stack.redo()
    assert (asm.get("3PTB").universe.atoms.tempfactors[lig_idx] == -1.0).all()
    print("set beta for a selection + undo/redo: OK")

    # occupancy column, and a multi-component selection sets both structures
    ca3_idx = asm.get("3PTB").select_indices("protein and name CA")
    ca1_idx = asm.get("1UBQ").select_indices("protein and name CA")
    occ3_before = asm.get("3PTB").universe.atoms.occupancies.copy()
    occ1_before = asm.get("1UBQ").universe.atoms.occupancies.copy()
    both_ca = S.make_selection(asm, "protein and name CA", "all", "both_ca")
    cmd2 = S.build_set_scalar_column(asm, both_ca, "occupancy", 0.0, "Exclude from pressure")
    stack.push(cmd2)
    assert (asm.get("3PTB").universe.atoms.occupancies[ca3_idx] == 0.0).all()
    assert (asm.get("1UBQ").universe.atoms.occupancies[ca1_idx] == 0.0).all()
    mask3 = np.ones(occ3_before.size, dtype=bool); mask3[ca3_idx] = False
    mask1 = np.ones(occ1_before.size, dtype=bool); mask1[ca1_idx] = False
    assert (asm.get("3PTB").universe.atoms.occupancies[mask3] == occ3_before[mask3]).all()
    assert (asm.get("1UBQ").universe.atoms.occupancies[mask1] == occ1_before[mask1]).all()
    print("set occupancy across multiple components in one macro: OK")

    # an empty-matching selection is a no-op
    empty = S.make_selection(asm, "resname ZZZ9", "current:3PTB", "empty")
    assert S.build_set_scalar_column(asm, empty, "beta", 1.0, "no-op") is None
    print("empty selection -> no command: OK")

    # generalised attribute setter: a string atom attribute (chainID) and a
    # residue-level one (resname). Residue/segment attrs rewrite whole
    # residues/segments, so use a whole-residue selection (the BEN ligand).
    lig2 = S.make_selection(asm, "resname BEN", "current:3PTB", "lig2")
    cid_before = asm.get("3PTB").universe.atoms.chainIDs.copy()
    stack.push(S.build_set_attribute(asm, lig2, "chainID", "Z", "Set chainID"))
    u3b = asm.get("3PTB").universe
    assert (u3b.atoms.chainIDs[lig_idx] == "Z").all(), "BEN atoms should be chain Z"
    m = np.ones(u3b.atoms.n_atoms, dtype=bool); m[lig_idx] = False
    assert (u3b.atoms.chainIDs[m] == cid_before[m]).all(), "other atoms untouched"
    stack.undo()
    assert (asm.get("3PTB").universe.atoms.chainIDs == cid_before).all(), "undo restores chainIDs"
    print("set chainID (string atom attr) + undo: OK")

    rn_before = asm.get("3PTB").universe.atoms.resnames.copy()
    stack.push(S.build_set_attribute(asm, lig2, "resname", "LIG", "Set resname"))
    assert (asm.get("3PTB").universe.atoms.resnames[lig_idx] == "LIG").all()
    stack.undo()
    assert (asm.get("3PTB").universe.atoms.resnames == rn_before).all(), "undo restores resnames"
    print("set resname (residue attr) + undo: OK")

    try:
        S.build_set_attribute(asm, lig2, "charge", 0.0, "bad")
        assert False, "expected KeyError for a non-settable attribute"
    except KeyError:
        pass
    print("unknown attribute -> KeyError: OK")

    # auto_chain_selections: pre-loaded per-chain picks for a freshly loaded
    # structure -- 4MDD has 4 chains with real chainIDs, 1UBQ has 1
    asm4 = Assembly(); c4 = asm4.load(D / "4MDD.pdb")
    auto4 = S.auto_chain_selections(c4)
    assert [s.name for s in auto4] == [f"4MDD: chain {c}" for c in "ABCD"], auto4
    for s in auto4:
        assert s.members == {"4MDD": f"chainID {s.name[-1]}"}
        assert s.count(asm4) > 0
    print("auto_chain_selections (chainID, multi-chain): OK")

    auto1 = S.auto_chain_selections(c1)
    assert [s.name for s in auto1] == ["1UBQ: chain A"], auto1
    print("auto_chain_selections (chainID, single chain): OK")

    print("\nM2 SELECTION CORE OK")


if __name__ == "__main__":
    main()
