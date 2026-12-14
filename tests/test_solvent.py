"""Headless tests for water classification and the retention policy built on
it. Qt-free, no VMD needed.

Run: .venv/bin/python tests/test_solvent.py
"""
import warnings
warnings.simplefilter("ignore")

from pathlib import Path

import MDAnalysis as mda
import numpy as np

from prothub.core import solvent as SOL

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _synthetic():
    """A zinc, a water completing its shell at 2.2 Å, and a bulk water 8 Å
    away with nothing near it."""
    n = 3
    u = mda.Universe.empty(n, n_residues=3, atom_resindex=[0, 1, 2], trajectory=True)
    u.add_TopologyAttr("names", ["ZN", "OH2", "OH2"])
    u.add_TopologyAttr("elements", ["ZN", "O", "O"])
    u.add_TopologyAttr("resnames", ["ZN", "HOH", "HOH"])
    u.add_TopologyAttr("resids", [1, 2, 3])
    u.atoms.positions = np.array(
        [[0, 0, 0], [2.2, 0, 0], [8.0, 0, 0]], dtype=float)
    return u


def main():
    # --- the distinction the whole feature rests on ----------------------
    u = _synthetic()
    survey = SOL.scan(u)
    assert list(survey.categories) == ["metal_shell", "surface"], list(survey.categories)
    assert len(survey.ions) == 1 and survey.ions[0].resname == "ZN"
    assert survey.ions[0].n_water == 1, survey.ions[0]
    print("shell vs bulk water classified OK", survey.counts())

    drop = SOL.indices_to_drop(u, survey, SOL.PROFILES["docking"])
    assert drop.tolist() == [2], ("the docking profile must keep the shell water "
                                  "and drop the bulk one", drop.tolist())
    assert SOL.indices_to_drop(u, survey, SOL.PROFILES["md"]).size == 0, (
        "the MD profile keeps every water")
    print("docking/MD profiles OK (shell retained, bulk dropped)")

    # An ion whose shell is emptied is the failure this exists to prevent, so
    # assert it directly rather than trusting the category names.
    kept = np.setdiff1d(np.arange(u.atoms.n_atoms), drop)
    zn = u.atoms[0].position
    shell = [i for i in kept
             if u.atoms[int(i)].resname == "HOH"
             and np.linalg.norm(u.atoms[int(i)].position - zn) <= SOL.SHELL_A]
    assert shell, "the zinc must keep a coordinating water after a docking strip"
    print("ion coordination survives the strip OK")

    # --- a real structure: 3PTB has Ca2+, a BEN ligand and 62 waters ------
    u2 = mda.Universe(str(D / "3PTB.pdb"))
    s2 = SOL.scan(u2)
    counts = s2.counts()
    assert sum(counts.values()) == 62, counts
    assert counts["metal_shell"] > 0, ("3PTB's calcium should hold a shell", counts)
    assert counts["ligand"] > 0, ("waters contact BEN in 3PTB", counts)
    assert "BEN" in s2.ligand_resnames, s2.ligand_resnames
    assert any(i.resname == "CA" for i in s2.ions), [i.resname for i in s2.ions]
    print(f"3PTB classified OK ({s2.describe()})")

    drop2 = SOL.indices_to_drop(u2, s2, SOL.PROFILES["docking"])
    kept2 = set(np.setdiff1d(np.arange(u2.atoms.n_atoms), drop2).tolist())
    ca = u2.select_atoms("resname CA")[0].position
    for res in u2.residues:
        if str(res.resname).strip().upper() != "HOH":
            continue
        idx = [int(i) for i in res.atoms.indices]
        near_ca = np.linalg.norm(res.atoms[0].position - ca) <= SOL.SHELL_A
        if near_ca:
            assert all(i in kept2 for i in idx), (
                "a calcium-coordinating water was dropped", res.resid)
        # whole residues only -- never an oxygen kept with its hydrogens gone
        assert all(i in kept2 for i in idx) or not any(i in kept2 for i in idx), (
            "waters must be dropped as whole residues", res.resid)
    print(f"3PTB docking strip OK ({len(drop2)} atoms dropped, Ca shell intact)")

    # --- a structure with no water at all must be a clean no-op ----------
    # Merge rather than select: an AtomGroup's .universe is its parent, so a
    # selection alone would hand back the very waters this is meant to exclude.
    dry = mda.Merge(mda.Universe(str(D / "1UBQ.pdb")).select_atoms("protein"))
    s3 = SOL.scan(dry)
    assert sum(s3.counts().values()) == 0, s3.counts()
    assert SOL.indices_to_drop(dry, s3, SOL.PROFILES["docking"]).size == 0
    print("waterless structure is a no-op OK")

    print("\nSOLVENT OK")


if __name__ == "__main__":
    main()
