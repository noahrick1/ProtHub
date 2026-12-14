"""Headless tests for MOL2 export (CGenFF prep).

Qt-free. Run: .venv/bin/python tests/test_mol2.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core import io_mol2 as IM

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _atom_names(mol2_text: str):
    names, in_atom = [], False
    for line in mol2_text.splitlines():
        if line.startswith("@<TRIPOS>"):
            in_atom = line.strip() == "@<TRIPOS>ATOM"
            continue
        if in_atom and line.strip():
            names.append(line.split()[1])
    return names


def main():
    if not IM.have_backend():
        print("SKIP: OpenBabel/RDKit not installed — MOL2 export unverified")
        print("MOL2 EXPORT OK (skipped)")
        return

    u = mda.Universe(str(D / "3PTB.pdb"))

    groups = IM.ligand_groups(u)
    names = {g.resname for g in groups}
    assert "BEN" in names, f"expected BEN among ligand groups, got {names}"
    ben = next(g for g in groups if g.resname == "BEN")
    assert not ben.has_hydrogens, "3PTB's crystallographic BEN has no explicit H"
    print(f"ligand_groups: {names} OK")

    # BEN has no hydrogens in the source PDB -- this is the exact case that
    # drives export_mol2's OpenBabel path through "-p" (add H at pH), which
    # is what triggered every added H atom to be written with the bare,
    # non-unique name "H" (a real bug: CGenFF's uploader keys atoms by name
    # and broke on the collision -- "Cannot read properties of undefined
    # (reading 'dispose')").
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "BEN.mol2"
        res = IM.export_mol2(u, "BEN", out)
        assert res.ok, res.error
        assert res.n_atoms == 18, res.n_atoms  # 9 heavy + 9 added H
        assert res.net_charge == 1, "benzamidine's amidinium group is +1"
        text = out.read_text()
        atom_names = _atom_names(text)
        assert len(atom_names) == len(set(atom_names)), (
            "duplicate atom names in exported MOL2 -- CGenFF's uploader "
            f"will choke on this: {atom_names}")
        h_names = [n for n in atom_names if n.startswith("H")]
        assert len(h_names) == 9 and len(set(h_names)) == 9
        print(f"export_mol2 (H added, tool={res.tool}): "
              f"{len(atom_names)} unique atom names, {len(h_names)} H OK")

    # a ligand that already has explicit hydrogens shouldn't need add_h and
    # should also come out with unique names
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "BEN_noH.mol2"
        res = IM.export_mol2(u, "BEN", out, add_h=False)
        assert res.ok, res.error
        atom_names = _atom_names(out.read_text())
        assert len(atom_names) == len(set(atom_names))
        print(f"export_mol2 (add_h=False, tool={res.tool}): "
              f"{len(atom_names)} unique atom names OK")

    print("\nALL MOL2 TESTS PASSED")


if __name__ == "__main__":
    main()
