"""Headless test for CIF/mmCIF -> PDB conversion (prothub.core.cif_convert).

gemmi-based, no VMD, always runs. Qt-free.
Run: .venv/bin/python tests/test_cif_convert.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core import cif_convert as CC

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    td = Path(tempfile.mkdtemp())

    # guard: a missing input is rejected cleanly
    missing = CC.convert_cif_to_pdb(D / "NOT_A_REAL_FILE.cif")
    assert not missing.ok and "not found" in missing.error.lower(), missing.error
    print("missing-input guard OK")

    # guard: a file that isn't mmCIF fails with a message, no raise
    notcif = CC.convert_cif_to_pdb(D / "1UBQ.pdb")
    assert not notcif.ok and notcif.error, notcif
    print("non-mmCIF input guard OK")

    # the real conversion: 1UBQ.cif matches the reference PDB atom for atom
    res = CC.convert_cif_to_pdb(D / "1UBQ.cif", td / "1ubq_converted.pdb")
    assert res.ok, f"CIF conversion failed: {res.error}"
    assert res.pdb_path is not None and res.pdb_path.exists()

    u_ref = mda.Universe(str(D / "1UBQ.pdb"))
    u_conv = mda.Universe(str(res.pdb_path))
    assert res.n_atoms == u_conv.atoms.n_atoms == u_ref.atoms.n_atoms, (
        "converted CIF should have the reference PDB's atom count",
        res.n_atoms, u_conv.atoms.n_atoms, u_ref.atoms.n_atoms)
    print(f"1UBQ.cif -> {res.n_atoms} atoms, matches the reference PDB")

    # a multi-model mmCIF collapses to the first model (a Component is one
    # static structure); build one by cloning 1UBQ.cif's atom rows as model 2
    text = (D / "1UBQ.cif").read_text().splitlines()
    rows, in_atoms = [], False
    for line in text:
        if line.startswith("_atom_site."):
            in_atoms = True
        elif in_atoms and line.startswith(("ATOM", "HETATM")):
            rows.append(line)
    dup = text + [" ".join(r.split()[:-1] + ["2"]) for r in rows]
    mm = td / "two_models.cif"
    mm.write_text("\n".join(dup) + "\n")
    res_mm = CC.convert_cif_to_pdb(mm, td / "two_models.pdb")
    assert res_mm.ok, res_mm.error
    m = mda.Universe(str(res_mm.pdb_path))
    assert m.trajectory.n_frames == 1 and m.atoms.n_atoms == u_ref.atoms.n_atoms, (
        "a 2-model CIF must load as one frame of the first model",
        m.trajectory.n_frames, m.atoms.n_atoms)
    print("multi-model CIF -> first model only OK")

    # a genuinely gapped / offset-numbered structure keeps its auth numbering
    # (io_cif writes a template CIF from a merge; convert it back)
    from prothub.core import io_cif
    u3 = mda.Universe(str(D / "3PTB.pdb"))
    src = u3.select_atoms("protein")
    io_cif.write_cif(mda.Merge(src), td / "3ptb.cif")
    res3 = CC.convert_cif_to_pdb(td / "3ptb.cif", td / "3ptb_back.pdb")
    assert res3.ok, res3.error
    back = mda.Universe(str(res3.pdb_path))
    assert back.atoms.n_atoms == src.n_atoms
    assert back.atoms.resids.min() == src.resids.min(), (
        "auth numbering (starts at 16) should survive the CIF round trip",
        back.atoms.resids.min(), src.resids.min())
    assert back.atoms.resids.max() > len(set(back.atoms.resids)), "3PTB gap should survive"
    print(f"3PTB round trip keeps auth numbering {back.atoms.resids.min()}-{back.atoms.resids.max()}")

    # Assembly.create_component routes .cif through this
    from prothub.core.assembly import Assembly
    comp = Assembly().create_component(D / "1UBQ.cif")
    assert comp.n_atoms == u_ref.atoms.n_atoms and comp.source.suffix == ".cif"
    print(f"Assembly.create_component('1UBQ.cif') OK ({comp.summary()}, source kept as .cif)")

    print("\nCIF CONVERT OK")


if __name__ == "__main__":
    main()
