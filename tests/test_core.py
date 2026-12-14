"""Headless tests for the canonical model, presets, prune, and undo/redo.

Qt-free. Run: .venv/bin/python tests/test_core.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

from prothub.core.assembly import Assembly
from prothub.core.history import UndoStack
from prothub.core import commands as C
from prothub.core import presets as P

EX = Path(__file__).resolve().parents[1] / "prothub" / "examples" / "3PTB.pdb"


def main():
    asm = Assembly()
    stack = UndoStack()

    # undoable load
    comp = asm.create_component(EX)
    stack.push(C.AddComponent(asm, comp))
    n0 = comp.n_atoms
    print(f"loaded {comp.name}: {comp.summary()}")
    assert asm.names() == [comp.name]

    stack.undo(); assert asm.names() == [], "undo load failed"
    stack.redo(); assert asm.names() == [comp.name], "redo load failed"
    print("undo/redo load: OK")

    # presets
    u = comp.universe
    nw = P.water_drop(u).size
    ni = P.ion_drop(u).size
    print(f"presets: waters={nw} ions={ni} hydrogens={P.hydrogen_drop(u).size} "
          f"altlocs={P.altloc_drop(u).size} dups={P.duplicate_drop(u).size}")
    assert nw > 0 and ni > 0, "expected waters + a Ca2+ in 3PTB"

    # prune: strip waters (undoable)
    keep = C.keep_indices_from_drop(comp, P.water_drop(comp.universe))
    stack.push(C.prune_command(asm, comp, keep, "Strip waters"))
    n1 = comp.n_atoms
    assert n1 == n0 - nw, "water strip removed wrong count"
    stack.undo(); assert comp.n_atoms == n0, "undo strip did not restore"
    stack.redo(); assert comp.n_atoms == n1
    print(f"strip waters {n0}->{n1}, undo restores exactly: OK")

    # keep-only protein
    prot = comp.select_indices("protein")
    stack.push(C.prune_command(asm, comp, prot, "Keep only protein"))
    assert comp.n_atoms == prot.size
    print(f"keep-only protein: {comp.summary()}")

    # clean serialisation for the viewer (no COMPND -> NGL polymer OK)
    pdb = comp.to_pdb_string()
    assert "ATOM" in pdb and "COMPND" not in pdb, "serialised PDB must be clean"
    print("to_pdb_string clean (no COMPND): OK")

    # loading a .cif goes through prothub.core.cif_convert (gemmi) first --
    # MDAnalysis itself has no mmCIF reader. Component.source stays the
    # original .cif, not the converted temp PDB.
    cif_comp = asm.load(EX.parent / "1UBQ.cif")
    assert cif_comp.n_atoms > 0
    assert cif_comp.source == EX.parent / "1UBQ.cif", (
        "Component.source should stay the original .cif path", cif_comp.source)
    asm.remove(cif_comp)
    print(f"loaded 1UBQ.cif via gemmi conversion: {cif_comp.summary()}, "
          f"source preserved as the original .cif")

    # ------------------------------------------------------------ PSF sync
    # A structure with an attached PSF should keep that PSF in lockstep with
    # atom-removing edits (trim waters, resolve altlocs, ...) instead of the
    # export pairing an edited PDB with a stale, mismatched PSF.
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — PSF-sync regression unavailable")
    else:
        import tempfile

        import MDAnalysis as mda
        import parmed

        from prothub.core import io_pdb
        from prothub.core.assembly import Component

        psf_asm = Assembly()
        psf_stack = UndoStack()
        raw_u = mda.Universe(str(EX.parent / "1UBQ.pdb"))
        gen = PB.generate_psf(raw_u, Path(tempfile.mkdtemp()) / "1ubq.psf")
        assert gen.ok, gen.error
        psf_u = io_pdb.load_psf_pdb_universe(gen.psf_path, gen.pdb_path)
        psf_comp = Component("1UBQ_psf", psf_u)
        psf_comp.psf_path, psf_comp.psf_pdb_path = gen.psf_path, gen.pdb_path
        psf_stack.push(C.AddComponent(psf_asm, psf_comp))

        n_before = psf_comp.n_atoms
        old_psf = psf_comp.psf_path
        drop = psf_comp.universe.select_atoms("resname TIP3").indices
        assert drop.size > 0, "expected psfgen-built TIP3 waters"
        keep = C.keep_indices_from_drop(psf_comp, drop)
        psf_stack.push(C.prune_command(psf_asm, psf_comp, keep, "Strip waters"))

        assert psf_comp.n_atoms == n_before - drop.size
        assert psf_comp.psf_path != old_psf, "PSF pointer should move to a re-synced file"
        struct = parmed.load_file(str(psf_comp.psf_path))
        assert len(struct.atoms) == psf_comp.n_atoms, "re-synced PSF atom count mismatch"
        assert [a.name for a in struct.atoms] == list(psf_comp.universe.atoms.names), (
            "re-synced PSF atom order must match the pruned universe")

        psf_stack.undo()
        assert psf_comp.psf_path == old_psf, "undo should restore the original PSF pointer"
        assert psf_comp.n_atoms == n_before
        psf_stack.redo()
        assert psf_comp.n_atoms == n_before - drop.size
        print(f"PSF re-sync on prune: {n_before}->{psf_comp.n_atoms} atoms, "
              "PSF pointer swaps and undoes correctly: OK")

        # An edit that can add atoms (gap fill, mutation revert) can't be
        # reconciled the same way -- it should detach the PSF rather than
        # silently keep the stale one attached.
        same_u = psf_comp.universe.copy()
        psf_stack.push(C.EditComponent(psf_comp, same_u, "Simulated gap fill"))
        assert psf_comp.psf_path is None, "atom-adding edit should detach the stale PSF"
        psf_stack.undo()
        assert psf_comp.psf_path is not None, "undo should restore the PSF pointer"
        print("PSF detach on non-prune edit: OK")

    while stack.can_undo():
        stack.undo()
    assert asm.names() == [], "full unwind should remove the component"
    print("full-unwind undo: OK")
    print("\nALL CORE TESTS PASSED")


if __name__ == "__main__":
    main()
