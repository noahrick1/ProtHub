"""Headless tests for order-independent merge + clean PDB export.

Qt-free. Run: .venv/bin/python tests/test_merge.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core.assembly import Assembly
from prothub.core.history import UndoStack
from prothub.core import io_pdb
from prothub.core import selections as S
from prothub.core.merge import build_merge_command, build_merge_from_selections, merge_universes
from prothub.builds.charmm import psfbuilder as PB

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _many_segment_protein(asm, n_segments=40):
    """1UBQ re-segmented into `n_segments` consecutive pieces that all keep chain ID "A": a protein with
    far more segments than chains. The Selections panel reads chainID, so it still lists one chain."""
    import numpy as np
    from prothub.core.assembly import Component
    src = asm.load(D / "1UBQ.pdb").universe
    n_res = src.residues.n_residues
    seg_of_res = np.minimum(np.arange(n_res) * n_segments // n_res, n_segments - 1)
    u = mda.Universe.empty(src.atoms.n_atoms, n_residues=n_res, n_segments=n_segments,
                           atom_resindex=src.atoms.resindices, residue_segindex=seg_of_res, trajectory=True)
    u.add_TopologyAttr("names", src.atoms.names)
    u.add_TopologyAttr("resnames", src.residues.resnames)
    u.add_TopologyAttr("resids", src.residues.resids)
    u.add_TopologyAttr("segids", [f"S{i:02d}" for i in range(n_segments)])
    u.add_TopologyAttr("chainIDs", ["A"] * src.atoms.n_atoms)
    u.atoms.positions = src.atoms.positions
    return Component("many_seg_protein", u)


def test_many_segments_one_chain():
    """Chain letters follow the original chain, not the segment: a protein that is one chain but many
    segments must stay one chain after a merge (it used to become one chain per segment -- dozens)."""
    asm = Assembly()
    prot = _many_segment_protein(asm, 40)
    assert prot.universe.segments.n_segments == 40 and set(prot.universe.atoms.chainIDs) == {"A"}
    other = asm.load(D / "3PTB.pdb")
    m = merge_universes([prot, other])
    distinct = set(m.atoms.chainIDs)
    assert len(distinct) == 2, f"40 segments of one chain exploded into {len(distinct)} chains: {sorted(distinct)}"
    first_chain = {m.atoms.chainIDs[i] for i in range(prot.n_atoms)}
    assert len(first_chain) == 1, f"the protein's atoms span chains {sorted(first_chain)}"
    segids = list(m.segments.segids)
    assert len(segids) == len(set(segids)) == 41, "segids must stay one per segment and unique"
    print("a protein of 40 segments in one chain merges as ONE chain (segids still unique): OK")


def main():
    test_many_segments_one_chain()
    asm = Assembly()
    c3 = asm.load(D / "3PTB.pdb")
    c1 = asm.load(D / "1UBQ.pdb")
    total = c3.n_atoms + c1.n_atoms

    m = merge_universes([c3, c1])
    assert m.atoms.n_atoms == total, "atom count mismatch"
    segids = list(m.segments.segids)
    assert len(segids) == 2 and len(set(segids)) == 2, f"segids not unique: {segids}"
    chains = set(m.atoms.chainIDs)
    assert len(chains) == 2, f"chains not unique: {chains}"
    print(f"merged {total} atoms | segids={segids} chains={sorted(chains)}")

    # order-independence: reversed input -> identical labelling
    m2 = merge_universes([c1, c3])
    assert list(m2.segments.segids) == segids, "segids depend on order!"
    assert list(m2.atoms.chainIDs) == list(m.atoms.chainIDs), "chains depend on order!"
    assert list(m2.atoms.positions.ravel()) == list(m.atoms.positions.ravel())
    print("order-independent: reversed input gives identical result: OK")

    # clean export
    s = io_pdb.universe_to_pdb_string(m)
    assert "COMPND" not in s and "ATOM" in s, "export not clean"
    pdb_chains = {l[21] for l in s.splitlines() if l.startswith(("ATOM", "HETATM"))}
    assert len(pdb_chains) == 2, f"exported PDB chains: {pdb_chains}"
    n_atomrec = sum(l.startswith(("ATOM", "HETATM")) for l in s.splitlines())
    assert n_atomrec == total, f"exported {n_atomrec} atom records, expected {total}"
    print(f"clean PDB export: {n_atomrec} atom records, chains={sorted(pdb_chains)}, no COMPND: OK")

    # undoable merge command — non-destructive: sources kept, merged copy added
    stack = UndoStack()
    n_before = len(asm.components)
    cmd = build_merge_command(asm, list(asm.components))
    stack.push(cmd)
    assert len(asm.components) == n_before + 1, "merge should ADD a component, keep sources"
    merged = asm.components[-1]
    assert merged.n_atoms == total
    assert {"3PTB", "1UBQ"} <= set(asm.names()), "originals must remain"
    print(f"merge -> new '{merged.name}' ({total} atoms), sources kept: OK")
    stack.undo()
    assert len(asm.components) == n_before and set(asm.names()) == {"3PTB", "1UBQ"}
    print("undo removes only the merged copy: OK")

    # single component merge returns None
    assert build_merge_command(asm, [c3]) is None
    print("merge of <2 components rejected: OK")

    # selection-based merge (Selections panel's "Merge selection"): combines
    # exactly the given selections' atoms into a new structure, not whole
    # components -- and, unlike build_merge_command/merge_universes above,
    # keeps each selection's own chain ID unless it actually collides with
    # another one's, rather than reassigning every chain unconditionally.
    c4 = asm.load(D / "4MDD.pdb")   # chains A-D; chain B alone is 3 MDAnalysis
                                     # segments all already called "B" -- the
                                     # real case this regression-tests: group
                                     # by chain ID value, not segment count.
    selA = S.make_selection(asm, "chainID A", "current:3PTB", "3PTB chain A")
    selB = S.make_selection(asm, "chainID B", "current:4MDD", "4MDD chain B")
    n_a, n_b = c3.select_indices("chainID A").size, c4.select_indices("chainID B").size
    n3_before, n4_before = c3.n_atoms, c4.n_atoms

    cmd_sel = build_merge_from_selections(asm, [selA, selB])
    stack.push(cmd_sel)
    merged_sel = cmd_sel.component
    assert merged_sel.n_atoms == n_a + n_b, (merged_sel.n_atoms, n_a, n_b)
    assert sorted(set(merged_sel.universe.atoms.chainIDs)) == ["A", "B"], \
        "non-colliding chain IDs must be kept as they are, not reassigned"
    assert c3.n_atoms == n3_before and c4.n_atoms == n4_before, \
        "source structures must be untouched by a selection-based merge"
    print(f"selection-based merge keeps non-colliding chain IDs (A, B): OK")
    stack.undo()
    assert merged_sel.name not in asm.names()

    # a genuine collision (both selections are "chain A") still gets
    # disambiguated -- just not blown apart into more chains than selections
    selA4 = S.make_selection(asm, "chainID A", "current:4MDD", "4MDD chain A")
    cmd_collide = build_merge_from_selections(asm, [selA, selA4])
    chains_collide = set(cmd_collide.component.universe.atoms.chainIDs)
    assert len(chains_collide) == 2, f"a real collision must still be resolved: {chains_collide}"
    print(f"selection-based merge still resolves a genuine chain-ID collision: {sorted(chains_collide)}: OK")

    # selections confined to one structure -> no renaming machinery needed,
    # just the plain subset
    selC = S.make_selection(asm, "chainID C", "current:4MDD", "4MDD chain C")
    n_c = c4.select_indices("chainID C").size
    cmd_same = build_merge_from_selections(asm, [selB, selC])
    assert cmd_same.component.n_atoms == n_b + n_c
    print("selection-based merge within a single structure: OK")

    # no atoms matched -> None, not a crash
    empty_sel = S.make_selection(asm, "resname ZZZ9", "current:3PTB", "empty")
    assert build_merge_from_selections(asm, [empty_sel, empty_sel]) is None
    print("selection-based merge with no matching atoms -> None: OK")

    if PB.find_vmd() is None:
        print("SKIP: VMD not found — PSF merge untested")
    else:
        # components that already have PSFs get a merged PSF too (via
        # psfgen's readpsf, not a from-scratch autopsf rebuild)
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            r3 = PB.generate_psf(c3.universe, td / "3ptb.psf")
            r1 = PB.generate_psf(c1.universe, td / "1ubq.psf")
            assert r3.ok and r1.ok, (r3.error, r1.error)
            # reload each component's universe from its own generated PSF/PDB
            # (as the real app does via _add_derived_component) so its atom
            # count reflects psfgen's output (incl. added hydrogens), not the
            # original hydrogen-free PDB
            c3.universe = mda.Universe(str(r3.psf_path), str(r3.pdb_path))
            c1.universe = mda.Universe(str(r1.psf_path), str(r1.pdb_path))
            c3.psf_path, c3.psf_pdb_path = r3.psf_path, r3.pdb_path
            c1.psf_path, c1.psf_pdb_path = r1.psf_path, r1.pdb_path

            cmd2 = build_merge_command(asm, [c3, c1])
            stack.push(cmd2)
            merged2 = asm.components[-1]
            assert merged2.psf_path is not None, "expected a merged PSF"
            mu = mda.Universe(str(merged2.psf_path))
            assert mu.atoms.n_atoms == r3.n_atoms + r1.n_atoms == merged2.n_atoms
            expected_charge = round(r3.total_charge + r1.total_charge, 2)
            assert abs(float(mu.atoms.charges.sum()) - expected_charge) < 0.01, (
                float(mu.atoms.charges.sum()), expected_charge)
            print(f"merge with PSFs -> merged PSF ({mu.atoms.n_atoms} atoms, "
                 f"charge {float(mu.atoms.charges.sum()):+.2f}): OK")
            stack.undo()

            # genuine segid collision: the same structure loaded twice gets
            # the same autopsf-assigned default segids both times
            cA = asm.load(D / "1UBQ.pdb")
            cB = asm.load(D / "1UBQ.pdb")
            assert cA.name != cB.name
            rA = PB.generate_psf(cA.universe, td / "a.psf")
            rB = PB.generate_psf(cB.universe, td / "b.psf")
            assert rA.ok and rB.ok, (rA.error, rB.error)
            cA.universe = mda.Universe(str(rA.psf_path), str(rA.pdb_path))
            cB.universe = mda.Universe(str(rB.psf_path), str(rB.pdb_path))
            cA.psf_path, cA.psf_pdb_path = rA.psf_path, rA.pdb_path
            cB.psf_path, cB.psf_pdb_path = rB.psf_path, rB.pdb_path
            segidsA = set(mda.Universe(str(rA.psf_path)).segments.segids)
            segidsB = set(mda.Universe(str(rB.psf_path)).segments.segids)
            assert segidsA & segidsB, "test setup expected colliding segids"

            cmd3 = build_merge_command(asm, [cA, cB])
            stack.push(cmd3)
            merged3 = asm.components[-1]
            assert merged3.psf_path is not None, "expected a merged PSF despite the segid collision"
            mu3 = mda.Universe(str(merged3.psf_path))
            assert mu3.atoms.n_atoms == rA.n_atoms + rB.n_atoms
            merged_segids = list(mu3.segments.segids)
            assert len(merged_segids) == len(set(merged_segids)), (
                "colliding segids not resolved:", merged_segids)
            print(f"merge with colliding segids -> resolved to {merged_segids}: OK")
            stack.undo()

    # -- extended-format (>4-char) segid rename: a real CHARMM-GUI archive
    # system (mammalian_plasma_membrane) broke tiling with "MOLECULE
    # DESTROYED BY FATAL ERROR!" -- traced to a PSF in EXT format with
    # segids like GLPA1..GLPA4 (5 characters), which any PDB writer must
    # collapse to the identical 4-character "GLPA" (a hard PDB-format
    # limit, not a bug in a particular writer). _rename_pdb_segids()'s old
    # by-text lookup against that already-collapsed value could then only
    # rename ONE of several originally-distinct segments -- renamed PSF and
    # under-renamed PDB disagree on how many segments exist, which is what
    # psfgen's fatal error actually was. Hand-built minimal PSF/PDB text
    # (no VMD needed) reproduces exactly that collapse and checks the fix:
    # renaming now happens positionally, off the PSF's own original
    # per-atom segid list, not the PDB's lossy text.
    psf_text = (
        "PSF EXT\n\n       0 !NTITLE\n\n"
        "       3 !NATOM\n"
        "       1 LONGSEG1 1        ALA      N        NH1               -0.3    14.007           0\n"
        "       2 LONGSEG2 1        ALA      CA       CT1                0.0    12.011           0\n"
        "       3 LONGSEG3 1        ALA      C        C                  0.5    12.011           0\n"
        "\n       0 !NBOND\n\n       0 !NTHETA\n\n       0 !NPHI\n\n"
        "       0 !NIMPHI\n\n       0 !NDON\n\n       0 !NACC\n\n       0 !NNB\n\n"
        "       1       0 !NGRP\n\n       0 !NCRTERM\n")
    # a standard-width PDB writer collapses LONGSEG1/2/3 to the identical
    # 4-char "LONG" -- exactly reproduced by hand here, not derived.
    pdb_text = (
        "ATOM      1  N   ALA     1       0.000   0.000   0.000  1.00  0.00      LONG\n"
        "ATOM      2  CA  ALA     1       1.500   0.000   0.000  1.00  0.00      LONG\n"
        "ATOM      3  C   ALA     1       2.000   1.400   0.000  1.00  0.00      LONG\n")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        src_psf, src_pdb = td / "src.psf", td / "src.pdb"
        src_psf.write_text(psf_text)
        src_pdb.write_text(pdb_text)

        rename = {"LONGSEG1": "AAAA", "LONGSEG2": "BBBB", "LONGSEG3": "CCCC"}
        original_segids = PB._rename_psf_segids(src_psf, td / "out.psf", rename)
        assert original_segids == ["LONGSEG1", "LONGSEG2", "LONGSEG3"], original_segids
        assert PB.read_psf_segids(td / "out.psf") == ["AAAA", "BBBB", "CCCC"], \
            PB.read_psf_segids(td / "out.psf")

        # the fix: positional rename (psf_segids given) correctly separates
        # all three, despite the PDB's own text being identically "LONG".
        PB._rename_pdb_segids(src_pdb, td / "out_fixed.pdb", rename, psf_segids=original_segids)
        fixed_lines = (td / "out_fixed.pdb").read_text().splitlines()
        fixed_segids = [l[72:76].strip() for l in fixed_lines if l.startswith("ATOM")]
        assert fixed_segids == ["AAAA", "BBBB", "CCCC"], fixed_segids
        print("_rename_pdb_segids positional fix: three distinct extended-format "
              f"segids collapsed to one identical 4-char PDB value ('LONG') correctly "
              f"separated back out to {fixed_segids} OK")

        # the old by-text behaviour (no psf_segids): "LONG" isn't itself a
        # rename key (only the un-collapsed LONGSEG1/2/3 names are), so
        # nothing gets renamed at all -- demonstrating why this broke.
        PB._rename_pdb_segids(src_pdb, td / "out_old.pdb", rename)
        old_lines = (td / "out_old.pdb").read_text().splitlines()
        old_segids = [l[72:76].strip() for l in old_lines if l.startswith("ATOM")]
        assert old_segids == ["LONG", "LONG", "LONG"], old_segids
        print("by-text fallback (no psf_segids) reproduces the old collapsed "
              f"behaviour ({old_segids}) -- confirms the fix is what changed OK")

    if PB.find_vmd() is None:
        print("SKIP: VMD not found -- real extended-segid merge untested")
    else:
        from prothub.core import membrane_embed as ME
        preset = ME.MEMBRANE_PRESETS.get("mammalian_plasma_membrane")
        if preset is None or not preset.available():
            print("SKIP: mammalian_plasma_membrane preset not downloaded -- "
                  "real extended-segid merge untested")
        else:
            uA = mda.Universe(str(preset.psf_path), str(preset.pdb_path))
            uB = mda.Universe(str(preset.psf_path), str(preset.pdb_path))
            from prothub.core.assembly import Component
            compA = Component("pmA", uA)
            compA.psf_path, compA.psf_pdb_path = preset.psf_path, preset.pdb_path
            compB = Component("pmB", uB)
            compB.psf_path, compB.psf_pdb_path = preset.psf_path, preset.pdb_path
            from prothub.core.merge import merge_component_psfs
            res = merge_component_psfs([compA, compB])
            assert res.ok, res.error
            assert res.n_atoms == 2 * uA.atoms.n_atoms, (res.n_atoms, uA.atoms.n_atoms)
            print(f"real extended-format-segid merge (mammalian_plasma_membrane, "
                  f"GLPA1..GLPA4 -- the exact preset that reported "
                  f"'MOLECULE DESTROYED BY FATAL ERROR!'): {res.n_atoms} atoms OK")

    print("\nM3 MERGE/EXPORT OK")


if __name__ == "__main__":
    main()
