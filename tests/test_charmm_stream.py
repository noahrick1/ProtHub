"""Headless tests for the CHARMM RTF/stream statement parser
(prothub.builds.charmm.charmm_stream). Qt-free, VMD-free, OpenMM-free — pure text
parsing, so this suite always runs.

Every case here is one that produced a real, silent bug: dropped bonds
from multi-group lines, a parameter-section header mistaken for a topology
statement, or a card read out of the wrong residue's block.

Run: .venv/bin/python tests/test_charmm_stream.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

from prothub.builds.charmm import charmm_stream as CS
from prothub.builds.charmm import toppar as TP


def test_multi_group_lines():
    """CHARMM packs an arbitrary number of same-arity groups on one line.
    An earlier regex-based parser took only the first group per line and
    silently dropped the rest — which is most of a hand-curated residue's
    real connectivity (heme's own topology among them)."""
    text = "BOND FE NA  FE NB  FE NC  FE ND  NA C1A\n"
    bonds = CS.statements(text, "BOND", 2)
    assert bonds == [("FE", "NA"), ("FE", "NB"), ("FE", "NC"), ("FE", "ND"),
                     ("NA", "C1A")], bonds

    # two impropers on one line, the standard protein backbone card
    impr = CS.statements("IMPR N -C CA HN  C CA +N O\n", "IMPR", 4)
    assert impr == [("N", "-C", "CA", "HN"), ("C", "CA", "+N", "O")], impr

    # a trailing partial group is ignored rather than padded
    assert CS.statements("BOND A B  C\n", "BOND", 2) == [("A", "B")]
    print("  multi-group-per-line packing OK (5 bonds, 2 impropers from 1 line each)")


def test_singular_vs_plural_keyword():
    """A topology statement (``BOND``) and a parameter-file section header
    (``BONDS``) differ only by the plural. Matching as a prefix would read
    an entire parameter table as if it were connectivity."""
    text = "BONDS\nCA CB 200.0 1.5\nBOND N CA\n"
    assert CS.statements(text, "BOND", 2) == [("N", "CA")], CS.statements(text, "BOND", 2)
    # DELETE ANGLE is a two-token verb and must not match a bare ANGLE line
    text2 = "ANGLE A B C\nDELETE ANGLE X Y Z\n"
    assert CS.statements(text2, "ANGLE", 3) == [("A", "B", "C")]
    assert CS.statements(text2, "DELETE ANGLE", 3) == [("X", "Y", "Z")]
    print("  singular/plural and multi-token verbs distinguished OK")


def test_comments_stripped():
    assert CS.statements("BOND A B ! FE NC\n", "BOND", 2) == [("A", "B")]
    print("  trailing ! comments stripped OK")


def test_extract_block():
    text = ("RESI FOO 0.00\nATOM A CT1 0.1\nBOND A B\n"
            "RESI BAR 0.00\nATOM C CT2 0.2\nBOND C D\n")
    foo = CS.extract_block(text, "RESI", "FOO")
    assert "BOND A B" in foo and "BOND C D" not in foo, foo
    bar = CS.extract_block(text, "RESI", "BAR")
    assert "BOND C D" in bar and "BOND A B" not in bar, bar
    try:
        CS.extract_block(text, "RESI", "NOPE")
    except ValueError:
        pass
    else:
        raise AssertionError("extract_block should raise for a missing block")
    print("  RESI block scoping OK (a later residue's cards stay out)")


def test_split_slot():
    assert CS.split_slot("2NE2") == (2, "NE2")
    assert CS.split_slot("1CA") == (1, "CA")
    try:
        CS.split_slot("CA")
    except ValueError:
        pass
    else:
        raise AssertionError("split_slot should reject an unprefixed name")
    print("  patch-slot atom naming OK")


def test_atom_hydrogen_flags():
    """Both ATOM line formats in this project's pool: the CGenFF
    web-server export (element in a trailing penalty comment) and the
    plain hand-curated form (no comment at all)."""
    cgenff = "ATOM H1   HGA3    0.09 ! 0.000 1 H\nATOM C1   CG331  -0.27 ! 0.000 6 C\n"
    flags = CS.atom_hydrogen_flags(cgenff)
    assert flags == {"H1": True, "C1": False}, flags
    plain = "ATOM HN   H       0.31\nATOM CA   CT1     0.07\n"
    assert CS.atom_hydrogen_flags(plain) == {"HN": True, "CA": False}
    print("  hydrogen detection OK for both ATOM formats")


def test_real_disu_patch():
    """DISU parsed out of the real base topology, if the pool is present."""
    files = TP.files_for_patch("DISU")
    if not files:
        print("  SKIP: DISU not in the pool (CHARMM36 toppar not downloaded)")
        return
    spec = CS.parse_patch(Path(files[-1]).read_text(errors="ignore"), "DISU")
    assert spec.n_residues == 2, spec.n_residues
    assert (1, "SG", 2, "SG") in spec.add_bonds, spec.add_bonds
    deleted = {(s, n) for s, n in spec.delete_atoms}
    assert (1, "HG1") in deleted and (2, "HG1") in deleted, spec.delete_atoms
    # the ATOM lines are what carry the bridged (neutral) charges; without
    # them a forced template's own charges leak in and the protein comes out
    # with the wrong net charge
    assert spec.change_atoms, "DISU must carry ATOM retype/recharge lines"
    print(f"  real DISU patch OK ({len(spec.add_bonds)} bond, "
          f"{len(spec.delete_atoms)} deletions, {len(spec.change_atoms)} retypes)")


def test_real_phem_patch():
    files = TP.files_for_patch("PHEM")
    if not files:
        print("  SKIP: PHEM not in the pool")
        return
    spec = CS.parse_patch(Path(files[-1]).read_text(errors="ignore"), "PHEM")
    assert (1, "NE2", 2, "FE") in spec.add_bonds, spec.add_bonds
    # the two trans N-Fe-N angles the connectivity implies but CHARMM excludes
    assert len(spec.delete_angles) == 2, spec.delete_angles
    assert len(spec.add_angles) == 6, spec.add_angles
    assert len(spec.add_dihedrals) == 1, spec.add_dihedrals
    print(f"  real PHEM patch OK (1 bond, {len(spec.delete_angles)} deleted angles, "
          f"{len(spec.add_angles)} added angles, {len(spec.add_dihedrals)} dihedral)")


def main():
    test_multi_group_lines()
    test_singular_vs_plural_keyword()
    test_comments_stripped()
    test_extract_block()
    test_split_slot()
    test_atom_hydrogen_flags()
    test_real_disu_patch()
    test_real_phem_patch()
    print("\nCHARMM STREAM PARSER OK")


if __name__ == "__main__":
    main()
