"""Headless tests for deposition-numbered residue labels. Qt-free, no VMD.

Run: .venv/bin/python tests/test_labels.py
"""
import warnings
warnings.simplefilter("ignore")

import MDAnalysis as mda

from prothub.core import labels as LBL


def _universe():
    """Three residues numbered as psfgen would leave them after insertion-code
    renumbering: the deposition's 184, 184A, 185 arrive as 184, 185, 186."""
    u = mda.Universe.empty(3, n_residues=3, atom_resindex=[0, 1, 2], trajectory=True)
    u.add_TopologyAttr("names", ["CA", "CA", "CA"])
    u.add_TopologyAttr("resnames", ["GLY", "TYR", "LEU"])
    u.add_TopologyAttr("resids", [184, 185, 186])
    u.atoms.positions = [[0, 0, 0], [1, 0, 0], [2, 0, 0]]
    return u


def main():
    # Before any restoration the label is simply the topology number, so this
    # is safe to call on a freshly loaded structure.
    u = _universe()
    assert [LBL.resid_label(r) for r in u.residues] == ["184", "185", "186"]
    assert LBL.residue_label(u.residues[0]) == "GLY184"
    assert LBL.atom_label(u.atoms[0]) == "GLY184:CA"
    print("labels fall back to the topology number OK")

    mapping, notes = LBL.build_resid_map([
        (184, "GLY", 184, "A"),      # the inserted residue keeps 184, regains its code
        (185, "TYR", 184, ""),       # what was 184 was pushed to 185
        (186, "LEU", 185, ""),
    ])
    assert notes == [], notes
    restored = LBL.apply_original_numbering(u, mapping)
    assert restored == 3, restored
    assert [LBL.resid_label(r) for r in u.residues] == ["184A", "184", "185"]
    # the topology itself must be untouched -- psfgen needs those integers
    assert list(u.residues.resids) == [184, 185, 186], list(u.residues.resids)
    print("deposition numbering restored OK (184A/184/185 over topology 184/185/186)")

    # the label has to survive the copies the app makes constantly
    assert [LBL.resid_label(r) for r in u.copy().residues] == ["184A", "184", "185"]
    merged = mda.Merge(u.atoms)
    assert [LBL.resid_label(r) for r in merged.residues] == ["184A", "184", "185"], (
        "labels must survive Merge -- docking and PDB export both merge first")
    print("labels survive copy() and Merge OK")

    # Two chains that disagree cannot both be right, and guessing would put a
    # wrong number in front of the user; the entry is dropped and says so.
    conflicted, notes = LBL.build_resid_map([
        (190, "SER", 189, ""),
        (190, "SER", 188, ""),
    ])
    assert (190, "SER") not in conflicted, conflicted
    assert len(notes) == 1 and "could not be restored" in notes[0], notes
    # ...while a homodimer, which renumbers identically on both copies, is fine
    agreed, notes2 = LBL.build_resid_map([(190, "SER", 189, ""), (190, "SER", 189, "")])
    assert agreed[(190, "SER")] == (189, "") and notes2 == []
    print("conflicting chains dropped, agreeing chains folded OK")

    # An empty map must not touch anything, so the common case stays free.
    plain = _universe()
    assert LBL.apply_original_numbering(plain, {}) == 0
    assert [LBL.resid_label(r) for r in plain.residues] == ["184", "185", "186"]
    print("empty map is a no-op OK")

    print("\nLABELS OK")


if __name__ == "__main__":
    main()
