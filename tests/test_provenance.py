"""Headless tests for PDB export provenance (REMARK comments) and the
UndoStack.history_for() query it relies on.

Qt-free. Run: .venv/bin/python tests/test_provenance.py
"""
import re
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core import commands as C
from prothub.core import io_pdb
from prothub.core import provenance as PROV
from prothub.core.assembly import Assembly, Component
from prothub.core.history import UndoStack

EX = Path(__file__).resolve().parents[1] / "prothub" / "examples" / "3PTB.pdb"

# wwPDB REMARK format: "REMARK" (1-6), blank (7), number right-justified
# (8-10), blank (11), free text (12-80).
_REMARK_RE = re.compile(r"^REMARK (  1| \d\d|\d\d\d)( .*)?$")


class _FakeCmd:
    def __init__(self, text, affected):
        self.text = text
        self._affected = affected

    def affected(self):
        return self._affected

    def do(self):
        pass

    def undo(self):
        pass


def _assert_valid_remark_lines(block: str) -> None:
    for line in block.splitlines():
        assert line.startswith("REMARK"), f"non-REMARK line in provenance block: {line!r}"
        assert _REMARK_RE.match(line), f"malformed REMARK line: {line!r}"
        content = line[11:]
        assert len(content) <= 69, f"REMARK content exceeds col 80: {line!r}"


def main():
    # -- UndoStack.history_for -------------------------------------------
    stack = UndoStack()
    stack.push(_FakeCmd("Load protein", ["protein"]))
    stack.push(_FakeCmd("Strip waters", ["protein"]))
    stack.push(_FakeCmd("Load ligand", ["ligand"]))
    assert stack.history_for("protein") == ["Load protein", "Strip waters"]
    assert stack.history_for("ligand") == ["Load ligand"]
    assert stack.history_for("nonexistent") == []
    print("history_for: OK")

    # undone commands shouldn't be claimed as "done"
    stack.undo()  # undoes "Load ligand"
    assert stack.history_for("ligand") == []
    assert stack.history_for("protein") == ["Load protein", "Strip waters"]
    print("history_for excludes undone commands: OK")

    # Regression: a name can be reused the instant its component is removed
    # (Assembly._unique_name only checks currently-live components), so
    # AddComponent pushes reset that name's history -- otherwise reloading
    # "protein" after a failed attempt would inherit the earlier, unrelated
    # attempt's history. Needs real AddComponent/RemoveComponent (not
    # _FakeCmd) since the reset is keyed on that concrete class.
    asm = Assembly()
    stack2 = UndoStack()
    u = mda.Universe(str(EX))
    comp1 = Component("protein", u)
    stack2.push(C.AddComponent(asm, comp1, "Load protein"))
    stack2.push(_FakeCmd("Failed mutation revert", ["protein"]))
    assert stack2.history_for("protein") == ["Load protein", "Failed mutation revert"]
    stack2.push(C.RemoveComponent(asm, comp1, "Remove protein"))  # name free again
    comp2 = Component("protein", u)  # a fresh, unrelated component reusing the name
    stack2.push(C.AddComponent(asm, comp2, "Load protein"))
    assert stack2.history_for("protein") == ["Load protein"], (
        "reloading under a reused name must not inherit the removed "
        "component's history", stack2.history_for("protein"))
    print("history_for resets on component reload under a reused name: OK")

    # -- build_provenance_remarks: no source, no history -------------------
    block = PROV.build_provenance_remarks(None, [])
    _assert_valid_remark_lines(block)
    assert "prothub" in block
    assert "No processing recorded" in block
    print("no-source/no-history block: valid REMARK format, OK")

    # -- build_provenance_remarks: real source + history --------------------
    history = ["Load 3PTB", "Strip waters", "Generate PSF for '3PTB' (1629 atoms, charge +1.00)"]
    block = PROV.build_provenance_remarks(EX, history)
    _assert_valid_remark_lines(block)
    assert "Original input file: 3PTB.pdb" in block
    assert "HYDROLASE" in block, "expected 3PTB's HEADER classification carried forward"
    assert "BETA-TRYPSIN" in block, "expected 3PTB's COMPND molecule name carried forward"
    assert "1. Load 3PTB" in block
    assert "2. Strip waters" in block
    assert "3. Generate PSF" in block
    print("real-source block: header carried forward, history numbered, valid REMARK format, OK")

    # -- missing source file on disk shouldn't blow up -----------------------
    block = PROV.build_provenance_remarks(Path("/nonexistent/does_not_exist.pdb"), ["Load x"])
    _assert_valid_remark_lines(block)
    assert "Original input file" not in block
    print("missing source file: handled gracefully, OK")

    # -- io_pdb.write_pdb(remarks=...) end-to-end ----------------------------
    u = mda.Universe(str(EX))
    remarks = PROV.build_provenance_remarks(EX, ["Load 3PTB", "Strip waters"])
    with tempfile.TemporaryDirectory() as tmpdir:
        out = Path(tmpdir) / "out.pdb"
        io_pdb.write_pdb(u, out, remarks=remarks)
        text = out.read_text()
        lines = text.splitlines()
        remark_lines = [l for l in lines if l.startswith("REMARK")]
        atom_idx = next(i for i, l in enumerate(lines) if l.startswith(("ATOM", "HETATM")))
        assert all(l.startswith(("REMARK", "CRYST1")) for l in lines[:atom_idx] if l), \
            "only REMARK/CRYST1 records may precede ATOM/HETATM"
        assert remark_lines, "expected REMARK lines in the written file"
        # round-trip: MDAnalysis must still parse the file (REMARK is a
        # standard, universally-ignored record for coordinate parsers)
        reloaded = mda.Universe(str(out))
        assert reloaded.atoms.n_atoms == u.atoms.n_atoms
    print("io_pdb.write_pdb(remarks=...): REMARK precedes ATOM, file still parses, OK")

    # -- prepend_remarks on a PDB an external tool wrote ---------------------
    # psfgen/solvate write their own output, so the block is applied after the
    # fact -- onto a file that already opens with psfgen's own REMARK line.
    with tempfile.TemporaryDirectory() as tmpdir:
        out = Path(tmpdir) / "psfgen_out.pdb"
        io_pdb.write_pdb(u, out)
        out.write_text("REMARK original generated coordinate pdb file\n" + out.read_text())

        remarks = PROV.build_provenance_remarks(
            EX, ["Load 3PTB", "Generate PSF for '3PTB' (1629 atoms, charge +1.00)"])
        _assert_valid_remark_lines(remarks)
        PROV.prepend_remarks(out, remarks)

        lines = out.read_text().splitlines()
        atom_idx = next(i for i, l in enumerate(lines) if l.startswith(("ATOM", "HETATM")))
        head = "\n".join(lines[:atom_idx])
        assert all(l.startswith(("REMARK", "CRYST1")) for l in lines[:atom_idx] if l), \
            "only REMARK/CRYST1 records may precede ATOM/HETATM"
        assert "Original input file: 3PTB.pdb" in head
        assert "HYDROLASE" in head, "expected the original PDB's HEADER carried forward"
        assert "2. Generate PSF" in head, "expected the build itself in the history"
        assert "original generated coordinate pdb file" in head, \
            "psfgen's own REMARK must survive the prepend"
        reloaded = mda.Universe(str(out))
        assert reloaded.atoms.n_atoms == u.atoms.n_atoms
    print("prepend_remarks on tool-written PDB: block precedes ATOM, "
          "psfgen REMARK kept, file still parses, OK")

    # an empty block must leave the file byte-identical
    with tempfile.TemporaryDirectory() as tmpdir:
        out = Path(tmpdir) / "untouched.pdb"
        original = "ATOM      1  N   MET A   1      27.340  24.430   2.614\n"
        out.write_text(original)
        PROV.prepend_remarks(out, "")
        assert out.read_text() == original, "empty block must be a no-op"
    print("prepend_remarks with empty block: no-op, OK")

    # --- insertion-code renumbering recorded in the file itself -----------
    # A structure with insertion codes cannot keep its deposited numbering in
    # a PSF, so the written pair carries psfgen's. Without this block the file
    # no longer says what its residues were called, and a pair reopened later
    # (or attached with "Attach PSF") reports the topology numbering as though
    # it were the entry's own.
    resid_map = {(184, "GLY"): (184, "A"), (185, "TYR"): (184, ""),
                 (186, "LEU"): (185, "")}
    block = PROV.build_provenance_remarks(None, ["Generate PSF"], resid_map=resid_map)
    rows = [l for l in block.splitlines() if "RENUMBERED" in l]
    assert len(rows) == 3, rows
    assert all(l.startswith("REMARK   1 ") and len(l) <= 80 for l in rows), rows
    assert "RENUMBERED 184 GLY 184A" in block, block

    recovered = PROV.parse_renumbering_remarks(block)
    assert recovered == resid_map, (recovered, resid_map)

    # a file with no such block is the ordinary case and must parse to nothing
    assert PROV.parse_renumbering_remarks(
        PROV.build_provenance_remarks(None, ["Generate PSF"])) == {}
    assert PROV.parse_renumbering_remarks("ATOM      1  N   MET A   1\n") == {}
    print("renumbering block: written, round-trips, absent when not needed, OK")

    print("\nALL PROVENANCE TESTS PASSED")


if __name__ == "__main__":
    main()
