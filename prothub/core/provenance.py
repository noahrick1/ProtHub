"""PDB export provenance — REMARK-record comments describing what prothub did.

Follows wwPDB's REMARK record format (columns 1-6 "REMARK", col 7 blank,
cols 8-10 remark number right-justified, col 11 blank, cols 12-80 free
text). REMARK 1 is used throughout: the wwPDB spec's generic "software /
references used" slot, and the one PDBFixer/OpenMM already use for exactly
this purpose (documenting programmatic structure prep), so third-party PDB
readers already have precedent for what a REMARK 1 block from a prep tool
means. Free-text REMARK numbers 6-99 are deprecated by the current spec, and
the more specific numbers (2, 3, 465, 999, ...) are scoped to things this
tool doesn't do (crystallographic refinement, sequence conflicts), so they
aren't appropriate here.
"""
from __future__ import annotations

import textwrap
from pathlib import Path
from typing import List, Optional

_REMARK_NUM = 1
_CONTENT_WIDTH = 69  # cols 12-80
_CARRIED_RECORDS = ("HEADER", "TITLE", "COMPND")
_MAX_CARRIED_LINES = 8


def _remark_line(text: str = "") -> str:
    return f"REMARK {_REMARK_NUM:>3} {text}".rstrip()


def _carried_header(source: Optional[Path]) -> List[str]:
    """HEADER/TITLE/COMPND lines from the original input file, if any,
    carried forward as REMARK 1 lines so an export retains a pointer back to
    what it was built from. Re-reads the source file from disk rather than
    trusting any in-memory MDAnalysis header state, since that's lost once a
    universe passes through mda.Merge (used throughout prothub's edit
    pipeline)."""
    if source is None:
        return []
    try:
        path = Path(source)
        lines = path.read_text(errors="ignore").splitlines()
    except Exception:
        return []
    kept = [l.rstrip() for l in lines if l.startswith(_CARRIED_RECORDS)][:_MAX_CARRIED_LINES]
    if not kept:
        return []
    out = [_remark_line(f"Original input file: {path.name}")]
    for l in kept:
        wrapped = textwrap.wrap(l, _CONTENT_WIDTH) or [l]
        out.extend(_remark_line(w) for w in wrapped)
    return out


def prepend_remarks(path, remarks: str) -> None:
    """Insert a REMARK block at the top of an existing PDB file, in place.

    For PDBs an external tool writes directly (psfgen/solvate output comes
    out of VMD, not out of prothub's writer), where the block can only be
    applied after the fact — :func:`prothub.core.io_pdb.write_pdb` takes it as
    an argument instead. A no-op for an empty block.
    """
    if not remarks:
        return
    path = Path(path)
    path.write_text(remarks + path.read_text())


# Marks one renumbered residue, as "<this file's resid> <resname> <deposited>".
# A keyword rather than bare columns so the rows can be found again without
# depending on their position in the block.
_RENUMBER_TAG = "RENUMBERED"


def build_renumbering_remarks(resid_map) -> List[str]:
    """REMARK lines recording what insertion-code renumbering did.

    A structure with insertion codes cannot keep its deposited numbering in a
    PSF, so psfgen's numbering is what the written pair carries -- and without
    this block, the file no longer says what its residues were called. Writing
    the map means the deposited numbering survives in the file itself rather
    than only in the session that produced it, so reopening the pair later
    recovers it (see :func:`parse_renumbering_remarks`).
    """
    if not resid_map:
        return []
    lines = [
        _remark_line(),
        _remark_line("Insertion-code renumbering. psfgen keys residues by number"),
        _remark_line("alone and cannot represent a PDB insertion code, so residues"),
        _remark_line("were renumbered for this file. Each row below is this file's"),
        _remark_line("residue number and name, then the number the deposited entry"),
        _remark_line("uses for the same residue."),
    ]
    for (resid, resname), (original, icode) in sorted(resid_map.items()):
        lines.append(_remark_line(
            f"{_RENUMBER_TAG} {resid} {resname} {original}{icode}"))
    return lines


def parse_renumbering_remarks(text: str) -> dict:
    """Recover the map :func:`build_renumbering_remarks` wrote.

    Returns ``{(resid, resname): (original_resid, icode)}``, empty when the
    file carries no such block -- which is the ordinary case, since only
    structures with insertion codes ever get one.
    """
    out: dict = {}
    for line in text.splitlines():
        if not line.startswith("REMARK") or _RENUMBER_TAG not in line:
            continue
        fields = line.split(_RENUMBER_TAG, 1)[1].split()
        if len(fields) != 3:
            continue
        try:
            resid = int(fields[0])
        except ValueError:
            continue
        token = fields[2]
        icode = token[-1] if token and token[-1].isalpha() else ""
        try:
            original = int(token[:-1] if icode else token)
        except ValueError:
            continue
        out[(resid, fields[1])] = (original, icode)
    return out


def build_provenance_remarks(source: Optional[Path], history: List[str],
                             resid_map=None) -> str:
    """Build a REMARK block documenting prothub's processing history for a
    structure being exported, plus (where available) the original input
    file's HEADER/TITLE/COMPND lines. Returns text ready to prepend to a PDB
    file's contents (a trailing newline included).

    ``resid_map``, when a structure's insertion codes forced a renumbering,
    records what that renumbering did -- see
    :func:`build_renumbering_remarks`.
    """
    lines = [
        _remark_line("Structure prepared with prothub"),
        _remark_line("https://github.com/noahrick1/ProtHub"),
    ]

    carried = _carried_header(source)
    if carried:
        lines.append(_remark_line())
        lines.extend(carried)

    lines.append(_remark_line())
    if history:
        lines.append(_remark_line("Processing history:"))
        for i, text in enumerate(history, 1):
            wrapped = textwrap.wrap(f"{i}. {text}", _CONTENT_WIDTH) or [f"{i}."]
            lines.extend(_remark_line(w) for w in wrapped)
    else:
        lines.append(_remark_line("No processing recorded for this structure."))

    lines.extend(build_renumbering_remarks(resid_map))
    return "\n".join(lines) + "\n"
