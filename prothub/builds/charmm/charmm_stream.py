"""Low-level parsing of CHARMM RTF/stream-file statement lines (``BOND``,
``ANGLE``, ``DIHE``, ``IMPR``, ``DELETE ...``, ``ATOM``), shared by
:mod:`openmm_ligand` (hydrogen-placement tables) and the OpenMM patch
applier built on top of it.

Two format facts, both verified against this project's own real topology
files rather than assumed from the CHARMM spec in the abstract:

- CHARMM packs an arbitrary number of same-arity groups onto one statement
  line -- ``BOND FE NA  FE NB  FE NC  FE ND  NA C1A`` is five separate
  bonds on one line, not one. CGenFF web-server exports happen to always
  use one group per line, which is why an earlier, narrower version of
  this parsing (written against CGenFF ligand files only) worked for those
  but silently dropped most declared bonds/angles on hand-curated files
  that pack several per line -- HEME's real topology among them.
- A topology-level statement and its same-named parameter-file section
  header are distinguished purely by singular vs. plural keyword (``BOND``
  vs. ``BONDS``, ``ANGLE`` vs. ``ANGLES``, ...). Matching the keyword
  exactly (not as a prefix) handles this correctly with no special-casing.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Tuple


def _strip_comment(line: str) -> str:
    return line.split("!", 1)[0]


def statements(text: str, verb: str, arity: int) -> List[Tuple[str, ...]]:
    """Every ``arity``-tuple of atom names following an exact ``verb``
    keyword (e.g. ``verb="BOND"``, ``arity=2``; ``verb="DELETE ANGLE"``,
    ``arity=3``) at the start of a line, across every matching line.
    """
    verb_tokens = tuple(v.upper() for v in verb.split())
    n = len(verb_tokens)
    out: List[Tuple[str, ...]] = []
    for line in text.splitlines():
        tokens = _strip_comment(line).split()
        if len(tokens) <= n or tuple(t.upper() for t in tokens[:n]) != verb_tokens:
            continue
        rest = tokens[n:]
        for i in range(0, len(rest) - arity + 1, arity):
            out.append(tuple(rest[i:i + arity]))
    return out


_ATOM_CGENFF_RE = re.compile(r"^ATOM\s+(\S+)\s+\S+\s+[-\d.]+\s*!\s*[\d.]+\s+(\d+)\s+([A-Za-z]+)")
_ATOM_PLAIN_RE = re.compile(r"^ATOM\s+(\S+)\s+(\S+)\s+([-\d.]+)")


def atom_hydrogen_flags(text: str) -> Dict[str, bool]:
    """{atom_name: is_hydrogen} from every ``ATOM`` line.

    CGenFF web-server exports annotate every line with a ``! penalty ... Z
    EL ...`` comment carrying the element directly; hand-curated CHARMM
    residues (e.g. HEME) don't -- just ``ATOM name type charge``. For the
    latter, fall back to CHARMM's own near-universal naming convention: a
    hydrogen atom's name starts with "H" (real elements starting with H --
    He, Hf, Hg, Ho -- do not occur in biomolecular force fields).
    """
    out = {}
    for line in text.splitlines():
        m = _ATOM_CGENFF_RE.match(line)
        if m:
            out[m.group(1)] = (m.group(3).upper() == "H")
            continue
        m = _ATOM_PLAIN_RE.match(line)
        if m:
            out[m.group(1)] = m.group(1).upper().startswith("H")
    return out


def atom_type_charge(text: str) -> Dict[str, Tuple[str, float]]:
    """{atom_name: (type, charge)} from every plain-format ``ATOM`` line
    (``ATOM name type charge``) -- used inside a PRES block, where every
    ``ATOM`` line retypes/recharges an existing slot atom (CHARMM has no
    separate "change" keyword; redeclaring an atom already present in the
    base residue *is* the change). Doesn't attempt the CGenFF comment
    format since patches in this project's pool don't use it.
    """
    out = {}
    for line in text.splitlines():
        m = _ATOM_PLAIN_RE.match(line)
        if m:
            out[m.group(1)] = (m.group(2), float(m.group(3)))
    return out


def extract_block(text: str, keyword: str, name: str) -> str:
    """The raw text of one ``PRES``/``RESI`` block (``keyword`` is "PRES"
    or "RESI", ``name`` its name) -- from its declaration line up to (not
    including) the next top-level ``PRES``/``RESI`` line, or end of file.
    """
    lines = text.splitlines()
    start = None
    for i, line in enumerate(lines):
        tokens = _strip_comment(line).split()
        if (len(tokens) >= 2 and tokens[0].upper() == keyword.upper()
                and tokens[1].upper() == name.upper()):
            start = i
            break
    if start is None:
        raise ValueError(f"{keyword} {name} not found")
    end = len(lines)
    for i in range(start + 1, len(lines)):
        tokens = _strip_comment(lines[i]).split()
        if tokens and tokens[0].upper() in ("PRES", "RESI"):
            end = i
            break
    return "\n".join(lines[start:end])


_SLOT_ATOM_RE = re.compile(r"^(\d+)(\S+)$")


def split_slot(token: str) -> Tuple[int, str]:
    """"2NE2" -> (2, "NE2") -- CHARMM's patch-residue-slot atom naming
    (the leading digit is which patch-residue slot the atom belongs to,
    1-indexed, matching the order residues are given in a ``patch``
    statement)."""
    m = _SLOT_ATOM_RE.match(token)
    if not m:
        raise ValueError(f"expected a slot-prefixed atom name (e.g. '1CA'), got {token!r}")
    return int(m.group(1)), m.group(2)


@dataclass
class PatchSpec:
    """Everything needed to apply a CHARMM ``PRES`` patch programmatically
    (see :mod:`openmm_patches`), parsed directly from its raw text rather
    than routed through ParmEd's OpenMM-XML export -- confirmed that export
    silently drops multi-residue patches entirely (DISU and PHEM both:
    correctly parsed into ParmEd's own internal representation, absent
    from the written XML), so this bypasses it rather than working around it.
    """
    name: str
    n_residues: int
    delete_atoms: List[Tuple[int, str]] = field(default_factory=list)
    change_atoms: List[Tuple[int, str, str, float]] = field(default_factory=list)   # (slot, name, type, charge)
    add_bonds: List[Tuple[int, str, int, str]] = field(default_factory=list)
    delete_bonds: List[Tuple[int, str, int, str]] = field(default_factory=list)
    add_angles: List[Tuple[int, str, int, str, int, str]] = field(default_factory=list)
    delete_angles: List[Tuple[int, str, int, str, int, str]] = field(default_factory=list)
    add_dihedrals: List[Tuple[int, str, int, str, int, str, int, str]] = field(default_factory=list)
    delete_dihedrals: List[Tuple[int, str, int, str, int, str, int, str]] = field(default_factory=list)
    add_impropers: List[Tuple[int, str, int, str, int, str, int, str]] = field(default_factory=list)


def _slot_pairs(tuples: List[Tuple[str, ...]]) -> List[Tuple]:
    return [tuple(x for tok in t for x in split_slot(tok)) for t in tuples]


def parse_patch(text: str, patch_name: str) -> PatchSpec:
    """Parse a ``PRES`` block by name out of raw CHARMM stream-file text."""
    block = extract_block(text, "PRES", patch_name)
    delete_atoms = [split_slot(t[0]) for t in statements(block, "DELETE ATOM", 1)]
    change_atoms = [(*split_slot(name), typ, charge)
                     for name, (typ, charge) in atom_type_charge(block).items()]
    add_bonds = _slot_pairs(statements(block, "BOND", 2))
    delete_bonds = _slot_pairs(statements(block, "DELETE BOND", 2))
    add_angles = _slot_pairs(statements(block, "ANGLE", 3))
    delete_angles = _slot_pairs(statements(block, "DELETE ANGLE", 3))
    add_dihedrals = _slot_pairs(statements(block, "DIHE", 4))
    delete_dihedrals = _slot_pairs(statements(block, "DELETE DIHE", 4))
    add_impropers = _slot_pairs(statements(block, "IMPR", 4))

    all_slots = ([s for s, _ in delete_atoms] + [s for s, _, _, _ in change_atoms]
                 + [s for grp in (add_bonds, delete_bonds) for tup in grp for s in (tup[0], tup[2])]
                 + [s for grp in (add_angles, delete_angles) for tup in grp for s in (tup[0], tup[2], tup[4])]
                 + [s for grp in (add_dihedrals, delete_dihedrals, add_impropers) for tup in grp
                    for s in (tup[0], tup[2], tup[4], tup[6])])
    n_residues = max(all_slots, default=1)
    return PatchSpec(patch_name, n_residues, delete_atoms, change_atoms,
                      add_bonds, delete_bonds, add_angles, delete_angles,
                      add_dihedrals, delete_dihedrals, add_impropers)
