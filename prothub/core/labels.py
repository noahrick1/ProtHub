"""Residue labels that match the deposited structure.

psfgen keys residues by ``(segid, resid)`` and has no concept of a PDB
insertion code, so :mod:`prothub.builds.charmm.psfbuilder` renumbers before building a
topology. A single inserted residue shifts every residue after it in its
chain: two of them relabel 1366 residues in a COX-2 structure, which puts
Ser530, Tyr385 and Arg120 -- the residues the literature names -- one or two
out. The simulation needs those unique integers; nothing else does.

So the topology keeps the renumbering and the original label rides alongside
it on the universe, in MDAnalysis' own ``resnums`` (a per-residue number
independent of ``resids``, preserved across ``Universe.copy()`` and
``Merge``) plus an ``icodes`` attribute. Anything naming a residue to the
user goes through :func:`resid_label`, which falls back to ``resid`` when no
restoration happened -- so it is safe on any universe, restored or not.
"""
from __future__ import annotations

from typing import Dict, List, Tuple

import numpy as np

# {(renumbered resid, resname): (original resid, insertion code)}
ResidMap = Dict[Tuple[int, str], Tuple[int, str]]


def _residue_of(obj):
    """Accept a Residue, an Atom, or anything exposing ``residue``."""
    return getattr(obj, "residue", obj)


def resid_label(obj) -> str:
    """The residue's number as the deposition writes it, e.g. ``184A``.

    Falls back to the topology number whenever nothing was restored, so this
    is correct on a freshly loaded structure and on a renumbered one alike.
    """
    res = _residue_of(obj)
    try:
        number = int(res.resnum)
    except Exception:
        try:
            number = int(res.resid)
        except Exception:
            return "?"
    try:
        icode = str(res.icode).strip()
    except Exception:
        icode = ""
    return f"{number}{icode}"


def residue_label(obj) -> str:
    """``ASP184A`` -- resname and deposition number."""
    res = _residue_of(obj)
    return f"{str(res.resname).strip()}{resid_label(res)}"


def atom_label(atom) -> str:
    """``ASP184A:OD1``."""
    return f"{residue_label(atom)}:{str(atom.name).strip()}"


def apply_original_numbering(universe, mapping: ResidMap) -> int:
    """Write a psfgen renumbering map onto ``universe`` as resnums/icodes.

    Returns the number of residues restored. Residues the map does not name
    keep their topology number, which is what they should show when nothing
    moved them.
    """
    if not mapping or universe is None or not len(universe.atoms):
        return 0
    from MDAnalysis.core.topologyattrs import ICodes, Resnums

    residues = universe.residues
    resnums = np.array([int(r.resid) for r in residues], dtype=int)
    icodes = np.array([""] * len(residues), dtype=object)
    restored = 0
    for i, res in enumerate(residues):
        key = (int(res.resid), str(res.resname).strip())
        found = mapping.get(key)
        if found is None:
            continue
        resnums[i], icodes[i] = int(found[0]), str(found[1])
        restored += 1
    if not restored:
        return 0

    if hasattr(residues, "resnums"):
        residues.resnums = resnums
    else:
        universe.add_TopologyAttr(Resnums(resnums))
    if hasattr(residues, "icodes"):
        residues.icodes = icodes
    else:
        universe.add_TopologyAttr(ICodes(icodes))
    return restored


def build_resid_map(pairs) -> Tuple[ResidMap, List[str]]:
    """Fold ``(new_resid, resname, old_resid, icode)`` records into a map.

    The key deliberately omits the chain, because psfgen's output PDB does not
    preserve one -- real segmentation moves to segid, and the chain column
    comes back flat. Two chains therefore collide, which is harmless while
    they agree: a homodimer renumbers identically on both copies (COX-2's 1366
    shifted residues fold to 704 keys with no disagreement). Where two chains
    genuinely disagree the entry is dropped rather than guessed, so those
    residues keep the topology number and say so.
    """
    mapping: ResidMap = {}
    conflicting: set = set()
    for new_resid, resname, old_resid, icode in pairs:
        key = (int(new_resid), str(resname).strip())
        value = (int(old_resid), str(icode).strip())
        previous = mapping.get(key)
        if previous is not None and previous != value:
            conflicting.add(key)
            continue
        mapping[key] = value
    notes = []
    for key in conflicting:
        mapping.pop(key, None)
        notes.append(
            f"residue {key[1]} {key[0]} is numbered differently in different "
            "chains after insertion-code renumbering, so its deposited number "
            "could not be restored unambiguously — it keeps the topology number")
    return mapping, notes
