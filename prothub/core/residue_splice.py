"""Graft an external tool's newly-built residues into the live universe,
instead of letting the tool's own round-tripped reconstruction of the
*whole* structure quietly become the new source of truth.

PDBFixer -- and any other external tool driven through a serialize-to-PDB-
and-reparse cycle -- has no concept of alternate locations or insertion
codes. Anything that survives such a round trip loses that information for
every atom that passed through it, not just the ones the tool actually
needed to touch. prothub.core.mutations' revert and prothub.core.rebuild's
gap-fill both only ask PDBFixer to build a small, well-identified set of
residues; this module makes the boundary of what changes match the
boundary of what was actually asked for. Every residue outside that set
keeps every TopologyAttr the live universe already carried for it --
altLocs, icodes, deposited-numbering resnums from an earlier
labels.apply_original_numbering call, occupancies, ... -- because it is
never handed to the external tool's writer at all.

General policy (see docs/DEVELOPMENT_NOTES.md §7): the live universe is always
the source of truth. An external tool's file-based output is a source of
*new* atoms for whatever subset it was asked to build, never a wholesale
replacement for what ProtHub already knows about the rest of the structure.
"""
from __future__ import annotations

import warnings
from typing import Iterable, Tuple

import MDAnalysis as mda
import numpy as np
from MDAnalysis.core import topologyattrs as _ta

_ATOM_LEVEL_DEFAULTS = {
    "altLocs": "",
    "occupancies": 1.0,
    "tempfactors": 0.0,
    "record_types": "ATOM",
    "elements": "",
}
_RESIDUE_LEVEL_DEFAULTS = {
    "icodes": "",
}


def _chain_of(residue) -> str:
    try:
        return str(residue.atoms.chainIDs[0]).strip()
    except Exception:
        return ""


def _residue_key(residue) -> Tuple[str, int]:
    return (_chain_of(residue), int(residue.resid))


def _chain_segids(universe) -> dict:
    """chain letter -> the segid its existing residues already use."""
    segids = {}
    for res in universe.residues:
        chain = _chain_of(res)
        if not chain or chain in segids:
            continue
        try:
            segid = str(res.atoms.segids[0])
        except Exception:
            continue
        if segid:
            segids[chain] = segid
    return segids


def _align_attrs(a: mda.Universe, b: mda.Universe) -> None:
    """Give `a` and `b` the same set of standard per-atom/per-residue PDB
    attributes -- whichever side lacks one gets it filled with that
    attribute's neutral default. mda.Merge keeps only attributes present on
    *every* group it combines, so without this, a group from the side that
    lacks (say) icodes -- typically a PSF-loaded universe, which has no
    insertion-code column at all -- would silently drop icodes from the
    merged result even for atoms coming from the side that had real ones.
    """
    for name, default in _ATOM_LEVEL_DEFAULTS.items():
        for u in (a, b):
            if not hasattr(u.atoms, name):
                u.add_TopologyAttr(name, [default] * u.atoms.n_atoms)
    for name, default in _RESIDUE_LEVEL_DEFAULTS.items():
        for u in (a, b):
            if not hasattr(u.atoms, name):
                u.add_TopologyAttr(name, [default] * u.residues.n_residues)
    for u in (a, b):
        if not hasattr(u.atoms, "resnums"):
            u.add_TopologyAttr("resnums", list(u.residues.resids))


def regroup_segments(merged: mda.Universe, residue_segids) -> mda.Universe:
    """Rebuild `merged` so its segments are the distinct values of
    `residue_segids` (one per residue, in `merged`'s residue order), keeping
    every other topology attribute, bonds and coordinates.

    ``mda.Merge(*groups)`` makes one segment per *group*, so merging a
    structure residue by residue turns an N-residue protein into N
    segments; changing their segid strings afterwards never reduces the
    number of Segment objects, so the topology has to be rebuilt.
    """
    segids = [str(x) for x in residue_segids]
    order = list(dict.fromkeys(segids))
    seg_index = {sid: i for i, sid in enumerate(order)}
    n_res = merged.residues.n_residues
    if len(segids) != n_res:
        raise ValueError("one segid per residue is required")
    new = mda.Universe.empty(
        merged.atoms.n_atoms, n_residues=n_res, n_segments=len(order),
        atom_resindex=merged.atoms.resindices,
        residue_segindex=np.array([seg_index[s] for s in segids], dtype=int),
        trajectory=True)
    for attr in merged._topology.attrs:
        name = attr.attrname
        if name in ("segids", "segindices", "resindices"):
            continue
        if isinstance(attr, _ta._Connection):
            new.add_TopologyAttr(name, list(attr.values))
        elif isinstance(attr, _ta.AtomAttr):
            new.add_TopologyAttr(name, getattr(merged.atoms, name))
        elif isinstance(attr, _ta.ResidueAttr):
            new.add_TopologyAttr(name, getattr(merged.residues, name))
    new.add_TopologyAttr("segids", order)
    new.atoms.positions = merged.atoms.positions
    if merged.dimensions is not None:
        new.dimensions = merged.dimensions
    return new


def splice_residues(universe: mda.Universe, rebuilt: mda.Universe,
                     changed_keys: Iterable[Tuple[str, int]]) -> mda.Universe:
    """Build a new universe combining `universe` and `rebuilt`.

    Every residue whose ``(chain, resid)`` key is in `changed_keys` comes
    from `rebuilt` -- an external tool's freshly-built reconstruction of
    just those residues (a mutated side chain, or a newly-filled gap
    residue that doesn't exist in `universe` at all). Every other residue
    comes from `universe`, completely unchanged, including any attribute
    the external tool has no way to represent.

    `rebuilt`'s own residue order is used as the master sequence -- it
    already reflects the correct merged order, whether a residue was
    replaced in place or a new one was inserted between its neighbours.
    Every residue not in `changed_keys` must have a same-keyed counterpart
    in `universe`, and every such residue in `universe` must appear
    somewhere in `rebuilt`, or this raises rather than silently dropping
    atoms -- e.g. if the external tool's own parser failed to round-trip a
    heterogen it was never asked to touch.

    A changed residue's own segid, as `rebuilt` happens to report it, is
    discarded and replaced with whatever segid its chain already uses in
    `universe` -- a newly-built residue has no live-universe segid of its
    own to preserve, and leaving it at whatever an external tool's PDB
    round trip left it with (often blank) makes a later CHARMM PSF build
    split that one residue into its own segment.
    """
    changed = {tuple(k) for k in changed_keys}
    keep = universe.copy()
    new = rebuilt.copy()
    _align_attrs(keep, new)

    keep_by_key = {}
    for res in keep.residues:
        keep_by_key.setdefault(_residue_key(res), res)
    chain_segids = _chain_segids(keep)

    groups = []
    seen_keep_keys = set()
    for res in new.residues:
        key = _residue_key(res)
        if key in changed:
            atoms = res.atoms
            segid = chain_segids.get(key[0])
            if segid and str(atoms.segids[0]) != segid:
                atoms = atoms.copy()
                atoms.segments.segids = segid
            groups.append(atoms)
            continue
        orig = keep_by_key.get(key)
        if orig is None:
            raise ValueError(
                f"residue {key} appears in the rebuilt structure but not "
                "in the original, and wasn't marked as changed -- refusing "
                "to guess which one is right")
        groups.append(orig.atoms)
        seen_keep_keys.add(key)

    missing = set(keep_by_key) - seen_keep_keys - changed
    if missing:
        raise ValueError(
            f"{len(missing)} residue(s) from the original structure "
            "are absent from the rebuilt one and weren't marked as "
            f"changed -- refusing to silently drop them: {sorted(missing)[:5]}")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        merged = mda.Merge(*groups)
        return regroup_segments(
            merged, [str(g.segids[0]) for g in groups for _ in g.residues])
