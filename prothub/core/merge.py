"""Order-independent merging of components into one system.

Combines the atoms of several components into a single universe, then assigns
**unique segids and chain IDs** so the result is a valid CHARMM/PDB system with
no colliding segments — the thing VMD makes you do by hand with TopoTools.

Determinism: components are processed in a canonical (name-sorted) order, so the
same set of structures always yields the same labelling regardless of the order
they were loaded.
"""
from __future__ import annotations

import itertools
import string
import tempfile
import warnings
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

import numpy as np
import MDAnalysis as mda

from .assembly import Assembly, Component
from .selections import NamedSelection

_ALNUM = string.ascii_uppercase + string.digits
_CHAIN_POOL = string.ascii_uppercase + string.ascii_lowercase + string.digits


def _segid_candidates(preferred: str) -> Iterator[str]:
    base = "".join(ch for ch in (preferred or "").upper() if ch.isalnum())[:4]
    if base:
        yield base
    for n in range(1, 4):  # append 1-3 char suffixes, keeping total <= 4
        head = (base or "S")[: 4 - n]
        for combo in itertools.product(_ALNUM, repeat=n):
            yield (head + "".join(combo))[:4]


def _unique_segid(preferred: str, used: set) -> str:
    for cand in _segid_candidates(preferred):
        if cand and cand not in used:
            used.add(cand)
            return cand
    i = 0  # pathological fallback
    while f"S{i}" in used:
        i += 1
    used.add(f"S{i}")
    return f"S{i}"


def plan_segid_renames(comps: List[Component]) -> List[List[Tuple[str, str]]]:
    """For each component (already in canonical name-sorted order), the
    ordered ``(original_segid, new_unique_segid)`` pairs for its own
    segments.

    This is the single place the merge's segid uniquification happens, so a
    PSF-level merge (see :func:`prothub.builds.charmm.psfbuilder.merge_psfs`) can rename
    each source file's segments to match the merged ``Universe`` exactly."""
    used: set = set()
    return [[(seg.segid, _unique_segid(seg.segid, used)) for seg in c.universe.segments]
           for c in comps]


def merge_universes(components: Iterable[Component]) -> mda.Universe:
    """Merge components into one universe with unique segids/chains."""
    comps = sorted(components, key=lambda c: c.name)
    renames = plan_segid_renames(comps)
    new_segids = [new for pairs in renames for (_old, new) in pairs]
    original_segids = [old for pairs in renames for (old, _new) in pairs]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        merged = mda.Merge(*[c.universe.atoms for c in comps])
        if not hasattr(merged.atoms, "chainIDs"):
            merged.add_TopologyAttr("chainIDs")

        merged.segments.segids = np.array(new_segids, dtype=object)
        # The membrane-embedding patch is always collapsed to one segment
        # named "MEMB" before merging (core.membrane_embed._unify_segid) --
        # unlike every other segid, which stays a purely opaque de-collision
        # label, this one is reserved a fixed chain letter ("M") on purpose,
        # pulled out of the pool so it never collides with a generic,
        # position-assigned one. Every other segment still gets whatever
        # the pool hands out next, in the same cyclic order as before.
        pool = [c for c in _CHAIN_POOL if c != "M"]
        # Chain letters follow the *original chain*, not the segment. A structure routinely has several
        # segments sharing one chain ID (a chain split at a gap, or by a segment-splitting tool), and the
        # Selections panel lists chains by chainID -- so handing out one letter per segment turned a
        # single protein chain into dozens of chains after a merge. A segment with no chain ID of its own
        # (PSF-built output carries none) still gets one letter per segment, as before, and the same
        # chain letter in two different components still gets two different letters.
        seg_component = [ci for ci, pairs in enumerate(renames) for _ in pairs]
        original_chain = [str(seg.atoms.chainIDs[0]).strip() if seg.atoms.n_atoms else ""
                          for seg in merged.segments]
        letters: Dict[tuple, str] = {}
        j = 0
        for i, seg in enumerate(merged.segments):
            if original_segids[i] == "MEMB":
                seg.atoms.chainIDs = "M"
                continue
            key = (seg_component[i], original_chain[i]) if original_chain[i] else (seg_component[i], None, i)
            if key not in letters:
                letters[key] = pool[j % len(pool)]
                j += 1
            seg.atoms.chainIDs = letters[key]
    return merged


def merge_component_psfs(comps: List[Component]):
    """Combine several components' already-built PSFs into one, via psfgen's
    ``readpsf`` (:func:`prothub.builds.charmm.psfbuilder.merge_psfs`), using
    the same :func:`_unique_segid` de-collision :func:`plan_segid_renames`
    itself uses (a separate pass, against the PSF's own segids —
    :func:`prothub.builds.charmm.psfbuilder.read_psf_segids` — rather than
    the live ``Universe``'s, which can disagree; see that function's
    docstring). The one place this happens, so a caller combining PSFs never
    reaches for :mod:`prothub.builds.charmm.psfbuilder` / VMD directly:
    :func:`build_merge_command` (different components) and
    :mod:`prothub.core.membrane_embed`'s patch tiling (many copies of the
    *same* one) both call through here. ``None`` if any component lacks an
    attached PSF; never raises otherwise (errors come back on the returned
    PSFResult)."""
    if not all(c.psf_path is not None and c.psf_pdb_path is not None for c in comps):
        return None
    from ..builds.charmm import psfbuilder as PB
    used: set = set()
    sources = []
    for c in comps:
        segids = PB.read_psf_segids(c.psf_path)
        rename = {old: _unique_segid(old, used) for old in segids}
        sources.append((c.psf_path, c.psf_pdb_path, rename))
    merge_dir = Path(tempfile.mkdtemp(prefix="prothub_merge_"))
    return PB.merge_psfs(sources, merge_dir / "merged.psf")


def build_merge_command(assembly: Assembly, components: List[Component],
                        name: str = "merged"):
    """Undoable command that adds a merged copy of ``components`` as a **new**
    structure, keeping the originals (so you can build several systems in one
    session). Returns None if fewer than two components are given.

    If every input component already has an attached PSF, the merged
    structure gets one too, via :func:`merge_component_psfs` — so
    per-structure work already baked into those PSFs (confirmed disulfides,
    metal-coordination patches) survives the merge. Left unset, as before,
    if any input lacks a PSF, VMD isn't available, or the psfgen merge
    itself fails — the merged structure can still get one later via
    Generate PSF.
    """
    from . import commands as C

    comps = sorted(components, key=lambda c: c.name)
    if len(comps) < 2:
        return None
    merged_u = merge_universes(comps)
    merged_comp = Component(assembly._unique_name(name), merged_u)
    text = f"Merge {len(comps)} → {merged_comp.name}"

    res = merge_component_psfs(comps)
    if res is not None and res.ok and res.n_atoms == merged_comp.n_atoms:
        merged_comp.psf_path, merged_comp.psf_pdb_path = res.psf_path, res.pdb_path
        text += " (with merged PSF)"

    return C.AddComponent(assembly, merged_comp, text=text)


def _next_free_chain(used: set) -> str:
    for c in _CHAIN_POOL:
        if c not in used:
            return c
    i = 0  # pathological fallback -- exhausted the whole 62-character pool
    while str(i) in used:
        i += 1
    return str(i)


def _relabel_colliding_chains(u: mda.Universe, used: set) -> None:
    """Keep each of ``u``'s own distinct chain IDs where possible, updating
    ``used`` in place -- only reassign ones that collide with a chain ID a
    previously processed selection already claimed.

    Grouped by the actual chain ID *value*, not by ``u.segments`` the way
    :func:`merge_universes` groups for a whole-component merge: a plain PDB
    routinely has several segments sharing one chain ID (a protein chain's
    waters/ions, still labelled with its own letter -- confirmed directly,
    e.g. a real structure's chain B comes back as 3 MDAnalysis segments all
    already called "B"). Reassigning per segment there is fine -- a whole-
    structure merge has no single "this chain" identity to preserve in the
    first place -- but for a selection-based merge it would blow a chain
    picked by name (e.g. "chain B") apart into several new, unrelated
    letters, defeating the point of picking it by name at all.
    """
    if not hasattr(u.atoms, "chainIDs"):
        return
    chains = u.atoms.chainIDs
    rename: Dict[str, str] = {}
    changed = False
    for label in dict.fromkeys(chains):   # distinct values, first-seen order
        if label and label not in used:
            new = label
        else:
            new = _next_free_chain(used)
            changed = changed or new != label
        used.add(new)
        rename[label] = new
    if changed:
        u.atoms.chainIDs = np.array([rename[c] for c in chains], dtype=object)


def build_merge_from_selections(assembly: Assembly, selections: List[NamedSelection],
                                name: str = "merged"):
    """Undoable command that adds a **new** structure combining exactly the
    atoms of ``selections`` — not whole components, unlike
    :func:`build_merge_command`. The originals -- both the selections and
    whatever structures they came from -- are left untouched. Returns
    ``None`` if the combined selections match no atoms.

    Chain IDs are kept as they are wherever that's unambiguous, only
    reassigned on an actual collision (see :func:`_relabel_colliding_chains`
    for why this *doesn't* reuse :func:`merge_universes`'s own, differently-
    scoped de-collision) -- so merging "chain A" of one structure with
    "chain B" of another keeps them A and B, rather than renaming both into
    an arbitrary new scheme the way a whole-structure merge deliberately
    does.

    No PSF carries over (unlike a whole-component merge's
    :func:`merge_component_psfs`): an arbitrary atom subset has no PSF of
    its own to combine, only the source structures' complete ones, which no
    longer line up atom-for-atom with this subset. Generate PSF covers that
    afterward, same as a from-scratch structure.
    """
    from . import commands as C

    # Union each selection's own per-component indices first (not built
    # straight from selections.union(), which only ever combines two at a
    # time and would need chaining) -- overlapping atoms from two selected
    # selections on the same component must end up in the result exactly
    # once, not duplicated.
    per_component: Dict[str, np.ndarray] = {}
    for sel in selections:
        for cname, idx in sel.evaluate(assembly).items():
            if not idx.size:
                continue
            per_component[cname] = idx if cname not in per_component else np.union1d(per_component[cname], idx)
    per_component = {cname: idx for cname, idx in per_component.items() if idx.size}
    if not per_component:
        return None

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if len(per_component) == 1:
            # a single contributing structure -- nothing else to collide
            # with, so this is a plain subset extraction, no renaming needed
            (cname, idx), = per_component.items()
            merged_u = mda.Merge(assembly.get(cname).universe.atoms[idx])
        else:
            used_chains: set = set()
            parts = []
            for cname in sorted(per_component):   # canonical, deterministic order
                sub_u = mda.Merge(assembly.get(cname).universe.atoms[per_component[cname]])
                _relabel_colliding_chains(sub_u, used_chains)
                parts.append(sub_u)
            merged_u = mda.Merge(*[p.atoms for p in parts])

    merged_comp = Component(assembly._unique_name(name), merged_u)
    text = f"Merge {len(selections)} selection(s) → {merged_comp.name}"
    return C.AddComponent(assembly, merged_comp, text=text)
