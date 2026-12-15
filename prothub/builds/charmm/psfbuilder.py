"""Generate a CHARMM PSF from the assembled model via VMD's autopsf/psfgen.

Base pass — ``autopsf`` — handles the hard parts: splitting into segments,
aliasing PDB names to CHARMM (HIS→HSD, water/ions), terminal patches, disulfides
and guessing missing atoms/hydrogens. It is fed only the *minimal* topology
subset that covers the structure's residues (:func:`toppar.select_topologies`),
so the full CHARMM36 pool's overlapping definitions don't trip it up.

Metal pass (optional) — when the caller supplies metal-coordination patches, a
second ``psfgen`` pass reads autopsf's PSF/PDB back in, applies the patches, and
``regenerate``s the affected angles/dihedrals. Patch targets are matched to
autopsf's auto-assigned segids by atom **coordinate** (autopsf preserves existing
coordinates), which is robust to however it renamed/renumbered segments.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from ...core import altlocs
from ...core import labels
from ...core.io_pdb import universe_to_pdb_string
from ...core.mda_selections import ION_RESNAMES
from . import patches as PA
from . import toppar

_AUTOPSF_TCL = r"""package require autopsf
__SSBOND_OVERRIDE__
set m [mol new {__PDB__} type pdb waitfor all]
set tops [list __TOPS__]
if {[catch {autopsf -mol $m -prefix out -top $tops} err]} {
  puts "AUTOPSF_STATUS_ERROR $err"
} else {
  puts "AUTOPSF_STATUS_OK $err"
}
exit
"""

# autopsf auto-detects disulfides itself (SG-SG within 3.0 Å) and applies
# `patch DISU` unconditionally, before ProtHub ever sees the structure again.
# Redefining the proc after `package require autopsf` (Tcl looks procs up at
# call time, so a redefinition here takes effect) neuters that pass so
# prothub.core.disulfides' user-confirmed selection is what actually applies,
# via a second psfgen pass below — otherwise "uncheck this pair" in the UI
# would be a silent no-op.
_SUPPRESS_SSBOND_TCL = "proc ::autopsf::find_ssbonds { {dist 3.0} } { return {} }"

_PATCH_TCL = r"""package require psfgen
__TOPOLOGY__
readpsf {__PSF__}
coordpdb {__PDB__}
__PATCHES__
__REGEN__
guesscoord
if {[catch {writepsf {__OUT_PSF__}} err]} { puts "PATCH_STATUS_ERROR $err"; exit }
writepdb {__OUT_PDB__}
puts "PATCH_STATUS_OK"
exit
"""


@dataclass
class PSFResult:
    ok: bool
    psf_path: Optional[Path] = None
    pdb_path: Optional[Path] = None
    n_atoms: int = 0
    total_charge: float = 0.0
    warnings: List[str] = field(default_factory=list)
    unmatched: List[str] = field(default_factory=list)
    patches_applied: List[str] = field(default_factory=list)
    error: str = ""
    log: str = ""
    # Deposited numbering for residues insertion-code renumbering moved, so
    # they can still be *reported* by the number their deposition uses -- see
    # prothub.core.labels. Empty whenever nothing was renumbered.
    resid_map: Dict[tuple, tuple] = field(default_factory=dict)


def _resolve_altlocs(universe) -> Tuple[object, List[str]]:
    """Keep one conformer per alternate-location site before psfgen sees the
    structure. Returns ``(universe, [])`` unchanged when there is nothing to
    resolve, otherwise a subset with the losing conformers removed.

    Left unresolved, a residue reaches psfgen with each atom name appearing
    once per conformer. psfgen does not treat that as an error: it builds one
    atom per name and lets the *last* record win, so the structure silently
    ends up on whichever conformer the file happens to list second rather than
    the one the crystallographer weighted highest. Resolving here rather than
    leaving it to the Structure-repair panel's chooser means an unresolved structure
    is never silently mis-built -- the warning says which sites were decided
    and points at the chooser for anything the caller wants to overrule.
    """
    sites = altlocs.scan(universe)
    if not sites:
        return universe, []
    drop = altlocs.indices_to_drop(universe, altlocs.default_choices(sites))
    if not drop.size:
        return universe, []

    mask = np.ones(universe.atoms.n_atoms, dtype=bool)
    mask[drop] = False
    shown = "; ".join(f"{s.resname} {s.resid}->{s.default}" for s in sites[:6])
    if len(sites) > 6:
        shown += f"; +{len(sites) - 6} more"
    return universe.atoms[mask], [
        f"Kept the highest-occupancy conformer at {len(sites)} alternate-location "
        f"site(s), dropping {int(drop.size)} atoms ({shown}). Use Modelling → "
        "Structure preparation → Resolve altlocs… to choose differently."]


def _editable_copy(universe):
    """An independent copy of ``universe`` — a Universe or an AtomGroup —
    whose topology attributes can be rewritten without reaching back into the
    caller's structure.

    ``Universe.copy()`` gives that directly, but ``AtomGroup.copy()`` returns
    another *view* onto the same Universe, where renaming a residue would edit
    the caller's own model. Copying the parent Universe and re-selecting by
    atom index gives an AtomGroup caller the same subset, detached.
    """
    parent = universe.universe
    copied = parent.copy()
    if universe is parent:
        return copied
    return copied.atoms[universe.atoms.ix]


def _renumber_insertion_codes(universe) -> Tuple[object, List[str]]:
    """Detect PDB insertion-code residues and renumber affected chains so
    every residue has a unique resid before psfgen sees it.

    An insertion code (e.g. chymotrypsin-family numbering: residue 184,
    followed by an *inserted* extra residue "184A", then 185 continues as
    normal) lets a homolog-comparable numbering scheme stay fixed even when
    a specific protein has an extra residue somewhere — both residues are
    real, physically bonded, sequential links in the same chain (the icode
    residue's C sits a normal ~1.33 Å peptide bond from the next residue's
    N). But psfgen keys residues by ``(segid,
    resid)`` alone, with no concept of the icode letter, so "184" and "184A"
    collide from its point of view — this silently corrupts both residues
    (their sidechain atoms log "failed to set coordinate" and vanish from
    the built PSF) rather than raising a clean error.

    Renumbers a chain only if it actually has an insertion code, by walking
    its residues in file order (which reflects the real backbone
    connectivity) and adding a running +1 to every residue from the first
    insertion code onward — every real atom/residue/bond is preserved
    untouched, only the numeric label shifts.

    Returns ``(universe, [], {})`` unchanged when no insertion codes are
    present; otherwise a *copy* with the affected chains renumbered, one
    warning per renumbered residue, and a map back to the deposited numbering
    (see :func:`prothub.core.labels.build_resid_map`). The shift is what psfgen
    needs and what the literature does not use, so the map is what lets a
    residue still be *reported* by the number its deposition gives it.
    """
    if not hasattr(universe.residues, "icodes"):
        return universe, [], {}
    if not any(str(ic).strip() for ic in universe.residues.icodes):
        return universe, [], {}

    u2 = _editable_copy(universe)
    residues = u2.residues
    has_chain = hasattr(residues, "chainIDs")
    by_chain: dict = {}
    for i in range(residues.n_residues):
        key = str(residues.chainIDs[i][0]) if has_chain and len(residues.chainIDs[i]) else ""
        by_chain.setdefault(key, []).append(i)

    new_resids = residues.resids.copy()
    warnings_out: List[str] = []
    remap: List[tuple] = []
    for chain_key, idxs in by_chain.items():
        offset = 0
        for i in idxs:
            icode = str(residues.icodes[i]).strip()
            old_resid = int(residues.resids[i])
            new_resid = old_resid + offset
            new_resids[i] = new_resid
            if icode or new_resid != old_resid:
                remap.append((new_resid, str(residues.resnames[i]).strip(),
                              old_resid, icode))
            # the icode residue itself keeps close to its old label (it's the
            # bare-numbered residue right after it, in file/backbone order,
            # that actually collided with it and needs to move) — so bump the
            # offset *after* placing this one, affecting every later residue.
            if icode:
                offset += 1
                warnings_out.append(
                    f"Residue {old_resid}{icode} (chain {chain_key or '?'}, "
                    f"{residues.resnames[i]}) has a PDB insertion code, which "
                    f"psfgen cannot represent — renumbered to {new_resid}, "
                    f"and every residue after it in this chain shifted up by "
                    f"one (e.g. the following residue {old_resid} becomes "
                    f"{old_resid + offset}). No atoms were added, removed, "
                    "or moved.")
    residues.resids = new_resids
    resid_map, conflict_notes = labels.build_resid_map(remap)
    return u2, warnings_out + conflict_notes, resid_map


def _renumber_fragmented_hetero(universe, skip_resnames=frozenset()) -> Tuple[object, List[str]]:
    """Renumber non-polymer residues (water, ions, lipids, small molecules --
    anything not "protein or nucleic") to be resid-contiguous per resname
    before autopsf sees them.

    autopsf's own auto-segmentation has no bond/chain signal to unify
    residues that are each their own disconnected fragment -- every lipid,
    every monatomic ion, every water molecule -- so for these it falls back
    to resid-adjacency: a gap in the numbering reads as "a new segment
    starts here." A structure with many scattered gaps -- e.g. after
    deleting some residues (Waters & ions review, a membrane-embed clash
    trim, manual atom deletion) -- fragments into dozens or hundreds of
    near-empty segments this way. Confirmed against a real case: 402 lipid
    residues with 51 numbering gaps built as 52 segments; the same 402
    residues renumbered contiguous built as 1 (see below for why they don't
    actually get numbered from 1 here).

    Returns ``(universe, [])`` unchanged when nothing needs it; otherwise a
    *copy* with the affected residues renumbered, each group a contiguous
    block starting *above every resid already in the structure* -- real
    atoms/bonds untouched, only the numeric label moves -- and one warning
    per affected resname.

    Starting each block above the structure's existing max, rather than at
    1, matters: post-PSF, chain info is gone (see
    prothub.core.structure_report._present_residues/_still_present, which
    fall back to matching residues by (resid, resname) alone once chain
    reads empty). Renumbering water down to 1..62, say, silently collides
    with a real protein residue 22 or 42 at that same fallback key --
    confirmed as a real regression: 3PTB's own disulfide cross-check started
    reporting two genuine, correctly-built disulfides as "not declared"
    because a renumbered water now shadowed CYS 22 and CYS 42 in that
    lookup. Numbering above the existing max makes that collision
    structurally impossible.

    Not tracked in the resid_map _renumber_insertion_codes returns -- these
    are solvent/lipid/ion/ligand residues, not the deposition-numbered
    protein residues that map exists for.
    """
    try:
        polymer_resindices = set(universe.select_atoms("protein or nucleic").residues.resindices)
    except Exception:
        polymer_resindices = set()
    residues = universe.residues
    is_hetero = np.array([ri not in polymer_resindices for ri in residues.resindices])
    hetero_idx = np.where(is_hetero)[0]
    if hetero_idx.size == 0:
        return universe, []

    resnames = np.asarray(residues.resnames)
    resids = np.asarray(residues.resids)
    chains = np.array([_residue_chain(r) for r in residues])
    # residues built in the separate alias pass never reach autopsf, so they
    # must not sit inside its numbering run (they would leave a gap in it)
    hetero_idx = np.array([i for i in hetero_idx
                           if str(resnames[i]).strip().upper() not in skip_resnames], dtype=int)
    if hetero_idx.size == 0:
        return universe, []
    glycan_names = _glycan_resnames()
    solvent_names = ION_RESNAMES | _WATER_RESNAMES

    # autopsf segments solvent, ions, glycans and "everything else" (lipids,
    # ligands) as separate classes, each split wherever the resid is not the
    # previous one + 1. Water and ions are a single resname each, so one
    # contiguous run per resname is enough. Lipids are different: a membrane
    # interleaves its lipid types in file order, so numbering each type
    # separately still leaves a gap at every change of type and autopsf opens
    # a new segment there (hundreds of them for a mixed membrane). Everything
    # in the "other" class is therefore numbered as one run per chain, in file
    # order.
    groups: List[np.ndarray] = []
    for name in sorted(set(resnames[hetero_idx])):
        if name in solvent_names or name in glycan_names:
            groups.append(hetero_idx[resnames[hetero_idx] == name])
    other = np.array([i for i in hetero_idx
                      if resnames[i] not in solvent_names and resnames[i] not in glycan_names],
                     dtype=int)
    for chain in dict.fromkeys(chains[other]):
        groups.append(other[chains[other] == chain])

    fragmented = []
    for idx in groups:
        rid = [int(r) for r in resids[idx]] if idx.size and \
            (resnames[idx[0]] in solvent_names or resnames[idx[0]] in glycan_names) \
            else None
        if rid is None:
            # an "other" chain group: contiguous only if it already runs +1 in file order
            order_ok = all(int(resids[b]) == int(resids[a]) + 1 for a, b in zip(idx, idx[1:]))
            if not order_ok:
                fragmented.append(idx)
        else:
            rid = sorted(rid)
            if any(b != a + 1 for a, b in zip(rid, rid[1:])):
                fragmented.append(idx)
    if not fragmented:
        return universe, []

    u2 = _editable_copy(universe)
    residues = u2.residues
    new_resids = residues.resids.copy()
    resnames = np.asarray(residues.resnames)
    next_start = int(new_resids.max()) + 1 if new_resids.size else 1
    warnings_out: List[str] = []
    for idx in fragmented:
        last = next_start + len(idx) - 1
        new_resids[idx] = np.arange(next_start, last + 1)
        kinds = sorted(set(resnames[idx]))
        label = kinds[0] if len(kinds) == 1 else f"{len(kinds)} kinds of non-polymer"
        warnings_out.append(
            f"{len(idx)} {label} residue(s) had gaps or interleaved numbering (likely "
            f"from earlier atom removal or a mixed membrane) — renumbered {next_start}..{last} so "
            "autopsf builds one segment instead of fragmenting into many, with "
            "no risk of colliding with another residue's number once chain "
            "info is gone post-PSF. No atoms were added, removed, or moved.")
        next_start = last + 1
    residues.resids = new_resids
    return u2, warnings_out


_PDB_RESNAME_WIDTH = 4


def _alias_token(real: str, taken: set) -> str:
    """A 4-character stand-in for the long residue name ``real``: its leading
    characters plus a counter (``CER160`` -> ``CER0``, ``PAIPE``/``PAIPG`` ->
    ``PAI0``/``PAI1``), so a token in a log or intermediate file still reads
    as the residue it stands for. Never a name the pool already defines or the
    structure already uses -- the whole point is to avoid landing on a
    different, real residue."""
    for digits in (1, 2, 3):
        prefix = real[:_PDB_RESNAME_WIDTH - digits]
        for n in range(10 ** digits):
            cand = f"{prefix}{n:0{digits}d}"
            if cand not in taken:
                return cand
    raise ValueError(f"no free 4-character stand-in for residue name {real!r}")


def _alias_long_resnames(universe) -> Tuple[object, Dict[str, str], List[str]]:
    """Give every residue name wider than the PDB's 4-character column a
    unique 4-character stand-in, so it survives the PDB round trip psfgen
    needs. Without this the writer cuts ``CER160`` to ``CER1`` -- a different,
    real CHARMM residue (a longer ceramide), which psfgen then builds without
    complaint -- or cuts two residues to the same name (``PAIPE``/``PAIPG``).

    Returns ``(universe, {stand-in: real name}, warnings)``; the mapping feeds
    the same ``pdbalias`` pass confirmed truncation aliases use, so the PSF
    carries the real name. ``(universe, {}, [])`` when nothing is too long."""
    names = sorted({str(n).strip() for n in universe.residues.resnames
                    if len(str(n).strip()) > _PDB_RESNAME_WIDTH})
    if not names:
        return universe, {}, []
    try:
        known = set(toppar.known_residues())
    except Exception:
        known = set()
    taken = known | {str(n).strip().upper() for n in universe.residues.resnames}
    token_for: Dict[str, str] = {}
    for real in names:
        tok = _alias_token(real.upper(), taken)
        taken.add(tok)
        token_for[real] = tok

    u2 = _editable_copy(universe)
    for res in u2.residues:
        real = str(res.resname).strip()
        if real in token_for:
            res.resname = token_for[real]
    aliases = {tok: real.upper() for real, tok in token_for.items()}
    warnings_out = [
        f"Residue name {real} is longer than the PDB's {_PDB_RESNAME_WIDTH}-character "
        f"column, so it was built under the stand-in name {tok}; the PSF carries {real}."
        for real, tok in token_for.items()]
    return u2, aliases, warnings_out


def _with_glycolipid_patches(universe, patches, long_aliases: Dict[str, str]):
    """``patches`` plus the glycosidic-link patch for every glycosylated
    ceramide in ``universe`` (see :func:`patches.build_glycolipid_patches`).
    A link is only requested when the topology pool defines its patch, so a
    pool without the glycolipid stream builds as before instead of failing in
    psfgen; the skipped links are reported."""
    try:
        found = PA.build_glycolipid_patches(
            universe, _glycan_resnames(),
            real_resname=lambda r: long_aliases.get(str(r.resname).strip().upper(),
                                                    str(r.resname).strip().upper()))
    except Exception:
        return patches, []
    if not found.calls:
        return patches, []
    usable = [c for c in found.calls if toppar.files_for_patch(c.name)]
    skipped = len(found.calls) - len(usable)
    notes = [f"{len(usable)} glycolipid sugar-ceramide link(s) built with CERA/CERB."] if usable else []
    if skipped:
        notes.append(f"{skipped} glycolipid link(s) were left unbonded: the topology pool has no "
                     "CERA/CERB patch (download the CHARMM-GUI glycolipid stream, "
                     "toppar_all36_carb_glycolipid.str).")
    if not usable:
        return patches, notes
    merged = PA.PatchSet(calls=list(patches.calls) if patches else [],
                         notes=list(patches.notes) if patches else [])
    merged.calls.extend(usable)
    merged.notes.extend(found.notes)
    return merged, notes


def _residue_chain(residue) -> str:
    try:
        return str(residue.atoms.chainIDs[0]).strip()
    except Exception:
        return ""


_WATER_RESNAMES = frozenset(("HOH", "WAT", "TIP3", "TIP4", "TIP5", "SOL", "H2O", "TIP", "SPC"))


def _glycan_resnames() -> frozenset:
    """Residue names the CHARMM carbohydrate topologies define -- the
    stand-in for VMD's own ``glycan`` class, which autopsf segments by
    connected fragment rather than by resid numbering."""
    names: set = set()
    try:
        for f in toppar.topology_files():
            if "carb" in f.name.lower() or "glycolipid" in f.name.lower():
                names |= toppar._resis_and_pres_in(f)[0]
    except Exception:
        pass
    return frozenset(names)


# PDB ion names -> (CHARMM residue name, CHARMM atom name). autopsf carries
# ion aliases of its own, but keys sodium and chloride on INA/ICL — a naming
# convention the wwPDB never used — so a deposited structure reaches psfgen
# still called NA/CL and dies on "unknown residue type". CHARMM names a
# monatomic ion's single atom after its residue, so the atom name has to move
# with the residue: renaming only the residue builds the right topology and
# then fails to place its one atom. K/CA/ZN are left out because autopsf's own
# aliases already spell those the way the PDB does.
_ION_ALIASES = {
    "NA": ("SOD", "SOD"),
    "CL": ("CLA", "CLA"),
    "CD": ("CD2", "CD"),
}


def _alias_ion_names(universe) -> Tuple[object, List[str]]:
    """Rename monatomic ions from their PDB names to the CHARMM ones psfgen
    knows. Returns ``(universe, [])`` unchanged when there is nothing to
    rename, otherwise a *copy* with the new names and one warning per species.

    Only single-atom residues are touched, so a ligand that happens to share
    one of these names is left alone.
    """
    renames = []
    # indexed by position within this object's own residues, not residue.ix:
    # for an AtomGroup that is a universe-wide index into a subset, which
    # silently lands on an unrelated residue.
    for i, res in enumerate(universe.residues):
        alias = _ION_ALIASES.get(str(res.resname).strip().upper())
        if alias and res.atoms.n_atoms == 1:
            renames.append((i, str(res.resname).strip().upper(), *alias))
    if not renames:
        return universe, []

    u2 = _editable_copy(universe)
    for i, _old, resname, atomname in renames:
        residue = u2.residues[i]
        residue.resname = resname
        residue.atoms.names = [atomname]

    counts: Dict[Tuple[str, str], int] = {}
    for _i, old, resname, _atomname in renames:
        counts[(old, resname)] = counts.get((old, resname), 0) + 1
    return u2, [f"Renamed {n} {old} ion(s) to CHARMM's {new} — the CHARMM "
                f"topologies have no residue called {old}."
                for (old, new), n in sorted(counts.items())]


def find_vmd() -> Optional[str]:
    from ...core.toolfind import find_binary
    return find_binary("vmd")


def _tcl_list(paths) -> str:
    return " ".join("{" + str(p) + "}" for p in paths)


def _alias_tcl(resname_aliases: Optional[Dict[str, str]]) -> str:
    """``pdbalias residue <short> <real>`` lines for each confirmed truncated-
    PDB-name resolution (see toppar.find_truncation_candidates) — tells
    psfgen to treat e.g. a plain PDB's "TOCL" as the real "TOCL2" it was
    truncated from. Used by :func:`_run_alias_pass`'s own clean psfgen
    context, never injected into the autopsf pass itself — see that
    function's docstring for why."""
    if not resname_aliases:
        return ""
    return "\n".join(f"pdbalias residue {short} {real}"
                     for short, real in resname_aliases.items())


_ALIAS_TCL = r"""package require psfgen
__TOPOLOGY__
__RESUME__
__ALIASES__
segment __SEGID__ {
    pdb {__ALIAS_PDB__}
}
coordpdb {__ALIAS_PDB__} __SEGID__
guesscoord
regenerate angles dihedrals
if {[catch {writepsf {__OUT_PSF__}} err]} { puts "ALIAS_STATUS_ERROR $err"; exit }
writepdb {__OUT_PDB__}
puts "ALIAS_STATUS_OK"
exit
"""


def _run_alias_pass(vmd, psf, pdb, tops, resname_aliases, alias_pdb, tmp
                    ) -> Tuple[Path, Path, str, str]:
    """Add a new segment for residues that need resname aliasing (see
    toppar.find_truncation_candidates) — a separate psfgen pass, deliberately
    NOT a ``pdbalias`` injected into the autopsf pass itself.

    autopsf's own internal reset (``::autopsf::resetpsf_autopsf``, called
    partway through its multi-pass build whenever it hits a residue outside
    protein/nucleic/water — exactly the "other" case a truncated lipid name
    falls into) silently discards any alias registered before ``autopsf -mol
    ...`` was even called; the "other"-residue build path doesn't go through
    the redefinable proc that could otherwise reapply it. A plain,
    autopsf-free psfgen pass has no such reset fighting it.

    ``psf``/``pdb`` are the autopsf pass's own output to resume from (same
    "resume via readpsf+coordpdb" shape as :func:`_run_patch_pass`) — pass
    ``None`` for both when there was no autopsf pass at all (every atom in
    the structure needed aliasing, so there was nothing else to build).
    """
    topo_lines = "\n".join(f"topology {{{t}}}" for t in tops)
    resume = f"readpsf {{{psf}}}\ncoordpdb {{{pdb}}}" if psf is not None else ""
    out_psf, out_pdb = tmp / "out_aliased.psf", tmp / "out_aliased.pdb"
    script = tmp / "alias.tcl"
    script.write_text(_ALIAS_TCL
                      .replace("__TOPOLOGY__", topo_lines)
                      .replace("__RESUME__", resume)
                      .replace("__ALIASES__", _alias_tcl(resname_aliases))
                      .replace("__SEGID__", "MDHA")
                      .replace("__ALIAS_PDB__", str(alias_pdb))
                      .replace("__OUT_PSF__", str(out_psf))
                      .replace("__OUT_PDB__", str(out_pdb)))
    try:
        proc = subprocess.run([vmd, "-dispdev", "text", "-e", str(script)],
                              cwd=str(tmp), capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return psf, pdb, "", "alias pass timed out"
    log = proc.stdout + "\n" + proc.stderr
    if not out_psf.exists() or "ALIAS_STATUS_OK" not in log:
        return psf, pdb, log, log
    return out_psf, out_pdb, log, ""


def generate_psf(universe, out_psf, patches: "PA.PatchSet | None" = None,
                 manage_disulfides: bool = False,
                 resname_aliases: Optional[Dict[str, str]] = None) -> PSFResult:
    """Build a CHARMM PSF for a single MDAnalysis ``universe``.

    ``patches`` (a :class:`prothub.builds.charmm.patches.PatchSet`) adds metal-coordination/
    protonation/disulfide links via a second psfgen pass.

    ``manage_disulfides``: autopsf auto-detects and auto-patches disulfides
    itself (SG-SG within 3.0 Å) unless suppressed — set this ``True`` only
    when ``patches`` reflects a real, fresh disulfide scan (see
    :mod:`prothub.core.disulfides`), so the user's confirmed selection (which
    may exclude some autopsf would otherwise bond) is what actually applies.
    Leaving it ``False`` (the default) means autopsf bonds every Cys pair
    within 3.0 Å on its own.

    ``resname_aliases``: {short PDB-truncated resname -> real topology
    resname}, user-confirmed via toppar.find_truncation_candidates. Atoms
    whose resname is a key here are excluded from the autopsf pass entirely
    and added afterward via :func:`_run_alias_pass` — see its docstring for
    why aliasing can't just be injected into the autopsf pass itself.
    """
    vmd = find_vmd()
    if not vmd:
        return PSFResult(False, error="VMD not found (needed for psfgen/autopsf). "
                         "See VMD.md, or: conda install -c conda-forge vmd")
    u = universe
    if u.atoms.n_atoms == 0:
        return PSFResult(False, error="structure is empty")

    # altlocs first: it removes atoms, so the renumbering and renaming below
    # only ever see the conformer that is actually going into the PSF.
    u, prep_warnings = _resolve_altlocs(u)
    u, icode_warnings, resid_map = _renumber_insertion_codes(u)
    u, ion_warnings = _alias_ion_names(u)
    u, long_aliases, long_warnings = _alias_long_resnames(u)
    if long_aliases:
        resname_aliases = {**long_aliases, **(resname_aliases or {})}
    u, hetero_warnings = _renumber_fragmented_hetero(
        u, {k.upper() for k in (resname_aliases or {})})
    prep_warnings = (prep_warnings + icode_warnings + ion_warnings + hetero_warnings
                     + long_warnings)

    # PSF generation preserves the input's coordinate frame and does not
    # center the structure at the origin. The NAMD engine's cellOrigin
    # defaults to (0, 0, 0) in the generated setup script (see
    # 00_generate_setup.sh), so if a structure isn't centered by the time
    # Simulation Setup solvates it, use the Transform tab's "Center at
    # origin" button first.

    # Atoms needing resname aliasing are excluded from the autopsf pass
    # entirely (see _run_alias_pass's docstring for why) and added back via
    # their own psfgen pass afterward.
    alias_keys = {k.upper() for k in (resname_aliases or {})}
    if alias_keys:
        alias_sel = " or ".join(f"resname {k}" for k in alias_keys)
        alias_atoms = u.select_atoms(alias_sel)
        main_atoms = u.select_atoms(f"not ({alias_sel})")
    else:
        alias_atoms = u.atoms[[]]
        main_atoms = u.atoms

    patches, glyco_warnings = _with_glycolipid_patches(u, patches, long_aliases)
    prep_warnings = prep_warnings + glyco_warnings

    extra_pres = {c.name for c in patches.calls} if patches else set()
    tops, unmatched = toppar.select_topologies(set(main_atoms.resnames), extra_pres=extra_pres)
    alias_tops: List[Path] = []
    if alias_atoms.n_atoms:
        alias_tops, alias_unmatched = toppar.select_topologies(
            set(alias_atoms.resnames), resname_aliases=resname_aliases)
        unmatched = sorted(set(unmatched) | set(alias_unmatched))
    unmatched = [long_aliases.get(name, name) for name in unmatched]
    if not tops and not alias_tops:
        return PSFResult(False, error="No topology files found in the pool.",
                         unmatched=sorted(unmatched), warnings=prep_warnings)

    out_psf = Path(out_psf)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        log = ""
        psf = pdb = None
        if main_atoms.n_atoms:
            pdb_in = tmp / "input.pdb"
            pdb_in.write_text(universe_to_pdb_string(main_atoms))

            psf, pdb, log, err = _run_autopsf(vmd, pdb_in, tops, tmp,
                                             suppress_ssbond=manage_disulfides)
            if err:
                return PSFResult(False, error=_extract_error(err, unmatched),
                                 unmatched=sorted(unmatched), log=log, warnings=prep_warnings)

        if alias_atoms.n_atoms:
            alias_pdb = tmp / "alias_residues.pdb"
            alias_pdb.write_text(universe_to_pdb_string(alias_atoms))
            psf2, pdb2, alog, aerr = _run_alias_pass(
                vmd, psf, pdb, alias_tops, resname_aliases, alias_pdb, tmp)
            log += "\n---- resname alias pass ----\n" + alog
            if aerr:
                return PSFResult(False, error="Resname alias pass failed:\n" + aerr,
                                 unmatched=sorted(unmatched), log=log, warnings=prep_warnings)
            psf, pdb = psf2, pdb2

        applied: List[str] = []
        if patches and patches.calls:
            psf2, pdb2, plog, perr, applied = _run_patch_pass(
                vmd, psf, pdb, list(dict.fromkeys(tops + alias_tops)), patches, u, tmp)
            log += "\n---- metal patch pass ----\n" + plog
            if perr:
                return PSFResult(False, error="Metal patch pass failed:\n" + perr,
                                 unmatched=sorted(unmatched), log=log, warnings=prep_warnings)
            psf, pdb = psf2, pdb2

        _restore_scalar_columns(pdb, u)

        out_pdb = out_psf.with_suffix(".pdb")
        out_psf.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(psf), str(out_psf))
        shutil.move(str(pdb), str(out_pdb))
        n_atoms, charge = _psf_summary(out_psf)
        return PSFResult(True, out_psf, out_pdb, n_atoms, charge,
                         prep_warnings + _extract_warnings(log), sorted(unmatched),
                         applied, "", log, resid_map)


def _restore_scalar_columns(pdb_path: Path, universe) -> None:
    """psfgen carries coordinates through untouched but has no notion of the
    PDB beta/occupancy columns, so every autopsf/psfgen pass writes 0.00 for
    both -- silently dropping whatever the user set there before generating
    (the FEP alchemical/restraint/pressure-exclusion flags from
    ``selections._SCALAR_COLUMNS``). Restore them in-place on ``pdb_path`` by
    matching its atoms back onto ``universe`` via their (psfgen-preserved)
    coordinates -- the same coordinate-identity trick :func:`_atom_resolver`
    uses for patch targets.
    """
    has_beta = hasattr(universe.atoms, "tempfactors") and bool((universe.atoms.tempfactors != 0).any())
    has_occ = hasattr(universe.atoms, "occupancies") and bool((universe.atoms.occupancies != 0).any())
    if not has_beta and not has_occ:
        return
    import MDAnalysis as mda
    from scipy.spatial import cKDTree
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out_u = mda.Universe(str(pdb_path))
    tree = cKDTree(np.asarray(universe.atoms.positions, dtype=float))
    d, j = tree.query(np.asarray(out_u.atoms.positions, dtype=float), k=1)
    matched = d <= 0.2                    # psfgen preserves coords -> expect ~0
    beta_col = universe.atoms.tempfactors[j] if has_beta else None
    occ_col = universe.atoms.occupancies[j] if has_occ else None

    lines = pdb_path.read_text().splitlines()
    out_lines = []
    atom_i = 0
    for line in lines:
        if line.startswith(("ATOM", "HETATM")) and atom_i < out_u.atoms.n_atoms:
            if matched[atom_i]:
                occ_v = occ_col[atom_i] if has_occ else float(line[54:60])
                beta_v = beta_col[atom_i] if has_beta else float(line[60:66])
                line = f"{line[:54]}{occ_v:6.2f}{beta_v:6.2f}{line[66:]}"
            atom_i += 1
        out_lines.append(line)
    pdb_path.write_text("\n".join(out_lines) + "\n")


# ---------------------------------------------------------------------------
# passes
# ---------------------------------------------------------------------------
def _run_autopsf(vmd, pdb_in, tops, tmp, suppress_ssbond: bool = False
                 ) -> Tuple[Path, Path, str, str]:
    script = tmp / "autopsf.tcl"
    script.write_text(_AUTOPSF_TCL.replace("__PDB__", str(pdb_in))
                      .replace("__TOPS__", _tcl_list(tops))
                      .replace("__SSBOND_OVERRIDE__",
                               _SUPPRESS_SSBOND_TCL if suppress_ssbond else ""))
    try:
        proc = subprocess.run([vmd, "-dispdev", "text", "-e", str(script)],
                              cwd=str(tmp), capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return Path(), Path(), "", "autopsf timed out"
    log = proc.stdout + "\n" + proc.stderr
    psf, pdb = tmp / "out_formatted_autopsf.psf", tmp / "out_formatted_autopsf.pdb"
    if not psf.exists() or "AUTOPSF_STATUS_OK" not in log:
        return Path(), Path(), log, log
    return psf, pdb, log, ""


def _run_patch_pass(vmd, psf, pdb, tops, patches: "PA.PatchSet", universe, tmp
                    ) -> Tuple[Path, Path, str, str, List[str]]:
    """Apply metal patches to the autopsf PSF/PDB in a second psfgen pass."""
    resolve, miss = _atom_resolver(pdb, universe)
    rendered = PA.render(patches, resolve)
    if not rendered.patch_lines:
        return psf, pdb, "", ("could not map any patch onto the built structure "
                              f"(unresolved: {', '.join(rendered.unresolved) or 'all'})."), []

    topo_lines = [f"topology {{{t}}}" for t in tops]
    if rendered.pres_text.strip():
        pres_file = tmp / "metal_patches.str"
        pres_file.write_text(rendered.pres_text)
        topo_lines.append(f"topology {{{pres_file}}}")

    out_psf, out_pdb = tmp / "out_patched.psf", tmp / "out_patched.pdb"
    regen = "regenerate angles dihedrals" if rendered.regenerate else ""
    script = tmp / "patch.tcl"
    script.write_text(_PATCH_TCL
                      .replace("__TOPOLOGY__", "\n".join(topo_lines))
                      .replace("__PSF__", str(psf)).replace("__PDB__", str(pdb))
                      .replace("__PATCHES__", "\n".join(rendered.patch_lines))
                      .replace("__REGEN__", regen)
                      .replace("__OUT_PSF__", str(out_psf))
                      .replace("__OUT_PDB__", str(out_pdb)))
    applied = rendered.applied
    try:
        proc = subprocess.run([vmd, "-dispdev", "text", "-e", str(script)],
                              cwd=str(tmp), capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return psf, pdb, "", "metal patch pass timed out", []
    log = proc.stdout + "\n" + proc.stderr
    if miss:
        log += "\nunmatched patch atoms: " + ", ".join(miss)
    if not out_psf.exists() or "PATCH_STATUS_OK" not in log:
        return psf, pdb, log, _extract_error(log, []), []
    return out_psf, out_pdb, log, "", applied


_MERGE_TCL = r"""package require psfgen
resetpsf
__READS__
if {[catch {writepsf {__OUT_PSF__}} err]} { puts "MERGE_STATUS_ERROR $err"; exit }
writepdb {__OUT_PDB__}
puts "MERGE_STATUS_OK"
exit
"""


def read_psf_segids(psf_path: Path) -> List[str]:
    """The distinct segids in a PSF's ``!NATOM`` section, in first-appearance
    order — the file's own ground truth, used to plan segid renames for
    :func:`merge_psfs` rather than trusting whatever segid a caller's
    in-memory ``Universe`` happens to carry (they can disagree, e.g. after
    "Attach PSF…" tags an already-loaded structure with an external PSF
    without reloading it)."""
    lines = Path(psf_path).read_text().splitlines()
    segids: List[str] = []
    seen = set()
    in_natom = False
    n_expected = n_seen = 0
    for line in lines:
        if "!NATOM" in line:
            in_natom = True
            n_expected = int(line.split()[0])
            continue
        if in_natom and n_seen < n_expected and line.strip():
            segid = line.split()[1]
            if segid not in seen:
                seen.add(segid)
                segids.append(segid)
            n_seen += 1
            if n_seen == n_expected:
                break
    return segids


@dataclass
class SegmentSummary:
    segid: str
    n_atoms: int
    n_residues: int
    first_resid: str
    first_resname: str
    last_resid: str
    last_resname: str
    resnames: List[str] = field(default_factory=list)   # distinct, first-appearance order


def summarize_psf_segments(psf_path: Path) -> List[SegmentSummary]:
    """Per-segment breakdown of a built PSF's ``!NATOM`` section -- segid,
    atom/residue counts, first/last residue, and which distinct resnames
    appear -- so a caller can show the user what a build actually produced
    (see :func:`prothub.builds.charmm.backend.generate_psf`'s
    ``confirm_segments``) before committing to it. Segments are automatically
    assigned by autopsf itself (see the module docstring) -- this just reads
    back what it decided, in the same first-appearance order
    :func:`read_psf_segids` already uses."""
    lines = Path(psf_path).read_text().splitlines()
    order: List[str] = []
    seen_segids: set = set()
    n_atoms: Dict[str, int] = {}
    residues: Dict[str, List[Tuple[str, str]]] = {}     # segid -> [(resid, resname), ...] first-appearance
    seen_residues: Dict[str, set] = {}
    resnames: Dict[str, List[str]] = {}
    seen_resnames: Dict[str, set] = {}

    in_natom = False
    n_expected = n_seen = 0
    for line in lines:
        if "!NATOM" in line:
            in_natom = True
            n_expected = int(line.split()[0])
            continue
        if not (in_natom and n_seen < n_expected and line.strip()):
            continue
        toks = line.split()
        segid, resid, resname = toks[1], toks[2], toks[3]
        if segid not in seen_segids:
            seen_segids.add(segid)
            order.append(segid)
            n_atoms[segid] = 0
            residues[segid] = []
            seen_residues[segid] = set()
            resnames[segid] = []
            seen_resnames[segid] = set()
        n_atoms[segid] += 1
        res_key = (resid, resname)
        if res_key not in seen_residues[segid]:
            seen_residues[segid].add(res_key)
            residues[segid].append(res_key)
        if resname not in seen_resnames[segid]:
            seen_resnames[segid].add(resname)
            resnames[segid].append(resname)
        n_seen += 1
        if n_seen == n_expected:
            break

    return [
        SegmentSummary(
            segid=segid, n_atoms=n_atoms[segid], n_residues=len(residues[segid]),
            first_resid=residues[segid][0][0], first_resname=residues[segid][0][1],
            last_resid=residues[segid][-1][0], last_resname=residues[segid][-1][1],
            resnames=resnames[segid],
        )
        for segid in order
    ]


def _rename_psf_segids(src_psf: Path, out_psf: Path, rename: Dict[str, str]) -> List[str]:
    """Write a copy of ``src_psf`` with every ``!NATOM`` line's segid column
    relabelled per ``rename`` (unlisted segids are left untouched). Returns
    the *original* (pre-rename) segid for every atom, in file order — the
    PSF's own ground truth for :func:`_rename_pdb_segids` to rename
    positionally against, since a PDB's own segid text can be lossy (see
    that function's docstring).

    Bonds/angles/dihedrals/CMAP cross-terms reference atoms by index, not
    segid, so this is the only section that needs touching to change a
    segment's name."""
    lines = src_psf.read_text().splitlines()
    out: List[str] = []
    original_segids: List[str] = []
    in_natom = False
    n_expected = n_seen = 0
    for line in lines:
        if "!NATOM" in line:
            in_natom = True
            n_expected = int(line.split()[0])
            out.append(line)
            continue
        if in_natom and n_seen < n_expected and line.strip():
            toks = line.split()
            original_segids.append(toks[1])
            toks[1] = rename.get(toks[1], toks[1])
            out.append(" ".join(toks))
            n_seen += 1
            if n_seen == n_expected:
                in_natom = False
            continue
        out.append(line)
    out_psf.write_text("\n".join(out) + "\n")
    return original_segids


def _rename_pdb_segids(src_pdb: Path, out_pdb: Path, rename: Dict[str, str],
                       psf_segids: Optional[List[str]] = None) -> None:
    """Write a copy of ``src_pdb`` with the segID field (PDB columns 73-76)
    relabelled per ``rename``, kept in sync with :func:`_rename_psf_segids` —
    psfgen's ``readpsf ... pdb ...`` cross-checks each atom's segid between
    the two files and rejects the pair if they disagree.

    ``psf_segids`` (the same PSF's original per-atom segid list, in file
    order — :func:`_rename_psf_segids`'s return value), when given, renames
    *positionally*: the Nth ``ATOM``/``HETATM`` line is relabelled from
    ``psf_segids[N]``, not from whatever segid text is already sitting in
    that PDB column. This matters because a standard PDB's segid column is
    only 4 characters wide, while a PSF in ``EXT`` (extended) format allows
    longer segids (confirmed on a real CHARMM-GUI biomembrane archive
    system: distinct segids like ``GLPA1``..``GLPA4`` all collapse to the
    identical, ambiguous 4-character ``GLPA`` once written into any PDB, by
    any writer — this is a hard PDB-format limit, not a fixable writer bug).
    A by-text lookup against that already-collapsed PDB value can then only
    rename *one* of several originally-distinct segments (or none, if the
    collapsed text isn't itself a rename key), leaving the renamed PSF and
    an under-renamed PDB internally inconsistent — psfgen sees the PSF
    claim more distinct segments than the PDB shows, which is exactly what
    produces its "atom mismatch" / "MOLECULE DESTROYED" fatal error, not a
    real topology problem. Falls back to the old by-text lookup when
    ``psf_segids`` isn't given (kept for any caller without a PSF handy),
    which remains correct as long as every segid involved is 4 characters
    or fewer."""
    lines = src_pdb.read_text().splitlines()
    out: List[str] = []
    atom_idx = 0
    n_psf = len(psf_segids) if psf_segids is not None else 0
    for line in lines:
        if (line.startswith("ATOM") or line.startswith("HETATM")) and len(line) >= 76:
            if psf_segids is not None and atom_idx < n_psf:
                old = psf_segids[atom_idx]
            else:
                old = line[72:76].strip()
            new = rename.get(old, old)
            line = line[:72] + new.ljust(4) + line[76:]
            atom_idx += 1
        out.append(line)
    out_pdb.write_text("\n".join(out) + "\n")


def merge_psfs(sources: List[Tuple[Path, Path, Dict[str, str]]], out_psf: Path) -> PSFResult:
    """Combine several already-built PSF/PDB pairs into one system, via
    psfgen's ``readpsf`` — reusing each source's exact topology (segments,
    charges, patches, CMAP terms) instead of re-deriving it from scratch with
    another autopsf pass, which would silently drop any per-structure
    customization (confirmed disulfides, metal-coordination patches) that
    isn't recoverable from the atoms alone.

    ``sources`` is ``[(psf_path, pdb_path, segid_rename), ...]``, combined in
    the given order. ``segid_rename`` maps that file's own segids to the
    unique segids the merged system should use — two independently-built
    PSFs commonly reuse the same default segid (e.g. both ``PROA`` for a
    single protein chain), which ``readpsf`` would otherwise merge into one
    colliding segment instead of keeping them separate.
    """
    vmd = find_vmd()
    if not vmd:
        return PSFResult(False, error="VMD not found (needed for psfgen). "
                         "See VMD.md, or: conda install -c conda-forge vmd")
    if len(sources) < 2:
        return PSFResult(False, error="Need at least two PSFs to merge.")

    out_psf = Path(out_psf)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        read_lines = []
        for i, (psf_path, pdb_path, rename) in enumerate(sources):
            psf_path, pdb_path = Path(psf_path), Path(pdb_path)
            if rename:
                work_psf, work_pdb = tmp / f"in{i}.psf", tmp / f"in{i}.pdb"
                original_segids = _rename_psf_segids(psf_path, work_psf, rename)
                _rename_pdb_segids(pdb_path, work_pdb, rename, psf_segids=original_segids)
            else:
                work_psf, work_pdb = psf_path, pdb_path
            read_lines.append(f"readpsf {{{work_psf}}} pdb {{{work_pdb}}}")

        work_out_psf, work_out_pdb = tmp / "merged.psf", tmp / "merged.pdb"
        script = tmp / "merge.tcl"
        script.write_text(_MERGE_TCL
                          .replace("__READS__", "\n".join(read_lines))
                          .replace("__OUT_PSF__", str(work_out_psf))
                          .replace("__OUT_PDB__", str(work_out_pdb)))
        try:
            proc = subprocess.run([vmd, "-dispdev", "text", "-e", str(script)],
                                  cwd=str(tmp), capture_output=True, text=True, timeout=900)
        except subprocess.TimeoutExpired:
            return PSFResult(False, error="PSF merge timed out.")
        log = proc.stdout + "\n" + proc.stderr
        if not work_out_psf.exists() or "MERGE_STATUS_OK" not in log:
            return PSFResult(False, error=_extract_error(log, []), log=log)

        out_psf.parent.mkdir(parents=True, exist_ok=True)
        out_pdb = out_psf.with_suffix(".pdb")
        shutil.move(str(work_out_psf), str(out_psf))
        shutil.move(str(work_out_pdb), str(out_pdb))
        n_atoms, charge = _psf_summary(out_psf)
        return PSFResult(True, out_psf, out_pdb, n_atoms, charge, [], [], [], "", log)


def _atom_resolver(autopsf_pdb: Path, universe):
    """Return (resolve, missing): resolve(orig_atom_index) -> (segid, resid, name)
    by matching the atom's original coordinate against the autopsf PDB (autopsf
    preserves existing coordinates, so the match is exact)."""
    import MDAnalysis as mda
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = mda.Universe(str(autopsf_pdb))
    from scipy.spatial import cKDTree
    rpos = np.asarray(ref.atoms.positions, dtype=float)
    tree = cKDTree(rpos)
    segids = [str(s).strip() for s in ref.atoms.segids]
    resids = [int(r) for r in ref.atoms.resids]
    names = [str(n).strip() for n in ref.atoms.names]
    opos = np.asarray(universe.atoms.positions, dtype=float)
    missing: List[str] = []

    def resolve(idx: int):
        d, j = tree.query(opos[idx], k=1)
        if d > 0.2:                       # autopsf preserves coords → expect ~0
            missing.append(str(idx))
            return None
        return segids[j], resids[j], names[j]

    return resolve, missing


# ---------------------------------------------------------------------------
# reporting helpers
# ---------------------------------------------------------------------------
def _psf_summary(psf: Path):
    try:
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(psf))
        charge = float(u.atoms.charges.sum()) if hasattr(u.atoms, "charges") else 0.0
        return int(u.atoms.n_atoms), round(charge, 3)
    except Exception:
        return 0, 0.0


def _extract_warnings(log: str) -> List[str]:
    out: List[str] = []
    guessed = log.count("poorly guessed coordinate")
    if guessed:
        out.append(f"{guessed} atoms had guessed coordinates (mostly added "
                   "hydrogens) — run a short minimization before dynamics.")
    for line in log.splitlines():
        low = line.lower()
        if any(k in low for k in ("unknown residue", "unparam", "does not match")):
            out.append(line.strip())
    return out[:15]


def _extract_error(log: str, unmatched: List[str]) -> str:
    lines = [l.strip() for l in log.splitlines()
             if any(k in l.lower() for k in
                    ("unknown residue", "failed", "aborting", "can't", "couldn't",
                     "error", "no atom", "unknown"))]
    msg = "\n".join(dict.fromkeys(lines[-8:]))  # de-dup, keep last few
    if unmatched:
        msg = (f"Residues with no topology in the pool: {', '.join(unmatched)}.\n"
               "Import their .rtf/.str (System-building panel) or strip them.\n\n" + msg)
    return msg or "psfgen did not produce a PSF (see log)."
