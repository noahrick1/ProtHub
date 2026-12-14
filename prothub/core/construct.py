"""Sequence that is construct rather than protein.

Deposited structures routinely contain residues that exist to make the protein
express or crystallise rather than because they are part of it: purification
tags, cloning scars, and whole unrelated proteins fused into a chain to give it
a crystal contact. The entry says which is which -- ``SEQADV`` names tags and
cloning artifacts, ``DBREF`` shows a stretch of chain mapping to a different
database entry entirely -- so this is a matter of reading the file, not of
guessing from the coordinates.

Some depositions annotate none of it: a fusion partner spliced into a loop with
no ``SEQADV``, a single self-referencing ``DBREF``, and one UniProt accession
in SIFTS (6S0L's apocytochrome b562RIL in the A2A receptor is the case in
point). :func:`sifts_unaligned_runs` catches those from RCSB's own residue-level
SIFTS alignment: any stretch of the deposited sequence that does not align to
the target's own reference sequence is construct, whether or not it is modelled
and whether or not anything in the file names it.

Three rules keep the trimming safe:

* **Only a run at a chain end defaults to being removed.** Cutting from the
  middle leaves a chain break, which then needs capping or gap filling and is
  a different, larger decision than dropping a couple of terminal residues.
* **The residue number is never the criterion.** 4EIY's ``PRO 1`` is an
  expression tag despite an ordinary positive number, while a zymogen numbers
  real propeptide sequence below 1. Only ``SEQADV`` and ``DBREF`` say which is
  which.
* **A fusion partner is a separate decision from a tag, and defaults off.**
  Removing 160 residues of T4 lysozyme spliced into a receptor is not the same
  call as removing a two-residue tag, and measured against the panel those
  partners sit 27-49 A from the ligand -- so the case for removing them is
  system size, not correctness.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .align import ONE_TO_THREE, THREE_TO_ONE
from .pdb_header import DbRef, Header

KINDS = ("tag", "artifact", "fusion", "partner_chain")

_LABELS = {
    "tag": "Expression tag",
    "artifact": "Cloning artifact",
    "fusion": "Fusion partner",
    "partner_chain": "Separate chain",
}


@dataclass(frozen=True)
class ConstructPart:
    """One contiguous run of construct sequence present in the structure."""

    kind: str
    chain: str
    resids: Tuple[int, ...]
    resnames: Tuple[str, ...]
    terminal: bool
    source_note: str
    default_drop: bool

    @property
    def n_residues(self) -> int:
        return len(self.resids)

    def describe(self) -> str:
        # "to" rather than a dash: numbering below 1 is ordinary here, and
        # "-1-1" for a run from -1 to 1 reads as nonsense.
        span = (f"{self.resids[0]} to {self.resids[-1]}" if len(self.resids) > 1
                else f"{self.resids[0]}")
        where = "at a chain end" if self.terminal else "inside the chain"
        return (f"{_LABELS.get(self.kind, self.kind)}: {self.n_residues} residue(s) "
                f"{span} (chain {self.chain or '?'}), {where} — {self.source_note}")


def _numbering(residue) -> Tuple[int, str]:
    """The residue's deposited number, which is what the header's numbers mean
    (see :mod:`prothub.core.labels`)."""
    try:
        number = int(residue.resnum)
    except Exception:
        number = int(residue.resid)
    try:
        icode = str(residue.icode).strip()
    except Exception:
        icode = ""
    return number, icode


def _chain_of(residue) -> str:
    chains = getattr(residue.atoms, "chainIDs", None)
    if chains is not None and len(chains):
        return str(chains[0]).strip()
    return str(getattr(residue, "segid", "")).strip()


def _split_seqid(token) -> Tuple[Optional[int], str]:
    """``"221A"`` -> ``(221, "A")``, ``"-8"`` -> ``(-8, "")``. The values in
    RCSB's ``auth_to_entity_poly_seq_mapping`` are author seqids, usually a
    plain integer but occasionally insertion-coded."""
    token = str(token).strip()
    icode = ""
    if token and token[-1].isalpha():
        token, icode = token[:-1], token[-1]
    try:
        return int(token), icode
    except ValueError:
        return None, ""


def _by_chain(universe) -> Dict[str, List[tuple]]:
    """``{chain: [(number, icode, resname, resindex), ...]}`` in file order,
    which is backbone order and therefore what "at a chain end" means."""
    out: Dict[str, List[tuple]] = {}
    for res in universe.residues:
        number, icode = _numbering(res)
        out.setdefault(_chain_of(res), []).append(
            (number, icode, str(res.resname).strip().upper(), int(res.resindex)))
    return out


def _runs(members: Sequence[int]) -> List[List[int]]:
    """Split integer positions into contiguous ascending runs."""
    runs: List[List[int]] = []
    for position in sorted(members):
        if runs and position == runs[-1][-1] + 1:
            runs[-1].append(position)
        else:
            runs.append([position])
    return runs


def _fusion_ranges(header: Header) -> List[tuple]:
    """DBREF stretches belonging to a different database entry than the one
    the structure is mostly about -- a fused partner or a co-complexed chain.

    The target is whichever accession covers the most residues; everything
    else is a partner. A structure with one accession has none.
    """
    if len(header.accessions) < 2:
        return []
    covered: Dict[str, int] = {}
    for ref in header.dbrefs:
        covered[ref.accession] = covered.get(ref.accession, 0) + abs(ref.end - ref.start) + 1
    target = max(covered, key=lambda a: covered[a])
    target_chains = {r.chain for r in header.dbrefs if r.accession == target}
    out = []
    for ref in header.dbrefs:
        if ref.accession == target:
            continue
        kind = "fusion" if ref.chain in target_chains else "partner_chain"
        out.append((ref.chain, min(ref.start, ref.end), max(ref.start, ref.end),
                    kind, ref.accession, ref.entry_name))
    return out


def scan(universe, header: Optional[Header]) -> List[ConstructPart]:
    """Construct sequence present in ``universe``, as the header identifies it.

    Returns runs, not residues: a tag is a stretch, and whether it can be cut
    safely depends on the stretch sitting at a chain end rather than on any
    individual residue.
    """
    if header is None or universe is None or not len(universe.atoms):
        return []
    chains = _by_chain(universe)

    tagged: Dict[Tuple[str, int], str] = {}
    for entry in header.seqadv:
        if entry.is_construct:
            kind = "artifact" if "CLONING" in entry.conflict.upper() else "tag"
            tagged[(entry.chain, entry.resid)] = kind

    parts: List[ConstructPart] = []
    for chain, ordered in chains.items():
        positions_by_kind: Dict[str, List[int]] = {}
        for position, (number, _icode, _name, _ix) in enumerate(ordered):
            kind = tagged.get((chain, number)) or tagged.get(("", number))
            if kind:
                positions_by_kind.setdefault(kind, []).append(position)
        for kind, positions in positions_by_kind.items():
            for run in _runs(positions):
                terminal = run[0] == 0 or run[-1] == len(ordered) - 1
                parts.append(ConstructPart(
                    kind=kind, chain=chain,
                    resids=tuple(ordered[p][0] for p in run),
                    resnames=tuple(ordered[p][2] for p in run),
                    terminal=terminal,
                    source_note=("SEQADV: expression tag" if kind == "tag"
                                 else "SEQADV: cloning artifact"),
                    # A run inside the chain leaves a break when cut, which is
                    # a larger decision than trimming an end.
                    default_drop=terminal))

    for chain, start, end, kind, accession, entry_name in _fusion_ranges(header):
        ordered = chains.get(chain) or chains.get("") or []
        positions = [p for p, (number, _i, _n, _x) in enumerate(ordered)
                     if start <= number <= end]
        if not positions:
            continue
        for run in _runs(positions):
            parts.append(ConstructPart(
                kind=kind, chain=chain,
                resids=tuple(ordered[p][0] for p in run),
                resnames=tuple(ordered[p][2] for p in run),
                terminal=run[0] == 0 or run[-1] == len(ordered) - 1,
                source_note=f"DBREF: {entry_name or accession}",
                # Off by default whether terminal or not: this is a different
                # decision from trimming a tag, and it does not affect docking
                # at the orthosteric site.
                default_drop=False))

    parts.sort(key=lambda p: (p.chain, p.resids[0]))
    return parts


def indices_to_drop(universe, parts: Sequence[ConstructPart]) -> np.ndarray:
    """Atom indices of every residue in ``parts``, as whole residues."""
    wanted = {(p.chain, resid) for p in parts for resid in p.resids}
    if not wanted:
        return np.array([], dtype=int)
    drop: List[int] = []
    for res in universe.residues:
        number, _icode = _numbering(res)
        chain = _chain_of(res)
        if (chain, number) in wanted or ("", number) in wanted:
            drop.extend(int(i) for i in res.atoms.indices)
    return np.array(sorted(drop), dtype=int)


@dataclass(frozen=True)
class FusionHole:
    """Native sequence a fusion/chimera construct excised entirely -- not a
    crystallographic gap (the residues are unmodelled but present in
    ``SEQRES``), but sequence that was never part of *this* deposited
    construct at all, because a fusion partner sits where it used to be.
    ``rebuild.py``'s own SEQRES-vs-modeled gap scan has nothing to align
    against for this (SEQRES only describes what was deposited), which is
    why this needs a separate, DBREF-driven detection path -- see
    docs/DEVELOPMENT_NOTES.md Phase 6b.

    ``resnames`` is empty until a reference sequence for ``accession`` is
    supplied to :func:`fusion_holes` -- the hole's *existence* and *length*
    are pure DBREF arithmetic, but its *identity* needs an external source
    (RCSB's cached UniProt fetch, see core/rcsb_fetch.py, or a user-supplied
    FASTA import as the offline fallback -- neither is required to detect
    the hole, only to fill it).

    ``ready`` is whether ``anchor_before``/``anchor_after`` are currently
    adjacent in the live structure's own file order -- i.e. whether the
    fusion partner sitting between them has actually been removed yet
    (see core/structure_report.py's construct-trim flow). Filling a hole
    that isn't ready would splice the new residues in among the
    still-present fusion partner rather than in its place.
    """

    chain: str
    accession: str
    entry_name: str
    anchor_before: int
    anchor_after: int
    ref_start: int
    ref_end: int
    resnames: Tuple[str, ...] = ()
    ready: bool = False

    @property
    def n_residues(self) -> int:
        return self.ref_end - self.ref_start + 1

    @property
    def identity(self):
        """Same shape as ``rebuild.Gap.identity`` -- (chain, anchor_before,
        anchor_after) -- so a hole and a GapSpec/Gap can be matched by
        identity across modules without either importing the other."""
        return (self.chain, self.anchor_before, self.anchor_after)

    @property
    def resolved(self) -> bool:
        return bool(self.resnames)

    def label(self) -> str:
        name = self.entry_name or self.accession
        tag = ""
        if not self.resolved:
            tag = "  (no reference sequence)"
        elif not self.ready:
            tag = "  (remove the fusion sequence first)"
        return (f"{self.chain} {self.anchor_before}–{self.anchor_after} · "
                f"{self.n_residues} res · {name} {self.ref_start}-{self.ref_end}{tag}")


def _target_dbrefs(header: Header) -> Dict[Tuple[str, str], List[DbRef]]:
    """``{(chain, accession): [DbRef, ...]}``, db-side-numbered entries only,
    sorted by that numbering -- the raw material for finding a coverage gap
    within one accession's own stretches of one chain."""
    out: Dict[Tuple[str, str], List[DbRef]] = {}
    for ref in header.dbrefs:
        if ref.db_start is None or ref.db_end is None:
            continue
        out.setdefault((ref.chain, ref.accession), []).append(ref)
    for refs in out.values():
        refs.sort(key=lambda r: r.db_start)
    return out


def _between(universe, chain: str, before: int, after: int) -> Optional[List[int]]:
    """Residue numbers currently sitting strictly between ``before`` and
    ``after`` on ``chain``, in the live structure's real file order -- or
    ``None`` if ``before``/``after`` aren't both present on this chain (or
    not in that order), which a caller should treat as "can't tell"."""
    ordered = _by_chain(universe).get(chain, [])
    numbers = [number for number, _icode, _resname, _resindex in ordered]
    try:
        i, j = numbers.index(before), numbers.index(after)
    except ValueError:
        return None
    return numbers[i + 1:j] if j > i else None


def _hole_ranges(header: Header):
    """Every fusion-excised span, straight from ``header.dbrefs`` alone --
    pure arithmetic on ranges already parsed, no network and no live
    universe involved. E.g. 3QAK's two adenosine-receptor DBREF stretches
    are db-numbered 2-208 and 222-316, leaving db positions 209-221
    uncovered -- exactly the receptor's own 13-residue loop the T4-
    lysozyme fusion partner replaces.

    Yields ``(chain, accession, entry_name, anchor_before, anchor_after,
    ref_start, ref_end)`` for every chain/accession with two or more
    db-numbered DBREF stretches where consecutive stretches' db-side
    coverage leaves a gap -- native sequence that exists in the reference
    but was never part of this deposited construct. Stays true regardless
    of whether that span has since been filled, which is why
    :func:`fusion_hole_boundaries` (unlike :func:`fusion_holes`) can use it
    with no live-state check at all.
    """
    for (chain, accession), refs in _target_dbrefs(header).items():
        entry_name = refs[0].entry_name
        for earlier, later in zip(refs, refs[1:]):
            ref_start, ref_end = earlier.db_end + 1, later.db_start - 1
            if ref_start > ref_end:
                continue  # contiguous (or overlapping) db coverage -- no hole
            yield (chain, accession, entry_name, earlier.end, later.start, ref_start, ref_end)


def fusion_hole_boundaries(header: Optional[Header]) -> set:
    """``{(chain, anchor_before, anchor_after), ...}`` for every fusion-
    excised span, header-only like :func:`_hole_ranges` -- unlike
    :func:`fusion_holes`, stays true whether or not that span has since
    been filled, which is exactly what a caller needs when the span being
    filled is the reason it would otherwise disappear from that function's
    own output (see core/rebuild.py's own use, waiving its no-insertion-
    between-file-adjacent-residues rule at these specific seams)."""
    if header is None:
        return set()
    return {(chain, before, after) for chain, _acc, _name, before, after, _rs, _re
            in _hole_ranges(header)}


def _build_hole(universe, chain: str, accession: str, entry_name: str,
                anchor_before: int, anchor_after: int, ref_start: int, ref_end: int,
                reference_sequences: Optional[Dict[str, str]]) -> Optional["FusionHole"]:
    """One resolved (or not-yet-resolvable) :class:`FusionHole`, or ``None``
    if the anchors aren't both present on ``chain`` or the span has already
    been filled -- shared tail for every detection path (DBREF dual-stretch,
    see :func:`fusion_holes`; RCSB per-accession alignment, see
    :func:`accession_fusion_holes`), which differ only in how they arrive
    at this same ``(chain, accession, anchor_before, anchor_after,
    ref_start, ref_end)`` tuple."""
    n_residues = ref_end - ref_start + 1
    between = _between(universe, chain, anchor_before, anchor_after)
    if between is None:
        return None  # anchors not both present on this chain -- nothing to report
    if (len(between) == n_residues
            and between == list(range(anchor_before + 1, anchor_before + 1 + n_residues))):
        return None  # already filled -- exactly the expected span is there
    resnames: Tuple[str, ...] = ()
    seq = (reference_sequences or {}).get(accession)
    if seq and len(seq) >= ref_end:
        letters = seq[ref_start - 1:ref_end]
        three = [ONE_TO_THREE.get(letter) for letter in letters]
        if all(three):  # never guess past an unresolvable/non-standard letter
            resnames = tuple(three)
    return FusionHole(
        chain=chain, accession=accession, entry_name=entry_name,
        anchor_before=anchor_before, anchor_after=anchor_after,
        ref_start=ref_start, ref_end=ref_end, resnames=resnames,
        ready=len(between) == 0)


def fusion_holes(universe, header: Optional[Header],
                  reference_sequences: Optional[Dict[str, str]] = None) -> List[FusionHole]:
    """Native sequence excised by a fusion/chimera construct -- see
    :func:`_hole_ranges` for how a span is identified. ``resnames`` is
    filled in when ``reference_sequences`` (``{accession: full 1-based
    sequence}``) has an entry for that accession and it is long enough to
    cover the hole -- otherwise left empty (the hole is still reported,
    just not yet fillable). ``reference_sequences`` is deliberately
    source-agnostic: the caller supplies it from wherever it has one
    (core/rcsb_fetch.py's cache, or a user-imported FASTA), this function
    never fetches anything itself.

    A hole that has already been filled (the live structure now has real
    residues sitting exactly where the missing span belongs -- checked by
    number and count, not just "something is there") is left out of the
    result entirely, the same way a filled crystallographic gap drops out
    of rebuild.scan_gaps's own list -- this is pure DBREF arithmetic with
    no memory of what filled it, so the only way to tell "done" from
    "still needs the fusion partner removed" is to look.

    This is the *offline* detection path: header-only, no network. See
    :func:`accession_fusion_holes` for the complementary path that catches
    a fusion partner the file's own DBREF doesn't cleanly separate out.
    """
    if header is None or universe is None:
        return []
    out: List[FusionHole] = []
    for chain, accession, entry_name, anchor_before, anchor_after, ref_start, ref_end in _hole_ranges(header):
        hole = _build_hole(universe, chain, accession, entry_name,
                           anchor_before, anchor_after, ref_start, ref_end,
                           reference_sequences)
        if hole is not None:
            out.append(hole)
    out.sort(key=lambda h: (h.chain, h.anchor_before))
    return out


def _ref_position(alignment, entity_pos: int) -> Optional[int]:
    """Where ``entity_pos`` (1-based, into the entity's own SEQRES/entity
    sequence) lands in ``alignment``'s reference sequence, or ``None`` if
    none of its regions cover that position."""
    for region in alignment.regions:
        span_end = region.entity_beg_seq_id + region.length - 1
        if region.entity_beg_seq_id <= entity_pos <= span_end:
            return region.ref_beg_seq_id + (entity_pos - region.entity_beg_seq_id)
    return None


def accession_fusion_holes(universe, source, entities,
                           reference_sequences: Optional[Dict[str, str]] = None) -> List[FusionHole]:
    """Native sequence excised by a fusion/chimera construct, detected from
    RCSB's own per-accession sequence alignment (``entities``, a list of
    ``rcsb_fetch.EntityInfo`` -- SIFTS-derived, entity-sequence-indexed,
    independent of however the file's own legacy ``DBREF`` numbers things)
    rather than :func:`_hole_ranges`'s DBREF dual-stretch pattern.

    This catches a fusion partner :func:`fusion_holes` cannot: one with no
    numbering signal of its own in the file (e.g. a minimal T4 lysozyme
    spliced into a loop using the *same* chain's insertion-coded numbering
    throughout, rather than a separate numbered stretch -- confirmed on a
    real structure, 7YMH chain A, where the deposited DBREF is a single
    self-referencing stretch with no split at all, yet RCSB's own alignment
    cleanly separates the 25-246/253-257/364-473 receptor stretches from
    the 263-363 bacteriophage-T4-lysozyme one). Needs ``entities`` to
    actually be available (only true once a structure has been fetched via
    "Load from PDB ID..." and RCSB happened to have alignment data for it)
    -- :func:`fusion_holes` remains the offline-capable path this
    complements, not replaces.

    For each gap :func:`prothub.core.rebuild.gap_entity_ranges` currently
    finds, the entity/chain's alignments are split into a "native" accession
    (whichever covers the most residues total -- same heuristic
    :func:`_fusion_ranges` already uses for the DBREF case) and the rest.
    A gap is reported only if some *other* accession's region actually
    overlaps its entity-position span -- a gap with no foreign sequence in
    it is an ordinary crystallographic gap, not a fusion hole. The hole's
    own reference range is anchored on the native accession's own
    alignment immediately flanking the gap, not on the foreign region's
    extent -- deliberately: a short unaligned or weakly-aligned run right
    at the splice junction (a cloning linker, or a few residues SIFTS still
    recognises as native despite having no coordinates) is absorbed into
    the hole rather than treated as a separate, tiny, unreconstructable
    fragment, since nothing in the gap has real coordinates to preserve
    either way.
    """
    if universe is None or not entities:
        return []
    from . import rebuild as RB
    entity_gaps = RB.gap_entity_ranges(universe, source)
    if not entity_gaps:
        return []
    out: List[FusionHole] = []
    for (chain, anchor_before, anchor_after), (entity_start, entity_end) in entity_gaps.items():
        if anchor_before is None or anchor_after is None:
            continue  # a chain terminus, not a span a fusion partner could sit inside
        entity = next((e for e in entities if chain in e.auth_chains), None)
        if entity is None or len(entity.alignments) < 2:
            continue
        native = max(entity.alignments, key=lambda a: sum(r.length for r in a.regions))
        overlaps_foreign = any(
            r.entity_beg_seq_id <= entity_end and r.entity_beg_seq_id + r.length - 1 >= entity_start
            for a in entity.alignments if a is not native
            for r in a.regions)
        if not overlaps_foreign:
            continue
        ref_before = _ref_position(native, entity_start - 1)
        ref_after = _ref_position(native, entity_end + 1)
        if ref_before is None or ref_after is None:
            continue  # the native accession doesn't actually flank this span
        ref_start, ref_end = ref_before + 1, ref_after - 1
        if ref_start > ref_end:
            continue
        hole = _build_hole(universe, chain, native.accession, "",
                           anchor_before, anchor_after, ref_start, ref_end,
                           reference_sequences)
        if hole is not None:
            out.append(hole)
    out.sort(key=lambda h: (h.chain, h.anchor_before))
    return out


# ---------------------------------------------------------------------------
# SIFTS coverage-gap detection: construct sequence the deposited header does
# not name at all -- a fusion partner spliced in with no SEQADV, one DBREF,
# one UniProt accession. The signal is purely that the residues do not align
# to the entity's own reference sequence (see the module docstring, 6S0L).
# ---------------------------------------------------------------------------

_SIFTS_TAG_MAX = 15      # a terminal unaligned run this short, unmatched, is a tag
_SIFTS_FUSION_MIN = 25   # an unaligned run this long is a fused domain
# SIFTS routinely aligns a coincidental 3-4 residue window inside a fusion
# partner back to the target's reference (seen on 6S0L: the BRIL insert carried
# two spurious 3-residue P29274 "matches"). An aligned island shorter than this,
# with unaligned sequence on both sides, is noise -- ignoring it keeps the
# fusion partner one run instead of three.
_SIFTS_MIN_REGION = 10

# Non-standard names that are still polypeptide -- selenomethionine, chain
# caps. THREE_TO_ONE has the 20 + protonation variants; a chain's file-order
# termini must be found among polymer residues only, not a trailing water or
# ion that shares the chain letter (1UBQ's waters are chain A after Gly76).
_POLYMER_EXTRA = frozenset({"MSE", "SEC", "PYL", "UNK", "ACE", "NME", "NMA"})


def _is_polymer_resname(name: str) -> bool:
    name = str(name).strip().upper()
    return name in THREE_TO_ONE or name in _POLYMER_EXTRA


def _native_alignment(alignments):
    """The alignment covering the most residues -- the target itself. Every
    other accession on the same entity is a fused partner or a co-crystallised
    chain (same heuristic as :func:`_fusion_ranges`). ``None`` if none has any
    aligned region."""
    real = [a for a in alignments if a.regions]
    return max(real, key=lambda a: sum(r.length for r in a.regions)) if real else None


def _substantial_regions(alignment) -> List:
    """The alignment's regions long enough to be real (see
    :data:`_SIFTS_MIN_REGION`), sorted by entity position."""
    return sorted((r for r in alignment.regions if r.length >= _SIFTS_MIN_REGION),
                  key=lambda r: r.entity_beg_seq_id)


def _covered_entity_positions(alignment) -> set:
    out: set = set()
    for r in _substantial_regions(alignment):
        out.update(range(r.entity_beg_seq_id, r.entity_beg_seq_id + r.length))
    return out


def _auth_seqid(mapping: Sequence[str], entity_pos: int) -> Optional[int]:
    """Author seqid (integer part) at 1-based ``entity_pos`` in an
    ``auth_to_entity_poly_seq_mapping`` list, or ``None`` out of range."""
    if not 1 <= entity_pos <= len(mapping):
        return None
    return _split_seqid(mapping[entity_pos - 1])[0]


def _unaligned_part(chain: str, resids, resnames, terminal: bool,
                    native_acc: str, foreign_acc: Optional[str]) -> ConstructPart:
    from . import fusion_partners as FP
    n = len(resids)
    one_letter = "".join(THREE_TO_ONE.get(str(nm).upper(), "X") for nm in resnames)
    match = FP.identify(one_letter)
    note = f"SIFTS: not aligned to {native_acc}"
    if match:
        note += f"; sequence matches {match[0]}"
    elif foreign_acc:
        note += f"; aligns to {foreign_acc}"
    if match or foreign_acc or n >= _SIFTS_FUSION_MIN:
        kind, default_drop = "fusion", False
    elif terminal and n <= _SIFTS_TAG_MAX:
        kind, default_drop = "tag", True
    else:
        kind, default_drop = "fusion", False
        note += " (short unaligned run, verify manually)"
    return ConstructPart(kind=kind, chain=chain, resids=tuple(resids),
                         resnames=tuple(resnames), terminal=terminal,
                         source_note=note, default_drop=default_drop)


def sifts_unaligned_runs(universe, entities) -> List[ConstructPart]:
    """Construct sequence found from RCSB's SIFTS alignment rather than the
    deposited header: every stretch of a chain that does not align to its
    entity's own reference (UniProt) sequence -- an expression tag, a cloning
    scar, or a fusion partner -- named from
    :mod:`prothub.core.fusion_partners` where it matches one.

    ``entities`` is a list of ``rcsb_fetch.EntityInfo`` (only populated once a
    structure has been fetched via "Load from PDB ID..."); each needs both
    ``alignments`` and ``auth_seq_map``. Unlike :func:`_fusion_ranges` (needs a
    second DBREF accession) and :func:`accession_fusion_holes` (needs a
    modelled coordinate gap), this fires on a fully-modelled, wholly
    unannotated fusion partner -- the common 6S0L case.

    Runs come back the same shape :func:`scan` returns, so both feed the one
    construct-trim path. A terminal run of <= 15 residues with no partner
    match defaults to being removed (a tag); anything longer, or any partner
    match, defaults off (a fusion partner -- see the module docstring).

    A partner numbered entirely in insertion codes on one residue (7YMH's
    minimal T4 lysozyme, ``214I``..``218U``) is not reachable this way --
    MDAnalysis collapses those into a single residue, so there is nothing to
    trim; :func:`sifts_fusion_holes` still recovers that partner's displaced
    native loop, since it reads the mapping rather than the universe.
    """
    if universe is None or not entities:
        return []
    chains = _by_chain(universe)
    parts: List[ConstructPart] = []
    for entity in entities:
        alignments = list(getattr(entity, "alignments", None) or [])
        seq_map = dict(getattr(entity, "auth_seq_map", None) or {})
        native = _native_alignment(alignments)
        if native is None or not seq_map:
            continue
        covered = _covered_entity_positions(native)
        foreign = [a for a in alignments if a is not native and a.regions]
        for auth_chain, mapping in seq_map.items():
            ordered = [row for row in (chains.get(auth_chain) or chains.get("") or [])
                       if _is_polymer_resname(row[2])]
            if not ordered:
                continue
            pos_in_chain = {(num, icode): i
                            for i, (num, icode, _nm, _ix) in enumerate(ordered)}
            uncovered = [p for p in range(1, len(mapping) + 1) if p not in covered]
            for ent_run in _runs(uncovered):
                foreign_acc = next(
                    (a.accession for a in foreign for r in a.regions
                     if r.entity_beg_seq_id <= ent_run[-1]
                     and r.entity_beg_seq_id + r.length - 1 >= ent_run[0]), None)
                idxs = []
                for p in ent_run:
                    num, icode = _split_seqid(mapping[p - 1])
                    if num is None:
                        continue
                    i = pos_in_chain.get((num, icode))
                    if i is not None:
                        idxs.append(i)
                for sub in _runs(sorted(set(idxs))):
                    terminal = sub[0] == 0 or sub[-1] == len(ordered) - 1
                    parts.append(_unaligned_part(
                        auth_chain,
                        tuple(ordered[i][0] for i in sub),
                        tuple(ordered[i][2] for i in sub),
                        terminal, native.accession, foreign_acc))
    parts.sort(key=lambda p: (p.chain, p.resids[0]))
    return parts


def _sifts_hole_ranges(entities):
    """Every fusion-excised native span, from the *native* SIFTS alignment's
    own reference-space gaps -- consecutive aligned regions whose reference
    numbering jumps (native sequence a fusion partner displaced). Yields the
    same tuple :func:`_hole_ranges` yields from a DBREF dual-stretch:
    ``(chain, accession, entry_name, anchor_before, anchor_after, ref_start,
    ref_end)``. A pure insertion (reference numbering stays contiguous across
    the splice) yields nothing -- there is no native loop to rebuild."""
    for entity in entities or []:
        alignments = list(getattr(entity, "alignments", None) or [])
        seq_map = dict(getattr(entity, "auth_seq_map", None) or {})
        native = _native_alignment(alignments)
        if native is None or not seq_map:
            continue
        regions = _substantial_regions(native)
        for earlier, later in zip(regions, regions[1:]):
            e_end = earlier.entity_beg_seq_id + earlier.length - 1
            ref_start = earlier.ref_beg_seq_id + earlier.length
            ref_end = later.ref_beg_seq_id - 1
            if ref_start > ref_end:
                continue
            for auth_chain, mapping in seq_map.items():
                before = _auth_seqid(mapping, e_end)
                after = _auth_seqid(mapping, later.entity_beg_seq_id)
                if before is None or after is None:
                    continue
                yield (auth_chain, native.accession, "", before, after, ref_start, ref_end)


def sifts_fusion_holes(universe, entities,
                       reference_sequences: Optional[Dict[str, str]] = None) -> List[FusionHole]:
    """Native loop a fusion partner displaced, from the native SIFTS
    alignment's reference-space gap (see :func:`_sifts_hole_ranges`) -- the
    companion to :func:`sifts_unaligned_runs` for the case both
    :func:`fusion_holes` (needs a DBREF split) and
    :func:`accession_fusion_holes` (needs a modelled gap and a second
    accession) miss. Same :class:`FusionHole` output; ``reference_sequences``
    fills ``resnames`` when it has the native accession, as in
    :func:`fusion_holes`."""
    if universe is None or not entities:
        return []
    out: List[FusionHole] = []
    for chain, accession, entry_name, before, after, ref_start, ref_end in _sifts_hole_ranges(entities):
        hole = _build_hole(universe, chain, accession, entry_name,
                           before, after, ref_start, ref_end, reference_sequences)
        if hole is not None:
            out.append(hole)
    out.sort(key=lambda h: (h.chain, h.anchor_before))
    return out


def sifts_hole_boundaries(entities) -> set:
    """``{(chain, anchor_before, anchor_after), ...}`` for every SIFTS-detected
    fusion-excised span -- the :func:`sifts_fusion_holes` counterpart to
    :func:`fusion_hole_boundaries`, for :mod:`prothub.core.rebuild`'s seam
    handling where the header alone does not name the hole."""
    return {(chain, before, after)
            for chain, _acc, _name, before, after, _rs, _re in _sifts_hole_ranges(entities or [])}
