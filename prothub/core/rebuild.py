"""Rebuild short missing residues from a crystal structure (via PDBFixer).

Crystal structures leave flexible loops/termini unmodelled; the full sequence is
in the file's ``SEQRES`` records. PDBFixer compares ``SEQRES`` to the resolved
residues to find the gaps, and builds coordinates for them, at any length --
optionally excluding chain termini. A gap that cannot physically close between
its two anchors is still reported, just not offered as fillable (see
:func:`_span_reason`).

This needs the *original* PDB (SEQRES lives in the header, which our clean_pdb
strips and MDAnalysis doesn't retain), so it runs from ``Component.source``.
Only the missing residues are built — existing atoms are left untouched — and
hydrogens are left for psfgen. The result is a fresh MDAnalysis universe the
caller swaps in via an undoable EditComponent.

Where a live universe is available (:func:`fill_gaps`), only the newly-built
residues' own atoms come from PDBFixer's output --
:func:`prothub.core.residue_splice.splice_residues` grafts them into that
universe rather than accepting PDBFixer's own reconstruction of the whole
structure, so everything PDBFixer's PDB round trip can't represent (altLocs,
icodes, ...) survives for every residue that wasn't built.

PDBFixer's own ``findMissingResidues`` arrays each chain by raw residue
number (``max(resid) - min(resid) + 1`` slots) and searches for where that
array fits inside the chain's declared SEQRES length. That's fine for an
ordinary chain with a few missing loop residues, but it silently returns
*nothing* -- no error, just an empty result -- for a chain whose numbering
isn't roughly monotonic, e.g. an engineered fusion/chimera construct where
an inserted domain is numbered in a completely different range (a real case:
a GPCR crystallized as a T4-lysozyme fusion, numbered protein-1..208,
lysozyme-1002..1161, protein-222..291, all one PDB chain). :func:`_align_missing`
replaces that residue-*number* comparison with a residue-*identity*
alignment instead (SEQRES as the reference, a chain's modeled residues
embedded into it as a subsequence, by name and order alone) -- unaffected by
however the chain happens to be numbered, since resid is never consulted.
PDBFixer's own coordinate-building (``findMissingAtoms``/``addMissingAtoms``,
see :func:`_apply_fill`) is untouched -- it just needs the same
``missingResidues`` dict shape it always did, however it was computed.

**Coordinate placement is a pluggable "gap-fill backend"**
(:mod:`prothub.core.build_backends`, ``kind="gapfill"``), the same registry
pattern used for PSF/AMBER build backends -- but only one is actually
registered: ``"promod3"`` (:mod:`prothub.core.gapfill_promod3`), a real,
physics/statistics-based loop-closure search (open source, no license/
registration needed, spiked at sub-Angstrom accuracy against known test
cases). This module's own PDBFixer-based placement (``_apply_fill``, still
used directly by :func:`rebuild` below and by ``mutations.py``'s revert
feature) was tried as the default gap-fill backend early on, but PDBFixer's
own placement is geometrically crude by design (see ``_apply_fill``'s
docstring and ``_addMissingResiduesToChain`` in PDBFixer's own source -- a
straight line/arc between anchors, idealized per-residue template geometry,
no Ramachandran sampling or clash awareness) and was removed as a gap-fill
option, along with the never-implemented MODELLER and PyRosetta backends,
rather than kept as unreliable/unfinished choices in the picker -- one
consequence is that a *terminal* gap (an open chain end) is no longer
fillable through :func:`fill_gaps`/:func:`fill_fusion_hole` at all, since
ProMod3's own ``CloseGaps`` refuses those by design and there is no backend
left to fall back to. See docs/DEVELOPMENT_NOTES.md.
"""
from __future__ import annotations

import io
import os
import tempfile
import warnings
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import MDAnalysis as mda

from . import build_backends as BB

try:
    from openmm.app import PDBFile
    from openmm.unit import angstrom
    from pdbfixer import PDBFixer
    HAVE_PDBFIXER = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_PDBFIXER = False

# Max trans Cα–Cα spacing (Å). N residues can bridge anchors at most
# CA_CA_STEP*(N+1) apart; a wider gap is physically unclosable.
CA_CA_STEP = 3.81


def feasible_span(distance: float, n: int) -> Tuple[bool, float]:
    """Whether ``n`` residues can bridge anchors ``distance`` Å apart, and the
    theoretical reach for reporting."""
    reach = CA_CA_STEP * (n + 1)
    return distance <= reach, reach


def _quality(n: int, location: str) -> str:
    """Rough reliability of a de-novo build of this gap (PDBFixer is not a real
    loop modeller — longer loops are increasingly a guess)."""
    if location != "internal":
        return "reliable" if n <= 2 else "unreliable (open terminus)"
    if n <= 4:
        return "reliable"
    if n <= 8:
        return "use with care"
    return "unreliable"


@dataclass
class Gap:
    chain: str
    n: int
    location: str                 # "internal" | "N-term" | "C-term"
    resnames: List[str] = field(default_factory=list)
    filled: bool = False
    reason: str = ""              # why it was skipped, if not filled
    quality: str = ""             # reliability note for a build of this length
    anchor_before: Optional[int] = None   # resid of the resolved residue before the gap
    anchor_after: Optional[int] = None    # resid of the resolved residue after the gap

    @property
    def identity(self):
        """Stable, cross-run gap id (chain + flanking crystal residue numbers)."""
        return (self.chain, self.anchor_before, self.anchor_after)

    @property
    def blocked(self) -> bool:
        """Physically unclosable (can't be filled even on request)."""
        return self.reason.startswith("span")

    def describe(self) -> str:
        seq = " ".join(self.resnames if self.n <= 6 else self.resnames[:6] + ["…"])
        if self.filled:
            tag = "fill" if self.quality in ("", "reliable") else f"fill · {self.quality}"
        else:
            tag = f"skip · {self.reason}"
        return f"chain {self.chain} · {self.n} res · {self.location} · [{tag}]  {seq}"

    def label(self) -> str:
        """Compact one-line label for the gap list."""
        rng = ""
        if self.anchor_before is not None and self.anchor_after is not None:
            rng = f" {self.anchor_before + 1}–{self.anchor_after - 1}"
        note = self.reason if self.reason else self.quality
        note = f"  ({note})" if note and note != "reliable" else ""
        return f"{self.chain}{rng} · {self.n} res · {self.location}{note}"


@dataclass
class GapSpec:
    """One gap to build, in the backend-agnostic shape every ``kind="gapfill"``
    backend receives: which residues are missing and, via the two anchor
    resids (deposited numbering, ``None`` at a chain terminus), where they go
    -- the same identity a :class:`Gap` exposes, with the resolved names
    attached. Never PDBFixer-topology-indexed (chain/insertion-index), so a
    non-PDBFixer backend never needs to know PDBFixer's own internals."""

    chain: str
    anchor_before: Optional[int]
    anchor_after: Optional[int]
    resnames: Tuple[str, ...]


@dataclass
class RebuildResult:
    gaps: List[Gap] = field(default_factory=list)
    universe: Optional[mda.Universe] = None   # set only if residues were built
    n_residues: int = 0                       # residues built
    n_atoms: int = 0                          # heavy atoms added
    filled_selection: str = ""                # MDAnalysis selection of built residues
    filled_residues: list = field(default_factory=list)  # [(chainID, resid)] built
    error: Optional[str] = None

    @property
    def ok(self) -> bool:
        return self.error is None

    @property
    def n_fillable(self) -> int:
        return sum(1 for g in self.gaps if g.filled)


def _location(insert_idx: int, chain_res_count: int) -> str:
    if insert_idx <= 0:
        return "N-term"
    if insert_idx >= chain_res_count:
        return "C-term"
    return "internal"


def _ca_xyz(residue, positions):
    """Cα coordinate (Å) of an OpenMM residue, or None if it has no Cα."""
    for atom in residue.atoms():
        if atom.name == "CA":
            v = positions[atom.index]
            return np.array([v[0], v[1], v[2]], dtype=float)
    return None


def _res_id(residue) -> Optional[int]:
    """Integer residue number of an OpenMM residue (drops any insertion code)."""
    try:
        return int("".join(c for c in str(residue.id) if c.isdigit() or c == "-"))
    except (ValueError, TypeError):
        return None


def _seqres_by_chain(seqres) -> dict:
    """{chainID: [resName, ...]} in declared order, from raw SEQRES lines
    (chainID at column 12; residue names are whitespace-separated from
    column 20 on, up to 13 per line -- splitting on whitespace rather than
    hardcoding each 4-column field is robust to that repetition)."""
    out: dict = defaultdict(list)
    for line in seqres:
        chain_id = line[11:12].strip()
        if chain_id:
            out[chain_id].extend(line[19:].split())
    return dict(out)


def _align_missing(seqres_names: List[str], modeled_names: List[str],
                   modeled_resids: Optional[List[Optional[int]]] = None,
                   force_delete_ok: Optional[set] = None) -> Tuple[dict, dict]:
    """Align ``modeled_names`` (one chain's actual residues, in file/topology
    order) as a subsequence of ``seqres_names`` (that chain's full declared
    sequence) -- by residue *name* and *order*, never by residue number,
    unlike PDBFixer's own ``findMissingResidues`` (see module docstring for
    why that matters). Returns ``({insertion_index: [missing resnames]},
    {insertion_index: (first_seqres_position, last_seqres_position)})``,
    insertion_index being a position in ``0..len(modeled_names)`` (0 =
    before the first modeled residue, ``len(modeled_names)`` = after the
    last) -- matching PDBFixer's own ``missingResidues`` key convention
    exactly, since :func:`_apply_fill` consumes the first dict unchanged.
    ``seqres_position`` is 1-based, into ``seqres_names`` itself.

    Finds the minimum-total-missing embedding by dynamic programming --
    equivalent to an edit distance with three operations: "delete from
    SEQRES" (cost 1 -- a real missing residue), "exact match" (cost 0, no
    substitution: a modeled residue is always expected to equal the SEQRES
    position it aligns to, since it's the same construct, not a homolog),
    and "skip a modeled residue" (cost 0 -- present in the structure but not
    part of the declared polymer sequence at all, e.g. a water or ligand
    HETATM sharing the same chain letter with no intervening TER; SEQRES
    never lists these, so there's nothing to align them to or delete for
    them). O(n*m) in the two sequence lengths, trivial at the scale of a
    single chain's sequence.

    ``modeled_resids``, if given, rules out one specific failure mode of
    pure name-based alignment: with a repeated residue nearby (not unusual
    over a few hundred residues), the minimum-total-missing solution can
    legally -- but wrongly -- park a "deletion" between two modeled residues
    that are already directly adjacent in the file (consecutive resids),
    inventing a gap where none exists instead of at the real one a few
    positions over. Two file-adjacent (resid step of exactly 1) residues can
    never have a real missing residue between them -- if they did, the
    skipped resid simply wouldn't appear in the file at all -- so a
    deletion is forbidden at that specific insertion point (any *other*
    insertion point, including both termini, stays open).

    ``force_delete_ok``, if given, is a set of insertion-index positions
    where that forbidding rule is waived even though the two residues are
    file-adjacent -- a construct edit (a filled fusion-excised loop, see
    core/construct.py's FusionHole) can make two residues file-adjacent at
    exactly the seam where a whole excised stretch's own SEQRES entries
    still need to be accounted for as missing; without this, that stretch
    has nowhere legal to go and the minimum-cost solution instead relocates
    it to a real, unrelated gap elsewhere on the same chain, inflating its
    reported size.
    """
    n, m = len(seqres_names), len(modeled_names)
    can_delete_at = [True] * (m + 1)
    if modeled_resids is not None:
        for j in range(1, m):
            a, b = modeled_resids[j - 1], modeled_resids[j]
            if (a is not None and b is not None and b - a == 1
                    and not (force_delete_ok and j in force_delete_ok)):
                can_delete_at[j] = False

    INF = float("inf")
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i   # can_delete_at[0] is always True -- a leading (N-term) gap is always legal
    for i in range(1, n + 1):
        row, prev_row = dp[i], dp[i - 1]
        for j in range(1, m + 1):
            best = prev_row[j] + 1 if can_delete_at[j] else INF   # seqres[i-1] missing
            best = min(best, row[j - 1])                          # modeled[j-1] not in SEQRES
            if seqres_names[i - 1] == modeled_names[j - 1]:
                best = min(best, prev_row[j - 1])                 # matched, no cost
            row[j] = best

    # Backtrack from (n, m); matching is checked before either skip so a tie
    # prefers the match, keeping missing runs minimal rather than shifted.
    # ``positions_at`` records each missing name's own 1-based position in
    # ``seqres_names`` alongside it -- a missing run is always contiguous
    # there by construction (one insertion point, one deletion run), so
    # this doubles as that run's own entity-sequence coordinates, which
    # core/construct.py needs to relate a gap to an external per-accession
    # alignment (RCSB's own SIFTS data is entity-sequence-indexed, not
    # auth-numbered) without redoing this alignment itself.
    missing_at: dict = defaultdict(list)
    positions_at: dict = defaultdict(list)
    i, j = n, m
    while i > 0 or j > 0:
        if (i > 0 and j > 0 and seqres_names[i - 1] == modeled_names[j - 1]
                and dp[i][j] == dp[i - 1][j - 1]):
            i, j = i - 1, j - 1
        elif j > 0 and dp[i][j] == dp[i][j - 1]:
            j -= 1                                           # modeled[j-1] skipped
        else:
            missing_at[j].append(seqres_names[i - 1])
            positions_at[j].append(i)
            i -= 1
    for names in missing_at.values():
        names.reverse()
    seqres_positions = {ri: (min(pos), max(pos)) for ri, pos in positions_at.items()}
    return dict(missing_at), seqres_positions


def _insertion_coded_resids(source) -> dict:
    """``{chain: {resid, ...}}`` for every integer residue number the
    deposited entry's own missing-residue list (REMARK 465) also lists
    insertion-coded continuations of -- e.g. if 215A, 215B, ... are listed
    alongside plain 215, this reports ``215`` for that chain.

    An insertion-coded missing residue never changes the *integer* it's
    attached to, so the modeled residue right after it can still read as
    numerically consecutive with the modeled residue right before the
    whole insertion-coded run -- exactly the "file-adjacent" pattern
    :func:`_align_missing`'s own safeguard otherwise (correctly, for a
    plain-numbered gap) treats as proof no residue is missing there. This
    is the one independent signal (see :func:`_declared_missing_residue_
    count`'s own docstring) that a given file-adjacent pair is not
    actually one of those cases.
    """
    if not source:
        return {}
    from . import pdb_header as PH
    header = PH.read(source)
    if header is None:
        return {}
    out: dict = {}
    for r in header.missing_residues:
        if r.icode:
            out.setdefault(r.chain, set()).add(r.resid)
    return out


def _find_missing_residues(fixer, seqres, fusion_boundaries: Optional[set] = None,
                           insertion_coded: Optional[dict] = None) -> Tuple[dict, dict]:
    """Drop-in replacement for PDBFixer's own ``fixer.findMissingResidues()``
    -- returns ``({(chain_index, residue_index): [resnames]}, {(chain_index,
    residue_index): (first_seqres_position, last_seqres_position)})``, the
    first exactly PDBFixer's own ``missingResidues`` shape, computed by
    aligning each chain's modeled residues against its declared
    SEQRES by name (:func:`_align_missing`) rather than by raw residue
    number, which is what makes this work for a fusion/chimera chain (see
    module docstring). A chain with no SEQRES entry (e.g. water/ligand
    chains, which are never listed in SEQRES) contributes nothing, same as
    PDBFixer's own method.

    SEQRES declares one polymer sequence per chain *letter*, but a real
    structure can have more than one ``topology.Chain`` object sharing that
    letter -- a TER record (e.g. between a protein chain and its own
    same-lettered trailing waters/ligands) starts a new chain object without
    changing the letter. Only the first such object gets matched against
    that letter's SEQRES (matching real PDB convention -- ATOM records for
    the polymer always precede any same-lettered HETATM continuation -- and
    the same one-chain-per-sequence assumption PDBFixer's own algorithm
    already makes); a later same-lettered object is never the polymer
    SEQRES describes, so aligning it too would just report the entire
    sequence as spuriously missing.

    ``fusion_boundaries`` (``{(chain, anchor_before, anchor_after), ...}``,
    see core/construct.py's FusionHole) waives the file-adjacency deletion
    ban above at each hole's own two anchors -- once its loop is filled,
    the modeled sequence gains a *new* file-adjacent pair at each anchor
    (anchor_before now sits next to the loop's first residue, anchor_after
    next to its last), neither of which existed before the fill, so
    matching on the anchor resid itself (not the literal anchor_before/
    anchor_after pair, which the fill has already split apart) is what
    actually finds them. Without this the excised partner's own leftover
    SEQRES entries have nowhere legal to go, so :func:`_align_missing`
    instead relocates them to a real, unrelated gap elsewhere on the chain
    and inflates its size.

    ``insertion_coded`` (``{chain: {resid, ...}}``, see
    :func:`_insertion_coded_resids`) waives the same file-adjacency ban at
    each listed resid, for the same reason but a different cause: an
    insertion-coded run of missing residues (215, 215A, 215B, ...) never
    bumps the integer, so its own flanking modeled residues can be
    numerically consecutive despite real residues sitting between them.

    A chain whose *current* modeled-residue count exceeds its own SEQRES's
    declared count also contributes nothing. SEQRES only ever describes the
    originally deposited construct and never gets rewritten, so once a
    filled loop pushes modeled count past it, no result from this algorithm
    can be trusted, and none is reported rather than guessed.

    The second dict's positions are 1-based, into that chain's own SEQRES
    list -- the same coordinate system RCSB's per-accession alignment data
    uses (``rcsb_fetch.py``'s ``AlignedRegion.entity_beg_seq_id``), which is
    what lets :mod:`prothub.core.construct` relate a gap found here to
    "does this span cross into a different accession" (a fusion partner
    inserted with no numbering signal of its own -- see
    :func:`gap_entity_ranges`) without redoing this alignment itself.
    """
    from pdbfixer.pdbfixer import substitutions
    seqres_by_chain = _seqres_by_chain(seqres)
    missing = {}
    entity_ranges = {}
    matched_letters = set()
    for ci, chain in enumerate(fixer.topology.chains()):
        if chain.id in matched_letters:
            continue
        names = seqres_by_chain.get(chain.id)
        residues = list(chain.residues())
        if not names or not residues:
            continue
        matched_letters.add(chain.id)
        modeled_names = [r.name for r in residues]
        if len(modeled_names) > len(names):
            continue
        modeled_resids = [_res_id(r) for r in residues]
        starts = {before for c, before, _after in (fusion_boundaries or ()) if c == chain.id}
        ends = {after for c, _before, after in (fusion_boundaries or ()) if c == chain.id}
        starts = starts | (insertion_coded or {}).get(chain.id, set())
        force_ok = ({j for j in range(1, len(modeled_resids))
                    if modeled_resids[j - 1] in starts or modeled_resids[j] in ends}
                   if (starts or ends) else None)
        chain_missing, chain_positions = _align_missing(names, modeled_names, modeled_resids, force_ok)
        for ri, resnames in chain_missing.items():
            missing[(ci, ri)] = [substitutions.get(n, n) for n in resnames]
        for ri, span in chain_positions.items():
            entity_ranges[(ci, ri)] = span
    return missing, entity_ranges


def _span_reason(ci, ri, n, location, chain_residues, positions) -> str:
    """"" if an internal gap can physically close, else why it can't."""
    if location != "internal" or positions is None:
        return ""
    residues = chain_residues.get(ci, [])
    if ri < 1 or ri >= len(residues):
        return ""
    before = _ca_xyz(residues[ri - 1], positions)
    after = _ca_xyz(residues[ri], positions)
    if before is None or after is None:
        return ""                         # can't assess (non-standard anchors)
    d = float(np.linalg.norm(before - after))
    ok, reach = feasible_span(d, n)
    return "" if ok else f"span {d:.0f}Å > ~{reach:.0f}Å reach for {n} res"


def _universe_from_pdb_text(text: str) -> mda.Universe:
    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        Path(tmp).write_text(text)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(tmp)
        # Detach from the temp file before it's deleted below: Universe.copy()
        # (e.g. psfgen's generate_psf) re-opens the trajectory by re-reading
        # its backing file path rather than the already-loaded coordinates,
        # which crashes once that path no longer exists.
        u.transfer_to_memory()
        return u
    finally:
        os.unlink(tmp)


def rebuild(source, include_termini: bool = True,
            apply: bool = True) -> RebuildResult:
    """Find (and optionally build) missing residues in ``source``.

    ``apply=False`` only scans and reports gaps; ``apply=True`` also builds the
    kept gaps, returns a new universe in ``RebuildResult.universe`` and lists the
    built residues in ``RebuildResult.filled_residues`` (so the caller can later
    minimise them via :func:`prothub.core.loop_minimize.build_minimizer`).
    """
    if not HAVE_PDBFIXER:
        return RebuildResult(error="pdbfixer/openmm are not installed")
    if source is None:
        return RebuildResult(error="this structure has no source file "
                                   "(rebuild needs the original PDB with SEQRES)")
    source = Path(source)
    if not source.exists():
        return RebuildResult(error=f"source file not found: {source}")

    seqres = _read_seqres(source)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fixer = PDBFixer(filename=str(source))
            fixer.missingResidues, _ = _find_missing_residues(
                fixer, seqres, insertion_coded=_insertion_coded_resids(source))
    except Exception as exc:
        return RebuildResult(error=f"PDBFixer could not read {source.name}: {exc}")

    gaps, keep = _scan_from_fixer(fixer, include_termini, source)

    if not apply or not keep:
        return RebuildResult(gaps=gaps)

    try:
        universe, n_atoms, sel, filled_res = _apply_fill(fixer, keep)
    except Exception as exc:
        return RebuildResult(gaps=gaps, error=f"building residues failed: {exc}")

    return RebuildResult(
        gaps=gaps, universe=universe,
        n_residues=sum(g.n for g in gaps if g.filled),
        n_atoms=n_atoms, filled_selection=sel, filled_residues=filled_res,
    )


def _declared_missing_residue_count(source, chain: str, anchor_before: int,
                                     anchor_after: int) -> Optional[int]:
    """How many residues the deposited entry itself explicitly lists as
    unresolved (never modeled) for ``chain``, strictly between the two
    anchors -- or ``None`` if that isn't known (no readable header).

    Reads ``core/pdb_header.py``'s ``Header.missing_residues``, which keeps
    each entry's insertion code separate from its integer number --
    PDBFixer/OpenMM's own topology drops insertion codes entirely (see
    :func:`_res_id`), so a real disordered loop can be numbered with far
    more residues in a numeric range than plain integer subtraction
    allows, when the deposited entry used insertion codes there (e.g.
    215, 215A, 215B, ..., 215Z, 216, ...). This is the one place that
    survives to check it against.
    """
    if not source:
        return None
    from . import pdb_header as PH
    header = PH.read(source)
    if header is None:
        return None
    return sum(1 for r in header.missing_residues
               if r.chain == chain and anchor_before <= r.resid <= anchor_after)


def _scan_from_fixer(fixer, include_termini, source=None):
    """Classify a fixer's missing residues into Gaps; return (gaps, keep-dict)."""
    chains = list(fixer.topology.chains())
    chain_residues = {i: list(c.residues()) for i, c in enumerate(chains)}
    res_counts = {i: len(r) for i, r in chain_residues.items()}
    try:
        positions = fixer.positions.value_in_unit(angstrom)
    except Exception:
        positions = None

    gaps: List[Gap] = []
    keep = {}
    for key in sorted(fixer.missingResidues):
        ci, ri = key
        names = list(fixer.missingResidues[key])
        loc = _location(ri, res_counts.get(ci, 0))
        residues = chain_residues.get(ci, [])
        anchor_before = _res_id(residues[ri - 1]) if ri >= 1 else None
        anchor_after = _res_id(residues[ri]) if ri < len(residues) else None
        # Two modeled, deposited-numbered residues can never have more real
        # missing residues between them than their own plain-integer
        # numbering leaves room for -- unless the deposited entry packed
        # extra residues into that range with insertion codes (215, 215A,
        # 215B, ..., a real and not-uncommon convention for a large
        # disordered loop), which PDBFixer's own topology can't see (see
        # _res_id) and so this count can legitimately exceed. The entry's
        # own declared-missing-residue list (independent of SEQRES/
        # PDBFixer, and the one place insertion codes on a *missing*
        # residue survive at all) settles it when available: an exact
        # match confirms the count is real, not a mismatched region of
        # SEQRES landing here.
        if (loc == "internal" and anchor_before is not None and anchor_after is not None
                and len(names) > anchor_after - anchor_before - 1
                and _declared_missing_residue_count(
                    source, chains[ci].id, anchor_before, anchor_after) != len(names)):
            continue
        g = Gap(chain=chains[ci].id, n=len(names), location=loc, resnames=names,
                quality=_quality(len(names), loc),
                anchor_before=anchor_before, anchor_after=anchor_after)
        span = _span_reason(ci, ri, g.n, loc, chain_residues, positions)
        if loc != "internal" and not include_termini:
            g.reason = "chain terminus"
        elif span:
            g.reason = span                # physically unclosable
        else:
            g.filled = True
            keep[key] = fixer.missingResidues[key]
        gaps.append(g)
    return gaps, keep


def _fusion_boundaries(source) -> set:
    """``{(chain, anchor_before, anchor_after), ...}`` for every fusion-
    excised native loop, from the deposited header (core/construct.py's
    ``fusion_hole_boundaries``) and, when the structure came from "Load from
    PDB ID...", the RCSB SIFTS alignment (``sifts_hole_boundaries``) -- the
    latter catches a splice the header alone doesn't name (6S0L). Both derive
    from data that doesn't change as loops are filled, which is exactly what
    :func:`_find_missing_residues` needs at the seam where a filled loop has
    made its own flanking residues file-adjacent."""
    if not source:
        return set()
    from . import construct as CON
    from . import pdb_header as PH
    from . import rcsb_fetch as RCSB
    out = CON.fusion_hole_boundaries(PH.read(source))
    cached = RCSB.cached_entry_for_source(source)
    if cached is not None:
        out = out | CON.sifts_hole_boundaries(cached.entities)
    return out


def _polymer_hetero_boundary_resindices(universe) -> set:
    """Residue (MDAnalysis) resindices needing an explicit PDB ``TER``
    record immediately after them so PDBFixer's own topology parser splits
    them from whatever follows -- every polymer residue whose immediate
    next residue shares its chain letter but isn't itself a polymer residue
    (a same-chain-lettered ligand/ion/water with no TER of its own, exactly
    what a plain ``universe_to_pdb_string(universe)`` produces -- that
    writer never emits ``TER`` at all, see its own module docstring).

    ``_find_missing_residues``'s own docstring documents the real-PDB
    convention it depends on: "ATOM records for the polymer always precede
    any same-lettered HETATM continuation," with a TER marking the
    boundary, so a second same-lettered ``topology.Chain`` object is
    correctly skipped rather than aligned against SEQRES. Without a TER
    there, PDBFixer keeps polymer and heterogen in one continuous chain
    object, and the heterogen ends up inside that chain's own
    ``modeled_names`` as if it were a real residue -- corrupting the anchor
    of whatever gap sits at the true chain terminus (its "after" anchor
    becomes the heterogen's own resid, sometimes tens of Å away in space,
    and an open, unfillable terminal gap reads instead as an ordinary,
    fillable internal one). Confirmed for real against 6GDG (an adenosine
    A2A receptor construct with its bound agonist NEC sharing chain A, no
    TER surviving the round trip): a genuine open C-terminal gap
    (receptor residues 300-316, never resolved in the cryo-EM map) was
    offered as a fillable 17-residue "internal" gap anchored 32 Å away at
    the ligand -- filling it asks the loop-closure backend to bridge a real
    backbone atom to a small molecule with no backbone geometry at all,
    producing a structure severe enough to fail any later minimization.
    """
    from pdbfixer.pdbfixer import dnaResidues, proteinResidues, rnaResidues
    polymer_names = set(proteinResidues) | set(dnaResidues) | set(rnaResidues)

    def _chain_letter(residue) -> str:
        try:
            return str(residue.atoms.chainIDs[0]).strip()
        except Exception:
            return ""

    residues = list(universe.residues)
    out = set()
    for i, res in enumerate(residues):
        if res.resname.upper() not in polymer_names:
            continue
        nxt = residues[i + 1] if i + 1 < len(residues) else None
        if (nxt is not None and nxt.resname.upper() not in polymer_names
                and _chain_letter(nxt) == _chain_letter(res)):
            out.add(res.resindex)
    return out


def _pdb_text_with_ter(universe) -> str:
    """``universe_to_pdb_string(universe)``, with a ``TER`` record inserted
    after every residue :func:`_polymer_hetero_boundary_resindices` flags --
    see that function's own docstring for why PDBFixer needs one there and
    the shared writer never provides it."""
    from .io_pdb import universe_to_pdb_string
    text = universe_to_pdb_string(universe)
    ter_after = _polymer_hetero_boundary_resindices(universe)
    if not ter_after:
        return text
    atom_resindices = universe.atoms.resindices
    out_lines: List[str] = []
    ai = 0
    for line in text.splitlines():
        out_lines.append(line)
        if line.startswith(("ATOM", "HETATM")):
            ri = int(atom_resindices[ai])
            ai += 1
            last_of_residue = ai >= len(atom_resindices) or int(atom_resindices[ai]) != ri
            if last_of_residue and ri in ter_after:
                out_lines.append("TER")
    return "\n".join(out_lines) + "\n"


def _fixer_from_universe(universe, source):
    """A PDBFixer over ``universe`` with ``source``'s SEQRES re-injected (the
    live universe lacks it -- lost in the clean_pdb/MDAnalysis round trip),
    or (None, reason)."""
    seqres = _read_seqres(source) if source else []
    if not seqres:
        return None, "the source file has no SEQRES"
    fusion_boundaries = _fusion_boundaries(source)
    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        Path(tmp).write_text("\n".join(seqres) + "\n" + _pdb_text_with_ter(universe))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fixer = PDBFixer(filename=tmp)
            fixer.missingResidues, fixer._entity_ranges = _find_missing_residues(
                fixer, seqres, fusion_boundaries, _insertion_coded_resids(source))
        return fixer, None
    except Exception as exc:
        return None, f"PDBFixer could not process the structure: {exc}"
    finally:
        os.unlink(tmp)


def scan_gaps(universe, source, include_termini: bool = True) -> RebuildResult:
    """Scan the *current* structure for still-missing residues (reflecting any
    gaps already filled), using SEQRES from ``source``."""
    if not HAVE_PDBFIXER:
        return RebuildResult(error="pdbfixer/openmm are not installed")
    fixer, err = _fixer_from_universe(universe, source)
    if fixer is None:
        return RebuildResult(gaps=[], error=err)
    gaps, _ = _scan_from_fixer(fixer, include_termini, source)
    return RebuildResult(gaps=gaps)


def gap_entity_ranges(universe, source) -> Dict[Tuple[str, Optional[int], Optional[int]], Tuple[int, int]]:
    """``{(chain, anchor_before, anchor_after): (entity_seq_id_start,
    entity_seq_id_end)}`` for every gap :func:`scan_gaps` currently finds
    on ``universe`` -- the 1-based position range, within that chain's own
    SEQRES/entity sequence, the gap's missing residues occupy.

    This is the bridge :mod:`prothub.core.construct` needs to ask "does
    this gap cross into a different protein" against RCSB's own per-
    accession alignment data (``rcsb_fetch.py``'s ``AlignedRegion``,
    entity-sequence-indexed, not auth-numbered) -- without redoing this
    module's own name-based SEQRES alignment a second time, independently,
    which risks quietly disagreeing with it for exactly the numbering-
    irregular chains (insertion codes, chimera renumbering) it exists to
    handle correctly in the first place.
    """
    fixer, err = _fixer_from_universe(universe, source)
    if fixer is None:
        return {}
    entity_ranges = getattr(fixer, "_entity_ranges", {})
    if not entity_ranges:
        return {}
    chains = list(fixer.topology.chains())
    chain_residues = {i: list(c.residues()) for i, c in enumerate(chains)}
    out = {}
    for (ci, ri), span in entity_ranges.items():
        residues = chain_residues.get(ci, [])
        anchor_before = _res_id(residues[ri - 1]) if ri >= 1 else None
        anchor_after = _res_id(residues[ri]) if ri < len(residues) else None
        out[(chains[ci].id, anchor_before, anchor_after)] = span
    return out


def _apply_fill(fixer, keep, universe=None):
    """Build only the residues in ``keep`` on ``fixer`` (existing atoms untouched,
    no hydrogens). If ``universe`` (the live structure being edited) is given,
    the newly-built residues are spliced into it -- see
    :mod:`prothub.core.residue_splice` -- instead of returning PDBFixer's own
    round-tripped reconstruction of the whole structure. Returns
    (universe, n_atoms_added, selection, filled_residues)."""
    fixer.missingResidues = keep
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fixer.findMissingAtoms()
        fixer.missingAtoms = {}
        fixer.missingTerminals = {}
        n_before = fixer.topology.getNumAtoms()
        pre = _residue_keys(fixer.topology)
        fixer.addMissingAtoms()
        n_after = fixer.topology.getNumAtoms()
        built = _residue_keys(fixer.topology) - pre
        buf = io.StringIO()
        PDBFile.writeFile(fixer.topology, fixer.positions, buf, keepIds=True)
    from .io_pdb import clean_pdb
    rebuilt = _universe_from_pdb_text(clean_pdb(buf.getvalue()))
    if universe is not None:
        from .residue_splice import splice_residues
        rebuilt = splice_residues(universe, rebuilt, built)
    return rebuilt, n_after - n_before, _selection_for(built), sorted(built)


# ============================================================ gap-fill backends
#
# kind="gapfill" backends turn a list of GapSpec into built coordinates,
# spliced into `universe` via residue_splice -- see the module docstring.
# Contract: build(universe, source, specs) -> (universe, n_atoms_added,
# selection, filled_residues), the same 4-tuple _apply_fill already returns;
# raise on failure (fill_gaps() catches it and reports RebuildResult.error),
# never return a partial/ambiguous result silently.

def _promod3_gapfill_available():
    # Lazy import: ProMod3/OpenStructure is a heavy, optional dependency --
    # this module is imported often (any Structure-repair UI action), so it
    # must not force that import just to check availability.
    from . import gapfill_promod3
    return gapfill_promod3.available()


def _promod3_gapfill_build(universe, source, specs):
    from . import gapfill_promod3
    return gapfill_promod3.build(universe, source, specs)


BB.register(BB.BuildBackend(
    kind="gapfill", key="promod3", label="ProMod3",
    tooltip="Real loop-closure search (fragment-database + Monte Carlo + "
            "CCD, the engine behind SwissModel) scored against a real "
            "energy function -- open source, no license/registration "
            "needed (unlike MODELLER/PyRosetta below). Spiked at sub-"
            "Angstrom accuracy on known test cases; see "
            "docs/DEVELOPMENT_NOTES.md Phase 6b for the full writeup.",
    available=_promod3_gapfill_available, build=_promod3_gapfill_build))


def _read_seqres(source):
    try:
        return [l for l in Path(source).read_text().splitlines()
                if l.startswith("SEQRES")]
    except Exception:
        return []


def _gap_identity_map(fixer):
    """{(chain, anchor_before, anchor_after): missingResidues-key} for a fixer."""
    chains = list(fixer.topology.chains())
    chain_residues = {i: list(c.residues()) for i, c in enumerate(chains)}
    out = {}
    for key in fixer.missingResidues:
        ci, ri = key
        residues = chain_residues.get(ci, [])
        before = _res_id(residues[ri - 1]) if ri >= 1 else None
        after = _res_id(residues[ri]) if ri < len(residues) else None
        out[(chains[ci].id, before, after)] = key
    return out


def fill_gaps(universe, source, targets, backend: str = "promod3") -> RebuildResult:
    """Fill the gaps identified by ``targets`` (a list of ``(chain,
    anchor_before, anchor_after)`` from a prior scan) ONTO ``universe`` — i.e.
    accumulating, preserving already-present residues and their coordinates.

    Re-injects ``SEQRES`` from ``source`` (which the in-memory universe lacks) so
    PDBFixer's own scan can still tell what is missing, matches the requested
    gaps by their flanking crystal residue numbers, and resolves them to
    ``GapSpec``s. Detection stays PDBFixer-based regardless of backend (its
    SEQRES-vs-modeled scan, not its own placement, is what's being reused
    here); ``backend`` only selects which ``kind="gapfill"``
    :mod:`prothub.core.build_backends` entry places the missing atoms'
    coordinates -- "promod3" (the default, and the only one registered) is
    the real loop-closure search this app ships with; PDBFixer's own crude
    arc placement and the never-implemented MODELLER/PyRosetta backends
    were removed rather than kept as unreliable/unfinished options (see
    docs/DEVELOPMENT_NOTES.md).
    """
    if not HAVE_PDBFIXER:
        return RebuildResult(error="pdbfixer/openmm are not installed")
    if not targets:
        return RebuildResult(error="no gap selected")
    fixer, err = _fixer_from_universe(universe, source)
    if fixer is None:
        return RebuildResult(error=err)

    ident = _gap_identity_map(fixer)
    want = {tuple(t) for t in targets}
    keep = {ident[i]: fixer.missingResidues[ident[i]] for i in want if i in ident}
    if not keep:
        return RebuildResult(error="the selected gap was not found (already filled?)")
    specs = [GapSpec(chain=identity[0], anchor_before=identity[1],
                     anchor_after=identity[2], resnames=tuple(keep[key]))
             for identity, key in ident.items() if key in keep]

    return _dispatch_build(universe, source, specs, backend)


def _check_seam_bonds(universe, specs: List[GapSpec]) -> Optional[str]:
    """A backend can report success while leaving one of a gap's own two
    seams genuinely disconnected -- confirmed directly on a real,
    unusually long (47-residue) ProMod3 fill (7YMH chain A): ``CloseGaps``
    reported its own internal gap list empty (its own "closed" signal) while
    the anchor-before seam measured 4.55 Å, nowhere near a real peptide
    bond (~1.33 Å); the anchor-after seam, on the same fill, closed
    correctly. Root-caused since: ``CloseGaps`` routinely nudges the
    backbone of the residue(s) immediately flanking a gap by up to ~1 Å (in
    small cases) to make the closure geometrically achievable at all --
    ``gapfill_promod3.py``'s ``_close_one_gap`` now re-extracts ProMod3's
    own copy of those flanking residues instead of splicing the new
    residue against a stale, un-nudged anchor, which is what actually fixes
    this (see that module's docstring). Kept as a general, backend-
    agnostic safety net regardless -- a backend's own "gap closed"
    bookkeeping tracks structural completeness (every atom got
    coordinates), not bond-geometry correctness, so this checks the actual
    geometry once, centrally, for every backend, rather than trusting each
    one's own success signal.

    Only checked where both anchors exist (an internal gap) -- a terminal
    fill has only one seam and no second anchor to check against.
    """
    for spec in specs:
        if spec.anchor_before is None or spec.anchor_after is None:
            continue
        first = spec.anchor_before + 1
        last = spec.anchor_before + len(spec.resnames)
        for c_resid, n_resid in ((spec.anchor_before, first), (last, spec.anchor_after)):
            c = universe.select_atoms(f"chainID {spec.chain} and resid {c_resid} and name C")
            n = universe.select_atoms(f"chainID {spec.chain} and resid {n_resid} and name N")
            if c.n_atoms != 1 or n.n_atoms != 1:
                continue  # can't check this seam -- not this function's job to catch
            d = float(np.linalg.norm(c.positions[0] - n.positions[0]))
            if not (1.2 < d < 1.5):
                return (f"chain {spec.chain} residues {c_resid}/{n_resid}: "
                        f"{d:.2f} Å apart, not a real peptide bond (expected ~1.33 Å)")
    return None


def _dispatch_build(universe, source, specs: List[GapSpec], backend: str) -> RebuildResult:
    """Shared tail of every ``kind="gapfill"`` entry point once it has real
    ``GapSpec``s in hand: resolve the backend, check availability, build,
    verify, wrap the result -- used by both :func:`fill_gaps` (specs
    resolved via SEQRES-vs-modeled scanning) and :func:`fill_fusion_hole`
    (specs resolved via DBREF + an external reference sequence instead, see
    core/construct.py -- a fusion-excised hole is not representable in
    SEQRES terms at all, so it cannot go through this function's sibling's
    own detection step, only this shared dispatch tail).

    A build that reports success is still checked against the actual
    geometry it produced (:func:`_check_seam_bonds`) before being trusted --
    see that function's own docstring for the real case that motivated it.
    """
    bk = BB.get("gapfill", backend)
    if bk is None:
        return RebuildResult(error=f"unknown gap-fill backend {backend!r}")
    bk_ok, bk_reason = bk.available()
    if not bk_ok:
        return RebuildResult(error=f"gap-fill backend {backend!r} unavailable: {bk_reason}")
    try:
        universe2, n_atoms, sel, filled_res = bk.build(universe, source, specs)
    except Exception as exc:
        return RebuildResult(error=f"building residues failed: {exc}")
    bad_seam = _check_seam_bonds(universe2, specs)
    if bad_seam:
        return RebuildResult(error=f"{backend!r} reported success but left a broken "
                                    f"connection: {bad_seam}")
    return RebuildResult(universe=universe2, n_residues=len(filled_res),
                         n_atoms=n_atoms, filled_selection=sel,
                         filled_residues=filled_res)


def fill_fusion_hole(universe, hole, backend: str = "promod3") -> RebuildResult:
    """Build the native sequence a fusion/chimera construct excised, from a
    :class:`prothub.core.construct.FusionHole` (see that module -- DBREF
    arithmetic + an external reference sequence, not SEQRES). Bypasses
    :func:`fill_gaps`'s own SEQRES-vs-modeled detection entirely, since a
    fusion hole is not something SEQRES can represent (the excised
    residues were never part of the deposited construct), but shares its
    backend-dispatch tail via :func:`_dispatch_build`. Builds straight
    from the hole's own resolved resnames with no SEQRES step involved.
    """
    if not hole.resolved:
        return RebuildResult(error=f"no reference sequence resolved for chain {hole.chain} "
                                    f"{hole.anchor_before}-{hole.anchor_after} yet -- load the "
                                    "structure via 'Load from PDB ID...' or import a FASTA")
    if not hole.ready:
        return RebuildResult(error=f"chain {hole.chain} residues {hole.anchor_before} and "
                                    f"{hole.anchor_after} are not yet adjacent -- remove the "
                                    "fusion/construct sequence between them first")
    spec = GapSpec(chain=hole.chain, anchor_before=hole.anchor_before,
                   anchor_after=hole.anchor_after, resnames=hole.resnames)
    return _dispatch_build(universe, None, [spec], backend)


def _residue_keys(topology) -> set:
    """{(chainId, resid_int)} for every residue currently in the topology."""
    keys = set()
    for res in topology.residues():
        rid = _res_id(res)
        if rid is not None:
            keys.add((res.chain.id, rid))
    return keys


def _selection_for(res_keys) -> str:
    """MDAnalysis selection string covering the given (chainId, resid) residues."""
    by_chain = defaultdict(list)
    for chain, rid in res_keys:
        by_chain[chain].append(rid)
    parts = [f"(chainID {chain} and resid {' '.join(str(r) for r in sorted(rs))})"
             for chain, rs in sorted(by_chain.items()) if rs]
    return " or ".join(parts)
