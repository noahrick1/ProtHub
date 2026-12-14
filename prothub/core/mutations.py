"""Detect and revert RCSB-deposited engineered point mutations (SEQADV).

Crystallization/expression constructs often carry deliberate point mutations
relative to the wildtype sequence; the PDB header records each one as a
``SEQADV`` line — the residue actually present (``resName``/``chainID``/
``seqNum``) plus, when the conflict comment reads ``ENGINEERED MUTATION``,
the wildtype residue from the reference database entry (``dbRes``). That is
already the wildtype identity for the position — no UniProt/network lookup
needed.

This needs the *original* PDB (``SEQADV`` lives in the header, which our
``clean_pdb`` strips and MDAnalysis doesn't retain), so it runs from
``Component.source`` — same constraint as :mod:`prothub.core.rebuild`'s
``SEQRES`` handling.

Reverting uses PDBFixer's own ``applyMutations()`` API, which keeps backbone
atoms and deletes the side chain of the named residue; ``findMissingAtoms()``/
``addMissingAtoms()`` then rebuilds it as the wildtype residue — the same
"keep backbone, rebuild side chain" trick VMD's Mutator plugin uses. Mirrors
:mod:`prothub.core.rebuild`'s ``_apply_fill`` serialize/clean/rebuild sequence.

Only the reverted residues' own atoms come from PDBFixer's output --
:func:`prothub.core.residue_splice.splice_residues` grafts them into the
original universe rather than accepting PDBFixer's own reconstruction of
the whole structure, so everything PDBFixer's PDB round trip can't
represent (altLocs, icodes, ...) survives for every residue that wasn't
reverted.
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

import MDAnalysis as mda

try:
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer
    HAVE_PDBFIXER = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_PDBFIXER = False


@dataclass
class EngineeredMutation:
    chain: str
    resid: int
    mutant_resname: str      # SEQADV resName -- residue in the deposited structure
    wildtype_resname: str    # SEQADV dbRes -- residue in the reference database
    database: str = ""
    db_accession: str = ""
    conflict: str = ""       # raw comment text, e.g. "ENGINEERED MUTATION"
    include: bool = True
    revertible: bool = True
    note: str = ""           # why not revertible, or a warning

    @property
    def identity(self) -> Tuple[str, int]:
        return (self.chain, self.resid)

    def label(self) -> str:
        chain_part = f"{self.chain}/" if self.chain else ""
        base = f"{chain_part}{self.resid} {self.mutant_resname} → {self.wildtype_resname}"
        return f"{base} — {self.note}" if self.note else base


@dataclass
class MutationScanResult:
    mutations: List[EngineeredMutation] = field(default_factory=list)
    error: Optional[str] = None

    @property
    def ok(self) -> bool:
        return self.error is None


@dataclass
class RevertResult:
    universe: Optional[mda.Universe] = None
    reverted: List[Tuple[str, int]] = field(default_factory=list)
    n_atoms: int = 0
    selection: str = ""      # MDAnalysis selection of touched residues
    error: Optional[str] = None

    @property
    def ok(self) -> bool:
        return self.error is None


def _residue_lookup(u) -> Dict[Tuple[str, int], str]:
    """{(chain, resid): resname} -- one entry per residue, from vectorised
    per-atom columns with safe fallbacks (mirrors disulfides.py's _atom_view)."""
    ats = u.atoms
    n = len(ats)

    def col(attr, default):
        try:
            return list(getattr(ats, attr))
        except Exception:
            return [default] * n

    resid = [int(x) for x in col("resids", 0)]
    resname = [str(x).upper() for x in col("resnames", "")]
    chain = [str(x).strip() for x in col("chainIDs", "")]
    out: Dict[Tuple[str, int], str] = {}
    for i in range(n):
        out.setdefault((chain[i], resid[i]), resname[i])
    return out


def _parse_seqadv_line(line: str) -> Optional[dict]:
    try:
        resname = line[12:15].strip().upper()
        chain = line[16].strip()
        seqnum_s = line[18:22].strip()
        if not resname or not seqnum_s:
            return None
        resid = int(seqnum_s)
        database = line[24:28].strip()
        dbacc = line[29:38].strip()
        dbres = line[39:42].strip().upper()
        conflict = line[49:].strip()
    except (ValueError, IndexError):
        return None
    return dict(chain=chain, resid=resid, resname=resname, database=database,
                dbacc=dbacc, dbres=dbres, conflict=conflict)


def detect_mutations(universe, source) -> MutationScanResult:
    """Scan ``source``'s SEQADV records for engineered mutations, cross-checked
    against ``universe``'s current residues."""
    if source is None:
        return MutationScanResult(
            error="this structure has no source file (mutation scan needs "
                  "the original PDB with SEQADV)")
    source = Path(source)
    if not source.exists():
        return MutationScanResult(error=f"source file not found: {source}")

    try:
        lines = [l for l in source.read_text().splitlines() if l.startswith("SEQADV")]
    except Exception as exc:
        return MutationScanResult(error=f"could not read {source.name}: {exc}")

    lookup = _residue_lookup(universe)
    out: List[EngineeredMutation] = []
    for line in lines:
        rec = _parse_seqadv_line(line)
        if rec is None:
            continue
        if "ENGINEERED MUTATION" not in rec["conflict"].upper():
            continue
        if not rec["dbres"]:
            continue
        m = EngineeredMutation(
            chain=rec["chain"], resid=rec["resid"],
            mutant_resname=rec["resname"], wildtype_resname=rec["dbres"],
            database=rec["database"], db_accession=rec["dbacc"],
            conflict=rec["conflict"])
        actual = lookup.get((m.chain, m.resid))
        if actual is None:
            m.revertible = False
            m.include = False
            m.note = "residue not present in the current structure (unmodelled — fill gaps first?)"
        elif actual == m.wildtype_resname:
            m.revertible = False
            m.include = False
            m.note = "already reverted to wildtype"
        elif actual != m.mutant_resname:
            m.revertible = False
            m.include = False
            m.note = f"structure has {actual} here, SEQADV expected {m.mutant_resname} — verify before reverting"
        out.append(m)

    out.sort(key=lambda m: (m.chain, m.resid))
    return MutationScanResult(mutations=out)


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


def _selection_for(res_keys) -> str:
    """MDAnalysis selection string covering the given (chainId, resid) residues."""
    by_chain = defaultdict(list)
    for chain, rid in res_keys:
        by_chain[chain].append(rid)
    parts = [f"(chainID {chain} and resid {' '.join(str(r) for r in sorted(rs))})"
             for chain, rs in sorted(by_chain.items()) if rs]
    return " or ".join(parts)


def revert_mutations(universe, source, targets) -> RevertResult:
    """Revert the mutations identified by ``targets`` (a list of ``(chain,
    resid)`` identities from a prior scan) on ``universe``.

    Re-resolves the identities against the *current* universe (so a partial
    revert followed by another revert call stays correct without a staleness
    guard, same as :func:`prothub.core.rebuild.fill_gaps`).
    """
    if not HAVE_PDBFIXER:
        return RevertResult(error="pdbfixer/openmm are not installed")
    if not targets:
        return RevertResult(error="no mutation selected")

    scan = detect_mutations(universe, source)
    if not scan.ok:
        return RevertResult(error=scan.error)

    ident_map = {m.identity: m for m in scan.mutations}
    want = {tuple(t) for t in targets}
    chosen = [ident_map[t] for t in want if t in ident_map and ident_map[t].revertible]
    if not chosen:
        return RevertResult(error="selected mutation(s) not found or not "
                                   "revertible (already reverted?)")

    by_chain: Dict[str, List[str]] = defaultdict(list)
    for m in chosen:
        by_chain[m.chain].append(f"{m.mutant_resname}-{m.resid}-{m.wildtype_resname}")

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fd, tmp = tempfile.mkstemp(suffix=".pdb")
            os.close(fd)
            try:
                from .io_pdb import universe_to_pdb_string
                Path(tmp).write_text(universe_to_pdb_string(universe))
                fixer = PDBFixer(filename=tmp)
            finally:
                os.unlink(tmp)
            for chain_id, muts in by_chain.items():
                fixer.applyMutations(muts, chain_id)
            fixer.findMissingResidues()
            fixer.missingResidues = {}    # don't pull in unrelated pre-existing gaps
            fixer.findMissingAtoms()
            n_before = fixer.topology.getNumAtoms()
            fixer.addMissingAtoms()
            n_after = fixer.topology.getNumAtoms()
            buf = io.StringIO()
            PDBFile.writeFile(fixer.topology, fixer.positions, buf, keepIds=True)
    except Exception as exc:
        return RevertResult(error=f"reverting mutation(s) failed: {exc}")

    from .io_pdb import clean_pdb
    rebuilt = _universe_from_pdb_text(clean_pdb(buf.getvalue()))
    reverted = [m.identity for m in chosen]
    from .residue_splice import splice_residues
    try:
        new_universe = splice_residues(universe, rebuilt, set(reverted))
    except ValueError as exc:
        return RevertResult(error=f"reverting mutation(s) failed: {exc}")
    return RevertResult(universe=new_universe, reverted=reverted,
                         n_atoms=n_after - n_before,
                         selection=_selection_for(reverted))
