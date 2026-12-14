"""Acquire a structure directly from the RCSB PDB, plus enough SIFTS-derived
UniProt alignment to later resolve a fusion-excised loop's native sequence
(see :mod:`prothub.core.construct` and ``docs/DEVELOPMENT_NOTES.md``'s Phase 6).

Two independent things are fetched together per entry and cached under
``CACHE_DIR/<PDB_ID>/`` -- by default ``~/.config/prothub/rcsb_cache/``, never
under ``prothub/resources/``, same posture :mod:`prothub.core.hpc_cluster`
already takes for cluster targets: this is fetched, per-user runtime data, not
app source. Relocatable via the ``downloads_dir`` setting
(:func:`prothub.settings.downloads_subdir`), shared with the CHARMM36 toppar
pool and membrane-embedding presets so one setting moves everything ProtHub
fetches from the internet.

* The coordinate file itself -- legacy PDB format when RCSB still serves one,
  mmCIF otherwise (a very new or unusually large deposition can be mmCIF-only).
* RCSB's Data API polymer-entity metadata: ``rcsb_polymer_entity_align``, the
  SIFTS-derived residue-level UniProt alignment. This is a structured
  equivalent of legacy ``DBREF`` that also works for mmCIF-only entries with
  no legacy ``DBREF`` at all, plus each referenced UniProt accession's actual
  reference sequence. ``rcsb_polymer_entity_align`` gives ranges into the
  reference sequence (``ref_beg_seq_id``/``length``), never the sequence
  itself, so resolving an actual reference identity needs one further call
  to UniProt's own REST API per accession.
* Per chain instance, ``auth_to_entity_poly_seq_mapping`` -- RCSB's own
  entity-sequence-position to author-seqid table. The alignment above is
  entity-indexed; this is what turns an entity-indexed span back into the
  author residue numbers a loaded structure actually carries, without
  re-deriving a SEQRES/modeled alignment (see
  :func:`prothub.core.construct.sifts_unaligned_runs`).

RCSB entries are immutable once deposited, so the cache needs no
mtime/hash staleness check -- existence is enough. A cached entry is
re-fetched only on an explicit ``force=True`` or when it was written by an
older version whose metadata lacked a field now expected (``_CACHE_SCHEMA``).

Network access happens only when the user asks (the "Load from PDB ID..."
action); everything is guarded and returns a structured result instead of
raising -- same convention as builds/charmm/toppar_download.py. The JSON
parsing itself is kept pure and separate from the live ``requests`` calls
(mirroring toppar_download.py's own ``latest_tarball_name(page_html=...)``
shape) so it can be tested against a real captured response with no network
involved.
"""
from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from prothub import settings

CACHE_DIR = settings.downloads_subdir(
    "rcsb_cache", Path.home() / ".config" / "prothub" / "rcsb_cache")

# Bump when the cached metadata gains a field the parsers now expect. A
# cache written by an older version is treated as a miss and re-fetched --
# RCSB entries are immutable, but our record of them is not. (2: added the
# per-instance ``auth_to_entity_poly_seq_mapping``.)
_CACHE_SCHEMA = 2

ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{id}"
ENTITY_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{id}/{entity_id}"
INSTANCE_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity_instance/{id}/{asym_id}"
COORD_URL = "https://files.rcsb.org/download/{id}.{ext}"
UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"

_ID_RE = re.compile(r"^[0-9A-Za-z]{4}$")


@dataclass
class AlignedRegion:
    entity_beg_seq_id: int
    ref_beg_seq_id: int
    length: int


@dataclass
class EntityAlignment:
    database: str
    accession: str
    regions: List[AlignedRegion] = field(default_factory=list)


@dataclass
class EntityInfo:
    entity_id: str
    auth_chains: List[str] = field(default_factory=list)
    alignments: List[EntityAlignment] = field(default_factory=list)
    # {auth_chain: auth_to_entity_poly_seq_mapping} -- RCSB's own residue-level
    # bridge from entity-sequence position (1-based, = list index + 1) to author
    # seqid, per chain instance. Empty when the instance endpoint wasn't fetched
    # or carried no mapping. construct.sifts_unaligned_runs() uses it to turn
    # SIFTS alignment gaps (entity-indexed) into author-numbered residue runs
    # without re-deriving a SEQRES/modeled alignment.
    auth_seq_map: Dict[str, List[str]] = field(default_factory=dict)


@dataclass
class ReferenceSequence:
    database: str
    sequence: str
    description: str = ""


@dataclass
class FetchResult:
    ok: bool
    pdb_id: str = ""
    coord_path: Optional[Path] = None
    metadata_path: Optional[Path] = None
    entities: List[EntityInfo] = field(default_factory=list)
    reference_sequences: Dict[str, ReferenceSequence] = field(default_factory=dict)
    from_cache: bool = False
    warnings: List[str] = field(default_factory=list)
    error: str = ""


def normalize_id(pdb_id: str) -> str:
    return pdb_id.strip().upper()


def is_valid_id(pdb_id: str) -> bool:
    return bool(_ID_RE.match(pdb_id))


def _cache_dir(pdb_id: str) -> Path:
    return CACHE_DIR / pdb_id


# ---------------------------------------------------------------------------
# pure parsing (no network) -- testable against a real captured response
# ---------------------------------------------------------------------------

def parse_entity_json(entity_id: str, data: dict) -> Tuple[EntityInfo, List[str]]:
    """One polymer_entity API response -> (:class:`EntityInfo`, warnings).

    Never raises: a malformed ``aligned_regions`` entry is skipped and
    warned about rather than sinking the whole fetch, since one bad
    alignment shouldn't cost the caller every other entity's data.
    """
    warnings: List[str] = []
    auth_chains = [c.strip() for c in
                   (data.get("entity_poly", {}).get("pdbx_strand_id") or "").split(",") if c.strip()]
    alignments: List[EntityAlignment] = []
    for align in (data.get("rcsb_polymer_entity_align") or []):
        accession = align.get("reference_database_accession")
        database = align.get("reference_database_name", "")
        if not accession:
            continue
        regions: List[AlignedRegion] = []
        for r in align.get("aligned_regions") or []:
            try:
                regions.append(AlignedRegion(entity_beg_seq_id=int(r["entity_beg_seq_id"]),
                                              ref_beg_seq_id=int(r["ref_beg_seq_id"]),
                                              length=int(r["length"])))
            except (KeyError, TypeError, ValueError) as exc:
                warnings.append(f"entity {entity_id}, {accession}: skipped a malformed "
                                 f"aligned region ({exc}).")
        alignments.append(EntityAlignment(database=database, accession=accession, regions=regions))
    return EntityInfo(entity_id=str(entity_id), auth_chains=auth_chains, alignments=alignments), warnings


def parse_instance_json(data: dict) -> Tuple[str, List[str], List[str]]:
    """One polymer_entity_instance API response -> ``(auth_chain, mapping,
    warnings)``, where ``mapping[i]`` is the author seqid string for entity-
    sequence position ``i + 1``.

    Never raises: a response with no mapping (some instances carry none)
    returns an empty list and a warning rather than sinking the fetch.
    """
    warnings: List[str] = []
    ids = data.get("rcsb_polymer_entity_instance_container_identifiers", {}) or {}
    auth_chain = str(ids.get("auth_asym_id") or ids.get("asym_id") or "").strip()
    raw = ids.get("auth_to_entity_poly_seq_mapping") or []
    mapping = [str(v).strip() for v in raw]
    if not mapping:
        warnings.append(f"instance {auth_chain or '?'}: no auth_to_entity_poly_seq_mapping.")
    return auth_chain, mapping, warnings


def parse_fasta(text: str) -> Tuple[str, str]:
    """A single-record FASTA body -> (sequence, description). Only the first
    record is read -- every reference-sequence endpoint used here returns
    exactly one."""
    lines = text.strip().splitlines()
    if not lines:
        return "", ""
    description = lines[0][1:].strip() if lines[0].startswith(">") else ""
    sequence = "".join(l.strip() for l in lines[1:] if not l.startswith(">"))
    return sequence, description


def result_to_json(result: FetchResult) -> dict:
    return {
        "schema": _CACHE_SCHEMA,
        "pdb_id": result.pdb_id,
        "entities": [
            {
                "entity_id": e.entity_id,
                "auth_chains": e.auth_chains,
                "alignments": [
                    {"database": a.database, "accession": a.accession,
                     "regions": [asdict(r) for r in a.regions]}
                    for a in e.alignments
                ],
                "auth_seq_map": e.auth_seq_map,
            }
            for e in result.entities
        ],
        "reference_sequences": {acc: asdict(ref) for acc, ref in result.reference_sequences.items()},
    }


def result_from_json(pdb_id: str, coord_path: Path, metadata_path: Path, raw: dict) -> FetchResult:
    entities = [
        EntityInfo(
            entity_id=e["entity_id"], auth_chains=e.get("auth_chains", []),
            alignments=[
                EntityAlignment(database=a["database"], accession=a["accession"],
                                 regions=[AlignedRegion(**r) for r in a.get("regions", [])])
                for a in e.get("alignments", [])
            ],
            auth_seq_map={k: list(v) for k, v in (e.get("auth_seq_map") or {}).items()},
        )
        for e in raw.get("entities", [])
    ]
    reference_sequences = {acc: ReferenceSequence(**data)
                            for acc, data in raw.get("reference_sequences", {}).items()}
    return FetchResult(ok=True, pdb_id=pdb_id, coord_path=coord_path, metadata_path=metadata_path,
                        entities=entities, reference_sequences=reference_sequences, from_cache=True)


# ---------------------------------------------------------------------------
# cache + live fetch
# ---------------------------------------------------------------------------

def cached_entry(pdb_id: str) -> Optional[FetchResult]:
    """Already-fetched result for ``pdb_id``, or ``None`` if nothing usable
    is cached -- never raises, a corrupt cache entry is treated the same as
    a missing one (the next :func:`fetch_entry` call re-fetches it)."""
    pdb_id = normalize_id(pdb_id)
    d = _cache_dir(pdb_id)
    metadata_path = d / f"{pdb_id}.rcsb.json"
    if not metadata_path.exists():
        return None
    coord_path = next((p for p in (d / f"{pdb_id}.pdb", d / f"{pdb_id}.cif") if p.exists()), None)
    if coord_path is None:
        return None
    try:
        raw = json.loads(metadata_path.read_text())
        if raw.get("schema") != _CACHE_SCHEMA:
            return None      # written by an older version -- re-fetch for the new fields
        return result_from_json(pdb_id, coord_path, metadata_path, raw)
    except (OSError, json.JSONDecodeError, KeyError, TypeError):
        return None


def cached_entry_for_source(path) -> Optional[FetchResult]:
    """Whichever cached RCSB fetch owns ``path``, if any -- i.e. ``path``
    lives directly under ``CACHE_DIR/<PDB_ID>/`` as that entry's own
    coordinate file. Lets a caller holding only a ``Component.source`` path
    (no separately tracked PDB ID -- Component carries none) find its RCSB
    metadata, for a structure that was loaded via "Load from PDB ID..."
    rather than a local file. Never raises; ``None`` for a local file, a
    stale/moved cache entry, or an unreadable one."""
    try:
        path = Path(path).resolve()
        cache_root = CACHE_DIR.resolve()
    except OSError:
        return None
    if cache_root not in path.parents:
        return None
    result = cached_entry(path.parent.name)
    if result is None or result.coord_path is None:
        return None
    if result.coord_path.resolve() != path:
        return None
    return result


def _fetch_coordinates(requests_mod, pdb_id: str) -> Tuple[Optional[Path], str]:
    d = _cache_dir(pdb_id)
    d.mkdir(parents=True, exist_ok=True)
    for ext in ("pdb", "cif"):
        try:
            resp = requests_mod.get(COORD_URL.format(id=pdb_id, ext=ext), timeout=60)
        except Exception as exc:
            return None, f"coordinate download failed: {exc}"
        if resp.status_code == 404:
            continue
        try:
            resp.raise_for_status()
        except Exception as exc:
            return None, f"coordinate download failed: {exc}"
        path = d / f"{pdb_id}.{ext}"
        path.write_bytes(resp.content)
        return path, ""
    return None, f"no PDB or mmCIF coordinate file found on RCSB for {pdb_id!r}."


def fetch_entry(pdb_id: str, force: bool = False) -> FetchResult:
    """Fetch ``pdb_id``'s coordinate file + RCSB polymer-entity alignment
    metadata, caching both under :data:`CACHE_DIR`. Returns the cached copy
    unmodified when one already exists and ``force`` is False.
    """
    pdb_id = normalize_id(pdb_id)
    if not is_valid_id(pdb_id):
        return FetchResult(ok=False, pdb_id=pdb_id,
                            error=f"{pdb_id!r} is not a 4-character PDB ID.")

    if not force:
        cached = cached_entry(pdb_id)
        if cached is not None:
            return cached

    try:
        import requests
    except Exception as exc:  # pragma: no cover
        return FetchResult(ok=False, pdb_id=pdb_id, error=f"requests unavailable: {exc}")

    try:
        entry_resp = requests.get(ENTRY_URL.format(id=pdb_id), timeout=20)
        if entry_resp.status_code == 404:
            return FetchResult(ok=False, pdb_id=pdb_id, error=f"No RCSB entry {pdb_id!r}.")
        entry_resp.raise_for_status()
        entry = entry_resp.json()
    except Exception as exc:
        return FetchResult(ok=False, pdb_id=pdb_id, error=f"entry lookup failed: {exc}")

    entity_ids = entry.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])

    warnings: List[str] = []
    entities: List[EntityInfo] = []
    accessions_needed: Dict[str, str] = {}  # accession -> database name
    for entity_id in entity_ids:
        try:
            resp = requests.get(ENTITY_URL.format(id=pdb_id, entity_id=entity_id), timeout=20)
            resp.raise_for_status()
            data = resp.json()
        except Exception as exc:
            warnings.append(f"entity {entity_id}: lookup failed ({exc}).")
            continue
        info, entity_warnings = parse_entity_json(entity_id, data)
        warnings.extend(entity_warnings)
        # The instance endpoint is keyed by label asym_id, not the author
        # strand id -- they coincide for most X-ray entries but not all.
        container = data.get("rcsb_polymer_entity_container_identifiers", {}) or {}
        asym_ids = [str(a).strip() for a in (container.get("asym_ids") or []) if str(a).strip()]
        for asym_id in (asym_ids or info.auth_chains):
            try:
                iresp = requests.get(INSTANCE_URL.format(id=pdb_id, asym_id=asym_id), timeout=20)
                iresp.raise_for_status()
                chain_id, mapping, iwarn = parse_instance_json(iresp.json())
            except Exception as exc:
                warnings.append(f"entity {entity_id} instance {asym_id}: lookup failed ({exc}).")
                continue
            warnings.extend(iwarn)
            if mapping:
                info.auth_seq_map[chain_id or asym_id] = mapping
        entities.append(info)
        for a in info.alignments:
            accessions_needed.setdefault(a.accession, a.database)

    reference_sequences: Dict[str, ReferenceSequence] = {}
    for accession, database in accessions_needed.items():
        if database != "UniProt":
            warnings.append(f"{accession}: reference-sequence lookup only supports UniProt "
                             f"(got {database!r}) -- alignment ranges cached, sequence not resolved.")
            continue
        try:
            fresp = requests.get(UNIPROT_FASTA_URL.format(accession=accession), timeout=20)
            fresp.raise_for_status()
            sequence, description = parse_fasta(fresp.text)
            if not sequence:
                raise ValueError("empty FASTA body")
            reference_sequences[accession] = ReferenceSequence(
                database=database, sequence=sequence, description=description)
        except Exception as exc:
            warnings.append(f"{accession}: reference-sequence fetch failed ({exc}).")

    coord_path, coord_error = _fetch_coordinates(requests, pdb_id)
    if coord_path is None:
        return FetchResult(ok=False, pdb_id=pdb_id, error=coord_error, warnings=warnings)

    metadata_path = _cache_dir(pdb_id) / f"{pdb_id}.rcsb.json"
    result = FetchResult(ok=True, pdb_id=pdb_id, coord_path=coord_path, metadata_path=metadata_path,
                          entities=entities, reference_sequences=reference_sequences, warnings=warnings)
    try:
        metadata_path.write_text(json.dumps(result_to_json(result), indent=2))
    except OSError as exc:
        result.warnings.append(f"could not write metadata cache: {exc}")
    return result
