"""The topology pool, indexed by residue name, with a minimal-cover resolver.

Three layers, searched in order:

1. **Base** CHARMM36 set (protein/NA/carb/lipid/CGenFF + water/ions). Resolved
   from the downloaded MacKerell pool if present, else VMD's bundled copy.
2. **Downloaded** MacKerell ``toppar`` tree (``resources/toppar/charmm36`` —
   populated by :mod:`prothub.builds.charmm.toppar_download`): the full ``stream/`` set of
   lipid/carb/NA/cofactor topologies that CHARMM-GUI draws from.
3. **User drop-ins** (``resources/toppar/user`` and, for back-compat, loose
   files directly under ``resources/toppar``): custom ligand ``.str``/``.rtf``.

The full pool has hundreds of overlapping ``RESI`` definitions, so we never hand
psfgen *everything*. :func:`select_topologies` walks the pool in priority order
and returns the minimal set of files that covers a structure's residue names,
skipping any file that would only redefine already-covered residues (which is
what triggers psfgen "duplicate residue" errors).
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Set, Tuple

from prothub import settings

_RES_DIR = Path(__file__).resolve().parents[2] / "resources" / "toppar"
# populated by toppar_download; relocatable via the downloads_dir setting
# (prothub.settings.downloads_subdir), shared with rcsb_fetch's cache and the
# membrane-embedding presets.
CHARMM36_DIR = settings.downloads_subdir("toppar/charmm36", _RES_DIR / "charmm36")
USER_TOPPAR_DIR = _RES_DIR / "user"      # preferred user drop-in location
EXTRACTED_PARAMS_DIR = _RES_DIR / "extracted"  # cache for _ensure_extracted_param_file --
                                          # never alongside the source: it can live in a
                                          # read-only/system location (VMD's own bundled
                                          # toppar_water_ions_namd.str, in particular)

# VMD's bundled CHARMM36 topology dir — the fallback source of the base
# files. Not a single fixed path: VMD's own install location varies (a
# from-source/manual install typically lands at /usr/local, a conda-forge
# one at $CONDA_PREFIX/lib/vmd/...) -- see _vmd_top_dirs() below, which
# derives real candidates from wherever `vmd` actually resolves to.
_VMD_TOP_SUBPATH = ("plugins", "noarch", "tcl", "readcharmmtop1.2")

# Base topology basenames, protein first. Resolved from the downloaded pool when
# available (newer), else VMD's bundle. water+ions only ships with VMD (NAMD str).
_BASE_BASENAMES = [
    "top_all36_prot.rtf",
    "top_all36_na.rtf",
    "top_all36_carb.rtf",
    "top_all36_lipid.rtf",
    "top_all36_cgenff.rtf",
    "toppar_water_ions_namd.str",
]

_TOP_EXTS = (".rtf", ".str", ".top", ".inp")

# PDB residue/atom names -> CHARMM names that psfgen/autopsf alias internally.
# Used so the pre-flight residue check doesn't cry wolf on names it *can* handle.
RESNAME_ALIASES = {
    "HIS": "HSD", "HOH": "TIP3", "WAT": "TIP3", "H2O": "TIP3", "SOL": "TIP3",
    "TIP": "TIP3", "NA": "SOD", "CL": "CLA", "K": "POT", "CA": "CAL",
    "MG": "MG", "ZN": "ZN2", "CES": "CES", "RUB": "RUB", "BAR": "BAR",
    "CD": "CD2", "IOD": "CLA", "HEM": "HEME", "HEC": "HEME",
}


# ---------------------------------------------------------------------------
# pool discovery
# ---------------------------------------------------------------------------
def _vmd_top_dirs() -> List[Path]:
    """Candidate locations for VMD's own bundled CHARMM36 topology dir,
    derived from wherever the resolved `vmd` binary actually lives (its
    install prefix varies: /usr/local for a from-source/manual install,
    $CONDA_PREFIX for the conda-forge package) rather than one hardcoded
    path. Local import: psfbuilder already imports this module, so
    importing find_vmd at module level here would be circular."""
    from .psfbuilder import find_vmd
    dirs = []
    vmd = find_vmd()
    if vmd:
        # .../bin/vmd -> .../lib/vmd/<subpath> (the conda-forge/typical
        # Unix layout: bin/ and lib/ as siblings under one prefix)
        dirs.append(Path(vmd).resolve().parent.parent / "lib" / "vmd" / Path(*_VMD_TOP_SUBPATH))
    dirs.append(Path("/usr/local/lib/vmd", *_VMD_TOP_SUBPATH))
    return dirs


def _base_file(name: str) -> Path | None:
    """Locate a base topology file, preferring the downloaded pool over VMD."""
    for root in (CHARMM36_DIR, *_vmd_top_dirs()):
        p = root / name
        if p.exists():
            return p
    return None


def base_files() -> List[Path]:
    return [p for n in _BASE_BASENAMES if (p := _base_file(n))]


def stream_files() -> List[Path]:
    """The downloaded MacKerell stream tree (everything beyond the base files)."""
    if not CHARMM36_DIR.is_dir():
        return []
    # A user drop-in with the same basename replaces the downloaded stream
    # file, so the same residues are never defined twice.
    skip = {p.name for p in base_files()} | {p.name for p in user_files()}
    return sorted(p for p in CHARMM36_DIR.rglob("*")
                  if p.suffix.lower() in _TOP_EXTS and p.name not in skip)


def user_files() -> List[Path]:
    """User drop-in topologies: ``resources/toppar/user`` plus legacy loose files
    directly under ``resources/toppar`` (excluding the managed subdirs)."""
    out: List[Path] = []
    if USER_TOPPAR_DIR.is_dir():
        out += [p for p in sorted(USER_TOPPAR_DIR.rglob("*"))
                if p.suffix.lower() in _TOP_EXTS]
    if _RES_DIR.is_dir():
        out += [p for p in sorted(_RES_DIR.glob("*"))
                if p.suffix.lower() in _TOP_EXTS]
    return out


def topology_files() -> List[Path]:
    """The full pool in priority order: base, then downloaded streams, then user
    drop-ins (which get last say / can override)."""
    seen: set = set()
    ordered: List[Path] = []
    for p in base_files() + stream_files() + user_files():
        key = p.resolve()
        if key not in seen:
            seen.add(key)
            ordered.append(p)
    return ordered


def pool_status() -> Dict[str, object]:
    """Summary for the UI: whether the MacKerell pool is downloaded and its size."""
    downloaded = CHARMM36_DIR.is_dir() and any(CHARMM36_DIR.rglob("*.str"))
    return {
        "downloaded": downloaded,
        "charmm36_dir": CHARMM36_DIR,
        "n_stream_files": len(stream_files()),
        "n_user_files": len(user_files()),
        "n_residues": len(known_residues()),
    }


# ---------------------------------------------------------------------------
# indexing (cached by pool signature so download/import invalidates it)
# ---------------------------------------------------------------------------
_RESI_RE = re.compile(r"^\s*RESI\s+([^\s!]+)", re.IGNORECASE)
_PRES_RE = re.compile(r"^\s*PRES\s+([^\s!]+)", re.IGNORECASE)

_cache: Dict[str, object] = {}


def _signature() -> tuple:
    return tuple((str(p), p.stat().st_mtime) for p in topology_files())


def _resis_and_pres_in(path: Path) -> Tuple[Set[str], Set[str]]:
    """RESI and PRES names defined in ``path`` -- one read, one pass over its
    lines for both (not one of each): the pool can run to dozens of files,
    each read and re-regexed only once per name sought add up fast."""
    resis: Set[str] = set()
    press: Set[str] = set()
    try:
        for line in path.read_text(errors="ignore").splitlines():
            m = _RESI_RE.match(line)
            if m:
                resis.add(m.group(1).upper())
                continue
            m = _PRES_RE.match(line)
            if m:
                press.add(m.group(1).upper())
    except OSError:
        pass
    return resis, press


def _index() -> Dict[str, object]:
    """Build (and memoise) per-file RESI/PRES sets and residue->files maps."""
    sig = _signature()
    if _cache.get("sig") == sig:
        return _cache  # type: ignore[return-value]
    files = topology_files()
    per_file = [(f, *_resis_and_pres_in(f)) for f in files]
    res_map: Dict[str, List[Path]] = {}
    pres_map: Dict[str, List[Path]] = {}
    for f, resis, press in per_file:
        for r in resis:
            res_map.setdefault(r, []).append(f)
        for p in press:
            pres_map.setdefault(p, []).append(f)
    _cache.clear()
    _cache.update(sig=sig, per_file=per_file, res_map=res_map, pres_map=pres_map)
    return _cache


def refresh() -> None:
    """Force a rebuild of the index (call after downloading/importing files)."""
    _cache.clear()


def known_residues() -> Set[str]:
    """All RESI names defined across the pool (upper-cased)."""
    return set(_index()["res_map"])  # type: ignore[index]


def known_patches() -> Set[str]:
    """All PRES (patch) names defined across the pool (upper-cased)."""
    return set(_index()["pres_map"])  # type: ignore[index]


def files_for_residue(resname: str) -> List[Path]:
    ru = resname.upper()
    idx = _index()["res_map"]  # type: ignore[index]
    return list(idx.get(ru) or idx.get(RESNAME_ALIASES.get(ru, ru), []))


def files_for_patch(pres: str) -> List[Path]:
    return list(_index()["pres_map"].get(pres.upper(), []))  # type: ignore[index]


def topology_source(resname: str, resname_aliases: Dict[str, str] | None = None
                    ) -> Tuple[Path, str] | None:
    """The pool's RESI card text for ``resname`` (with its source file), so a
    user can eyeball which topology a ligand will match before generating a
    PSF. Returns None if the pool has no match. Prefers the last (highest-
    priority, i.e. most-specific/user) file when several define the residue.
    ``resname_aliases``: a user-confirmed truncated-PDB-name resolution (see
    find_truncation_candidates) resolves to the real name's own topology."""
    target = resname
    if resname_aliases and resname.upper() in resname_aliases:
        target = resname_aliases[resname.upper()]
    files = files_for_residue(target)
    if not files:
        return None
    path = files[-1]
    names = set(_canon(target))
    lines = path.read_text(errors="ignore").splitlines()
    start = next((i for i, line in enumerate(lines)
                 if (m := _RESI_RE.match(line)) and m.group(1).upper() in names), None)
    if start is None:
        return path, ""
    end = len(lines)
    for j in range(start + 1, len(lines)):
        if (_RESI_RE.match(lines[j]) or _PRES_RE.match(lines[j])
                or lines[j].strip().upper() == "END"):
            end = j
            break
    return path, "\n".join(lines[start:end]).rstrip()


def _canon(resname: str, resname_aliases: Dict[str, str] | None = None) -> Tuple[str, str]:
    ru = resname.upper()
    if resname_aliases and ru in resname_aliases:
        return ru, resname_aliases[ru].upper()
    return ru, RESNAME_ALIASES.get(ru, ru)


_ATOM_RE = re.compile(r"^\s*ATOM\s+\S", re.IGNORECASE)


def resi_atom_count(resi_name: str) -> int | None:
    """Number of ``ATOM`` cards in the pool's RESI block for ``resi_name``
    (highest-priority file that defines it), or ``None`` if the pool has no
    such RESI. Used to disambiguate PDB-truncated names by matching against
    the real atom count of the residue instance in the structure — e.g.
    ubiquinol's tail-length variants UQOL1..UQOL10 all truncate to "UQOL" in
    a PDB, but each is exactly 13 atoms (one isoprene unit) longer than the
    last, so the structure's own atom count picks out the right one."""
    files = list(_index()["res_map"].get(resi_name.upper(), []))  # type: ignore[index]
    if not files:
        return None
    ru = resi_name.upper()
    try:
        lines = files[-1].read_text(errors="ignore").splitlines()
    except OSError:
        return None
    start = next((i for i, line in enumerate(lines)
                 if (m := _RESI_RE.match(line)) and m.group(1).upper() == ru), None)
    if start is None:
        return None
    count = 0
    for line in lines[start + 1:]:
        if _RESI_RE.match(line) or _PRES_RE.match(line) or line.strip().upper() == "END":
            break
        if _ATOM_RE.match(line):
            count += 1
    return count


def closest_candidate_by_atom_count(candidates: List[str], n: int) -> str | None:
    """Of ``candidates`` (pool RESI names), the one whose declared atom count
    is nearest to ``n`` — or ``None`` if none of them have a known atom
    count. A convenience hint for the UI to surface as a suggested default
    when an *exact* match (see ``find_truncation_candidates``) isn't
    possible — e.g. a deprotonated/otherwise-modified residue instance that
    doesn't exactly match any pool variant's atom count. Never auto-applied:
    the caller must still get an explicit user pick before this becomes a
    ``resname_aliases`` entry — a near match can still be the wrong one
    (charge-mismatched), just less wrong to browse to first."""
    known = [(c, cnt) for c in candidates if (cnt := resi_atom_count(c)) is not None]
    if not known:
        return None
    return min(known, key=lambda t: abs(t[1] - n))[0]


def find_truncation_candidates(unmatched, atom_counts: Dict[str, int] | None = None
                               ) -> Dict[str, List[str]]:
    """For each name in ``unmatched`` (already come from a PDB, so at most 4
    characters), find pool ``RESI`` names that would truncate to it at PDB's
    4-character resName field width — the classic CHARMM36-lipid-in-a-PDB
    problem: cardiolipin's real names (``TOCL2``, ``TMCL1``, ...) are 5-6
    characters, so a PDB copy of a CHARMM-GUI structure can only ever show
    ``TOCL``/``TMCL`` — the writer that made it discarded the rest.

    ``atom_counts``: optional ``{short_name: atom_count}`` — the actual atom
    count of the residue instance(s) in the loaded structure (a caller should
    only supply one when every instance of that short name agrees; see
    ``main_window._detect_and_apply_resname_aliases``). When known, narrows
    the candidates to those whose own RESI atom count matches it exactly —
    e.g. ubiquinol's UQOL1..UQOL10 (38, 51, ..., 156 atoms) collapse to a
    single match once the real 129-atom instance is known, turning a 10-way
    ambiguity into an auto-resolve. Falls back to the unfiltered name-only
    list if nothing matches by count (e.g. missing hydrogens), so there's
    still something to offer the user rather than nothing at all.

    Returns ``{short_name: [full_name, ...]}`` for every short name with at
    least one candidate (sorted, so a caller can tell "exactly one" apart from
    "ambiguous, let the user pick" just from ``len(...)``); a short name with
    no candidates at all is omitted. Scans the whole pool (base + downloaded +
    user), not just user drop-ins — a plain "Download CHARMM36 toppar" already
    pulls in the same cardiolipin stream file, no custom import required.
    """
    res_map = _index()["res_map"]  # type: ignore[index]
    out: Dict[str, List[str]] = {}
    for short in unmatched:
        su = short.upper()
        if len(su) != 4:
            continue  # PDB truncation always leaves exactly 4 characters
        candidates = sorted(full for full in res_map if len(full) > 4 and full[:4] == su)
        if not candidates:
            continue
        n = (atom_counts or {}).get(su)
        if n is not None:
            by_count = [c for c in candidates if resi_atom_count(c) == n]
            if by_count:
                candidates = by_count
        out[su] = candidates
    return out


def check_residues(resnames, resname_aliases: Dict[str, str] | None = None
                   ) -> Tuple[List[str], List[str]]:
    """Split resnames into (matched, unmatched) accounting for known aliases."""
    known = known_residues()
    matched, unmatched = [], []
    for r in sorted(set(resnames)):
        ru, target = _canon(r, resname_aliases)
        (matched if (ru in known or target in known) else unmatched).append(r)
    return matched, unmatched


def select_topologies(resnames, extra_pres: Set[str] | None = None,
                      resname_aliases: Dict[str, str] | None = None
                      ) -> Tuple[List[Path], List[str]]:
    """Return (files, unmatched) — the minimal pool subset covering ``resnames``.

    Base files are always included (they carry the NTER/CTER/DISU patches); then
    stream/user files are added only when they contribute a residue not yet
    covered, so redundant files that would merely redefine base residues are
    dropped. ``extra_pres`` forces inclusion of any file defining those patch
    names (e.g. a metal patch that lives in a stream file). ``resname_aliases``
    (short PDB-truncated name -> real topology name, from a user-confirmed
    :func:`find_truncation_candidates` resolution) makes sure the file that
    actually defines the real name gets selected even though the structure
    itself only has the truncated name.
    """
    idx = _index()
    per_file = idx["per_file"]  # type: ignore[index]
    base = {p.resolve() for p in base_files()}

    needed: Set[str] = set()
    for r in resnames:
        needed.update(_canon(r, resname_aliases))

    chosen: List[Path] = []
    covered: Set[str] = set()

    # pass 1: base files always in.
    for f, resis, _press in per_file:
        if f.resolve() in base:
            chosen.append(f)
            covered |= resis
    # pass 2: streams/user that add a needed-but-uncovered residue, or a wanted patch.
    want_pres = {p.upper() for p in (extra_pres or set())}
    for f, resis, press in per_file:
        if f.resolve() in base:
            continue
        adds_res = (resis & needed) - covered
        adds_pres = press & want_pres
        if adds_res or adds_pres:
            chosen.append(f)
            covered |= resis
            want_pres -= press

    unmatched = sorted({r for r in resnames
                        if not (set(_canon(r, resname_aliases)) & covered)})
    return chosen, unmatched


# ---------------------------------------------------------------------------
# parameters (.prm) — the same downloaded pool already carries these; MacKerell's
# distribution bundles topology (.rtf) and parameter (.prm) files together. A
# .str stream file (lipid/carb/NA extras, or a user-imported CGenFF ligand)
# carries a `read rtf card` block AND its own `read para card` block, but for
# a CGenFF web-server export that second block is very often *present but
# empty*: every term is penalty=0.000, meaning the CGenFF server judged it
# identical to an existing base entry rather than generating a new one, so
# the export's own parameter block has section headers and no entries at
# all. Those terms still have to come from *somewhere*: they're the base
# CGenFF parameter set itself, matched "by analogy" — so any selected
# topology file from the user pool (i.e. a CGenFF import) always pulls in
# the base CGenFF pair too, on top of extracting whatever real entries its
# own stream block does contain.
# ---------------------------------------------------------------------------
_BASE_RTF_TO_PARAM = {
    "top_all36_prot.rtf": "par_all36m_prot.prm",
    "top_all36_na.rtf": "par_all36_na.prm",
    "top_all36_carb.rtf": "par_all36_carb.prm",
    "top_all36_lipid.rtf": "par_all36_lipid.prm",
    "top_all36_cgenff.rtf": "par_all36_cgenff.prm",
}
# always bundled alongside par_all36_cgenff.prm (CGenFF main+increments convention)
_CGENFF_INCREMENTS = "par_all36_cgenff_increments.prm"

_PARAM_BLOCK_RE = re.compile(
    r"^[ \t]*read\s+para\w*\s+card\b[^\n]*\n(.*?)^[ \t]*END[ \t]*$",
    re.IGNORECASE | re.MULTILINE | re.DOTALL,
)
_PARAM_SECTION_KEYWORDS = {
    "BONDS", "ANGLES", "DIHEDRALS", "IMPROPERS", "NONBONDED", "CMAP", "HBOND", "NBFIX", "END",
}


def _extract_param_section(stream_path: Path) -> str:
    """Best-effort extraction of a CHARMM stream file's own bundled
    ``read param card ... END`` block (its embedded parameters, distinct
    from the ``read rtf card ... END`` topology block earlier in the same
    file) — verbatim, so it can be saved as a standalone .prm. "" if the
    file has no such block at all (a pure-topology stream)."""
    try:
        text = stream_path.read_text(errors="replace")
    except OSError:
        return ""
    m = _PARAM_BLOCK_RE.search(text)
    return m.group(1).strip() if m else ""


def _has_param_entries(section_text: str) -> bool:
    """True if `section_text` (from _extract_param_section) has at least one
    real term line, not just section headers/comments — a CGenFF export's
    own parameter block is routinely present-but-empty (see module note
    above), and an all-header, no-data .prm would be actively misleading to
    surface as "this ligand's parameters", not just harmlessly redundant."""
    for line in section_text.splitlines():
        stripped = line.split("!", 1)[0].strip()
        if not stripped or stripped.startswith("*"):
            continue
        if stripped.upper() in _PARAM_SECTION_KEYWORDS:
            continue
        return True
    return False


def _extracted_param_path(stream_path: Path) -> Path:
    # Never alongside the source (see EXTRACTED_PARAMS_DIR) -- e.g.
    # toppar_water_ions_namd.str lives inside VMD's own install tree, which
    # ProtHub must never write into.
    return EXTRACTED_PARAMS_DIR / f"{stream_path.stem}.prm"


def _ensure_extracted_param_file(stream_path: Path) -> Path | None:
    """Get-or-create the standalone .prm derived from a stream file's own
    bundled parameter section, cached in EXTRACTED_PARAMS_DIR and
    regenerated if the source is edited/re-imported. None if that section
    has no real entries of its own (see _has_param_entries) — the common
    CGenFF case, handled instead by always including the base CGenFF pair
    for a user import (see select_parameters)."""
    section = _extract_param_section(stream_path)
    if not _has_param_entries(section):
        return None
    derived = _extracted_param_path(stream_path)
    try:
        if not derived.exists() or derived.stat().st_mtime < stream_path.stat().st_mtime:
            derived.parent.mkdir(parents=True, exist_ok=True)
            derived.write_text(
                f"* Parameters extracted from {stream_path.name}'s own `read param "
                "card` block by ProtHub, so NAMD can load them directly like any other "
                ".prm.\n* Auto-generated -- don't hand-edit; re-import the source "
                "file instead.\n*\n\n" + section + "\n"
            )
    except OSError:
        return None
    return derived


def _is_user_import(path: Path) -> bool:
    try:
        return path.resolve().is_relative_to(USER_TOPPAR_DIR.resolve())
    except OSError:
        return False


def parameter_files() -> List[Path]:
    """All .prm files across the pool (base + downloaded stream + user), for
    a pool-status count — mirrors topology_files(). Note VMD's own bundled
    topology set (the fallback when the CHARMM36 pool hasn't been downloaded)
    carries no .prm files at all — it exists only to support psfgen, which
    needs no parameters — so this is empty until the pool is downloaded."""
    seen: set = set()
    ordered: List[Path] = []
    for root in (CHARMM36_DIR, USER_TOPPAR_DIR):
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("*.prm")):
            key = p.resolve()
            if key not in seen:
                seen.add(key)
                ordered.append(p)
    return ordered


def select_parameters(resnames, extra_pres: Set[str] | None = None,
                      resname_aliases: Dict[str, str] | None = None
                      ) -> Tuple[List[Path], List[str]]:
    """Parameter (.prm) files needed to cover ``resnames``, mirroring
    :func:`select_topologies`: for each base .rtf topology file it selects,
    include the paired .prm; a .str/.top/.inp stream file's own bundled
    parameter block is extracted into a standalone .prm when it has real
    entries (see _ensure_extracted_param_file), and any such file from the
    user pool (a CGenFF import) also always pulls in the base CGenFF pair,
    since its "by analogy" terms live there even when its own block is empty.

    ``unmatched`` is *not* simply ``select_topologies``' own list: VMD ships
    its own minimal topology set as a fallback (so psfgen keeps working
    before the CHARMM36 pool is downloaded), but that fallback carries no
    ``.prm`` files at all — so a residue can have topology coverage (a PSF
    can be built) while still having *no* parameter coverage (NAMD can't run)
    if the pool has never been downloaded. In that case every residue is
    reported unmatched here, even ones ``select_topologies`` considers fine.
    """
    tops, top_unmatched = select_topologies(resnames, extra_pres=extra_pres,
                                            resname_aliases=resname_aliases)
    if not CHARMM36_DIR.is_dir():
        return [], sorted(set(resnames))

    chosen: List[Path] = []
    seen: set = set()

    def _add(p: Path | None) -> None:
        if p is not None and p.resolve() not in seen:
            seen.add(p.resolve())
            chosen.append(p)

    for t in tops:
        if t.suffix.lower() != ".rtf":
            # .str/.top/.inp: extract its own bundled parameter block if it
            # has real entries (a high-penalty CGenFF term the web server
            # had to generate fresh, or a hand-maintained MacKerell stream).
            extracted = _ensure_extracted_param_file(t)
            if extracted is not None:
                _add(extracted)
            # A user-pool file (CGenFF import) also always needs the base
            # CGenFF pair: its low-penalty "by analogy" terms are matched to
            # *that* file's entries, not duplicated into its own (often
            # empty) parameter block — see the module note above.
            if _is_user_import(t):
                _add(_base_file("par_all36_cgenff.prm"))
                _add(_base_file(_CGENFF_INCREMENTS))
            continue
        prm_name = _BASE_RTF_TO_PARAM.get(t.name)
        if prm_name is None:
            continue
        _add(_base_file(prm_name))
        if prm_name == "par_all36_cgenff.prm":
            _add(_base_file(_CGENFF_INCREMENTS))

    return chosen, top_unmatched
