"""Fetch a membrane preset's structure into the local preset pool, from
either of two sources -- never bundling a copy into ProtHub itself.

**Limonada** (limonada.univ-reims.fr) distributes real, MD-equilibrated
model membranes (PSF+PDB+CRD plus a short README, one reference paper per
entry) as a stable, unauthenticated per-entry ZIP. "Please cite the primary
source" is its own reuse norm, not a redistribution grant, and there is no
confirmed license extending to the deposited structure files themselves.

**The CHARMM-GUI biomembrane archive**
(charmm-gui.org/?doc=archive&lib=biomembrane) hosts the 18 realistic
membrane systems from Pogozheva et al. 2022 as a per-type ``.tar.gz`` of
full simulation input (topology) plus a separately-linked ``last.pdb`` (the
real equilibrated/production snapshot -- *not* the pre-equilibration
``step4_lipid``/``step5_assembly`` build stage some of these archives also
contain, which is why this fetches ``last.pdb`` specifically rather than
just unpacking the tarball). The archive page states its own two-paper
citation requirement directly; again, no explicit redistribution license.

Both: fetched on demand, straight from the original server, the same
"fetch, don't redistribute" convention :mod:`prothub.builds.charmm.toppar_download`
already uses for the CHARMM36 force field (see ``.gitignore``'s
``prothub/resources/membranes/`` entry) -- each user's own machine talks to
the original source directly, so ProtHub never redistributes anything.

Every source ships solvated/ionized and (for Limonada) off-center. Both are
stripped to water/ions (matching every other bundled preset's bare-lipid
convention -- solvate the embedded system afterward via the Waterbox panel)
via the same VMD ``atomselect``/``writepsf`` technique
:mod:`prothub.core.membrane_embed`'s ``trim_patch``/``embed`` already use,
then recentered to the canonical frame
:func:`prothub.core.membrane_embed.plan_embed` assumes (membrane normal
along +Z -- the near-universal convention in this field -- midplane through
the origin) before writing ``{preset.patch_dir}/patch.psf``/``.pdb``.

The CHARMM-GUI archive's tarball also bundles the *exact* CHARMM36 stream
files it used to build that system (``toppar/*.str``), which
:func:`_import_charmmgui_toppar_extras` copies into ProtHub's own parameter
pool as user drop-ins -- covering exotic chemistry (LPS/lipid-A, archaeal
lipids, ...) ProtHub's own separately-downloaded MacKerell pool may be
missing or behind, with no extra network request (same bytes already
fetched for the PSF). Limonada's package carries no such bundle, so this is
CHARMM-GUI-only.
"""
from __future__ import annotations

import io
import json
import re
import shutil
import tarfile
import tempfile
import warnings
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Tuple

from .mda_selections import ION_RESNAMES
from .membrane_embed import MembranePreset, write_selection

_CHARMMGUI_ARCHIVE_BASE = "https://charmm-gui.org/archive/biomembrane"

# Plain "not (water or resname ...)" is safe here (no "same residue as"
# wrapper needed): every water molecule and every ion is a single, uniform
# resname per residue in these systems, so no residue can ever be split
# between kept and dropped atoms by this condition.
_STRIP_SOLVENT_SELECTION = "not (water or resname " + " ".join(sorted(ION_RESNAMES)) + ")"


@dataclass
class MembraneDownloadResult:
    ok: bool
    n_atoms: int = 0
    resname_counts: dict = field(default_factory=dict)
    added_toppar_files: list = field(default_factory=list)
    error: str = ""
    log: str = ""


def charmmgui_archive_urls(archive_type: str) -> tuple:
    """(tar_gz_url, last_pdb_url) for a CHARMM-GUI biomembrane archive type
    (e.g. "G-IM", "MOM") -- both are separate downloads; ``last.pdb`` (the
    real equilibrated/production snapshot) is not bundled inside the
    tarball."""
    base = f"{_CHARMMGUI_ARCHIVE_BASE}/{archive_type}"
    return f"{base}/{archive_type}.tar.gz", f"{base}/last.pdb"


_BOX_A_RE = re.compile(r"\bA\s*=\s*([\d.]+)")
_BOX_B_RE = re.compile(r"\bB\s*=\s*([\d.]+)")


def _parse_box_ab(text: str) -> Optional[Tuple[float, float]]:
    """The in-plane periodic box size (A, B) from either source's own
    metadata text -- CHARMM-GUI's ``step3_size.str`` (``SET A = 79.79`` /
    ``SET B = 79.79`` as separate lines) or Limonada's ``.crd`` header
    comment (``A = B = 55.37;  C = 87.83`` shorthand for a square box).
    Independent regex searches for A's own value and B's own value, each
    falling back to the other when only one is directly present -- the
    shorthand form has no digits directly after "A =" (the next token is
    "B", not a number), so only the B search matches it, and the fallback
    recovers A from that. None if neither is found or parseable -- never
    raises; the caller (:func:`_strip_and_write`) treats a miss as "box
    size unknown", not an error."""
    try:
        a_match, b_match = _BOX_A_RE.search(text), _BOX_B_RE.search(text)
        a = float(a_match.group(1)) if a_match else None
        b = float(b_match.group(1)) if b_match else None
        if a is None:
            a = b
        if b is None:
            b = a
        if a and b and a > 0 and b > 0:
            return a, b
    except Exception:
        pass
    return None


def _strip_and_write(raw_psf: Path, raw_pdb: Path, preset: MembranePreset,
                     box_xy: Optional[Tuple[float, float]] = None) -> MembraneDownloadResult:
    """The shared tail both sources funnel into: strip water/ions, recenter
    to the canonical frame, write ``patch.psf``/``.pdb``. Needs VMD (for the
    strip step); never raises.

    ``box_xy``, when known (see :func:`_parse_box_ab`), is written alongside
    as ``{patch_dir}/box.json`` -- the patch's real periodic repeat length,
    read back by :func:`prothub.core.membrane_embed.preset_box_xy` to tile
    the patch precisely instead of falling back to its own bounding box."""
    with tempfile.TemporaryDirectory(prefix="prothub_membrane_dl_") as td:
        td = Path(td)
        stripped = write_selection(raw_psf, raw_pdb, _STRIP_SOLVENT_SELECTION, td / "stripped")
        if not stripped.ok:
            return MembraneDownloadResult(
                False, error=f"Could not strip water/ions: {stripped.error}", log=stripped.log)

        try:
            import MDAnalysis as mda
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                u = mda.Universe(str(stripped.psf_path), str(stripped.pdb_path))
            pos = u.atoms.positions.astype(float)
            center = (pos.max(axis=0) + pos.min(axis=0)) / 2.0
            u.atoms.positions = pos - center
            centered_pdb = td / "centered.pdb"
            u.atoms.write(str(centered_pdb))
        except Exception as exc:
            return MembraneDownloadResult(False, error=f"Could not recenter: {exc}")

        preset.patch_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(stripped.psf_path, preset.psf_path)
        shutil.copy2(centered_pdb, preset.pdb_path)
        if box_xy is not None:
            (preset.patch_dir / "box.json").write_text(
                json.dumps({"x": box_xy[0], "y": box_xy[1]}))

    return MembraneDownloadResult(True, n_atoms=stripped.n_atoms,
                                  resname_counts=stripped.resname_counts)


# --------------------------------------------------------------- Limonada

def import_zip_bytes(data: bytes, preset: MembranePreset) -> MembraneDownloadResult:
    """The network-free half: given an already-fetched Limonada entry ZIP's
    raw bytes, extract its PSF+PDB pair and hand off to
    :func:`_strip_and_write`. Separated from :func:`download_limonada_patch`
    so it's injectable in tests against a tiny synthetic zip, the same split
    :mod:`prothub.builds.charmm.toppar_download` uses between
    ``download_toppar`` (network) and ``extract_tarball`` (bytes in, files
    out). Never raises."""
    try:
        zf = zipfile.ZipFile(io.BytesIO(data))
    except Exception as exc:
        return MembraneDownloadResult(False, error=f"Not a valid zip: {exc}")

    psf_names = [n for n in zf.namelist() if n.lower().endswith(".psf")]
    pdb_names = [n for n in zf.namelist() if n.lower().endswith(".pdb")]
    if not psf_names or not pdb_names:
        return MembraneDownloadResult(
            False, error="The zip did not contain a .psf/.pdb pair "
                        f"(found: {zf.namelist()[:10]}).")

    # The .crd file's own header comment states the real periodic box size
    # (e.g. "A = B = 55.37;  C = 87.83") -- not otherwise used (the .psf/.pdb
    # pair already carries everything plan_embed/embed need), so a missing
    # or unparseable .crd just means box_xy stays unknown, not an error.
    box_xy = None
    crd_names = [n for n in zf.namelist() if n.lower().endswith(".crd")]
    if crd_names:
        try:
            box_xy = _parse_box_ab(zf.read(crd_names[0]).decode("utf-8", errors="ignore"))
        except Exception:
            box_xy = None

    with tempfile.TemporaryDirectory(prefix="prothub_limonada_") as td:
        td = Path(td)
        raw_psf, raw_pdb = td / "raw.psf", td / "raw.pdb"
        raw_psf.write_bytes(zf.read(psf_names[0]))
        raw_pdb.write_bytes(zf.read(pdb_names[0]))
        return _strip_and_write(raw_psf, raw_pdb, preset, box_xy=box_xy)


def download_limonada_patch(preset: MembranePreset) -> MembraneDownloadResult:
    """Fetch ``preset.download_url`` (a Limonada entry's ZIP) and hand its
    bytes to :func:`import_zip_bytes`. Never raises."""
    if not preset.download_url:
        return MembraneDownloadResult(False, error=f"'{preset.key}' has no download URL.")
    try:
        import requests
    except Exception as exc:
        return MembraneDownloadResult(False, error=f"requests unavailable: {exc}")

    try:
        resp = requests.get(preset.download_url, timeout=120)
        resp.raise_for_status()
        data = resp.content
    except Exception as exc:
        return MembraneDownloadResult(False, error=f"Download failed: {exc}")

    return import_zip_bytes(data, preset)


# ------------------------------------------------------- CHARMM-GUI archive

def _supersedes(data: bytes, old: Path) -> bool:
    """Whether a tarball stream file should replace the pool's same-named
    one: it must define every residue and patch the pool's file does, plus at
    least one more. CHARMM36 stream files are revised over time (the
    miscellaneous-lipid stream gained PAPE, PAPS and dozens of others), so a
    system built from a newer revision can use lipids an older pool copy
    lacks; a differently-scoped file that merely shares the name (fewer
    residues, or a different set) is left alone."""
    from ..builds.charmm import toppar as TP
    new_resi, new_pres = set(), set()
    for line in data.decode("utf-8", errors="ignore").splitlines():
        if (m := TP._RESI_RE.match(line)):
            new_resi.add(m.group(1).upper())
        elif (m := TP._PRES_RE.match(line)):
            new_pres.add(m.group(1).upper())
    old_resi, old_pres = TP._resis_and_pres_in(old)
    return bool(old_resi <= new_resi and old_pres <= new_pres
                and (new_resi - old_resi or new_pres - old_pres))


def _import_charmmgui_toppar_extras(tf: tarfile.TarFile, names: list) -> list:
    """Copy any ``toppar/*.str`` stream file from the tarball's own bundled
    force-field set into ProtHub's parameter pool as a user drop-in --
    skipping any basename the pool already covers unless the tarball's copy is a
    strict superset of it (see :func:`_supersedes`). CHARMM-GUI ships the *exact*
    stream files used to build this specific system (e.g.
    ``toppar_all36_lipid_lps.str`` for an LPS-containing outer membrane,
    ``toppar_all36_lipid_archaeal.str`` for the archaeal preset) alongside
    the topology in the same tarball already fetched for the PSF, no extra
    request -- guaranteeing parameter coverage for a system's chemistry even
    when ProtHub's own separately-downloaded MacKerell pool
    (:mod:`prothub.builds.charmm.toppar_download`) is missing or behind a
    less common stream (confirmed: ProtHub's own pool as of this session is
    missing ``archaeal``/``dag``/``hmmm``/``lnp``/``mycobacterial``/``tag``,
    all present in the CHARMM-GUI archive's own bundle). The base
    ``top_all36_*``/``par_all36_*`` files are deliberately skipped -- those
    are covered by :data:`prothub.builds.charmm.toppar._BASE_BASENAMES`
    already, from either source. Returns the basenames actually added; never
    raises (a copy failure is silently skipped, not fatal to the download)."""
    from ..builds.charmm import toppar as TP
    try:
        existing = {p.name: p for p in TP.topology_files()}
    except Exception:
        existing = {}
    added: List[str] = []
    for name in names:
        if not name.startswith("tarball/toppar/") or not name.endswith(".str"):
            continue
        basename = Path(name).name
        try:
            member = tf.extractfile(name)
            if member is None:
                continue
            data = member.read()
            old = existing.get(basename)
            if old is not None and not _supersedes(data, old):
                continue
            TP.USER_TOPPAR_DIR.mkdir(parents=True, exist_ok=True)
            (TP.USER_TOPPAR_DIR / basename).write_bytes(data)
            added.append(basename)
        except OSError:
            continue
    if added:
        TP.refresh()
    return added


def import_charmmgui_archive_bytes(tar_gz_data: bytes, last_pdb_data: bytes,
                                   preset: MembranePreset) -> MembraneDownloadResult:
    """The network-free half: given an already-fetched CHARMM-GUI archive
    tarball's raw bytes (for the topology -- ``step5_assembly.psf``, the
    full solvated/ionized system's PSF, unchanged through equilibration and
    production) and ``last.pdb``'s raw bytes (the real equilibrated/
    production coordinate snapshot -- matched atom-for-atom against that
    same PSF, confirmed by identical NATOM counts), extract and hand off to
    :func:`_strip_and_write`. Never raises."""
    try:
        tf = tarfile.open(fileobj=io.BytesIO(tar_gz_data), mode="r:gz")
    except Exception as exc:
        return MembraneDownloadResult(False, error=f"Not a valid tar.gz: {exc}")

    try:
        names = tf.getnames()
        psf_name = next((n for n in names if n.endswith("step5_assembly.psf")), None)
        if psf_name is None:
            return MembraneDownloadResult(
                False, error=f"tarball did not contain step5_assembly.psf (found: {names[:10]}).")
        psf_member = tf.extractfile(psf_name)
        if psf_member is None:
            return MembraneDownloadResult(False, error=f"could not read {psf_name} from the tarball.")
        psf_bytes = psf_member.read()

        # step3_size.str states the real packing-time box size numerically
        # (e.g. "SET A = 79.79" / "SET B = 79.79") -- the box a well-
        # equilibrated membrane's production run stays close to. Same
        # "missing/unparseable -> box_xy stays unknown, not an error" posture
        # as the Limonada .crd lookup above.
        box_xy = None
        size_name = next((n for n in names if n.endswith("step3_size.str")), None)
        if size_name is not None:
            size_member = tf.extractfile(size_name)
            if size_member is not None:
                try:
                    box_xy = _parse_box_ab(size_member.read().decode("utf-8", errors="ignore"))
                except Exception:
                    box_xy = None

        added_toppar = _import_charmmgui_toppar_extras(tf, names)
    finally:
        tf.close()

    with tempfile.TemporaryDirectory(prefix="prothub_charmmgui_archive_") as td:
        td = Path(td)
        raw_psf, raw_pdb = td / "raw.psf", td / "raw.pdb"
        raw_psf.write_bytes(psf_bytes)
        raw_pdb.write_bytes(last_pdb_data)
        res = _strip_and_write(raw_psf, raw_pdb, preset, box_xy=box_xy)
        res.added_toppar_files = added_toppar
        return res


def download_charmmgui_archive_patch(preset: MembranePreset) -> MembraneDownloadResult:
    """Fetch ``preset.charmmgui_archive_type``'s tarball + ``last.pdb`` and
    hand them to :func:`import_charmmgui_archive_bytes`. Never raises."""
    if not preset.charmmgui_archive_type:
        return MembraneDownloadResult(False, error=f"'{preset.key}' has no CHARMM-GUI archive type.")
    try:
        import requests
    except Exception as exc:
        return MembraneDownloadResult(False, error=f"requests unavailable: {exc}")

    tar_url, pdb_url = charmmgui_archive_urls(preset.charmmgui_archive_type)
    try:
        tar_resp = requests.get(tar_url, timeout=180)
        tar_resp.raise_for_status()
        pdb_resp = requests.get(pdb_url, timeout=120)
        pdb_resp.raise_for_status()
    except Exception as exc:
        return MembraneDownloadResult(False, error=f"Download failed: {exc}")

    return import_charmmgui_archive_bytes(tar_resp.content, pdb_resp.content, preset)


# ------------------------------------------------------------- dispatch

def source_urls(preset: MembranePreset) -> list:
    """The URL(s) :func:`download_patch` would fetch for ``preset``, without
    fetching them -- so the UI can show exactly where a click will send a
    request before it happens (see :meth:`MembranePreset.is_downloadable`).
    ``[]`` if the preset has no configured download source."""
    if preset.download_url:
        return [preset.download_url]
    if preset.charmmgui_archive_type:
        return list(charmmgui_archive_urls(preset.charmmgui_archive_type))
    return []


def download_patch(preset: MembranePreset) -> MembraneDownloadResult:
    """Fetch ``preset`` from whichever source it's configured for (see
    :meth:`prothub.core.membrane_embed.MembranePreset.is_downloadable`) --
    the one place that knows which of the two download functions above to
    call, so callers (the UI controller) don't need to. Never raises."""
    if preset.download_url:
        return download_limonada_patch(preset)
    if preset.charmmgui_archive_type:
        return download_charmmgui_archive_patch(preset)
    return MembraneDownloadResult(False, error=f"'{preset.key}' has no configured download source.")
