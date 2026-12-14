"""Fetch the MacKerell CHARMM36 ``toppar`` distribution into the local pool.

CHARMM-GUI's membrane/ligand topologies are just the CHARMM36 ``toppar`` set,
which the MacKerell lab publishes as a single login-free, licensed tarball. We
grab the newest ``toppar_c36_*.tgz``, extract only the topology-bearing files
(base ``top_all36_*`` / ``par_all36_*`` and the ``stream/`` lipid/carb/NA/cofactor
files), and drop them under ``resources/toppar/charmm36`` for
:mod:`prothub.builds.charmm.toppar` to index. Bulk-metal surface models, Drude/CHEQ/GBSW
variants and constant-pH duplicates are skipped so the pool stays clean.

Network access happens only when the user asks; everything is guarded and
returns a structured result instead of raising.
"""
from __future__ import annotations

import io
import re
import tarfile
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional

from . import toppar

FF_PAGE = "http://mackerell.umaryland.edu/charmm_ff.shtml"
DOWNLOAD_BASE = "http://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/"
# Fallback used only if the listing page can't be parsed; the parser below
# normally resolves the current tarball name instead.
DEFAULT_TARBALL = "toppar_c36_feb26.tgz"

# Stream subdirectories worth keeping (skip cphmd = constant-pH duplicates).
_KEEP_STREAM = ("lipid", "carb", "na", "prot", "misc")
_MON = {m: i for i, m in enumerate(
    ["jan", "feb", "mar", "apr", "may", "jun",
     "jul", "aug", "sep", "oct", "nov", "dec"], start=1)}


@dataclass
class DownloadResult:
    ok: bool
    version: str = ""
    n_files: int = 0
    n_residues: int = 0
    dest: Optional[Path] = None
    added: List[str] = field(default_factory=list)
    error: str = ""


# ---------------------------------------------------------------------------
# resolving the newest tarball
# ---------------------------------------------------------------------------
def _tarball_key(name: str) -> tuple:
    """Sort key from ``toppar_c36_<mon><yy>.tgz`` (year then month)."""
    m = re.search(r"toppar_c36_([a-z]{3})(\d{2})\.tgz$", name, re.I)
    if not m:
        return (-1, -1)
    return (int(m.group(2)), _MON.get(m.group(1).lower(), 0))


def latest_tarball_name(page_html: str | None = None,
                        fetch: Callable[[str], str] | None = None) -> str:
    """Newest ``toppar_c36_*.tgz`` filename from the MacKerell listing page.

    ``fetch`` is injectable for testing; falls back to ``requests``. Returns
    :data:`DEFAULT_TARBALL` if the page is unavailable or unparseable.
    """
    try:
        if page_html is None:
            if fetch is None:
                import requests
                page_html = requests.get(FF_PAGE, timeout=30).text
            else:
                page_html = fetch(FF_PAGE)
        names = re.findall(r"toppar_c36_[a-z]{3}\d{2}\.tgz", page_html, re.I)
        # exclude oddballs like *_mass_orig
        names = [n for n in names if _tarball_key(n) != (-1, -1)]
        if names:
            return max(names, key=_tarball_key)
    except Exception:
        pass
    return DEFAULT_TARBALL


def tarball_url(name: str) -> str:
    return DOWNLOAD_BASE + name


# ---------------------------------------------------------------------------
# extraction
# ---------------------------------------------------------------------------
def _wanted(member_name: str) -> Optional[str]:
    """Map an archive path to a destination-relative path, or None to skip.

    Guards against absolute paths / ``..`` traversal.
    """
    parts = Path(member_name).parts
    if any(p in ("", "..") for p in parts) or member_name.startswith("/"):
        return None
    # strip a leading "toppar/" root component if present
    if parts and parts[0].lower() == "toppar":
        parts = parts[1:]
    if not parts:
        return None
    name = parts[-1]
    low = name.lower()
    if not low.endswith((".rtf", ".str", ".prm")):
        return None
    if "_for_new_psf_gen_code" in low:      # specialised psfgen variants (dup RESI)
        return None
    # base files live at the archive root
    if len(parts) == 1:
        if low.startswith(("top_all36", "par_all36")) or low.startswith("toppar_water_ions"):
            return name
        return None
    # stream files: keep only selected subdirs
    if parts[0].lower() == "stream" and len(parts) >= 3:
        if parts[1].lower() in _KEEP_STREAM:
            return str(Path("stream", parts[1], name))
    return None


def extract_tarball(tgz: Path | bytes, dest: Path) -> List[str]:
    """Extract the wanted topology files from a ``.tgz`` into ``dest``.

    Accepts a path or raw bytes. Returns the list of written relative paths.
    """
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    if isinstance(tgz, (bytes, bytearray)):
        fobj = io.BytesIO(tgz)
        tf = tarfile.open(fileobj=fobj, mode="r:gz")
    else:
        tf = tarfile.open(tgz, mode="r:gz")
    written: List[str] = []
    try:
        for member in tf:
            if not member.isfile():
                continue
            rel = _wanted(member.name)
            if rel is None:
                continue
            src = tf.extractfile(member)
            if src is None:
                continue
            out = dest / rel
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(src.read())
            written.append(rel)
    finally:
        tf.close()
    return written


# ---------------------------------------------------------------------------
# the public download entry point
# ---------------------------------------------------------------------------
def download_toppar(dest: Path | None = None,
                    progress: Callable[[int, int], None] | None = None,
                    url: str | None = None) -> DownloadResult:
    """Download + extract the CHARMM36 toppar pool. ``progress(done, total)`` is
    called during the transfer (``total`` may be 0 if the server omits it)."""
    dest = Path(dest) if dest else toppar.CHARMM36_DIR
    try:
        import requests
    except Exception as exc:  # pragma: no cover
        return DownloadResult(False, error=f"requests unavailable: {exc}")

    name = Path(url).name if url else latest_tarball_name()
    url = url or tarball_url(name)
    try:
        with requests.get(url, stream=True, timeout=60) as resp:
            resp.raise_for_status()
            total = int(resp.headers.get("Content-Length", 0))
            buf = io.BytesIO()
            done = 0
            for chunk in resp.iter_content(chunk_size=1 << 16):
                buf.write(chunk)
                done += len(chunk)
                if progress:
                    progress(done, total)
            data = buf.getvalue()
    except Exception as exc:
        return DownloadResult(False, version=name, error=f"download failed: {exc}")

    if len(data) < 1024 or data[:2] != b"\x1f\x8b":
        return DownloadResult(False, version=name,
                              error="server did not return a gzip archive "
                                    "(check the URL / network).")
    try:
        with tempfile.NamedTemporaryFile(suffix=".tgz") as tmp:
            tmp.write(data)
            tmp.flush()
            written = extract_tarball(Path(tmp.name), dest)
    except Exception as exc:
        return DownloadResult(False, version=name, error=f"extraction failed: {exc}")

    toppar.refresh()
    return DownloadResult(True, version=name, n_files=len(written),
                          n_residues=len(toppar.known_residues()),
                          dest=dest, added=written)
