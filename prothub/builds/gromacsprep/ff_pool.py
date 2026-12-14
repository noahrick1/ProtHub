"""Fetch and cache the CHARMM36-for-GROMACS force field port.

Unlike CHARMM's own ``toppar`` set (:mod:`prothub.builds.charmm.toppar_download`),
a standard GROMACS install does not bundle this at all (confirmed directly:
this project's conda-forge GROMACS only ships ``charmm27.ff``) -- it is a
separate, MacKerell-lab-published ``.ff`` directory (built by the
``charmm2gmx`` tool; Wacha & Lemkul, *J. Chem. Inf. Model.* 2023) that
``gmx pdb2gmx -ff <name>`` needs to find either on ``$GMXLIB``/the current
directory, or copied next to the structure being built. This module fetches
it once into ProtHub's own download pool (relocatable via
``prothub.settings.downloads_dir``, same convention as the CHARMM toppar
pool) and keeps it there for :mod:`prothub.builds.gromacsprep.native` to use.

The fetch also patches ProtHub's *own cached copy only* -- never a copy the
user may have downloaded themselves elsewhere -- to remove a confirmed
upstream bug: ``ethers.n.tdb`` defines a block named ``[ MET1 ]`` (an
"append terminal methyl group" patch for sugar/ether chemistry, needs an
atom named ``C1``) that collides purely by name with ``pdb2gmx``'s own
terminus-matching for any protein chain starting with methionine -- the
translation start codon, so a common case -- causing
``Fatal error: atom C1 not found in buiding block 1MET while combining tdb
and rtp``. ``ethers.c.tdb``'s ``[ MET2 ]`` mirrors it for a chain *ending*
in methionine. Reproduced identically with or without ``-ter`` (confirmed
from this project's own saved pdb2gmx logs -- the plain default invocation
hits the same auto-selection collision, so there is no interactive menu
involved at all), and matches multiple independent reports on the GROMACS
user forums of the exact same error. Removing just these two mis-named
blocks lets ``pdb2gmx`` fall through to its correct, standard protein
termini (``NH3+``/``COO-``) non-interactively.
"""
from __future__ import annotations

import io
import re
import tarfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional, Tuple

from prothub import settings

_RES_DIR = Path(__file__).resolve().parents[2] / "resources" / "gmx_ff"
# populated by fetch_charmm36_gmx_ff; relocatable via the downloads_dir
# setting, same convention as prothub.builds.charmm.toppar.CHARMM36_DIR.
GMX_FF_DIR = settings.downloads_subdir("gmx_ff", _RES_DIR)

DEFAULT_URL = ("https://mackerell.umaryland.edu/download.php?filename="
              "CHARMM_ff_params_files/charmm36-feb2026_cgenff-5.0.ff.tgz")


@dataclass
class FFFetchResult:
    ok: bool
    ff_dir: Optional[Path] = None   # e.g. .../gmx_ff/charmm36-feb2026_cgenff-5.0.ff
    patched: List[str] = field(default_factory=list)
    error: str = ""


def find_cached_ff() -> Optional[Path]:
    """The newest already-fetched ``*.ff`` directory in the pool, or
    ``None`` if nothing has been fetched yet."""
    if not GMX_FF_DIR.is_dir():
        return None
    candidates = sorted(GMX_FF_DIR.glob("*.ff"), key=lambda p: p.stat().st_mtime,
                        reverse=True)
    return candidates[0] if candidates else None


# A .tdb block's own body is made of [ add ]/[ delete ]/[ replace ]
# subsections -- these also start with "[", so a named block only really
# ends at the next header that *isn't* one of these three (verified
# directly against the real ethers.n.tdb/ethers.c.tdb: MET1/MET2 are each
# the last top-level block in their file, nesting exactly these three).
_TDB_SUBSECTIONS = {"add", "delete", "replace"}
_HEADER_RE = re.compile(r"^\[\s*([A-Za-z0-9_+-]+)\s*\]\s*(?:;.*)?$")


def _strip_tdb_block(text: str, block_name: str) -> Tuple[str, bool]:
    lines = text.splitlines(keepends=True)
    out: List[str] = []
    removed = False
    i = 0
    while i < len(lines):
        m = _HEADER_RE.match(lines[i].strip())
        if m and m.group(1).upper() == block_name.upper():
            removed = True
            i += 1
            while i < len(lines):
                nxt = _HEADER_RE.match(lines[i].strip())
                if nxt and nxt.group(1).lower() not in _TDB_SUBSECTIONS:
                    break
                i += 1
            continue
        out.append(lines[i])
        i += 1
    return "".join(out), removed


def _patch_ethers_met_blocks(ff_dir: Path) -> List[str]:
    """Strip the colliding ``MET1``/``MET2`` blocks from this cached
    ``ff_dir``'s own ``ethers.n.tdb``/``ethers.c.tdb``, idempotently.
    Never touches anything outside ``ff_dir``."""
    notes: List[str] = []
    for fname, block in (("ethers.n.tdb", "MET1"), ("ethers.c.tdb", "MET2")):
        path = ff_dir / fname
        if not path.is_file():
            continue
        new_text, removed = _strip_tdb_block(path.read_text(), block)
        if removed:
            path.write_text(new_text)
            notes.append(f"{fname}: removed the colliding [ {block} ] block "
                        "(pdb2gmx terminus-matching bug, cached copy only).")
    return notes


def extract_ff_tarball(tgz: Path | bytes, dest: Path) -> Optional[Path]:
    """Extract a ``charmm2gmx``-produced ``.ff`` tarball into ``dest``.

    These archives are a single top-level ``<name>.ff/`` directory holding
    the force field verbatim (unlike CHARMM's ``toppar`` tarballs, no
    per-file filtering is needed or wanted -- ``pdb2gmx`` expects the whole
    directory as shipped). Returns the extracted ``.ff`` directory's path,
    or ``None`` if the archive didn't contain one.
    """
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    if isinstance(tgz, (bytes, bytearray)):
        tf = tarfile.open(fileobj=io.BytesIO(tgz), mode="r:gz")
    else:
        tf = tarfile.open(tgz, mode="r:gz")
    ff_name: Optional[str] = None
    try:
        for member in tf:
            parts = Path(member.name).parts
            if any(p in ("", "..") for p in parts) or member.name.startswith("/"):
                continue   # guard against absolute paths / traversal
            if not parts:
                continue
            if ff_name is None and parts[0].endswith(".ff"):
                ff_name = parts[0]
            if member.isfile():
                out = dest / Path(*parts)
                out.parent.mkdir(parents=True, exist_ok=True)
                src = tf.extractfile(member)
                if src is not None:
                    out.write_bytes(src.read())
    finally:
        tf.close()
    return (dest / ff_name) if ff_name else None


def fetch_charmm36_gmx_ff(dest: Path | None = None, url: str | None = None,
                          progress: Callable[[int, int], None] | None = None
                          ) -> FFFetchResult:
    """Download, extract, and patch (cached copy only) the CHARMM36-for-
    GROMACS port. Network access happens only when this is actually
    called. Never raises."""
    dest = Path(dest) if dest else GMX_FF_DIR
    url = url or DEFAULT_URL
    try:
        import requests
    except Exception as exc:  # pragma: no cover
        return FFFetchResult(False, error=f"requests unavailable: {exc}")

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
        return FFFetchResult(False, error=f"download failed: {exc}")

    if len(data) < 1024 or data[:2] != b"\x1f\x8b":
        return FFFetchResult(False, error="server did not return a gzip archive "
                                          "(check the URL / network).")
    try:
        ff_dir = extract_ff_tarball(data, dest)
    except Exception as exc:
        return FFFetchResult(False, error=f"extraction failed: {exc}")
    if ff_dir is None:
        return FFFetchResult(False, error="archive did not contain a '*.ff' directory.")

    notes = _patch_ethers_met_blocks(ff_dir)
    return FFFetchResult(True, ff_dir=ff_dir, patched=notes)
