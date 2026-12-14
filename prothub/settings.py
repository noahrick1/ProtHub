"""User settings that non-Qt code must read.

``prothub.core`` is Qt-free, and ``prothub.app`` reads some configuration before
importing PySide6 (same constraint :mod:`prothub.viewer_boot` lives under), so
``QSettings`` is unusable in those places. This is a small JSON store at
``~/.config/prothub/settings.json`` (honours ``XDG_CONFIG_HOME`` exactly like
:func:`prothub.viewer_boot.marker_path`, and sits beside the existing
``cluster_targets.json`` / ``rcsb_cache/``).

Split of responsibilities:

* **this module** (JSON) — anything ``prothub.core`` /
  :mod:`prothub.core.tunables` / ``prothub.app`` needs: external tool paths, the
  scratch directory, the downloads directory, and every registered algorithm
  tunable.
* **QSettings** (``prothub.ui`` only) — pure UI state: file-dialog directory
  memory, window geometry / dock layout, the axis-gizmo toggle.
* **the one-word file in** :mod:`prothub.viewer_boot` — the viewer render mode,
  kept separate because it is read earliest of all and must stay trivially
  corruption-proof.

Only the Settings dialog writes here (via :func:`set_many`); everything else
reads.
"""
from __future__ import annotations

import json
import os
import threading
from pathlib import Path
from typing import Any

_LOCK = threading.Lock()
_CACHE: dict | None = None
_CACHE_MTIME: float | None = None


def settings_path() -> Path:
    """Location of the JSON store. Reads ``XDG_CONFIG_HOME`` on every call (not
    cached) so a test can redirect it."""
    base = os.environ.get("XDG_CONFIG_HOME") or (Path.home() / ".config")
    return Path(base) / "prothub" / "settings.json"


def _load() -> dict:
    """The store as a dict. mtime-cached; tolerant of a missing or corrupt file
    (returns ``{}``)."""
    global _CACHE, _CACHE_MTIME
    path = settings_path()
    try:
        mtime = path.stat().st_mtime
    except OSError:
        mtime = None
    with _LOCK:
        if _CACHE is not None and mtime == _CACHE_MTIME:
            return _CACHE
        data: dict = {}
        if mtime is not None:
            try:
                loaded = json.loads(path.read_text())
                if isinstance(loaded, dict):
                    data = loaded
            except (OSError, ValueError):
                data = {}
        _CACHE, _CACHE_MTIME = data, mtime
        return data


def _dig(data: dict, dotted_key: str) -> Any:
    node: Any = data
    for part in dotted_key.split("."):
        if not isinstance(node, dict) or part not in node:
            return None
        node = node[part]
    return node


def get(dotted_key: str, default: Any = None) -> Any:
    """Value at ``a.b.c``, or ``default`` if absent."""
    val = _dig(_load(), dotted_key)
    return default if val is None else val


def get_str(dotted_key: str) -> str:
    """Value at ``dotted_key`` as a stripped string, or ``""``."""
    val = get(dotted_key, "")
    return str(val).strip() if val is not None else ""


def _deep_merge(base: dict, updates: dict) -> dict:
    for k, v in updates.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_merge(base[k], v)
        elif v is None:
            base.pop(k, None)
        else:
            base[k] = v
    return base


def set_many(updates: dict) -> None:
    """Deep-merge ``updates`` into the store and write it atomically. A ``None``
    value deletes that key. Takes effect for subsequent :func:`get` calls in
    this process and, on the next launch, everywhere."""
    global _CACHE, _CACHE_MTIME
    path = settings_path()
    with _LOCK:
        try:
            current = json.loads(path.read_text()) if path.exists() else {}
            if not isinstance(current, dict):
                current = {}
        except (OSError, ValueError):
            current = {}
        merged = _deep_merge(current, updates)
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(merged, indent=2, sort_keys=True) + "\n")
            os.replace(tmp, path)
        except OSError:
            return
        _CACHE, _CACHE_MTIME = None, None  # force a reload on next get()


# -- convenience accessors used by non-Qt code --------------------------------

def tool_path(name: str) -> str:
    """User-configured absolute path for an external tool (``vmd``, ``obabel``,
    ``promod3_python``), or ``""``. See :mod:`prothub.core.toolfind`."""
    return get_str(f"tools.{name}")


def tool_prefixes() -> list[str]:
    """Extra install prefixes to search for external tools -- currently just a
    configured AmberTools directory, if it is a real directory."""
    amberhome = get_str("tools.amberhome")
    if amberhome and Path(amberhome).is_dir():
        return [amberhome]
    return []


def scratch_dir() -> str:
    """User-configured scratch/temp directory, or ``""`` (→ system temp)."""
    return get_str("scratch_dir")


def downloads_dir() -> str:
    """User-configured root for data ProtHub fetches from the internet (RCSB
    structures, the CHARMM36 toppar pool, membrane-embedding presets, ...),
    or ``""`` to leave each consumer at its own built-in default location."""
    return get_str("downloads_dir")


def downloads_subdir(relative: str, default: Path) -> Path:
    """``downloads_dir()/relative`` if a downloads directory is configured,
    else ``default``. The one resolution point every internet-fetching
    module calls through, so a single setting relocates all of them
    together. Read once at import time by those modules (same "takes effect
    next launch" contract as :func:`tool_path`), not re-checked per call."""
    root = downloads_dir()
    return Path(root) / relative if root else default


def apply_process_defaults() -> None:
    """Point :mod:`tempfile` at the configured scratch directory, if it is a
    writable directory. Called once from ``prothub.app.main`` -- never from
    library or test code, so their temp behaviour is untouched."""
    d = scratch_dir()
    if d and os.path.isdir(d) and os.access(d, os.W_OK):
        import tempfile
        tempfile.tempdir = d
