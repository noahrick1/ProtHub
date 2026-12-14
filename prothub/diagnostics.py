"""Runtime provenance for ProtHub -- what interpreter, Qt, tools and settings
this launch actually resolved.

Every launch prints one condensed line (:func:`log_startup_provenance`) so a
"which Chromium / which VMD am I running" question is answered without an
investigation. ``prothub --doctor`` prints the full :func:`report`.

Imported lazily (it touches Qt / numpy / rdkit), never at package import.
"""
from __future__ import annotations

import os
import platform
import sys


def _pyside6_line() -> str:
    try:
        import PySide6
        from prothub import viewer_boot
        kind = "PyPI wheel" if viewer_boot._pyside6_is_bundled_wheel() else "conda/system"
        v = getattr(PySide6, "__version__", "?")
        chromium = ""
        try:
            from PySide6.QtWebEngineCore import qWebEngineChromiumVersion
            chromium = f", Chromium {qWebEngineChromiumVersion()}"
        except Exception:
            pass
        return f"PySide6 {v} ({kind}{chromium})"
    except Exception as exc:  # pragma: no cover
        return f"PySide6 unavailable ({exc})"


def _opt_version(mod: str) -> str:
    try:
        return __import__(mod).__version__
    except Exception:
        return "?"


def report() -> str:
    """Multi-line runtime report for ``prothub --doctor``."""
    from prothub import settings, viewer_boot
    from prothub.core import toolfind, tunables

    try:
        from prothub.core.gapfill_promod3 import _worker_python
        promod3 = _worker_python() or "not found"
    except Exception:
        promod3 = "?"

    n_overridden = sum(1 for t in tunables.REGISTRY
                       if tunables.value(t.key) != t.default)

    lines = [
        "ProtHub runtime",
        f"  python        {platform.python_version()}  ({sys.executable})",
        f"  {_pyside6_line()}",
        f"  numpy {_opt_version('numpy')} · rdkit {_opt_version('rdkit')} · "
        f"MDAnalysis {_opt_version('MDAnalysis')}",
        f"  render mode   {viewer_boot.viewer_render_mode()}"
        f"   (QTWEBENGINE_CHROMIUM_FLAGS={os.environ.get('QTWEBENGINE_CHROMIUM_FLAGS', '') or '-'})",
        f"  VMD           {toolfind.find_binary('vmd') or 'not found'}",
        f"  OpenBabel     {toolfind.find_binary('obabel') or 'not found'}",
        f"  tleap         {toolfind.find_binary('tleap') or 'not found'}",
        f"  ProMod3 py    {promod3}",
        f"  scratch dir   {settings.scratch_dir() or '(system temp)'}",
        f"  settings file {settings.settings_path()}",
        f"  tunables      {n_overridden} of {len(tunables.REGISTRY)} overridden",
        f"  CONDA_PREFIX  {os.environ.get('CONDA_PREFIX', '-')}",
    ]
    return "\n".join(lines)


def log_startup_provenance() -> None:
    """One ``[prothub]`` line to stderr at launch. Complements the
    ``[NGL] WebGL renderer: …`` line the viewer page emits."""
    try:
        from prothub import viewer_boot
        p = viewer_boot.provenance()
        chromium = ""
        try:
            from PySide6.QtWebEngineCore import qWebEngineChromiumVersion
            chromium = f" Chromium {qWebEngineChromiumVersion()}"
        except Exception:
            pass
        print(f"[prothub] python {p['python']} · {p['pyside6_kind']}{chromium} · "
              f"render {p['render_mode']} · {p['executable']}", file=sys.stderr)
    except Exception:
        pass
