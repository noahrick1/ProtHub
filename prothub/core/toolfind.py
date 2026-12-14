"""Locate an external command-line tool, checked into no particular env.

The fallback chain below was originally written twice, independently and
identically, for VMD (:func:`prothub.builds.charmm.psfbuilder.find_vmd`) and OpenBabel
(:func:`prothub.core.io_mol2.find_obabel`) -- both now thin wrappers around
this. AmberTools' ``tleap``/``antechamber``/``parmchk2`` need the exact same
chain a third time, which is what finally made factoring it out worth doing.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
from typing import Optional, Sequence, Union


def find_binary(name: str, extra_prefixes: Sequence[Union[str, Path]] = ()) -> Optional[str]:
    """Resolve ``name`` to an absolute path, or ``None`` if it can't be found.

    ``shutil.which`` already covers the common case (an activated conda
    env's own ``bin/`` is on PATH). The fallbacks below are for when it
    isn't -- a packaged desktop launch is exactly that case: the launcher
    execs the target env's own interpreter directly rather than running
    ``conda activate`` first, so ``$CONDA_PREFIX`` is never set even though
    this very process's interpreter already lives inside that env's
    ``bin/`` -- ``sys.executable`` finds the same prefix without needing
    that env var. ``extra_prefixes`` lets a caller add its own candidate
    install prefixes (e.g. ``$AMBERHOME``) to check ahead of the final
    hardcoded ``/usr/local/bin`` fallback.

    A path set explicitly in the Settings dialog (``prothub.settings`` key
    ``tools.<name>``) is a deliberate choice and wins over everything,
    including ``PATH``; a configured AmberTools directory adds itself to the
    searched prefixes via ``settings.tool_prefixes()``.
    """
    try:
        from prothub import settings as _settings
        explicit = _settings.tool_path(name)
        if explicit and Path(explicit).is_file():
            return explicit
        _settings_prefixes = tuple(_settings.tool_prefixes())
    except Exception:
        _settings_prefixes = ()
    exe = shutil.which(name)
    if exe:
        return exe
    for prefix in (Path(sys.executable).resolve().parent.parent,
                   os.environ.get("CONDA_PREFIX"),
                   *_settings_prefixes,
                   *extra_prefixes):
        if prefix and Path(prefix, "bin", name).exists():
            return str(Path(prefix, "bin", name))
    fallback = Path("/usr/local/bin", name)
    return str(fallback) if fallback.exists() else None


def find_sibling_env_python(env_name: str, override_env_var: str,
                            explicit: str = "") -> Optional[str]:
    """Resolve the ``python`` interpreter inside a *different*, sibling conda
    environment named ``env_name`` -- for a dependency that can't be
    installed alongside ProtHub's own packages in one environment (a real
    conflict, not a hypothetical one -- see
    :mod:`prothub.core.gapfill_promod3`'s module docstring for the
    ``promod3``/``openstructure`` case this was written for) and is instead
    run as a subprocess under its own dedicated env.

    Same ``sys.executable``-first derivation as :func:`find_binary` (robust
    to a packaged launch never setting ``$CONDA_PREFIX``, see that
    function's docstring), just resolving a *sibling* env directory
    (``.../envs/<env_name>/``, one level up from this process's own env
    prefix) rather than this process's own prefix. An ``explicit`` path (from
    the Settings dialog) is checked first, then ``override_env_var`` -- both
    returned as-is with no existence check, an explicit override being trusted.
    """
    if explicit:
        return explicit
    override = os.environ.get(override_env_var)
    if override:
        return override
    candidate_envs_dirs = []
    exe_prefix = Path(sys.executable).resolve().parent.parent  # this process's own env dir
    candidate_envs_dirs.append(exe_prefix.parent)              # .../envs/, sibling of exe_prefix
    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        candidate_envs_dirs.append(Path(conda_prefix).parent)
    for envs_dir in candidate_envs_dirs:
        for exe_name in ("python", "python3"):
            candidate = envs_dir / env_name / "bin" / exe_name
            if candidate.exists():
                return str(candidate)
    return None
