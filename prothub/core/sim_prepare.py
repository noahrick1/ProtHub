"""Persistence for prepared simulation-input bundles -- the materialized,
named output of a "Prepare input" click (see
:mod:`prothub.builds.gromacsprep`, and eventually
``prothub.builds.namdprep``). Converting a build artifact into an engine's
ready-to-run files is paid once; the bundle is then reusable for any number
of job submissions, never silently reconverted on every run.

Bundle metadata (name/engine/source_kind/created_at/warnings/paths) lives in
one flat JSON list -- same shape and load/save/upsert convention as
:mod:`prothub.core.hpc_cluster`'s ``ClusterTarget`` list, small records,
nothing sensitive. Unlike cluster targets (personal HPC account details,
kept under ``~/.config/prothub/``), a bundle is a reproducible, non-
sensitive output of a local build, so its index and the files it refers to
both live under ``prothub/resources/sim_inputs/`` -- gitignored, same
"regenerated on demand, not source" convention as
``prothub/resources/pulled_sims/`` (a bare path constant there too, not
routed through :func:`prothub.settings.downloads_subdir`, since that
resolution point is for *downloaded* content caches specifically, and a
prepared bundle is locally generated, not fetched).
"""
from __future__ import annotations

import json
import shutil
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional

SIM_INPUTS_DIR = Path(__file__).resolve().parents[1] / "resources" / "sim_inputs"
_INDEX_PATH = SIM_INPUTS_DIR / "bundles.json"


@dataclass
class SimInputBundle:
    name: str
    engine: str                                            # "namd" | "gromacs"
    source_kind: str                                       # "psf" | "amber"
    created_at: str = ""                                   # ISO 8601, stamped by save_bundle
    paths: Dict[str, str] = field(default_factory=dict)    # label -> absolute path string
    warnings: List[str] = field(default_factory=list)

    def bundle_dir(self) -> Path:
        return SIM_INPUTS_DIR / self.name


def list_bundles() -> List[SimInputBundle]:
    """``[]`` if the index doesn't exist yet or can't be parsed. Never
    raises."""
    if not _INDEX_PATH.exists():
        return []
    try:
        raw = json.loads(_INDEX_PATH.read_text())
    except (OSError, json.JSONDecodeError):
        return []
    bundles = []
    for entry in raw:
        try:
            bundles.append(SimInputBundle(**entry))
        except TypeError:
            continue
    return bundles


def _write_index(bundles: List[SimInputBundle]) -> None:
    _INDEX_PATH.parent.mkdir(parents=True, exist_ok=True)
    _INDEX_PATH.write_text(json.dumps([asdict(b) for b in bundles], indent=2))


def save_bundle(bundle: SimInputBundle) -> SimInputBundle:
    """Save ``bundle``, replacing any existing entry with the same name --
    same upsert convention as
    :func:`prothub.core.hpc_cluster.upsert_target`. Stamps ``created_at``
    now if not already set."""
    if not bundle.created_at:
        bundle.created_at = datetime.now(timezone.utc).isoformat()
    bundles = [b for b in list_bundles() if b.name != bundle.name]
    bundles.append(bundle)
    _write_index(bundles)
    return bundle


def load_bundle(name: str) -> Optional[SimInputBundle]:
    return next((b for b in list_bundles() if b.name == name), None)


def delete_bundle(name: str) -> None:
    """Removes both the index entry and the bundle's own file directory.
    No-op if ``name`` doesn't exist. Never raises."""
    bundle = load_bundle(name)
    _write_index([b for b in list_bundles() if b.name != name])
    if bundle is not None:
        shutil.rmtree(bundle.bundle_dir(), ignore_errors=True)
