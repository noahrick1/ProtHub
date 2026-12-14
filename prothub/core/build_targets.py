"""Registry of "build targets" -- what kind of thing the System-building
tab's picker is currently preparing a structure for (a CHARMM PSF, an AMBER
prmtop/inpcrd, later docking input files), and the UI-facing facts that
differ per target: the picker's label, the Generate button/section wording,
the per-ligand action button's label, and the ligand-workflow section's own
header/help text.

GROMACS is deliberately not a build target: it never parameterizes a
structure itself, only converts an already-built CHARMM PSF or AMBER
prmtop/inpcrd into its own run input (see
:mod:`prothub.core.sim_engines`/:mod:`prothub.builds.gromacsprep`) -- a
separate, later step from what this registry governs.

Exists to close a recurring bug class, not to add structure for its own
sake: every one of these facts used to be a hardcoded ``if target ==
"amber": ... else: ...`` (or, worse, no branch at all) scattered across
``ui/panels/system_build_panel.py`` and
``ui/controllers/system_build_controller.py``. Because CHARMM was always
the unlabeled "else", adding AMBER as a second target meant every call site
that *forgot* to branch silently kept doing CHARMM's thing under the AMBER
target -- a hidden "Check loaded structure" button, a "View topology"
dialog reading the CHARMM pool, a status message hardcoding "Generate PSF",
found and fixed one at a time, each only after a user hit it live. Routing
these facts through one registry, keyed the same way
``core.build_backends``/``core.artifacts`` already key their own registries,
means a third target (docking input files, ...) supplies its own entry
once and every reader picks it up automatically -- there is no "else" left
to silently fall into.

This registry deliberately holds only *data* (strings + one availability
callable), not behavior. Per-target *behavior* that's genuinely more than a
label swap (what "View topology" actually shows, what Generate does, what
the readiness strip's coverage chip means) stays as explicit, colocated
dispatch methods on ``SystemBuildController`` -- e.g. ``_on_view_topology``
branching to ``_on_view_topology_charmm``/``_on_view_topology_amber`` --
matching this codebase's established "one controller, paired per-target
methods" shape (chosen deliberately over per-target sub-controllers; see
the restructuring plan's Phase 3 sub-phase-3c write-up). The policy that
keeps *that* half honest is different from a registry: every such dispatch
must explicitly match on ``current_build_target()`` and either handle every
registered target key or fail loudly on one it doesn't recognize -- never
an unconditional trailing ``else`` that quietly means "do what CHARMM
does". See docs/DEVELOPMENT_NOTES.md's "Adding a build target" checklist for the
full policy this module and that dispatch convention exist to enforce
together.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Tuple


@dataclass
class BuildTarget:
    key: str                    # "charmm", "amber", "docking"...
    label: str                  # picker text when available, e.g. "CHARMM"
    description: str            # picker tooltip when available
    available: Callable[[], Tuple[bool, str]]
    generate_verb: str          # "Generate PSF" / "Generate topology" / ...
    ligand_action_label: str    # per-ligand action button text
    ligand_section_label: str   # "Ligands → CGenFF" / "Ligands → GAFF2 (antechamber)"
    ligand_section_help: str


_REGISTRY: Dict[str, BuildTarget] = {}


def register(target: BuildTarget) -> None:
    _REGISTRY[target.key] = target


def get(key: str) -> Optional[BuildTarget]:
    return _REGISTRY.get(key)


def all_keys() -> List[str]:
    """Registration order -- also the picker's display order."""
    return list(_REGISTRY)
