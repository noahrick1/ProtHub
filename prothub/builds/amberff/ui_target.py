"""Registers the "amber" BuildTarget (see core.build_targets) -- a module-
level side effect, imported purely for that registration the same way
resync.py registers the "amber" ArtifactKind."""
from __future__ import annotations

from prothub.core import build_targets as BT
from . import pool as APOOL


def _available():
    return APOOL.ambertools_available()


BT.register(BT.BuildTarget(
    key="amber",
    label="AMBER",
    description="Build an AMBER prmtop/inpcrd pair via tleap (ff14SB protein "
                "force field, TIP3P water).",
    available=_available,
    generate_verb="Generate topology",
    ligand_action_label="Parameterize…",
    ligand_section_label="Ligands → GAFF2 (antechamber)",
    ligand_section_help=(
        "GAFF2 atom types + AM1-BCC partial charges via antechamber/parmchk2, "
        "run in-process -- no external web hand-off, unlike CGenFF. Runs "
        "automatically for any ligand below when you Generate topology, or "
        "press \"Parameterize...\" to run it ahead of time and "
        "review the result. The checkbox on each row also decides whether "
        "that ligand is included in the Docking prep section's receptor "
        "PDBQT below -- and whichever row is selected (not just checked) is "
        "what Docking prep's box inference targets."),
))
