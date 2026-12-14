"""Registers the "docking" BuildTarget (see core.build_targets) -- a
module-level side effect, imported purely for that registration the same
way resync.py registers an ArtifactKind.

Named "Vina Docking" (the picker label), not "docking" or "PDBQT", because
"Vina" is the actual program this target's output feeds -- core.docking's own module
docstring already frames every function here as "for AutoDock/Vina docking,
via Meeko". Unlike CHARMM/AMBER, docking prep produces no persisted
Component.artifacts entry (a receptor/ligand PDBQT is a terminal
docking-tool input, not a structure to reload or keep syncing across
edits -- see core/artifacts.py's own ArtifactKind.load docstring), so
there is no matching resync.py here.
"""
from __future__ import annotations

from prothub.core import build_targets as BT
from prothub.core import docking as DOCK


def _available():
    if DOCK.HAVE_MEEKO:
        return True, ""
    return False, "Meeko not installed (pip install meeko)"


BT.register(BT.BuildTarget(
    key="docking",
    label="Vina Docking",
    description="Prepare receptor + ligand PDBQT files for AutoDock Vina "
                "docking, via Meeko.",
    available=_available,
    generate_verb="Generate PDBQT",
    ligand_action_label="Export ligand PDBQT…",
    ligand_section_label="Ligands → PDBQT (Meeko)",
    ligand_section_help=(
        "Prepare a flexible ligand PDBQT (rotatable-bond torsion tree, "
        "Gasteiger charges) for AutoDock Vina, via Meeko -- no CHARMM/AMBER "
        "topology involved, Meeko perceives bonds and charges directly from "
        "the structure. The checkbox on each row also decides whether that "
        "ligand is included in the Docking prep section's receptor PDBQT "
        "below -- and whichever row is selected (not just checked) is what "
        "Docking prep's box inference targets."),
))
