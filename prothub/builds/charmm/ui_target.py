"""Registers the "charmm" BuildTarget (see core.build_targets) -- a module-
level side effect, imported purely for that registration the same way
resync.py registers the "psf" ArtifactKind."""
from __future__ import annotations

from prothub.core import build_targets as BT

BT.register(BT.BuildTarget(
    key="charmm",
    label="CHARMM",
    description="Build a CHARMM PSF via psfgen or OpenMM.",
    available=lambda: (True, ""),
    generate_verb="Generate PSF",
    ligand_action_label="Export MOL2…",
    ligand_section_label="Ligands → CGenFF",
    ligand_section_help=(
        "Export a ligand as MOL2 (perceived bond orders + added "
        "hydrogens) to parameterise it on the CGenFF web server, "
        "then import the resulting .str above. The checkbox on each "
        "row also decides whether that ligand is included in the "
        "Docking prep section's receptor PDBQT below -- and whichever "
        "row is selected (not just checked) is what Docking prep's "
        "box inference targets."),
))
