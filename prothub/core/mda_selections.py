"""Custom MDAnalysis selection keywords: ``ligands``, ``ions``, ``lipids``.

Importing this module registers three extra keyword selections with the
MDAnalysis parser (via its ``_Selectionmeta`` metaclass, the same mechanism
behind built-ins like ``protein``/``water``). Once registered they behave like
any native keyword — composable in any expression and usable anywhere the app
calls ``select_atoms`` (Representations, Selections, Edit/Prune, presets):

    select_atoms("ligands")
    select_atoms("ions or lipids")
    select_atoms("protein and not (ligands or ions)")

Definitions
-----------
* ``ions``   — residues whose resname is a recognised monatomic ion.
* ``lipids`` — residues whose resname is a recognised lipid/sterol.
* ``ligands``— the organic-hetero remainder: anything that is *not* protein,
  nucleic, water, an ion or a lipid (e.g. bound small molecules, cofactors).

Singular aliases (``ligand``/``ion``/``lipid``) are registered too.
"""
from __future__ import annotations

import numpy as np
from MDAnalysis.core.selection import (
    NucleicSelection,
    ProteinSelection,
    Selection,
    WaterSelection,
)

# Monatomic ions across PDB / CHARMM / GROMACS / Amber naming.
ION_RESNAMES = frozenset((
    "NA CL K MG CA ZN FE MN CU CD CO NI HG BR IOD I F LI RB CS BA SR "
    "SOD CLA POT CAL CES LIT RUB BAR ZN2 CD2 MG2 FE2 FE3 CU1 CU2 MN2 NI2 CO2"
).split())

# Common phospholipids, sphingolipids and sterols (CHARMM36 single-residue
# naming plus a few generic ones). Amber "split-residue" lipids aren't covered.
LIPID_RESNAMES = frozenset((
    "POPC POPE POPS POPG POPA POPI POP2 "
    "DPPC DPPE DPPG DPPS DPPA DPPI "
    "DMPC DMPE DMPG DLPC DLPE DLPG "
    "DSPC DSPE DOPC DOPE DOPS DOPG DOPA "
    "SOPC PLPC PYPC DAPC DBPC DEPC "
    "PSM SSM CHL1 CHOL CLR ERG"
).split())

# A ligand is whatever isn't one of the well-known structural classes.
_NON_LIGAND_RESNAMES = frozenset(
    ProteinSelection.prot_res
    | NucleicSelection.nucl_res
    | WaterSelection.water_res
    | ION_RESNAMES
    | LIPID_RESNAMES
)


def _resname_mask(group, resnames: frozenset) -> np.ndarray:
    """Per-atom boolean mask for atoms whose residue name is in ``resnames``."""
    try:
        return np.isin(group.resnames, list(resnames))
    except Exception:            # topology without resnames — match nothing
        return np.zeros(len(group), dtype=bool)


class IonsSelection(Selection):
    token = "ions"

    def _apply(self, group):
        return group[_resname_mask(group, ION_RESNAMES)]


class IonSelection(IonsSelection):
    token = "ion"


class LipidsSelection(Selection):
    token = "lipids"

    def _apply(self, group):
        return group[_resname_mask(group, LIPID_RESNAMES)]


class LipidSelection(LipidsSelection):
    token = "lipid"


class LigandsSelection(Selection):
    token = "ligands"

    def _apply(self, group):
        try:
            names = group.resnames
        except Exception:            # no resnames — nothing counts as a ligand
            return group[np.zeros(len(group), dtype=bool)]
        return group[~np.isin(names, list(_NON_LIGAND_RESNAMES))]


class LigandSelection(LigandsSelection):
    token = "ligand"
