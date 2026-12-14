"""Force-field-independent net-charge estimation, from confirmed state alone.

Ionizing a system (placing neutralizing counter-ions) needs to know its net
charge. Today that's read off an already-built CHARMM PSF's per-atom partial
charges -- which means ionization can't happen until *after* a force field has
been chosen and a full topology built. But the charge itself doesn't actually
depend on which force field will eventually be used: confirmed directly,
CHARMM's and AMBER's own per-residue reference-charge tables
(:mod:`prothub.builds.charmm.validate`, :mod:`prothub.builds.amberff.validate`) agree
exactly for every standard amino acid at every standard protonation state --
the two force fields only differ in *which resname* represents a given state
post-parameterization, never in the charge that state carries. So the net
charge can be computed earlier, directly from the same confirmed,
force-field-agnostic decisions this pipeline already tracks before any
topology exists: protonation :class:`prothub.builds.charmm.protonation.Verdict`\\ s,
and metal-ligand deprotonation choices (:class:`prothub.core.metals.MetalSite`).

This module intentionally does not import from either ``builds.charmm`` or
``builds.amberff`` (nor do those validate-table dicts get pointed at this
module) -- this operates on *plain, pre-parameterization* resnames (HIS, ASP,
NA, CL, ...), the two validate modules check *already force-field-renamed*
ones (HSD/HID, SOD/NA already-aliased, ...), and forcing the two vocabularies
through one shared dict would be a cosmetic merge for no real benefit, the
exact trap :mod:`prothub.core.build_backends` warns against elsewhere.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

# Net formal charge of each standard residue/ion at its default state, as it
# appears in a plain, not-yet-parameterized structure (standard PDB resnames
# only -- "HIS" not "HSD"/"HID", "NA" not "SOD", etc.).
_STANDARD_RESIDUE_CHARGE: Dict[str, int] = {
    "ALA": 0, "GLY": 0, "VAL": 0, "LEU": 0, "ILE": 0, "PRO": 0, "PHE": 0,
    "MET": 0, "TRP": 0, "SER": 0, "THR": 0, "CYS": 0, "TYR": 0, "ASN": 0,
    "GLN": 0, "HIS": 0,
    "ARG": 1, "LYS": 1,
    "ASP": -1, "GLU": -1,
    "HOH": 0, "WAT": 0, "TIP3": 0,
    # standard monatomic ions, PDB short names
    "NA": 1, "K": 1, "LI": 1, "RB": 1, "CS": 1,
    "CL": -1, "F": -1, "BR": -1, "IOD": -1,
    "CA": 2, "MG": 2, "ZN": 2, "BA": 2, "CD": 2, "CU": 2, "NI": 2, "MN": 2,
}

# Charge shift a confirmed protonation.Verdict.state applies on top of the
# residue's default charge above -- "default" (no shift) deliberately absent.
_VERDICT_SHIFT: Dict[str, int] = {"ASPP": 1, "GLUP": 1, "LSN": -1, "HSP": 1}

# Charge shift a confirmed, deprotonated metal ligand (core.metals.Ligand)
# applies, by titratable group. HIS is 0: deprotonating ND1 vs NE2 only picks
# which tautomer coordinates, the residue stays neutral either way -- real
# His protonation is tracked separately, through the Verdict mechanism above.
_LIGAND_DEPROTONATION_SHIFT: Dict[str, int] = {
    "CYS": -1, "SER": -1, "THR": -1, "TYR": -1, "LYS": -1, "HIS": 0,
}

_STANDARD_PROTEIN_RESNAMES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
})


@dataclass
class ChargeEstimate:
    net_charge: int
    # Residues with no known reference charge (an unparameterized ligand or
    # cofactor not covered by `ligand_charges`) -- excluded from net_charge
    # (treated as contributing 0), named here so a caller can warn rather
    # than silently trust a number that might be wrong.
    unaccounted: List[str] = field(default_factory=list)


def _chain_key(residue) -> Tuple[str, str]:
    """``(segid, chainID)`` identity for chain-break detection -- mirrors the
    pattern prothub.core.metals/disulfides/amberff.chemistry already use."""
    try:
        chain = str(residue.atoms.chainIDs[0]).strip()
    except Exception:
        chain = ""
    try:
        segid = str(residue.segid).strip()
    except Exception:
        segid = ""
    return segid, chain


def _terminal_shifts(universe) -> Dict[int, int]:
    """``{resindex: charge_offset}`` for every protein chain's first (+1,
    free amine) and last (-1, free carboxylate) residue -- the same
    terminal-charge convention both validate.py modules already use, just
    computed from chain-boundary adjacency instead of a built bond graph
    (there isn't one yet at this stage)."""
    residues = list(universe.residues)
    out: Dict[int, int] = {}
    for i, res in enumerate(residues):
        if res.resname.upper() not in _STANDARD_PROTEIN_RESNAMES:
            continue
        prev = residues[i - 1] if i > 0 else None
        nxt = residues[i + 1] if i + 1 < len(residues) else None
        shift = 0
        if (prev is None or prev.resname.upper() not in _STANDARD_PROTEIN_RESNAMES
                or _chain_key(prev) != _chain_key(res)):
            shift += 1
        if (nxt is None or nxt.resname.upper() not in _STANDARD_PROTEIN_RESNAMES
                or _chain_key(nxt) != _chain_key(res)):
            shift -= 1
        if shift:
            out[res.resindex] = shift
    return out


def estimate_net_charge(universe, verdicts=None, metal_sites=None,
                        ligand_charges: Optional[Dict[str, int]] = None) -> ChargeEstimate:
    """Net formal charge of ``universe`` from confirmed, force-field-agnostic
    state alone -- no PSF/prmtop required.

    ``verdicts``: confirmed :class:`prothub.builds.charmm.protonation.Verdict`\\ s (only
    ``include``d, non-"default" ones shift anything). ``metal_sites``:
    confirmed :class:`prothub.core.metals.MetalSite`\\ s (only an ``include``d site's
    ``include``d, ``deprotonate``d ligands shift anything -- an unbonded
    metal ion itself is already covered by its own standard-ion charge
    below). ``ligand_charges``: ``{resname: net_charge}`` for any
    ligand/cofactor whose charge is already known (e.g. from CGenFF/GAFF2
    parameterization), checked only for resnames with no standard entry.

    Disulfide bonding is deliberately not a parameter here: forming one
    doesn't change either Cys's charge (SG loses its H, the residue stays
    neutral either way), so it has nothing to contribute.
    """
    ligand_charges = {str(k).upper(): int(v) for k, v in (ligand_charges or {}).items()}
    residues = list(universe.residues)

    resindex_by_chain_resid: Dict[Tuple[str, int], int] = {}
    for res in residues:
        _, chain = _chain_key(res)
        resindex_by_chain_resid[(chain, int(res.resid))] = res.resindex

    verdict_shift: Dict[int, int] = {}
    for v in (verdicts or []):
        if v.include and v.state in _VERDICT_SHIFT:
            verdict_shift[v.resindex] = _VERDICT_SHIFT[v.state]

    ligand_shift: Dict[int, int] = {}
    for site in (metal_sites or []):
        if not site.include:
            continue
        for lig in site.ligands:
            if not (lig.include and lig.deprotonate):
                continue
            ri = resindex_by_chain_resid.get((str(lig.chain), int(lig.resid)))
            if ri is None or ri in verdict_shift:
                continue   # a Verdict on the same residue already accounts for it
            group = "HIS" if lig.resname.upper() in ("HIS", "HSD", "HSE", "HSP") else lig.resname.upper()
            shift = _LIGAND_DEPROTONATION_SHIFT.get(group)
            if shift:
                ligand_shift[ri] = shift

    terminal = _terminal_shifts(universe)

    net = 0
    unaccounted: List[str] = []
    for res in residues:
        name = res.resname.upper()
        base = _STANDARD_RESIDUE_CHARGE.get(name)
        if base is None:
            base = ligand_charges.get(name)
        if base is None:
            _, chain = _chain_key(res)
            label = f"{res.resname}{int(res.resid)}" + (f" {chain}" if chain else "")
            unaccounted.append(label)
            continue
        ri = res.resindex
        net += base + verdict_shift.get(ri, 0) + ligand_shift.get(ri, 0) + terminal.get(ri, 0)

    return ChargeEstimate(net_charge=int(round(net)), unaccounted=unaccounted)
