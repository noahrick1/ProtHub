"""Automated sanity checks on a generated AMBER prmtop/inpcrd pair -- the
AMBER analogue of :mod:`prothub.builds.charmm.validate`, same motivation (a wrong
topology does not look wrong) and largely the same checks, adapted to
ff14SB's own residue-naming and connectivity conventions.

Ligand/GAFF2 checks (parmchk2's "ATTN, need revision" flag, placeholder
atom types) are not here -- ligand parameterization is sub-phase 3c, and
this sub-phase's build backend fails outright on an unrecognized residue
rather than producing a topology that would need them.
"""
from __future__ import annotations

import warnings
from typing import Dict, List, Set

from prothub.builds.charmm.validate import Finding

# Net formal charge of each standard AMBER ff14SB residue at its default
# protonation state, excluding terminal residues (handled separately --
# ff14SB's N-/C-terminal variants shift the charge by the same +1/-1 a
# free amine/carboxylate always does, same reasoning as the CHARMM table).
_RESIDUE_CHARGE: Dict[str, int] = {
    "ALA": 0, "GLY": 0, "VAL": 0, "LEU": 0, "ILE": 0, "PRO": 0, "PHE": 0,
    "MET": 0, "TRP": 0, "SER": 0, "THR": 0, "CYS": 0, "CYX": 0, "TYR": 0,
    "ASN": 0, "GLN": 0, "HID": 0, "HIE": 0, "ASH": 0, "GLH": 0, "LYN": 0,
    "ARG": 1, "LYS": 1, "HIP": 1,
    "ASP": -1, "GLU": -1,
    "WAT": 0, "HOH": 0,
    # ions -- AmberTools' own atomic_ions.lib PDB-style short names
    "NA": 1, "K": 1, "LI": 1, "RB": 1, "CS": 1,
    "CL": -1, "F": -1, "BR": -1, "IOD": -1,
    "CA": 2, "MG": 2, "ZN": 2, "BA": 2, "CD": 2, "CU": 2, "NI": 2, "MN": 2,
}

# A confirmed protonation rename (ASPP/GLUP/LSN/HSP's CHARMM analogues)
# shifts a residue's charge away from its own default entry above -- but
# here that's just a different resname, not a patch on top of a shared base
# residue (see prothub.builds.amberff.chemistry's module docstring), so there is
# no CHARMM-style "explainable vs suspicious" ambiguity to track separately:
# a residue already named ASH/GLH/LYN/HIP/HID/HIE simply has its own entry.

# No covalent bond in a biomolecular force field reaches this -- same
# threshold and reasoning as prothub.builds.charmm.validate._MAX_BOND_LENGTH.
_MAX_BOND_LENGTH = 3.0

_PROTEIN_RESNAMES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "CYX", "GLN", "GLU", "GLY", "HID",
    "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
    "TRP", "TYR", "VAL", "ASH", "GLH", "LYN",
})


def _check_bond_lengths(struct, max_report: int) -> List[Finding]:
    """Flag bonds far too long to be chemical, using the structure's own
    coordinates (loaded together with the topology via ``xyz=`` -- unlike
    the CHARMM/PSF case, an AmberParm loaded with coordinates already
    carries them, no separate PDB read needed). Same rationale as
    :func:`prothub.builds.charmm.validate._check_bond_lengths`: an impossible bond
    (e.g. a mis-targeted disulfide from a wrong tleap residue position, or
    a gap in an undetected chain break -- see
    :mod:`prothub.builds.amberff.chemistry`'s module docstring) is invisible in
    the topology itself and would otherwise only show up as an immediate
    simulation blow-up.
    """
    try:
        import numpy as np
        coords = np.asarray(struct.coordinates, dtype=float)
    except Exception:                                   # noqa: BLE001
        return []
    if coords is None or len(coords) != len(struct.atoms):
        return []
    offenders = []
    for bond in struct.bonds:
        i, j = bond.atom1.idx, bond.atom2.idx
        d = float(((coords[i] - coords[j]) ** 2).sum() ** 0.5)
        if d > _MAX_BOND_LENGTH:
            offenders.append(
                f"{bond.atom1.residue.name}{bond.atom1.residue.number}:"
                f"{bond.atom1.name}–{bond.atom2.residue.name}"
                f"{bond.atom2.residue.number}:{bond.atom2.name} = {d:.1f} Å")
    if not offenders:
        return []
    return [Finding(
        "error", f"{len(offenders)} bond(s) are far longer than any chemical bond "
                 f"(over {_MAX_BOND_LENGTH:.1f} Å): " + "; ".join(offenders[:max_report])
                 + (" …" if len(offenders) > max_report else "")
                 + ". A mis-numbered tleap disulfide bond or a chain gap looks "
                   "exactly like this.")]


def validate_amber(prmtop_path, inpcrd_path=None, universe=None, max_report: int = 8
                   ) -> List[Finding]:
    """Check a written AMBER prmtop/inpcrd pair for the silent-corruption
    modes described in this module's docstring.

    ``universe``: the structure the pair was built from, when available --
    enables the heavy-atom accounting check. Optional, same as the CHARMM
    side. Returns findings in severity order (errors first); an empty list
    means everything checked passed.
    """
    try:
        import parmed
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            struct = parmed.load_file(str(prmtop_path),
                                      xyz=str(inpcrd_path) if inpcrd_path else None)
    except Exception as exc:                            # noqa: BLE001
        return [Finding("error", f"prmtop could not be read back: "
                                 f"{type(exc).__name__}: {exc}")]

    findings: List[Finding] = []
    atoms = list(struct.atoms)
    if not atoms:
        return [Finding("error", "prmtop contains no atoms.")]

    # --- net charge ------------------------------------------------------
    # Looser than the per-residue tabulated-reference tolerance below:
    # AM1-BCC/GAFF2 charges antechamber writes are rounded to limited
    # per-atom precision, which is real, expected noise, not corruption --
    # confirmed directly on a real ligand (BEN/benzamidinium, formal charge
    # +1): its own atoms summed to 0.999, a 1e-3 residual on an 18-atom
    # molecule alone. A genuine charge-assignment error is a full electron
    # or more, three orders of magnitude past this.
    total = sum(a.charge for a in atoms)
    if abs(total - round(total)) > 5e-3:
        findings.append(Finding(
            "error", f"net charge {total:+.4f} is not an integer — the system's "
                     "charges are inconsistent (a correct AMBER system always "
                     "sums to a whole number)."))

    # --- per-residue charge ----------------------------------------------
    terminal = _terminal_residues(struct)
    suspicious: List[str] = []
    for residue in struct.residues:
        expected = _RESIDUE_CHARGE.get(residue.name.upper())
        if expected is None:
            continue                     # ligand/cofactor: no reference value
        actual = sum(a.charge for a in residue.atoms)
        if abs(actual - round(actual)) > 1e-3:
            suspicious.append(f"{residue.name} {residue.number}: charge "
                              f"{actual:+.3f} is not an integer")
            continue
        adjusted = expected + terminal.get(id(residue), 0)
        if abs(actual - adjusted) > 1e-3:
            suspicious.append(f"{residue.name} {residue.number}: charge {actual:+.0f}, "
                              f"expected {adjusted:+.0f}")
    if suspicious:
        findings.append(Finding(
            "error", f"{len(suspicious)} residue(s) carry a charge ff14SB does not "
                     "assign them: " + "; ".join(suspicious[:max_report])
                     + (" …" if len(suspicious) > max_report else "")))

    # --- bond count sanity -------------------------------------------------
    if struct.bonds:
        ratio = len(struct.bonds) / len(atoms)
        if ratio > 1.3:
            findings.append(Finding(
                "error", f"{len(struct.bonds)} bonds for {len(atoms)} atoms "
                         f"({ratio:.2f} per atom) — far more than a covalent "
                         "structure has."))

    # --- heavy-atom accounting --------------------------------------------
    if universe is not None:
        try:
            n_in = int((universe.atoms.elements != "H").sum()) \
                if hasattr(universe.atoms, "elements") else \
                int(sum(1 for n in universe.atoms.names if not str(n).startswith("H")))
        except Exception:                               # noqa: BLE001
            n_in = None
        if n_in:
            n_out = sum(1 for a in atoms if a.atomic_number != 1)
            if n_out < n_in:
                findings.append(Finding(
                    "error", f"{n_in - n_out} heavy atom(s) from the input are missing "
                             f"from the prmtop ({n_in} in, {n_out} out)."))

    # --- bond geometry ------------------------------------------------------
    if inpcrd_path is not None:
        findings += _check_bond_lengths(struct, max_report)

    findings.sort(key=lambda f: 0 if f.severity == "error" else 1)
    return findings


def _terminal_residues(struct) -> Dict[int, int]:
    """``{id(residue): charge_offset}`` for chain-terminal residues, from
    the real bond graph -- mirrors
    :func:`prothub.builds.charmm.validate._terminal_residues` exactly (an N-terminus
    carries +1, a C-terminus -1), just checked against this module's own
    AMBER-spelled protein resname set.
    """
    linked_prev: Set[int] = set()
    linked_next: Set[int] = set()
    residues = list(struct.residues)
    order = {id(r): i for i, r in enumerate(residues)}
    for bond in struct.bonds:
        r1, r2 = bond.atom1.residue, bond.atom2.residue
        if r1 is r2:
            continue
        i, j = order[id(r1)], order[id(r2)]
        if j == i + 1:
            linked_next.add(id(r1))
            linked_prev.add(id(r2))
        elif i == j + 1:
            linked_next.add(id(r2))
            linked_prev.add(id(r1))

    out: Dict[int, int] = {}
    for residue in residues:
        if residue.name.upper() not in _PROTEIN_RESNAMES:
            continue
        offset = 0
        if id(residue) not in linked_prev:
            offset += 1
        if id(residue) not in linked_next:
            offset -= 1
        if offset:
            out[id(residue)] = offset
    return out
