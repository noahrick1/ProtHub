"""Automated sanity checks on a generated PSF.

Backend-agnostic on purpose: it reads a finished PSF, so it checks the
psfgen path and the OpenMM path alike, and would equally catch a
regression in either.

The motivation is that a wrong PSF does not look wrong. Every real defect
found while building the OpenMM backend produced a file that loaded
cleanly, had a plausible atom count, and would have run in NAMD -- just
with the wrong physics. Each check below is here because it catches one of
those, and none of them were caught by the thing that usually gets checked
(the total atom count):

* **Non-integer net charge.** Any correct CHARMM system has one; a
  fractional total means charges were assembled from mismatched sources.
* **Per-residue charge against CHARMM's own values.** The check with the
  most teeth. A disulfide-bonded cysteine built by borrowing a
  thiolate-anion template's charges came out at -1 instead of 0 per
  residue -- a whole protein off by -6, with an atom count and a net
  charge that were both still integers and still plausible.
* **CMAP cross-terms present for a protein.** CHARMM36's backbone accuracy
  is defined by its CMAP correction; a protein PSF with none is not a
  CHARMM36 protein system. Cheap to check and catastrophic to get wrong,
  and CMAP is assembled from a different source than every other bonded
  section (see :mod:`openmm_struct`), so it can fail independently of them.
* **Bond count per atom.** Urey-Bradley 1-3 terms leaking into the bond
  section inflated a 1353-bond protein to 2492 bonds -- structurally
  invisible, chemically nonsense.
* **Placeholder atom types.** ParmEd synthesizes element-based types
  ("C1", "H1") when real CHARMM types are unavailable; those match nothing
  in a real parameter file.

Findings are advisory, not fatal. Several are legitimately explainable --
a protonation patch deliberately changes a residue's charge -- so the
caller surfaces them rather than refusing to write the file, and each
message says what would explain it.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set

# Net formal charge of each standard CHARMM residue at its default
# protonation state, excluding terminal patches (handled separately).
_RESIDUE_CHARGE: Dict[str, int] = {
    "ALA": 0, "GLY": 0, "VAL": 0, "LEU": 0, "ILE": 0, "PRO": 0, "PHE": 0,
    "MET": 0, "TRP": 0, "SER": 0, "THR": 0, "CYS": 0, "TYR": 0, "ASN": 0,
    "GLN": 0, "HSD": 0, "HSE": 0,
    "ARG": 1, "LYS": 1, "HSP": 1,
    "ASP": -1, "GLU": -1,
    "TIP3": 0, "HOH": 0,
    # ions
    "SOD": 1, "POT": 1, "CES": 1, "LIT": 1, "RUB": 1,
    "CLA": -1,
    "CAL": 2, "MG": 2, "ZN2": 2, "BAR": 2, "CD2": 2,
}

# Residues whose charge a common CHARMM patch legitimately shifts, so a
# mismatch is reported as explainable rather than suspicious.
_PATCHABLE = {"ASP": "ASPP", "GLU": "GLUP", "LYS": "LSN", "CYS": "DISU/CYSD"}

_PLACEHOLDER_TYPES = {"C1", "H1", "N1", "O1", "S1", "P1", "F1"}

# No covalent bond in a biomolecular force field reaches this. Set well
# above the longest real one here (a disulfide, ~2.05 Å, and metal-donor
# coordination bonds around 2.2-2.5 Å) so only genuinely impossible
# distances are reported.
_MAX_BOND_LENGTH = 3.0


@dataclass
class Finding:
    severity: str          # "error" | "warning"
    message: str

    def __str__(self) -> str:
        return f"[{self.severity}] {self.message}"


def _is_protein_residue(name: str) -> bool:
    return name.upper() in {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HSD", "HSE",
        "HSP", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
        "TRP", "TYR", "VAL"}


def _check_bond_lengths(struct, pdb_path, max_report: int) -> List[Finding]:
    """Flag bonds far too long to be chemical, using the PSF's companion
    coordinates.

    A PSF carries connectivity with no geometry, so an impossible bond is
    invisible in the file itself and only shows up once something tries to
    simulate it -- as an immediate blow-up rather than an error message.
    They arise easily: OpenMM's ``PDBFile`` bonds consecutive residues of a
    chain from the *sequence* rather than the geometry, so a structure with
    an unmodelled gap arrives with a peptide bond spanning the gap (22.8 A
    in a real four-chain test case).
    """
    try:
        import numpy as np
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            coords = np.asarray(mda.Universe(str(pdb_path)).atoms.positions, dtype=float)
    except Exception:                                   # noqa: BLE001
        return []
    if len(coords) != len(struct.atoms):
        return []
    offenders = []
    for bond in struct.bonds:
        i, j = bond.atom1.idx, bond.atom2.idx
        d = float(np.linalg.norm(coords[i] - coords[j]))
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
                 + ". A bond across an unmodelled gap looks exactly like this.")]


def validate_psf(psf_path, universe=None, max_report: int = 8, pdb_path=None) -> List[Finding]:
    """Check a written PSF for the silent-corruption modes described in
    this module's docstring.

    ``universe``: the structure the PSF was built from, when available --
    enables the heavy-atom accounting check (a PSF should contain every
    heavy atom that went in, plus hydrogens). Optional, because the check
    is still worth running on a PSF whose input isn't at hand.

    Returns findings in severity order (errors first); an empty list means
    everything checked passed.
    """
    try:
        import parmed
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            struct = parmed.load_file(str(psf_path))
    except Exception as exc:                            # noqa: BLE001
        return [Finding("error", f"PSF could not be read back: "
                                 f"{type(exc).__name__}: {exc}")]

    findings: List[Finding] = []
    atoms = list(struct.atoms)
    if not atoms:
        return [Finding("error", "PSF contains no atoms.")]

    # --- net charge ------------------------------------------------------
    total = sum(a.charge for a in atoms)
    if abs(total - round(total)) > 1e-3:
        findings.append(Finding(
            "error", f"net charge {total:+.4f} is not an integer — the system's "
                     "charges are inconsistent (a correct CHARMM system always "
                     "sums to a whole number)."))

    # --- per-residue charge ----------------------------------------------
    terminal = _terminal_residues(struct)
    suspicious: List[str] = []
    explainable: List[str] = []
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
            label = (f"{residue.name} {residue.number}: charge {actual:+.0f}, "
                     f"expected {adjusted:+.0f}")
            if residue.name.upper() in _PATCHABLE:
                explainable.append(f"{label} (normal if patched "
                                   f"{_PATCHABLE[residue.name.upper()]})")
            else:
                suspicious.append(label)
    if suspicious:
        findings.append(Finding(
            "error", f"{len(suspicious)} residue(s) carry a charge CHARMM does not "
                     "assign them: " + "; ".join(suspicious[:max_report])
                     + (" …" if len(suspicious) > max_report else "")))
    if explainable:
        findings.append(Finding(
            "warning", f"{len(explainable)} residue(s) differ from the default "
                       "charge in a way a patch would explain: "
                       + "; ".join(explainable[:max_report])
                       + (" …" if len(explainable) > max_report else "")))

    # --- CMAP presence ----------------------------------------------------
    protein_residues = sum(1 for r in struct.residues if _is_protein_residue(r.name))
    if protein_residues >= 3 and not struct.cmaps:
        findings.append(Finding(
            "error", f"{protein_residues} protein residues but no CMAP cross-terms. "
                     "CHARMM36's backbone energetics are defined by its CMAP "
                     "correction — a protein PSF without it is not a valid "
                     "CHARMM36 system."))

    # --- bond count sanity -------------------------------------------------
    ratio = len(struct.bonds) / len(atoms)
    if ratio > 1.3:
        findings.append(Finding(
            "error", f"{len(struct.bonds)} bonds for {len(atoms)} atoms "
                     f"({ratio:.2f} per atom) — far more than a covalent structure "
                     "has. Urey-Bradley 1-3 terms being written as bonds produce "
                     "exactly this."))

    # --- atom types --------------------------------------------------------
    placeholders = {a.type for a in atoms if a.type in _PLACEHOLDER_TYPES}
    if placeholders:
        findings.append(Finding(
            "error", "atoms carry generic placeholder types "
                     f"({', '.join(sorted(placeholders))}) instead of real CHARMM "
                     "types — no parameter file will match them."))
    untyped = sum(1 for a in atoms if not a.type or a.type.strip() in ("", "?"))
    if untyped:
        findings.append(Finding("error", f"{untyped} atom(s) have no atom type."))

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
                             f"from the PSF ({n_in} in, {n_out} out)."))

    # --- bond geometry ------------------------------------------------------
    companion = Path(pdb_path) if pdb_path else Path(psf_path).with_suffix(".pdb")
    if companion.exists():
        findings += _check_bond_lengths(struct, companion, max_report)

    findings.sort(key=lambda f: 0 if f.severity == "error" else 1)
    return findings


def _terminal_residues(struct) -> Dict[int, int]:
    """``{id(residue): charge_offset}`` for chain-terminal residues, from
    the real bond graph -- an N-terminus carries NTER's +1 and a
    C-terminus CTER's -1, so their expected charges shift accordingly.

    Only protein residues are considered: a lone ion or water is
    "terminal" by connectivity but takes no terminal patch.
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
        if not _is_protein_residue(residue.name):
            continue
        offset = 0
        if id(residue) not in linked_prev:
            offset += 1                  # NTER (or GLYP/PROP): +1
        if id(residue) not in linked_next:
            offset -= 1                  # CTER: -1
        if offset:
            out[id(residue)] = offset
    return out


def summarize(findings: List[Finding]) -> str:
    """One-line summary for a status bar."""
    if not findings:
        return "validation passed"
    errors = sum(1 for f in findings if f.severity == "error")
    warns = len(findings) - errors
    parts = []
    if errors:
        parts.append(f"{errors} validation error(s)")
    if warns:
        parts.append(f"{warns} validation warning(s)")
    return ", ".join(parts)
