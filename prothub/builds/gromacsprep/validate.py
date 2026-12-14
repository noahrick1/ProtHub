"""Automated sanity checks on a written GROMACS ``.top``/``.gro`` pair --
the GROMACS analogue of :mod:`prothub.builds.charmm.validate`/
:mod:`prothub.builds.amberff.validate` (reuses ``Finding`` from the
former), adapted to what can change across a CHARMM/AMBER -> GROMACS
*conversion* specifically, as opposed to a from-scratch build: the same
net-charge/bond-count/bond-length/heavy-atom checks those modules already
run on their own topology, re-run here against the GROMACS rewrite -- a
wrong conversion looks exactly as plausible as a wrong build -- plus, for a
CHARMM-sourced conversion, an explicit CMAP-survival check (the CHARMM
side's own CMAP-presence check would also catch a flat-out missing CMAP on
the *original* PSF, but says nothing about whether the conversion step
itself dropped it).
"""
from __future__ import annotations

import warnings
from typing import List, Optional

from prothub.builds.charmm.validate import Finding

# Same threshold and reasoning as
# prothub.builds.charmm.validate._MAX_BOND_LENGTH /
# prothub.builds.amberff.validate._MAX_BOND_LENGTH.
_MAX_BOND_LENGTH = 3.0

_PROTEIN_RESNAMES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "CYX", "GLN", "GLU", "GLY", "HSD", "HSE",
    "HSP", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
})


def _check_bond_lengths(struct, max_report: int) -> List[Finding]:
    """Same rationale as
    ``prothub.builds.amberff.validate._check_bond_lengths``: the structure
    already carries its own coordinates (loaded from the ``.gro`` alongside
    the ``.top``), so no separate coordinate file is needed."""
    try:
        import numpy as np
        coords = np.asarray(struct.coordinates, dtype=float)
    except Exception:                                       # noqa: BLE001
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
                 + ". The CHARMM/AMBER -> GROMACS conversion may have scrambled "
                   "atom ordering.")]


def validate_gromacs(top_path, gro_path, universe=None, source_kind: str = "",
                     n_atoms_before: Optional[int] = None,
                     n_cmaps_before: Optional[int] = None,
                     max_report: int = 8) -> List[Finding]:
    """Check a written GROMACS ``.top``/``.gro`` pair for conversion-
    introduced corruption. ``source_kind`` (``"psf"``|``"amber"``) and
    ``n_atoms_before``/``n_cmaps_before`` (the pre-conversion structure's
    own counts, from whichever ``convert_*_to_gromacs`` call produced this
    pair) make the accounting checks below exact rather than approximate.
    Returns findings in severity order (errors first); an empty list means
    everything checked passed."""
    try:
        import parmed
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            struct = parmed.load_file(str(top_path), xyz=str(gro_path))
    except Exception as exc:                                # noqa: BLE001
        return [Finding("error", f"GROMACS .top/.gro could not be read back: "
                                 f"{type(exc).__name__}: {exc}")]

    findings: List[Finding] = []
    atoms = list(struct.atoms)
    if not atoms:
        return [Finding("error", ".top/.gro contains no atoms.")]

    # --- net charge ----------------------------------------------------------
    total = sum(a.charge for a in atoms)
    if abs(total - round(total)) > 5e-3:
        findings.append(Finding(
            "error", f"net charge {total:+.4f} is not an integer after conversion "
                     "-- the original topology's charges did not survive intact."))

    # --- atom-count accounting (against the pre-conversion structure) --------
    if n_atoms_before is not None and len(atoms) != n_atoms_before:
        findings.append(Finding(
            "error", f"{n_atoms_before} atom(s) went into the conversion, "
                     f"{len(atoms)} came out of the GROMACS .top/.gro."))

    # --- bond count sanity -----------------------------------------------------
    if struct.bonds:
        ratio = len(struct.bonds) / len(atoms)
        if ratio > 1.3:
            findings.append(Finding(
                "error", f"{len(struct.bonds)} bonds for {len(atoms)} atoms "
                         f"({ratio:.2f} per atom) -- far more than a covalent "
                         "structure has."))

    # --- CMAP survival (CHARMM-sourced conversions only) ----------------------
    if source_kind == "psf":
        n_cmaps_after = len(struct.cmaps) if hasattr(struct, "cmaps") else 0
        if n_cmaps_before:
            if n_cmaps_after != n_cmaps_before:
                findings.append(Finding(
                    "error", f"{n_cmaps_before} CMAP cross-term(s) on the original "
                             f"PSF, {n_cmaps_after} after conversion to GROMACS -- "
                             "CHARMM36's backbone correction did not survive intact."))
        elif n_cmaps_before is None:
            protein_residues = sum(1 for r in struct.residues
                                   if r.name.upper() in _PROTEIN_RESNAMES)
            if protein_residues >= 3 and n_cmaps_after == 0:
                findings.append(Finding(
                    "warning", f"{protein_residues} protein residue(s) but no CMAP "
                               "cross-terms survived conversion, and the pre-"
                               "conversion count wasn't given to confirm whether "
                               "any were ever there -- a softer check than when "
                               "n_cmaps_before is known."))

    # --- heavy-atom accounting (against the live Universe, when given) -------
    if universe is not None:
        try:
            n_in = int((universe.atoms.elements != "H").sum()) \
                if hasattr(universe.atoms, "elements") else \
                int(sum(1 for n in universe.atoms.names if not str(n).startswith("H")))
        except Exception:                                   # noqa: BLE001
            n_in = None
        if n_in:
            n_out = sum(1 for a in atoms if a.atomic_number != 1)
            if n_out < n_in:
                findings.append(Finding(
                    "error", f"{n_in - n_out} heavy atom(s) from the input are "
                             f"missing from the converted GROMACS topology "
                             f"({n_in} in, {n_out} out)."))

    # --- bond geometry ----------------------------------------------------------
    findings += _check_bond_lengths(struct, max_report)

    findings.sort(key=lambda f: 0 if f.severity == "error" else 1)
    return findings
