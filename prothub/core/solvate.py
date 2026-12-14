"""Water-box solvation and charge-neutralizing ionization, kept
force-field independent.

Both steps used to shell out to VMD's bundled ``solvate``/``autoionize``
plugins, which only ever ran on an already-built CHARMM PSF+PDB pair -- not
because placing water or counting/placing ions actually needs a force
field, but because that was simply the API wrapped here. Solvation now uses
GROMACS's ``gmx solvate`` directly on a plain ``Universe`` (a pure geometry
tool -- fills a padded box with pre-equilibrated water, no topology
involved at all); ionization combines :mod:`prothub.core.residue_charge`'s
force-field-agnostic net-charge estimate (from confirmed protonation/metal-
ligand state, not from per-atom PSF charges) with
:mod:`prothub.core.ion_placement`'s geometric ion placement, neither of
which needs a PSF either. So this whole module now runs *before* any force
field is chosen, not after -- solvating/ionizing an already-built
CHARMM/AMBER system still works exactly the same, since both still just
operate on the Universe directly, before or after.
"""
from __future__ import annotations

import subprocess
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import MDAnalysis as mda

from .toolfind import find_binary
from . import residue_charge as RC
from . import ion_placement as IP
from prothub.core import tunables as _t  # Settings → Structure prep (restart to apply)

_DEFAULT_PADDING = _t.value("solvate.padding")
_DEFAULT_CATION = _t.value("solvate.cation")
_DEFAULT_ANION = _t.value("solvate.anion")

# gmx solvate's default solvent (spc216.gro) names its water "SOL"/OW/HW1/HW2
# -- rewritten to this project's own standard PDB-style convention (matching
# e.g. a real structure's own crystallographic waters) so it reads the same
# regardless of which tool added it, and so each force-field backend's own,
# already-existing water-resname aliasing (CHARMM's pdbalias, AMBER's
# leaprc.water.tip3p, both of which already recognize "HOH") applies
# unchanged at parameterization time.
_WATER_ATOM_RENAME = {"OW": "O", "HW1": "H1", "HW2": "H2"}


def find_gmx() -> Optional[str]:
    return find_binary("gmx")


@dataclass
class SolvateResult:
    ok: bool
    universe: Optional["mda.Universe"] = None
    n_atoms: int = 0
    n_waters_added: int = 0
    box_dims: tuple = (0.0, 0.0, 0.0)
    warnings: List[str] = field(default_factory=list)
    error: str = ""
    log: str = ""


@dataclass
class IonizeResult:
    ok: bool
    universe: Optional["mda.Universe"] = None
    n_atoms: int = 0
    n_ions_added: int = 0
    charge_before: int = 0
    charge_after: int = 0
    warnings: List[str] = field(default_factory=list)
    error: str = ""


def solvate_box(universe, padding: float = _DEFAULT_PADDING,
                water_resname: str = "HOH") -> SolvateResult:
    """A copy of ``universe`` with a water box added around it, padded by
    ``padding`` Å beyond its extent in every direction. No PSF/prmtop
    needed -- this is pure geometry, so it can run before a force field is
    even chosen. Never raises.

    ``gmx solvate`` doesn't centre the solute in the requested box itself
    (confirmed directly from its own ``-h`` text: "If you want the solute
    centered in the box, [use] gmx editconf") -- so this translates a copy
    of ``universe`` to the box centre first, rather than shelling out to a
    second GROMACS tool for what is just one vector subtraction.
    """
    gmx = find_gmx()
    if not gmx:
        return SolvateResult(False, error="gmx (GROMACS) not found (needed for solvate). "
                             "conda install -c conda-forge gromacs")
    if universe.atoms.n_atoms == 0:
        return SolvateResult(False, error="nothing to solvate -- the structure has no atoms")

    pos = np.asarray(universe.atoms.positions, dtype=float)
    extent = pos.max(axis=0) - pos.min(axis=0)
    box_angstrom = extent + 2 * padding
    centroid = (pos.max(axis=0) + pos.min(axis=0)) / 2.0
    shift = box_angstrom / 2.0 - centroid

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        centered = universe.copy()
        centered.atoms.positions = centered.atoms.positions + shift

        tmp = Path(tempfile.mkdtemp(prefix="prothub_solvate_"))
        solute_pdb, out_pdb = tmp / "solute.pdb", tmp / "solvated.pdb"
        centered.atoms.write(solute_pdb)

    box_nm = [f"{v / 10.0:.4f}" for v in box_angstrom]   # gmx wants nm, not Å
    try:
        proc = subprocess.run(
            [gmx, "solvate", "-cp", str(solute_pdb), "-o", str(out_pdb), "-box", *box_nm],
            cwd=str(tmp), capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return SolvateResult(False, error="gmx solvate timed out")
    log = proc.stdout + "\n" + proc.stderr

    if not out_pdb.exists():
        return SolvateResult(False, error=extract_gmx_error(log), log=log)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solvated = mda.Universe(str(out_pdb))
        sol = solvated.select_atoms("resname SOL")
        n_waters_added = len(sol.residues)
        if n_waters_added:
            sol.names = [_WATER_ATOM_RENAME.get(n, n) for n in sol.names]
            sol.residues.resnames = water_resname
        box_dims = tuple(round(float(v), 1) for v in
                         (solvated.atoms.positions.max(axis=0)
                          - solvated.atoms.positions.min(axis=0)))

    msgs = []
    if n_waters_added == 0:
        msgs.append("gmx solvate added no water -- the box may be too small for its padding.")
    return SolvateResult(True, solvated, int(solvated.atoms.n_atoms), n_waters_added,
                        box_dims, warnings=msgs, log=log)


def ionize_neutralize(universe, verdicts=None, metal_sites=None,
                      ligand_charges: Optional[Dict[str, int]] = None,
                      cation: str = _DEFAULT_CATION, anion: str = _DEFAULT_ANION,
                      water_resname: str = "HOH") -> IonizeResult:
    """A copy of ``universe`` with enough ``cation``/``anion`` ions (default
    CHARMM resnames for Na+/Cl-) placed to neutralize its net charge. No
    PSF/prmtop needed: the net charge comes from
    :func:`prothub.core.residue_charge.estimate_net_charge` (confirmed
    protonation/metal-ligand state, not per-atom PSF charges), and the ions
    themselves replace water molecules via
    :func:`prothub.core.ion_placement.place_ions`. Never raises.

    ``verdicts``/``metal_sites``/``ligand_charges``: passed straight through
    to :func:`residue_charge.estimate_net_charge` -- see its docstring. Any
    resname that function can't account for is listed in the result's
    ``warnings`` rather than silently treated as neutral.
    """
    estimate = RC.estimate_net_charge(universe, verdicts=verdicts, metal_sites=metal_sites,
                                      ligand_charges=ligand_charges)
    msgs = [f"charge of {label!r} is unknown and was treated as 0 for this estimate"
           for label in estimate.unaccounted]
    charge = estimate.net_charge
    count = round(abs(charge))
    if count == 0:
        return IonizeResult(True, universe, int(universe.atoms.n_atoms), 0,
                            charge, charge, warnings=msgs)

    ion_resname = anion if charge > 0 else cation
    placed = IP.place_ions(universe, count, ion_resname, water_resname=water_resname)
    if not placed.ok:
        return IonizeResult(False, error=placed.error, charge_before=charge, warnings=msgs)

    charge_after = charge - placed.n_placed if charge > 0 else charge + placed.n_placed
    return IonizeResult(True, placed.universe, int(placed.universe.atoms.n_atoms),
                        placed.n_placed, charge, charge_after, warnings=msgs)


def extract_gmx_error(log: str) -> str:
    """The last few error-ish lines of a ``gmx`` subprocess's combined
    stdout+stderr -- shared with :mod:`prothub.builds.gromacsprep.native`,
    which shells out to ``gmx pdb2gmx``/``gmx editconf`` the same way."""
    lines = [l.strip() for l in log.splitlines()
             if any(k in l.lower() for k in
                    ("error", "fatal", "failed", "can't", "couldn't"))]
    return "\n".join(dict.fromkeys(lines[-8:])) or "gmx did not produce output (see log)."
