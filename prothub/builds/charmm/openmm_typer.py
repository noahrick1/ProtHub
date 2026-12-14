"""Recover real CHARMM atom types (and canonical CHARMM atom names) for a
topology built via OpenMM's ``ForceField`` + ``charmm36.xml`` -- part of the
spike into generating a PSF without VMD/psfgen (see openmm_psf.py).

The problem this solves: OpenMM's ``System`` object -- what
``ForceField.createSystem()`` returns, and what ``parmed.openmm.load_topology``
builds a PSF-writable Structure from -- only carries *numeric* per-particle
parameters (charge, mass, sigma, epsilon). It does not carry the symbolic
CHARMM type string (e.g. "CT1", "NH3", "SM") that a PSF's ATOM section needs
and that NAMD looks up bonded/nonbonded terms by. Without it, ParmEd falls
back to synthesizing generic element-based types ("C1", "H1", "N1", ...),
which is not usable against a real CHARMM36 parameter file.

``ForceField`` itself resolves the real type for every atom internally, as
part of matching each residue (patched or not -- including multi-residue
patches like DISU for disulfides) against its registered templates. That
result briefly exists as local state inside ``createSystem()`` and is
discarded once the ``System`` is built. Two ways to get it back were tried:

- The public ``ForceField.getMatchingTemplates()`` -- documented as
  "experimental, API subject to change" -- uses a different, stricter
  matching path than ``createSystem()``/``Modeller.addHydrogens()`` actually
  use, and fails outright on multi-residue patches (verified: raises on
  every disulfide-bonded CYS in a real structure, even though
  ``createSystem()`` succeeds on the identical topology).
- Calling the private ``ForceField._matchAllResiduesToTemplates()`` directly
  (the method ``createSystem()`` itself calls first) was also tried and,
  confusingly, produced ``None`` matches for the same disulfide-bonded
  residues that a real ``createSystem()`` call resolves without error on the
  same topology -- some state ``createSystem()`` relies on isn't reproduced
  by calling this method in isolation.

What actually works, used here: let ``createSystem()`` run for real (it's
proven reliable), and intercept the private
``ForceField._SystemData.recordMatchedAtomParameters(residue, template,
matches)`` call it makes internally for every residue it successfully
resolves -- that call is exactly where OpenMM itself records the type/name
match, before discarding it. Monkeypatching a private method is fragile
across OpenMM versions by nature; this is a spike, not yet hardened for
that.
"""
from __future__ import annotations

from typing import Dict, Tuple

import openmm.app as app
import openmm.app.forcefield as _ff


def capture_charmm_types(forcefield: app.ForceField, topology: app.Topology,
                          positions, **system_kwargs
                          ) -> Tuple["object", Dict[int, Tuple[str, str]]]:
    """Build the System via forcefield.createSystem(), capturing each atom's
    matched CHARMM type and canonical (template) name as a side effect.

    Returns ``(system, types_by_index)`` where ``types_by_index`` maps each
    atom's ``topology`` index to ``(charmm_type, canonical_name)``.
    """
    captured: Dict[int, Tuple[str, str]] = {}
    orig = _ff.ForceField._SystemData.recordMatchedAtomParameters

    def _spy(self, residue, template, matches):
        for atom, match in zip(residue.atoms(), matches):
            captured[atom.index] = (template.atoms[match].type, template.atoms[match].name)
        return orig(self, residue, template, matches)

    _ff.ForceField._SystemData.recordMatchedAtomParameters = _spy
    try:
        system = forcefield.createSystem(topology, **system_kwargs)
    finally:
        _ff.ForceField._SystemData.recordMatchedAtomParameters = orig

    n_atoms = topology.getNumAtoms()
    if len(captured) != n_atoms:
        missing = n_atoms - len(captured)
        raise RuntimeError(f"CHARMM type capture incomplete: {missing}/{n_atoms} atoms "
                            "unaccounted for (createSystem succeeded, so every atom should "
                            "have triggered recordMatchedAtomParameters -- this likely means "
                            "OpenMM's internals changed under this monkeypatch)")
    return system, captured


def apply_charmm_types(structure, topology: app.Topology,
                        types_by_index: Dict[int, Tuple[str, str]]) -> None:
    """Set ``atom.type`` and ``atom.name`` on a ParmEd Structure built via
    ``parmed.openmm.load_topology(topology, ...)`` from the captured CHARMM
    types/names, replacing ParmEd's generic element-based placeholders.

    Relies on ``load_topology`` preserving ``topology``'s atom order
    (verified empirically against a real structure -- 0 mismatches across
    3220 atoms zipped positionally).
    """
    omm_atoms = list(topology.atoms())
    if len(omm_atoms) != len(structure.atoms):
        raise ValueError(f"atom count mismatch: topology has {len(omm_atoms)}, "
                          f"structure has {len(structure.atoms)}")
    for omm_atom, struct_atom in zip(omm_atoms, structure.atoms):
        charmm_type, canonical_name = types_by_index[omm_atom.index]
        struct_atom.type = charmm_type
        struct_atom.name = canonical_name


def apply_default_resname_aliases(structure) -> None:
    """Rename residues to autopsf's own default CHARMM naming (bare PDB name
    -> CHARMM residue name: water -> TIP3, ion elements -> CHARMM ion
    residue names, HIS -> HSD) -- the same table :mod:`toppar` already uses
    for the VMD/psfgen path's own pre-flight residue check, reused here
    rather than duplicated.

    Type/charge assignment (:func:`apply_charmm_types`) already matches
    correctly regardless of the residue's *name* string (template matching
    is by element/connectivity, not the name) -- this only fixes the label
    to match what psfgen would have written, for anything downstream that
    keys off the resname (selections, PDB output, tests).

    autopsf applies HIS -> HSD unconditionally as its own default (verified:
    every real structure tested here got HSD with zero explicit protonation
    patches involved) -- a real protonation-state decision (HSE/HSP) is a
    separate, later rewrite on top of this default, not something this
    function needs to know about.
    """
    from . import toppar
    for residue in structure.residues:
        residue.name = toppar.RESNAME_ALIASES.get(residue.name.upper(), residue.name)
