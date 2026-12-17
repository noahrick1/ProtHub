"""Geometry-based ion placement, replacing solvent molecules.

Deciding how many ions a system needs is a counting problem
(read from a built topology, see :func:`prothub.core.solvate.topology_charge`); placing them is a geometry problem. Neither
VMD's ``autoionize`` nor ``gmx genion`` can run before a force field has been
chosen -- both need an existing topology (real atom charges, or a ``.tpr``)
to work from -- so unlike solvation (``gmx solvate``, pure geometry, no
topology needed), there is no existing force-field-agnostic tool to delegate
this one step to. This is new, from-scratch code. The scheme (replace water
molecules far enough from the solute and from each other) is the same basic
approach ``gmx genion``/VMD's ``autoionize`` use, evaluated directly on
coordinates instead of through an external tool -- not an energy-optimal
placement, just one that avoids the two things that would make it obviously
wrong: an ion in the binding site, or two ions stacked on top of each other.
"""
from __future__ import annotations

import random
import warnings
from dataclasses import dataclass
from typing import Optional

import numpy as np
import MDAnalysis as mda
from scipy.spatial import cKDTree


@dataclass
class IonPlacementResult:
    ok: bool
    universe: Optional["mda.Universe"] = None
    n_placed: int = 0
    error: str = ""
    # Index bookkeeping so a topology can be edited the same way: the original
    # atom indices that survive (ascending; every other atom was a replaced
    # water's hydrogen), and the ions' indices in the returned universe.
    keep_indices: Optional[np.ndarray] = None
    ion_indices: Optional[np.ndarray] = None


def place_ions(universe, count: int, ion_resname: str, *, water_resname: str = "HOH",
               water_oxygen_name: str = "O", min_solute_distance: float = 8.0,
               min_ion_distance: float = 5.0, seed: Optional[int] = None) -> IonPlacementResult:
    """A copy of ``universe`` with ``count`` water molecules replaced by
    ``ion_resname`` ions.

    Each replaced water keeps its own oxygen atom (renamed to the ion, at
    the oxygen's own position) and drops its hydrogens -- no atom is
    synthesized from scratch, so the ion inherits whatever the water's own
    coordinates/metadata already were, same as everything else in this
    pipeline still waiting on real force-field parameterization.

    Candidates are waters whose oxygen sits at least ``min_solute_distance``
    Å from every non-water atom (keeping ions out of the binding site/first
    solvation shell); among those, ``count`` are chosen in random order
    (seedable, for reproducible tests), rejecting any candidate within
    ``min_ion_distance`` Å of an already-chosen one (avoiding unrealistic
    ion pairing). Never raises -- a box too small/too tightly padded to fit
    the requested ion count at this spacing is reported as a failure, not an
    exception.
    """
    if count <= 0:
        return IonPlacementResult(True, universe, 0)

    solute = universe.select_atoms(f"not resname {water_resname}")
    waters_o = universe.select_atoms(f"resname {water_resname} and name {water_oxygen_name}")
    if solute.n_atoms == 0:
        return IonPlacementResult(False, error="no solute atoms -- refusing to place ions blindly")
    if waters_o.n_atoms == 0:
        return IonPlacementResult(False, error=f"no {water_resname!r} water found to replace")

    solute_tree = cKDTree(np.asarray(solute.positions, dtype=float))
    water_pos = np.asarray(waters_o.positions, dtype=float)
    dist_to_solute, _ = solute_tree.query(water_pos)
    eligible = np.where(dist_to_solute >= min_solute_distance)[0]
    if len(eligible) < count:
        return IonPlacementResult(
            False, error=f"only {len(eligible)} water molecule(s) are farther than "
                        f"{min_solute_distance:.1f} Å from the solute -- need {count} "
                        "for the confirmed net charge; box too small or padding too tight")

    rng = random.Random(seed)
    order = list(eligible)
    rng.shuffle(order)

    chosen: list = []
    chosen_pos: list = []
    for idx in order:
        if len(chosen) == count:
            break
        pos = water_pos[idx]
        if chosen_pos and float(np.linalg.norm(np.asarray(chosen_pos) - pos, axis=1).min()) < min_ion_distance:
            continue
        chosen.append(idx)
        chosen_pos.append(pos)
    if len(chosen) < count:
        return IonPlacementResult(
            False, error=f"could only place {len(chosen)}/{count} ions at least "
                        f"{min_ion_distance:.1f} Å apart -- box too small for this many "
                        "ions at this spacing")

    chosen_resindices = set(int(r) for r in waters_o.resindices[chosen])
    all_resindex = universe.atoms.resindices
    all_names = np.asarray(universe.atoms.names)
    drop_mask = np.isin(all_resindex, list(chosen_resindices)) & (all_names != water_oxygen_name)
    keep_indices = np.nonzero(~drop_mask)[0]
    new_index_of = {int(orig): j for j, orig in enumerate(keep_indices)}

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        merged = mda.Merge(universe.atoms[keep_indices])

    ion_indices = []
    for oi in waters_o.indices[chosen]:
        new_idx = new_index_of[int(oi)]
        atom = merged.atoms[new_idx]
        atom.residue.resname = ion_resname
        atom.name = ion_resname
        ion_indices.append(new_idx)

    return IonPlacementResult(True, merged, n_placed=len(chosen), keep_indices=keep_indices,
                              ion_indices=np.asarray(sorted(ion_indices), dtype=int))
