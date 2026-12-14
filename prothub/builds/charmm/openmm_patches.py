"""Apply a CHARMM ``PRES`` patch to an OpenMM ``Topology``/``System``
programmatically, bypassing OpenMM's declarative ``<Patch>`` XML entirely.

Why bypass it: ParmEd's OpenMM-XML export silently drops multi-residue
patches (confirmed against both ``DISU`` and ``PHEM`` -- correctly parsed
into ParmEd's own internal ``CharmmParameterSet.patches``, absent from the
written XML). Even a hand-written ``<Patch>`` couldn't fully replicate one
anyway: OpenMM's patch schema only has six verbs (``AddAtom``, ``AddBond``,
``ChangeAtom``, ``RemoveAtom``, ``RemoveBond``, ``RemoveExternalBond``) --
nothing for angles or dihedrals at all, while CHARMM patches routinely need
exactly that. Heme's ``PHEM`` explicitly deletes two angle terms that a
naive bond-graph auto-generation would otherwise add incorrectly (see
:func:`finalize_patch`) -- CHARMM's own patch language is strictly more
expressive than OpenMM's declarative one for this class of patch, not a
gap ParmEd happens to have.

The approach, verified end-to-end against a real heme/His-coordinated
structure (myoglobin):

1. :func:`apply_patch_topology_changes` adds the patch's new bond(s)
   directly to the ``Topology`` (mirrors ``createDisulfideBonds()``'s own
   approach for the one patch OpenMM handles natively) and deletes any
   already-existing atoms the patch removes -- see its own docstring for
   why those two actions don't necessarily happen at the same point
   relative to ``addHydrogens()``. The bond alone gets most angle/dihedral
   terms correct for free too -- confirmed empirically via disulfides,
   where the SG-SG bond alone produced correct surrounding angle terms
   with no explicit angle declaration anywhere -- via OpenMM's normal
   global-bond-graph auto-generation, wherever a matching type-triple/
   quadruple parameter already exists in the loaded force field.
2. A residue whose new external bond gives it a genuinely different
   connectivity than any registered template (heme's axial His) will not
   auto-match; force it via ``residueTemplates`` *and* ``ignoreExternalBonds
   =True`` on your own ``createSystem()`` call -- the template's internal
   atom/bond pattern still has to match on its own merits, but the new
   cross-residue bond itself (indistinguishable, from a single residue's
   perspective, from any other bond leaving its atom set) needs to be
   exempted from that check, or even an explicitly forced template is
   rejected (see the caveat in :func:`finalize_patch`'s docstring about
   resolving ``slot_atoms`` from the *final* topology object, not an
   earlier copy).
3. :func:`apply_patch_atom_changes` -- once the ParmEd ``Structure`` exists
   (after ``openmm_typer.apply_charmm_types``): apply the patch's own
   explicit ``ATOM`` retype/recharge lines on top. Forcing a template past
   step 2's external-bond check only gets you *some* template's charges
   for the atoms it retains, not necessarily the right ones for this
   specific patched state -- confirmed the hard way (disulfides: the
   nearest-matching forced template is a free thiolate anion's, and
   skipping this step silently produced the wrong net charge sign on a
   real 6-disulfide structure, -6 instead of +6).
4. :func:`finalize_patch` -- after the ``System`` exists: zero out
   whatever angle/dihedral terms the patch's own ``DELETE ANGLE``/``DELETE
   DIHE`` says shouldn't exist. Auto-generation has no way to know these
   must be excluded -- it matches purely by type, and CHARMM's own real
   parameter tables often cover both the wanted and unwanted type-triple
   with a single generic entry (heme: one ``NPH FE NPH`` angle type
   matches all 6 pyrrolic-N...Fe...pyrrolic-N triples, not just the 4
   CHARMM's real parameterization intends -- confirmed against a real
   psfgen-built reference PSF, which has exactly 4).

Explicit non-goal: applying a patch's own ``add_angles``/``add_dihedrals``/
``add_impropers`` by hand. For heme, every one of those type-triples
already has a matching generic parameter in the base force field, so
auto-generation reproduces them for free (verified). A patch whose new
bond needs a genuinely novel angle/dihedral parameter -- one auto-
generation can't find because no generic type-triple entry covers it, only
the patch's own explicit parameter block does -- isn't handled by this
module yet; :data:`PatchSpec` already carries what's needed
(``add_angles``/``add_dihedrals``/``add_impropers``, parseable alongside
matching values from the same ``CharmmParameterSet``), so extending this
is a matter of injecting those as explicit Force terms, not a redesign.
"""
from __future__ import annotations

from typing import List, Optional, Sequence

import openmm as mm
import openmm.app as app

from .charmm_stream import PatchSpec


def _resolve(slot_atoms: Sequence[app.topology.Residue], slot: int, name: str) -> Optional[app.topology.Atom]:
    residue = slot_atoms[slot - 1]
    return next((a for a in residue.atoms() if a.name == name), None)


def _strip_trailing_digits(name: str) -> str:
    return name.rstrip("0123456789")


def _resolve_for_deletion(slot_atoms: Sequence[app.topology.Residue], slot: int, name: str,
                           required: bool) -> Optional[app.topology.Atom]:
    """Like :func:`_resolve`, but for an atom the patch means to *delete*,
    where the risk of a naming mismatch is real: an atom ``addHydrogens()``
    itself just added can carry a different digit-suffix variant of the
    CHARMM-canonical name the patch was written against (confirmed: it
    names a free cysteine's thiol hydrogen ``HG`` where the real CHARMM
    template -- and the patch text itself, both read from the same
    ``top_all36_prot.rtf`` -- say ``HG1``).

    Falls back to a same-digit-stripped-prefix match (``HG1`` -> ``HG``)
    when the exact name isn't found and exactly one atom in the residue
    matches that relaxed form -- deliberately narrow (declines rather than
    guesses when more than one atom could match), not a general fuzzy
    search.

    ``required``: whether a target that resolves to nothing at all (not
    even loosely) is an error or a legitimate no-op. It's a genuine error
    when the atom is expected to already exist (the caller's slot mapping
    or the patch's own applicability assumption would otherwise be wrong,
    silently, exactly the kind of thing this whole function exists to
    catch) -- but a legitimate no-op for a caller that intentionally calls
    this before ``addHydrogens()``, where an atom ``addHydrogens`` would
    otherwise have added genuinely doesn't exist yet either way (see
    :func:`apply_patch_topology_changes`'s timing note).
    """
    residue = slot_atoms[slot - 1]
    atoms = list(residue.atoms())
    exact = next((a for a in atoms if a.name == name), None)
    if exact is not None:
        return exact
    stripped = _strip_trailing_digits(name)
    candidates = [a for a in atoms if _strip_trailing_digits(a.name) == stripped]
    if len(candidates) == 1:
        return candidates[0]
    if not required and not candidates:
        return None
    raise ValueError(
        f"DELETE ATOM {slot}{name}: no atom named {name!r} in residue "
        f"{residue.name}{residue.id} (slot {slot}), and "
        f"{'no' if not candidates else 'more than one'} atom matches the "
        f"relaxed name {stripped!r} either -- got {[a.name for a in atoms]}")


def apply_patch_topology_changes(modeller: app.Modeller, spec: PatchSpec,
                                  slot_atoms: Sequence[app.topology.Residue],
                                  require_existing_deletions: bool = True) -> None:
    """Delete the patch's removed atoms and add the patch's new bond(s)
    directly to the ``Topology``.

    Timing is the caller's call, not fixed by this function, and gets
    different answers for different atoms:

    - An atom the patch deletes that's *already present* (e.g. DISU's
      ``HG1``, once real hydrogens exist) -- call this after
      ``addHydrogens()``, so there's something to actually delete. This is
      the common case, and ``require_existing_deletions`` defaults to
      ``True`` for it: a delete target that resolves to nothing at all
      (not even under a plausible digit-suffix naming variant -- see
      :func:`_resolve_for_deletion`) is treated as an error, since it
      means the caller's slot mapping or the patch's own applicability
      assumption is wrong, and silently doing nothing would build an
      incorrect topology without any signal that something's off.
    - An atom the patch deletes that ``addHydrogens()`` would otherwise
      *add* (e.g. PHEM doesn't delete anything, but the general case is a
      coordinating residue's would-be proton, like a His's epsilon H) --
      calling this before ``addHydrogens()`` can't act on it since it
      doesn't exist yet either way; pass ``require_existing_deletions=
      False`` for that call so it's treated as a legitimate no-op instead
      of an error, and separately have the caller pick the correct
      tautomer directly via ``addHydrogens``'s own ``variants`` argument,
      so the atom is never added in the first place (verified working
      this way for PHEM's axial His -- see :mod:`openmm_patches`'s module
      docstring).

    The bond addition has no such ordering constraint by itself, but doing
    it before ``addHydrogens()`` is what lets hydrogen placement see the
    residue's final connectivity (relevant when the new bond changes which
    hydrogens *should* be added, as for a disulfide's ``SG``) -- so the
    natural split is: add bonds before ``addHydrogens()``, delete
    already-existing atoms after.

    ``slot_atoms[i]`` is the ``Residue`` for patch-residue slot ``i+1``
    (the spec is 1-indexed, matching CHARMM's own ``patch NAME 1:... 2:...``
    convention).

    Calling this again for a *different* patch on the same ``modeller``
    after this call deleted anything: re-resolve that next call's own
    ``slot_atoms`` fresh from ``modeller.topology.residues()`` first --
    ``Modeller.delete()`` rebuilds ``modeller.topology`` from scratch (a
    fresh ``Topology``, not an in-place edit), so any ``Residue``/``Atom``
    resolved before this call is stale afterward. (This function protects
    itself against exactly this for its *own* two steps -- see the
    re-resolution below -- but can't protect a caller's later, separate
    call.)
    """
    to_delete = [a for s, n in spec.delete_atoms
                 if (a := _resolve_for_deletion(slot_atoms, s, n, require_existing_deletions)) is not None]
    if to_delete:
        modeller.delete(to_delete)
        # modeller.topology is now a different object than when slot_atoms
        # was resolved -- re-resolve by (chain, resname, resid) identity
        # before using it again, or the add_bonds step below silently adds
        # bonds between atoms that no longer belong to modeller.topology
        # at all (confirmed: ParmEd's own topology/system loader then
        # can't find them and raises a bare KeyError with no indication
        # this is the cause).
        wanted = {(r.chain.id, r.name, r.id) for r in slot_atoms}
        by_key = {(r.chain.id, r.name, r.id): r for r in modeller.topology.residues()
                  if (r.chain.id, r.name, r.id) in wanted}
        slot_atoms = [by_key[(r.chain.id, r.name, r.id)] for r in slot_atoms]
    existing = {frozenset((b[0].index, b[1].index)) for b in modeller.topology.bonds()}
    for s1, n1, s2, n2 in spec.add_bonds:
        a1, a2 = _resolve(slot_atoms, s1, n1), _resolve(slot_atoms, s2, n2)
        if a1 is None or a2 is None:
            continue
        key = frozenset((a1.index, a2.index))
        if key in existing:
            continue  # already bonded (e.g. a raw structure's own parser already
                       # detected this contact) -- Topology.addBond has no
                       # duplicate guard of its own, and a second copy of the
                       # same bond would double its contribution wherever the
                       # force field auto-generates terms from the bond graph
        modeller.topology.addBond(a1, a2)
        existing.add(key)


def apply_patch_atom_changes(structure, topology: app.Topology, spec: PatchSpec,
                              slot_atoms: Sequence[app.topology.Residue]) -> None:
    """Apply the patch's own explicit ``ATOM`` (type/charge) overrides on
    top of whatever ``openmm_typer.apply_charmm_types`` already set from
    template auto-matching.

    Needed because forcing a template past an unrecognized external bond
    (see :func:`finalize_patch`'s docstring) only gets you *some* existing,
    unrelated template's charges for the atoms it retains -- not
    necessarily the patch's own. DISU is the concrete case: the only
    template whose atom count matches a disulfide-bonded cysteine (missing
    its thiol hydrogen) happens to be a free thiolate anion's -- same atom
    count, different real chemical state, and forcing that template
    silently carries its charges (net -1 on that residue) rather than
    DISU's own neutral-bridge charges. The patch's own ``ATOM`` lines
    (``change_atoms`` here) are exactly the correction, the same way they
    are in real CHARMM: an explicit override for the handful of atoms a
    patch actually touches, layered on top of whatever the base
    residue/template already gave everything else. Confirmed necessary,
    not theoretical: omitting this step against a real 6-disulfide
    structure produced the wrong overall net charge (-6 instead of the
    correct +6) before this function was added.

    ``structure`` and ``topology`` must correspond atom-for-atom in the
    same order (true for a ParmEd Structure built via
    ``parmed.openmm.load_topology(topology, ...)`` from this same
    ``topology`` -- the same assumption ``apply_charmm_types`` relies on).
    """
    index_to_struct = {a.index: sa for a, sa in zip(topology.atoms(), structure.atoms)}
    for slot, name, typ, charge in spec.change_atoms:
        atom = _resolve(slot_atoms, slot, name)
        if atom is None:
            continue
        struct_atom = index_to_struct.get(atom.index)
        if struct_atom is None:
            continue
        struct_atom.type = typ
        struct_atom.charge = charge


def finalize_patch(system: mm.System, spec: PatchSpec,
                    slot_atoms: Sequence[app.topology.Residue]) -> int:
    """After ``createSystem()``: zero the force constant of any
    ``HarmonicAngleForce``/``PeriodicTorsionForce`` term matching one of
    the patch's own ``DELETE ANGLE``/``DELETE DIHE`` entries.

    OpenMM ``Force`` objects don't support true removal of an individual
    term once added (append-only during construction); setting its force
    constant to zero makes it contribute exactly zero energy/force, which
    is physically identical to the term not existing -- the standard
    equivalent, not a workaround.

    Caveat on ``slot_atoms``: must be residues from the *same* topology
    object actually passed to ``createSystem()`` -- if a residue is looked
    up from an earlier copy (e.g. before an internal ``addHydrogens()``
    rebuild), atom-index lookups here will silently target the wrong
    particles. Resolve ``slot_atoms`` fresh from whatever topology you
    hand to ``createSystem()``.

    Returns how many terms were zeroed.
    """
    def _idx(slot: int, name: str) -> Optional[int]:
        atom = _resolve(slot_atoms, slot, name)
        return atom.index if atom is not None else None

    angle_targets = []
    for s1, n1, s2, n2, s3, n3 in spec.delete_angles:
        i1, i2, i3 = _idx(s1, n1), _idx(s2, n2), _idx(s3, n3)
        if None not in (i1, i2, i3):
            angle_targets.append((i1, i2, i3))

    dihedral_targets = []
    for s1, n1, s2, n2, s3, n3, s4, n4 in spec.delete_dihedrals:
        i1, i2, i3, i4 = _idx(s1, n1), _idx(s2, n2), _idx(s3, n3), _idx(s4, n4)
        if None not in (i1, i2, i3, i4):
            dihedral_targets.append((i1, i2, i3, i4))

    zeroed = 0
    for force in system.getForces():
        if isinstance(force, mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                p1, p2, p3, angle, k = force.getAngleParameters(i)
                for a, b, c in angle_targets:
                    if p2 == b and {p1, p3} == {a, c}:
                        force.setAngleParameters(i, p1, p2, p3, angle, k * 0)
                        zeroed += 1
                        break
        elif isinstance(force, mm.PeriodicTorsionForce) and dihedral_targets:
            for i in range(force.getNumTorsions()):
                p1, p2, p3, p4, per, phase, k = force.getTorsionParameters(i)
                for a, b, c, d in dihedral_targets:
                    if ((p1, p2, p3, p4) == (a, b, c, d)
                            or (p1, p2, p3, p4) == (d, c, b, a)):
                        force.setTorsionParameters(i, p1, p2, p3, p4, per, phase, k * 0)
                        zeroed += 1
                        break
    return zeroed
