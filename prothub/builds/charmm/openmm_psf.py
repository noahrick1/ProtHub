"""Generate a CHARMM PSF via OpenMM's ``ForceField`` instead of VMD/psfgen.

A second, VMD-free backend for :func:`prothub.builds.charmm.psfbuilder.generate_psf`,
implementing the same contract (same arguments, same
:class:`~prothub.builds.charmm.psfbuilder.PSFResult`) so the two are interchangeable --
see :mod:`prothub.builds.charmm.backend` for the dispatcher and how a caller picks one.

Why it exists: VMD is the project's one proprietary dependency
(non-commercial academic license, per-recipient registration), and psfgen
is the only thing it was needed for on the PSF path. This backend removes
that dependency for the cases it covers, at the cost of reimplementing what
``autopsf`` does for free.

What ``autopsf`` does that has to be rebuilt here explicitly:

* **Residue naming.** autopsf aliases PDB names to CHARMM ones itself
  (HIS->HSD, HOH->TIP3, CA->CAL). Here that happens in two places for two
  different reasons: non-standard residues (ligands, cofactors, ions) are
  renamed *before* OpenMM sees them, because hydrogen-definition
  registration and template forcing are both exact-name-keyed; standard
  protein/nucleic/water residues are left alone through the whole OpenMM
  stage (``Modeller``'s hydrogen placement and variant selection are
  written against PDB names) and renamed only at the end, on the finished
  ParmEd ``Structure``, via ``openmm_typer.apply_default_resname_aliases``.
* **Disulfides.** Always managed explicitly here, regardless of the
  caller's ``manage_disulfides`` flag -- see :func:`generate_psf`'s own
  note. This is a correctness requirement, not a preference.
* **Patches.** Applied programmatically (:mod:`openmm_patches`), because
  OpenMM's declarative ``<Patch>`` XML can't express what CHARMM patches
  actually do -- see that module's docstring.
* **Atom typing.** OpenMM's ``System`` carries only numeric parameters, not
  the symbolic CHARMM type strings a PSF needs; :mod:`openmm_typer`
  recovers them.
* **The bonded sections of the PSF itself.** Not derivable from the built
  ``System`` at all -- see :mod:`openmm_struct`, which rebuilds them.
* **Repairing what a deposited structure leaves out.** ``autopsf`` guesses
  missing atoms and segments a broken chain without comment; OpenMM's
  template matching rejects both outright. See
  :func:`_complete_partial_residues` and :func:`_split_chains_at_breaks`.

Verified against psfgen on five structures, requiring not just the same
atom count and net charge but the *same PSF* -- every bond, angle,
dihedral, improper, CMAP cross-term, atom type and charge identical (see
``tests/test_openmm_psf.py``): a plain protein; a structure combining six
disulfides, a CGenFF ligand, a calcium ion, water and insertion codes; a
heme coordinated to an axial histidine through CHARMM's ``PHEM`` patch; a
four-chain structure with an unmodelled loop, five partly-resolved side
chains and missing terminal oxygens; and a set of membrane lipids
(POPC/POPE/POPS/POPG/DPPC).

Which CHARMM revision is in play is a question about the *parameter* file,
not this code: CHARMM36 and CHARMM36m share one protein topology
(``top_all36_prot.rtf``), and a PSF records atom identity and connectivity
with no force constants at all. The 36m refinements therefore cannot
change what is written here; they are applied by the simulation engine
from ``par_all36m_prot.prm``, which is what :mod:`toppar` already selects.

Known limits, deliberately reported rather than papered over (each returns
a failed :class:`PSFResult` naming what it could not do, never a
silently-wrong PSF):

* A non-standard residue with no topology in the pool can't be built --
  same as the psfgen path, which fails the same way.
* A patch whose new bond needs a genuinely novel angle/dihedral parameter
  (one no generic type-triple in the loaded force field covers) isn't
  handled -- see :mod:`openmm_patches`' "explicit non-goal" note.
* Resname aliasing for PDB-truncated names (``toppar.find_truncation_
  candidates``) is honoured by rewriting the residue name before OpenMM
  sees it, which covers the lookup, but is not itself covered by the
  differential tests.
* Nucleic acids and carbohydrates are reachable in principle
  (``charmm36.xml`` carries them) but neither is covered by the
  differential tests.
* A *solvated* system is untested at this size: every verified case is a
  few thousand atoms, where a real solvated membrane is hundreds of
  thousands. Nothing here scales with anything worse than the bond graph,
  but that is reasoning, not measurement.

Building a PSF here is also several times slower than psfgen (seconds
rather than under one), dominated by loading ``charmm36.xml`` and by
``createSystem``. Converted ligand XML is cached (:mod:`openmm_ligand`)
because that part would otherwise dominate everything else.
"""
from __future__ import annotations

import tempfile
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from ...core.io_pdb import universe_to_pdb_string
from . import charmm_stream, openmm_ligand, openmm_struct, toppar
from .psfbuilder import (PSFResult, _psf_summary, _renumber_insertion_codes,
                         _restore_scalar_columns)

try:
    import openmm.app as app
    import parmed
    HAVE_OPENMM = True
except ImportError:                                    # pragma: no cover
    HAVE_OPENMM = False


# Biopolymer and water residues in their PDB spelling, which must keep that
# spelling all the way through the OpenMM stage: ``Modeller``'s hydrogen
# placement and its ``variants`` mechanism are both written against PDB
# names, so renaming HIS to its CHARMM name HSD up front leaves hydrogens
# unplaceable ("similar to HSD, but missing 7 hydrogen atoms"). These are
# renamed at the very end instead, on the finished ParmEd Structure.
_STANDARD_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH",
    "LYN", "MSE", "PYL", "SEC",
    "A", "C", "G", "U", "T", "DA", "DC", "DG", "DT", "DU",
    "RA", "RC", "RG", "RU", "ADE", "CYT", "GUA", "THY", "URA",
    "HOH", "WAT", "H2O", "SOL", "TIP", "TIP3", "TIP3P", "TIP4", "SPC",
}

_ff_resname_cache: Optional[Set[str]] = None


def _forcefield_resnames() -> Set[str]:
    """Every residue name the bundled ``charmm36.xml`` defines a template for.

    Read from the file rather than hardcoded. The base CHARMM36 port is far
    broader than the biopolymer set it is easy to assume -- 801 templates,
    lipids (POPC, POPE, POPS, POPG, DPPC), cholesterol and much of CGenFF
    included -- and a hardcoded list that understates it does real damage:
    a residue wrongly believed to be unknown gets sent through a ligand
    conversion that pulls in the whole CGenFF base library, once per
    residue name, to produce a template the force field already had.

    Parsed with a regex rather than by constructing a ``ForceField``,
    because building one costs seconds and this only needs the names.
    """
    global _ff_resname_cache
    if _ff_resname_cache is None:
        import os
        import re
        path = os.path.join(os.path.dirname(app.__file__), "data", "charmm36.xml")
        try:
            text = Path(path).read_text(errors="ignore")
            _ff_resname_cache = {m.upper() for m in
                                 re.findall(r'<Residue name="([^"]+)"', text)}
        except OSError:
            _ff_resname_cache = set()
    return _ff_resname_cache


def _is_covered_by_base(resname: str) -> bool:
    """True if the base force field already provides this residue, so no
    per-ligand topology conversion is needed for it.

    Deliberately a *different* question from "is this a standard residue"
    (:data:`_STANDARD_RESNAMES`, which is about whether renaming is safe).
    Conflating the two breaks both ways: HIS is standard but absent from
    the force field under that spelling, while POPC is not standard at all
    yet fully covered.
    """
    ru = resname.upper()
    return ru in _STANDARD_RESNAMES or ru in _forcefield_resnames()


def _ion_resnames() -> Set[str]:
    """Residue names defined by the water/ions stream file itself -- read
    from the real file rather than hardcoded, so it tracks whatever ion set
    the resolved CHARMM distribution actually ships."""
    path = toppar._base_file("toppar_water_ions_namd.str")
    return toppar._resis_and_pres_in(path)[0] if path else set()


def _build_overrides(prepared: Sequence["_PreparedPatch"], topology, types_by_index):
    """Translate every applied patch's own bonded-term declarations into
    index-space corrections for :func:`openmm_struct.build_structure`.

    Atom lookup goes through the CHARMM canonical names recovered by
    :func:`openmm_typer.capture_charmm_types`, not the topology's own atom
    names, for the same reason the improper/CMAP cards do -- the patch text
    is written against CHARMM naming.
    """
    overrides = openmm_struct.BondedOverrides()
    for item in prepared:
        slots = [ref.resolve(topology) for ref in item.slots]
        names: List[Dict[str, int]] = []
        for residue in slots:
            names.append({types_by_index[a.index][1]: a.index for a in residue.atoms()})

        def idx(slot: int, name: str) -> Optional[int]:
            if not 1 <= slot <= len(names):
                return None
            return names[slot - 1].get(name)

        def resolve_all(entries, arity):
            out = []
            for entry in entries:
                got = [idx(entry[n * 2], entry[n * 2 + 1]) for n in range(arity)]
                if None not in got:
                    out.append(tuple(got))
            return out

        for i, j, k in resolve_all(item.spec.delete_angles, 3):
            overrides.delete_angles.add(openmm_struct._angle_key(i, j, k))
        for quad in resolve_all(item.spec.delete_dihedrals, 4):
            overrides.delete_dihedrals.add(openmm_struct._dihedral_key(*quad))

        # A patch that forbids autogeneration (PHEM says so in its own
        # comment; prothub.builds.charmm.patches records it as no_regenerate) supplies
        # every term across its new bonds itself -- so enumeration must be
        # suppressed there and only the patch's explicit cards used.
        if getattr(item.call, "no_regenerate", False):
            for s1, n1, s2, n2 in item.spec.add_bonds:
                a, b = idx(s1, n1), idx(s2, n2)
                if a is not None and b is not None:
                    overrides.frozen_bonds.add(frozenset((a, b)))
            overrides.add_angles += resolve_all(item.spec.add_angles, 3)
            overrides.add_dihedrals += resolve_all(item.spec.add_dihedrals, 4)
            overrides.add_impropers += resolve_all(item.spec.add_impropers, 4)
    return overrides


def _segid_for_chain():
    """A stable, unique, PSF-legal (<=4 character) segid per OpenMM chain.

    Prefers the chain's own PDB chain ID so the built PSF stays readable
    against the input, falling back to a positional ``P<n>`` when a chain
    has no usable ID. Uniqueness is enforced across chains because
    :func:`prothub.builds.charmm.psfbuilder.merge_psfs` and ``read_psf_segids`` both key
    on segid, and two chains sharing one would silently merge into a single
    segment.
    """
    assigned: Dict[int, str] = {}
    used: Set[str] = set()

    def resolve(chain) -> str:
        if id(chain) in assigned:
            return assigned[id(chain)]
        base = "".join(ch for ch in str(chain.id or "") if ch.isalnum())[:4].upper()
        if not base:
            base = f"P{chain.index + 1}"
        segid = base
        n = 1
        while segid in used:
            n += 1
            suffix = str(n)
            segid = base[:4 - len(suffix)] + suffix
        used.add(segid)
        assigned[id(chain)] = segid
        return segid

    return resolve


def _canonical_resname(resname: str) -> str:
    """The CHARMM topology name for a PDB residue name (HEM->HEME,
    CA->CAL), but only when the pool actually defines that name -- an alias
    pointing at a residue no loaded topology file declares would just move
    the failure somewhere less clear."""
    target = toppar.RESNAME_ALIASES.get(resname.upper())
    if target and toppar.files_for_residue(target):
        return target
    return resname.upper()


class _ResRef:
    """A residue identity that survives topology rebuilds.

    ``Modeller.addHydrogens()`` and ``Modeller.delete()`` each build a
    brand-new ``Topology`` rather than editing in place, so any ``Residue``
    object held across one of those calls is stale -- it belongs to an
    object no longer being built. Re-resolving by (chain id, residue name,
    residue id) is stable across both, since neither renames or renumbers.
    """

    __slots__ = ("chain_id", "name", "id")

    def __init__(self, residue) -> None:
        self.chain_id = residue.chain.id
        self.name = residue.name
        self.id = residue.id

    def key(self) -> Tuple[str, str, str]:
        return (self.chain_id, self.name, self.id)

    def resolve(self, topology):
        for residue in topology.residues():
            if (residue.chain.id, residue.name, residue.id) == self.key():
                return residue
        raise KeyError(f"residue {self.name}{self.id} (chain {self.chain_id}) "
                       "not found in the current topology")


def _topology_without_bonds(topology, drop: Set[frozenset]):
    """A copy of ``topology`` with the given bonds (as frozensets of atom
    index pairs) removed.

    ``Topology`` has no ``removeBond``, so this rebuilds it. Needed because
    ``PDBFile`` creates bonds from a deposited structure's own ``CONECT``
    records -- including SG-SG disulfides -- before any of this module's
    code runs, and a disulfide bond that arrives that way carries none of
    the ``DISU`` patch's charge corrections with it.
    """
    new_top = app.Topology()
    new_top.setPeriodicBoxVectors(topology.getPeriodicBoxVectors())
    atom_map = {}
    for chain in topology.chains():
        new_chain = new_top.addChain(chain.id)
        for residue in chain.residues():
            new_res = new_top.addResidue(residue.name, new_chain, residue.id,
                                         residue.insertionCode)
            for atom in residue.atoms():
                atom_map[atom] = new_top.addAtom(atom.name, atom.element, new_res, atom.id)
    for bond in topology.bonds():
        if frozenset((bond[0].index, bond[1].index)) in drop:
            continue
        new_top.addBond(atom_map[bond[0]], atom_map[bond[1]], bond.type, bond.order)
    return new_top


def _find_sg_sg_bonds(topology) -> Set[frozenset]:
    """Every SG-SG bond in the topology, as index-pair frozensets."""
    return {frozenset((b[0].index, b[1].index)) for b in topology.bonds()
            if b[0].name == "SG" and b[1].name == "SG"}


# ---------------------------------------------------------------------------
# patch translation: prothub's backend-agnostic PatchCall -> a real PatchSpec
# ---------------------------------------------------------------------------
def _library_patch_spec(name: str) -> Optional[charmm_stream.PatchSpec]:
    """Parse a named CHARMM library patch (DISU, PHEM, ASPP, ...) out of
    whichever pool file declares it. ``None`` if the pool has no such PRES,
    which the caller reports by name rather than guessing a substitute."""
    for path in reversed(toppar.files_for_patch(name)):
        try:
            return charmm_stream.parse_patch(path.read_text(errors="ignore"), name)
        except (ValueError, OSError):
            continue
    return None


def _generic_patch_spec(call, universe) -> charmm_stream.PatchSpec:
    """Build a :class:`PatchSpec` for an auto-generated metal-coordination
    patch directly from its :class:`~prothub.builds.charmm.patches.PatchCall`.

    The psfgen path renders these as ``PRES`` text for psfgen to parse
    (:func:`prothub.builds.charmm.patches.render`); here the same information goes
    straight into the spec the programmatic applier consumes, so there's no
    round-trip through CHARMM syntax. Angles/dihedrals around the new bond
    are left to the force field's own auto-generation, exactly as the
    psfgen path leaves them to ``regenerate angles dihedrals``.
    """
    metal_name = str(universe.atoms[call.slots[0]].name).strip()
    add_bonds = []
    delete_atoms = []
    for bond in call.bonds:
        donor_name = str(universe.atoms[bond.donor_index].name).strip()
        add_bonds.append((1, metal_name, bond.donor_slot, donor_name))
        if bond.delete_h:
            delete_atoms.append((bond.donor_slot, bond.delete_h))
    return charmm_stream.PatchSpec(name=call.name, n_residues=len(call.slots),
                                   delete_atoms=delete_atoms, add_bonds=add_bonds)


class _PreparedPatch:
    """A patch resolved against the structure: its spec, the residues each
    slot maps to (as rebuild-surviving refs), and any hydrogen-variant or
    template forcing it implies."""

    def __init__(self, call, spec: charmm_stream.PatchSpec, slots: List[_ResRef]) -> None:
        self.call = call
        self.spec = spec
        self.slots = slots
        self.variants: Dict[Tuple[str, str, str], str] = {}
        self.templates: Dict[Tuple[str, str, str], str] = {}


# PHEM coordinates the heme iron to a histidine's NE2 or ND1. Whichever
# nitrogen is the donor must carry no proton, so the *other* tautomer is
# what has to be built -- and PHEM itself has no DELETE ATOM to remove a
# wrongly-placed one (verified against the real patch in
# toppar_all36_prot_heme.str), so it has to be right before hydrogens are
# added at all. Modeller's variant names are PDB-style (HID/HIE); the
# force field template names for the same two states are CHARMM-style.
_HIS_DONOR_STATE = {
    "NE2": ("HID", "HSD"),   # donor NE2 -> proton on ND1
    "ND1": ("HIE", "HSE"),   # donor ND1 -> proton on NE2
}


def _prepare_patches(patch_set, universe, topology) -> Tuple[List[_PreparedPatch], List[str]]:
    """Resolve every :class:`PatchCall` against the pre-hydrogen topology.

    Slot atom indices index the (insertion-code-fixed) universe, and the
    OpenMM topology is built from a PDB written from that same universe in
    the same order, so an index maps straight through to an atom -- and its
    residue is the slot residue. Returns ``(prepared, problems)``; a call
    whose patch the pool doesn't define contributes a problem string and no
    prepared patch, so a caller can report every missing patch at once.
    """
    atoms = list(topology.atoms())
    prepared: List[_PreparedPatch] = []
    problems: List[str] = []
    for call in patch_set.calls:
        if call.named:
            spec = _library_patch_spec(call.name)
            if spec is None:
                problems.append(f"patch {call.name}: no PRES by that name in the "
                                "topology pool (download the CHARMM36 toppar set, "
                                "or import the file that defines it)")
                continue
        else:
            spec = _generic_patch_spec(call, universe)

        try:
            slots = [_ResRef(atoms[i].residue) for i in call.slots]
        except IndexError:
            problems.append(f"patch {call.name}: atom index out of range for this "
                            "structure (it was built against a different one)")
            continue

        item = _PreparedPatch(call, spec, slots)
        if call.name.upper() == "PHEM":
            donor_name = str(universe.atoms[call.slots[0]].name).strip().upper()
            state = _HIS_DONOR_STATE.get(donor_name)
            if state is None:
                problems.append(f"patch PHEM: axial ligand atom {donor_name!r} is "
                                "neither NE2 nor ND1 — cannot pick a histidine "
                                "tautomer for it")
                continue
            variant, template = state
            item.variants[slots[0].key()] = variant
            item.templates[slots[0].key()] = template
        prepared.append(item)
    return prepared, problems


# ---------------------------------------------------------------------------
# main entry point
# ---------------------------------------------------------------------------
def generate_psf(universe, out_psf, patches=None, manage_disulfides: bool = False,
                 resname_aliases: Optional[Dict[str, str]] = None) -> PSFResult:
    """Build a CHARMM PSF from ``universe`` using OpenMM, no VMD required.

    Same signature and return type as
    :func:`prothub.builds.charmm.psfbuilder.generate_psf` -- see
    :mod:`prothub.builds.charmm.backend`.

    ``manage_disulfides`` is accepted for signature compatibility but does
    not gate anything here: this backend *always* manages disulfides
    explicitly. It has to. ``PDBFile`` builds bonds from a deposited
    structure's own ``CONECT`` records, so SG-SG bonds can already exist
    before any patching decision is made, and a disulfide that arrives that
    way is bonded without any of ``DISU``'s charge corrections -- the exact
    silently-wrong-charge failure this backend's validation exists to catch.
    So every SG-SG bond is stripped up front and re-added only through a
    real ``DISU`` patch: for the caller's confirmed pairs when ``patches``
    carries them, otherwise for pairs detected fresh here (matching what
    ``autopsf`` does by default on the psfgen path).
    """
    if not HAVE_OPENMM:
        return PSFResult(False, error="OpenMM and ParmEd are required for the "
                         "OpenMM PSF backend (conda install -c conda-forge "
                         "openmm parmed).")
    if universe.atoms.n_atoms == 0:
        return PSFResult(False, error="structure is empty")

    try:
        return _generate(universe, Path(out_psf), patches, resname_aliases or {})
    except Exception as exc:                            # noqa: BLE001
        # Deliberately broad: this pipeline drives OpenMM, ParmEd and the
        # patch applier, each of which raises its own unrelated exception
        # types, and a half-built PSF must never reach the caller as if it
        # succeeded. The message carries the real exception text through.
        return PSFResult(False, error=f"{type(exc).__name__}: {exc}")


def _apply_canonical_names(topology, resname_aliases: Dict[str, str]) -> Set[str]:
    """Rename non-standard residues to their CHARMM names, in place, and
    return the ligand/cofactor names that need their own converted topology.

    Done before OpenMM sees the structure because both hydrogen-definition
    registration and template forcing are exact-name-keyed. Standard
    protein/nucleic/water residues are deliberately left alone -- Modeller's
    hydrogen placement and variant selection are written against PDB names
    -- and get renamed at the very end instead, on the finished Structure.
    """
    ions = _ion_resnames()
    ligands: Set[str] = set()
    nonstandard: Set[str] = set()
    for residue in topology.residues():
        original = residue.name.upper()
        if original in _STANDARD_RESNAMES:
            continue                    # keep the PDB spelling (see the set's note)
        # a user-confirmed PDB-truncation resolution wins over the general
        # alias table: it was picked against this specific structure.
        canonical = (resname_aliases.get(original) or _canonical_resname(original)).upper()
        residue.name = canonical
        nonstandard.add(canonical)
        if canonical not in ions and not _is_covered_by_base(canonical):
            ligands.add(canonical)
    return ligands, nonstandard


_CHAIN_ID_ALPHABET = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"

# Longest C-N separation still counted as a real peptide bond. A peptide
# bond is ~1.33 A; the threshold is generous enough to tolerate poor
# geometry in a low-resolution model while being nowhere near the tens of
# angstroms an unmodelled gap leaves behind.
_MAX_PEPTIDE_BOND = 2.5


def _split_chains_at_breaks(topology, positions) -> Tuple[object, int]:
    """Start a new chain wherever a polymer chain is physically broken.

    A crystal structure that leaves a loop unmodelled produces two
    stretches of chain with no bond between them. ``autopsf`` treats each
    side as its own segment and caps it (``CTER`` on the residue before the
    gap, ``NTER`` on the one after), which is the chemically right answer:
    the two stretches genuinely are separate molecules as far as the model
    is concerned, and leaving the ends uncapped gives a bare carbonyl and a
    neutral amine that exist in no real protein.

    OpenMM decides termini per *chain*, not per broken stretch, so the same
    outcome is reached by splitting the chain -- after which each new end
    is an ordinary chain terminus that the force field's own terminal
    templates handle, and :func:`_complete_partial_residues` gives its
    missing terminal oxygen.

    Atom order is preserved exactly (only the chain grouping changes), so
    anything holding an atom index into this topology stays valid.
    Returns ``(topology, n_splits)``; the original topology is returned
    untouched when there is nothing to split.
    """
    import numpy as np
    from openmm import unit

    coords = np.asarray(positions.value_in_unit(unit.angstrom))

    def _linked(prev_res, res) -> bool:
        """Is there a real polymer bond between two consecutive residues?

        Checked by distance, never by the topology's own bond list.
        ``PDBFile`` links consecutive residues of a chain from the sequence
        rather than the geometry, so an unmodelled gap arrives already
        "bonded": in a real four-chain structure it produced a C-N bond
        across 22.8 A, which is not a chemical bond by any measure and
        would have gone into the PSF as one.
        """
        c = next((a for a in prev_res.atoms() if a.name == "C"), None)
        n = next((a for a in res.atoms() if a.name == "N"), None)
        if c is None or n is None:
            return True          # not a polymer linkage; nothing to judge
        return float(np.linalg.norm(coords[c.index] - coords[n.index])) <= _MAX_PEPTIDE_BOND

    breaks = []            # first residue of each stretch following a gap
    spurious: Set[frozenset] = set()
    for chain in topology.chains():
        residues = list(chain.residues())
        for i in range(1, len(residues)):
            if _linked(residues[i - 1], residues[i]):
                continue
            breaks.append((id(chain), id(residues[i])))
            for bond in topology.bonds():
                if {id(bond[0].residue), id(bond[1].residue)} == {id(residues[i - 1]),
                                                                  id(residues[i])}:
                    spurious.add(frozenset((bond[0].index, bond[1].index)))
    if not breaks:
        return topology, 0

    break_at = {r for _c, r in breaks}
    new_top = app.Topology()
    new_top.setPeriodicBoxVectors(topology.getPeriodicBoxVectors())
    used_ids = {str(c.id) for c in topology.chains()}
    spare = [c for c in _CHAIN_ID_ALPHABET if c not in used_ids]

    atom_map = {}
    for chain in topology.chains():
        new_chain = new_top.addChain(chain.id)
        for residue in chain.residues():
            if id(residue) in break_at:
                # a fresh chain for the stretch after the gap; reuse the
                # original id if we've run out of spare letters (PDB allows
                # only one character) -- the split still separates them in
                # the topology, which is what the terminal logic reads
                new_chain = new_top.addChain(spare.pop(0) if spare else chain.id)
            new_res = new_top.addResidue(residue.name, new_chain, residue.id,
                                         residue.insertionCode)
            for atom in residue.atoms():
                atom_map[atom] = new_top.addAtom(atom.name, atom.element, new_res, atom.id)
    for bond in topology.bonds():
        if frozenset((bond[0].index, bond[1].index)) in spurious:
            continue           # the sequence-implied link across the gap
        new_top.addBond(atom_map[bond[0]], atom_map[bond[1]], bond.type, bond.order)
    return new_top, len(breaks)


def _complete_partial_residues(topology, positions, tmp: Path,
                                resname_aliases: Dict[str, str]):
    """Rebuild side-chain atoms that a deposited structure leaves
    unmodelled, via PDBFixer.

    Crystal structures routinely resolve a flexible side chain only
    partway, leaving e.g. an arginine with its backbone and CB but nothing
    beyond. ``autopsf`` builds those atoms itself (``guesscoord``) and the
    psfgen path therefore never sees the problem; OpenMM's ``ForceField``
    has no such step and refuses the residue outright ("No template found
    ... the set of atoms is similar to ALA, but it is missing ..."), which
    would make this backend unusable on a large fraction of real PDB
    entries. Completing them here is what makes the two backends behave the
    same way on the same input.

    Missing *whole residues* are deliberately not built. ProtHub already has
    a user-driven feature for that (:mod:`prothub.core.rebuild`), which
    reports each gap's length and how reliable a de-novo build of it would
    be before the user accepts it. Silently modelling an unresolved loop as
    a side effect of building a PSF would bypass that judgement entirely.

    A missing terminal ``OXT`` *is* added. A chain whose last residue has
    no terminal oxygen matches neither the internal nor the C-terminal
    template, and OpenMM rejects it ("the set of atoms matches GLN, but the
    bonds are different"); psfgen has no equivalent problem because
    ``autopsf`` applies ``CTER`` and builds the carboxylate itself. Adding
    it only affects structures that lack it -- the cases verified to
    reproduce psfgen exactly already carried their terminal oxygens, so
    nothing that was right changes.

    Returns ``(topology, positions, notes)`` -- ``notes`` naming every
    residue that was completed, since a rebuilt side chain is a guess and
    the user should know it happened.
    """
    from pdbfixer import PDBFixer

    work_pdb = tmp / "for_completion.pdb"
    with open(work_pdb, "w") as handle:
        # keepIds so residue/chain identity survives the round trip -- patch
        # slots were already resolved to those identities
        app.PDBFile.writeFile(topology, positions, handle, keepIds=True)

    # PDB's resName field is three characters wide, and the writer truncates
    # to it. Plenty of CHARMM residue names are four (POPC, DPPC, POPE, CHL1
    # -- most of the lipid set), so a name survives being written and comes
    # back as "POP", matching no template. Residue order and count are
    # unchanged by everything below (missing *residues* are deliberately not
    # built), so the names are simply restored positionally afterwards.
    original_names = [r.name for r in topology.residues()]

    fixer = PDBFixer(filename=str(work_pdb))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    notes: List[str] = []
    if fixer.missingAtoms:
        described = [f"{r.name} {r.id}" + (f" (chain {r.chain.id})" if r.chain.id else "")
                     + ": " + ", ".join(a.name for a in atoms)
                     for r, atoms in fixer.missingAtoms.items()]
        notes.append(
            f"{len(described)} residue(s) had unmodelled side-chain atoms, rebuilt "
            "from CHARMM geometry (positions are estimates — minimize before "
            "dynamics): " + "; ".join(sorted(described)[:8])
            + (" …" if len(described) > 8 else ""))
    if fixer.missingTerminals:
        described = [f"{r.name} {r.id}" + (f" (chain {r.chain.id})" if r.chain.id else "")
                     for r in fixer.missingTerminals]
        notes.append(f"{len(described)} chain terminus/termini had no terminal oxygen; "
                     "added: " + "; ".join(sorted(described)[:8])
                     + (" …" if len(described) > 8 else ""))
    fixer.addMissingAtoms()

    topology, positions = fixer.topology, fixer.positions
    restored = list(topology.residues())
    if len(restored) == len(original_names):
        for residue, name in zip(restored, original_names):
            residue.name = name
    else:                       # defensive: should not happen, so say so
        notes.append(f"residue count changed during atom completion "
                     f"({len(original_names)} -> {len(restored)}); residue names "
                     "were left as the completion step wrote them")
    _apply_canonical_names(topology, resname_aliases)
    return topology, positions, notes


def _build_forcefield(ligands: Set[str], nonstandard: Set[str]
                      ) -> Tuple[object, List[str], List[str]]:
    """Assemble the ForceField and register hydrogen-placement definitions.

    ``ligands`` are the residues the base force field does *not* cover, each
    needing a converted topology of its own. ``nonstandard`` is every
    non-biopolymer residue present, covered or not: all of them need
    hydrogen definitions registered, because ``Modeller``'s hydrogen
    database is separate from the force field and covers only standard
    biopolymers (see :func:`openmm_ligand.cached_hydrogen_definitions`).

    Returns ``(forcefield, hydrogen_xml_paths, problems)``. Every residue
    that can't be converted becomes a problem string rather than an
    exception, so all of them get reported together.
    """
    xmls = ["charmm36.xml", str(openmm_ligand.cached_ion_xml())]
    hydrogen_xmls: List[str] = []
    problems: List[str] = []
    for resname in sorted(ligands):
        converted = openmm_ligand.cached_ligand_xml(resname)
        if converted is None:
            problems.append(
                f"{resname}: no topology in the pool (import its CGenFF .str via "
                "the System-building panel), or the CHARMM36 parameter set it extends "
                "hasn't been downloaded yet")
            continue
        xmls.append(str(converted.ff_xml))
        hydrogen_xmls.append(str(converted.hydrogens_xml))
    for resname in sorted(nonstandard - ligands):
        table = openmm_ligand.cached_hydrogen_definitions(resname)
        if table is not None:
            hydrogen_xmls.append(str(table))
    if problems:
        return None, hydrogen_xmls, problems
    for path in hydrogen_xmls:
        app.Modeller.loadHydrogenDefinitions(path)
    return app.ForceField(*xmls), hydrogen_xmls, []


def _disulfide_patches(universe, patches):
    """The DISU calls to apply: the caller's confirmed ones if it supplied
    any, else a fresh scan. See :func:`generate_psf`'s docstring for why
    this backend never simply leaves an existing SG-SG bond alone."""
    from ...core import disulfides as DIS
    from . import patches as PA

    if patches is not None and any(c.name.upper() == "DISU" for c in patches.calls):
        return []          # already present in the caller's set; don't double up
    pairs = DIS.detect_pairs(universe)
    return PA.build_disulfide_patches(pairs).calls


def _generate(universe, out_psf: Path, patches, resname_aliases: Dict[str, str]) -> PSFResult:
    from . import patches as PA

    u, icode_warnings, resid_map = _renumber_insertion_codes(universe)

    with tempfile.TemporaryDirectory() as tmp_name:
        tmp = Path(tmp_name)
        pdb_in = tmp / "input.pdb"
        pdb_in.write_text(universe_to_pdb_string(u.atoms))

        # Two topologies, in this order for a reason. The raw one is written
        # straight from the universe, so atom N here *is* universe atom N --
        # which is what patch slots are expressed in. Completing partial
        # residues inserts atoms and breaks that correspondence, so patches
        # are resolved first, to residue *identities* (see _ResRef) that
        # survive the rebuild.
        raw = app.PDBFile(str(pdb_in))
        ligands, nonstandard = _apply_canonical_names(raw.topology, resname_aliases)
        # Splitting only regroups residues into chains, so atom indices are
        # untouched and patch resolution below still lines up.
        split_topology, n_breaks = _split_chains_at_breaks(raw.topology, raw.positions)
        if n_breaks:
            icode_warnings = icode_warnings + [
                f"{n_breaks} chain break(s) found (unmodelled gaps): each side was "
                "capped as its own chain terminus, matching what psfgen does. Use "
                "Rebuild missing residues first if the gaps should be modelled "
                "instead."]

        forcefield, _h_xmls, ff_problems = _build_forcefield(ligands, nonstandard)
        if ff_problems:
            return PSFResult(False, unmatched=sorted(ligands), warnings=icode_warnings,
                             error="Residues with no usable topology:\n• "
                                   + "\n• ".join(ff_problems))

        calls = list(patches.calls) if patches is not None else []
        calls += _disulfide_patches(u, patches)
        notes = list(patches.notes) if patches is not None else []
        patch_set = PA.PatchSet(calls=calls, notes=notes)

        prepared, patch_problems = _prepare_patches(patch_set, u, split_topology)
        if patch_problems:
            return PSFResult(False, warnings=icode_warnings,
                             error="Could not apply patches:\n• " + "\n• ".join(patch_problems))

        topology, positions, completion_notes = _complete_partial_residues(
            split_topology, raw.positions, tmp, resname_aliases)
        icode_warnings = icode_warnings + completion_notes

        # Strip every SG-SG bond the input already carried; disulfides are
        # re-established only through a real DISU patch below.
        sg_bonds = _find_sg_sg_bonds(topology)
        if sg_bonds:
            topology = _topology_without_bonds(topology, sg_bonds)

        modeller = app.Modeller(topology, positions)

        # Template forcing, collected before any topology rebuild. Every
        # converted ligand is forced to its own template: a CGenFF import
        # brings the whole base library with it, which routinely contains a
        # generic fragment that also matches the ligand's atom pattern, and
        # an ambiguous match is a hard error rather than a silent pick.
        forced: Dict[Tuple[str, str, str], str] = {}
        for residue in modeller.topology.residues():
            if residue.name.upper() in ligands:
                forced[_ResRef(residue).key()] = residue.name.upper()
        for item in prepared:
            forced.update(item.templates)

        # --- hydrogens -----------------------------------------------------
        residues = list(modeller.topology.residues())
        variant_by_key: Dict[Tuple[str, str, str], str] = {}
        for item in prepared:
            variant_by_key.update(item.variants)
            if item.call.name.upper() == "DISU":
                # Build the free thiol, then let DISU itself delete the HG
                # and retype/recharge both cysteines -- the patch's own
                # ATOM lines are what carry the correct bridged charges.
                for ref in item.slots:
                    variant_by_key.setdefault(ref.key(), "CYS")
        variants = [variant_by_key.get(_ResRef(r).key()) for r in residues]

        add_h_templates = {r: forced[_ResRef(r).key()] for r in residues
                           if _ResRef(r).key() in forced}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            modeller.addHydrogens(forcefield, variants=variants,
                                  residueTemplates=add_h_templates)

        # --- patch topology (bonds in, deleted atoms out) -------------------
        for item in prepared:
            slots = [ref.resolve(modeller.topology) for ref in item.slots]
            from .openmm_patches import apply_patch_topology_changes
            apply_patch_topology_changes(modeller, item.spec, slots)

        # --- build the System, capturing CHARMM types ----------------------
        from .openmm_patches import apply_patch_atom_changes, finalize_patch
        from .openmm_typer import apply_default_resname_aliases, capture_charmm_types

        final_templates = {}
        for residue in modeller.topology.residues():
            key = _ResRef(residue).key()
            if key in forced:
                final_templates[residue] = forced[key]

        system, types_by_index = capture_charmm_types(
            forcefield, modeller.topology, modeller.positions,
            nonbondedMethod=app.NoCutoff,
            residueTemplates=final_templates,
            # Only relaxed when a patch actually introduced a cross-residue
            # bond: such a residue's connectivity no longer matches any
            # registered template by construction, and without this even an
            # explicitly forced template is rejected. Left strict otherwise,
            # so a genuinely malformed residue still fails loudly.
            ignoreExternalBonds=bool(prepared))

        for item in prepared:
            slots = [ref.resolve(modeller.topology) for ref in item.slots]
            finalize_patch(system, item.spec, slots)

        # --- ParmEd Structure -> PSF ---------------------------------------
        # Built by openmm_struct, NOT parmed.openmm.load_topology(topology,
        # system): that route reads connectivity back out of the System's
        # generic Force objects, which turns Urey-Bradley terms into
        # fictitious covalent bonds and drops CMAP entirely -- see
        # openmm_struct's docstring for the measured comparison.
        struct = openmm_struct.build_structure(
            modeller.topology, system, types_by_index, modeller.positions,
            segid_for_chain=_segid_for_chain(),
            overrides=_build_overrides(prepared, modeller.topology, types_by_index))
        for item in prepared:
            slots = [ref.resolve(modeller.topology) for ref in item.slots]
            apply_patch_atom_changes(struct, modeller.topology, item.spec, slots)
        apply_default_resname_aliases(struct)

        out_psf.parent.mkdir(parents=True, exist_ok=True)
        out_pdb = out_psf.with_suffix(".pdb")
        struct.save(str(out_psf), format="psf", overwrite=True)
        struct.save(str(out_pdb), format="pdb", overwrite=True)
        _restore_scalar_columns(out_pdb, u)

        n_atoms, charge = _psf_summary(out_psf)
        applied = [f"{i.call.name} ({i.call.comment})" if i.call.comment else i.call.name
                   for i in prepared]
        return PSFResult(True, out_psf, out_pdb, n_atoms, charge,
                         icode_warnings, [], applied, "", "", resid_map)
