"""Assemble a CHARMM-correct ParmEd ``Structure`` (PSF-writable) from an
OpenMM ``Topology``/``System``.

Why this exists rather than just calling ``parmed.openmm.load_topology(
topology, system)``: that function rebuilds a Structure out of the
``System``'s generic OpenMM ``Force`` objects, and by the time a CHARMM
force field has been flattened into those, the distinctions a PSF needs are
already gone. Measured, as written to disk, against a psfgen-built
reference for the same structure (ubiquitin, 1405 atoms):

===================  ==================  ========
section              load_topology       psfgen
===================  ==================  ========
atoms                1405                1405
bonds                2492                1353
angles               2257                2315
dihedrals            1458                3293
impropers            1468                212
CMAP cross-terms     74                  74
===================  ==================  ========

Atom typing and charges came out right; every bonded section except CMAP
did not. The bond inflation is Urey-Bradley terms: OpenMM's CHARMM
implementation represents each UB 1-3 interaction as an extra
``HarmonicBondForce`` entry, indistinguishable downstream from a real
covalent bond, so they arrive in the PSF as fictitious bonds. The
dihedral/improper split is wrong because a ``PeriodicTorsionForce`` mixes
proper and improper terms with nothing to tell them apart, and the angle
and dihedral shortfalls are terms the force field had no parameter for --
which is a legitimate reason for OpenMM to omit a *force term*, but not a
reason to omit it from a PSF, where the term's absence silently changes
the topology NAMD is given.

CMAP happens to survive that route intact, but is rebuilt here regardless,
because it cannot come from the same source as the rest: ParmEd's CHARMM
residue templates have no CMAP support at all (they keep impropers, as a
private ``_impr``, and nothing for cross-terms), so it is read from the
topology files directly like the impropers are.

What this module does instead mirrors how psfgen builds these sections:

* **Bonds** come from the ``Topology`` itself, which is exactly the real
  covalent connectivity and nothing else (verified: 1353, matching psfgen).
* **Angles and dihedrals** are enumerated from that bond graph, the same
  thing psfgen's ``regenerate angles dihedrals`` does -- every i-j-k with
  two bonds sharing j, every i-j-k-l path across a central bond (verified:
  2315 and 3293, both matching psfgen exactly).
* **Impropers and CMAP cross-terms** cannot be derived from connectivity --
  they are declared per residue in the topology files' own ``IMPR``/
  ``CMAP`` cards -- so they are read from the RTF residue definition for
  each residue actually present, via :mod:`charmm_stream` (which already
  handles CHARMM's multi-group-per-line packing: ``IMPR N -C CA HN  C CA
  +N O`` is two impropers on one line, not one).

Atom *typing* still comes from OpenMM, which is the part it does well and
the part psfgen equivalents are hardest to reproduce -- see
:mod:`openmm_typer`. This module only takes over the bonded sections.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Set, Tuple

import parmed
from parmed.topologyobjects import Angle, Cmap, Dihedral, Improper

from . import charmm_stream, toppar

# CHARMM's inter-residue atom references inside an IMPR/CMAP card: "-C" is
# atom C of the preceding residue in the chain, "+N" atom N of the following
# one. Resolved against the real bond graph rather than by residue numbering,
# so a chain break (no peptide bond) correctly yields no term instead of
# silently coupling two residues that aren't actually connected.
_PREV, _NEXT, _SELF = -1, 1, 0


def _split_ref(token: str) -> Tuple[int, str]:
    if token.startswith("-"):
        return _PREV, token[1:]
    if token.startswith("+"):
        return _NEXT, token[1:]
    return _SELF, token


class ResidueTerms:
    """One residue definition's ``IMPR`` and ``CMAP`` cards, as
    ``(offset, atom_name)`` tuples, plus the terminal patches CHARMM would
    apply at each end of a chain."""

    __slots__ = ("impropers", "cmaps", "first_patch", "last_patch")

    def __init__(self, impropers, cmaps, first_patch="", last_patch="") -> None:
        self.impropers: List[Tuple[Tuple[int, str], ...]] = impropers
        self.cmaps: List[Tuple[Tuple[int, str], ...]] = cmaps
        self.first_patch = first_patch
        self.last_patch = last_patch


def _terminal_patch_names(text: str, block: str) -> Tuple[str, str]:
    """The (first, last) terminal patch names for one residue.

    CHARMM declares these at two levels: a file-wide ``DEFA FIRS NTER LAST
    CTER`` default, overridden per residue by its own ``PATCHING FIRS ...
    LAST ...`` line (``PATC`` is the same keyword abbreviated). A
    non-polymer -- water, an ion, a ligand -- says ``PATCHING FIRS NONE
    LAST NONE``, which is how it opts out of getting terminal chemistry
    applied to it.
    """
    first = last = ""
    for source in (text, block):          # residue's own line wins
        for line in source.splitlines():
            tokens = line.split("!", 1)[0].split()
            if len(tokens) < 3:
                continue
            head = tokens[0].upper()
            if head not in ("DEFA", "DEFAULT", "PATC", "PATCHING"):
                continue
            for i, token in enumerate(tokens[:-1]):
                key = token.upper()
                if key.startswith("FIRS"):
                    first = tokens[i + 1].upper()
                elif key.startswith("LAST"):
                    last = tokens[i + 1].upper()
    return ("" if first == "NONE" else first, "" if last == "NONE" else last)


_patch_improper_cache: Dict[str, List[Tuple[Tuple[int, str], ...]]] = {}


def patch_improper_cards(patch_name: str) -> List[Tuple[Tuple[int, str], ...]]:
    """The ``IMPR`` cards declared by a named single-residue patch (``CTER``
    contributes ``IMPR C CA OT2 OT1``, the C-terminal carboxylate's
    improper, which no residue's own RESI block carries).

    Single-residue patch cards use plain atom names, not the ``1CA``/``2FE``
    slot-prefixed form multi-residue patches use, so these are read directly
    rather than through :func:`charmm_stream.parse_patch`.
    """
    key = patch_name.upper()
    if key in _patch_improper_cache:
        return _patch_improper_cache[key]
    cards: List[Tuple[Tuple[int, str], ...]] = []
    for path in reversed(toppar.files_for_patch(key)):
        try:
            block = charmm_stream.extract_block(path.read_text(errors="ignore"), "PRES", key)
        except (OSError, ValueError):
            continue
        cards = [tuple(_split_ref(t) for t in card)
                 for card in charmm_stream.statements(block, "IMPR", 4)]
        break
    _patch_improper_cache[key] = cards
    return cards


def load_residue_terms(resnames: Set[str]) -> Dict[str, ResidueTerms]:
    """Read the ``IMPR``/``CMAP`` cards for each residue name from whichever
    pool file defines it (highest-priority file wins, matching
    :func:`toppar.files_for_residue`'s own ordering, so a user drop-in
    overrides a base definition here the same way it does everywhere else).

    Residue names with no pool definition are simply absent from the result
    -- a caller reports those separately; they'd already have failed
    template matching long before reaching this point.
    """
    out: Dict[str, ResidueTerms] = {}
    for resname in resnames:
        files = toppar.files_for_residue(resname)
        if not files:
            continue
        # The RTF declares the CHARMM name, which is not always the name the
        # structure carries: a PDB "HIS" is "RESI HSD" in the topology file,
        # so looking the block up by the structure's own name alone silently
        # finds nothing and drops that residue's impropers and CMAP term.
        names = [resname.upper()]
        alias = toppar.RESNAME_ALIASES.get(resname.upper())
        if alias and alias.upper() not in names:
            names.append(alias.upper())
        for path in reversed(files):
            text = None
            block = None
            try:
                text = path.read_text(errors="ignore")
            except OSError:
                continue
            for candidate in names:
                try:
                    block = charmm_stream.extract_block(text, "RESI", candidate)
                    break
                except ValueError:
                    continue
            if block is None:
                continue
            impropers = [tuple(_split_ref(t) for t in card)
                         for card in charmm_stream.statements(block, "IMPR", 4)]
            cmaps = [tuple(_split_ref(t) for t in card)
                     for card in charmm_stream.statements(block, "CMAP", 8)]
            first, last = _terminal_patch_names(text, block)
            out[resname.upper()] = ResidueTerms(impropers, cmaps, first, last)
            break
    return out


def _residue_neighbours(topology) -> Dict[int, Tuple[Optional[object], Optional[object]]]:
    """For every residue, its bonded predecessor and successor.

    Determined from the bond graph, not from residue numbering: two
    residues count as adjacent only if an actual bond joins them. That is
    what makes a chain break (a gap in the deposited model) produce no
    cross-residue improper or CMAP term, instead of coupling residues that
    are sequential by number but not connected in reality.
    """
    order: Dict[int, int] = {}
    residues = list(topology.residues())
    for i, residue in enumerate(residues):
        order[id(residue)] = i

    linked: Dict[int, Set[int]] = {id(r): set() for r in residues}
    for bond in topology.bonds():
        r1, r2 = bond[0].residue, bond[1].residue
        if r1 is not r2:
            linked[id(r1)].add(id(r2))
            linked[id(r2)].add(id(r1))

    by_id = {id(r): r for r in residues}
    out: Dict[int, Tuple[Optional[object], Optional[object]]] = {}
    for residue in residues:
        i = order[id(residue)]
        prev_r = next_r = None
        for other_id in linked[id(residue)]:
            j = order[other_id]
            # the immediately-preceding/following bonded residue; a
            # disulfide partner is bonded too but is not sequential, so
            # comparing positions keeps it out of backbone terms
            if j == i - 1:
                prev_r = by_id[other_id]
            elif j == i + 1:
                next_r = by_id[other_id]
        out[id(residue)] = (prev_r, next_r)
    return out


class BondedOverrides:
    """Patch-driven corrections to the auto-enumerated bonded terms, in
    atom-index space.

    Graph enumeration is right for an ordinary covalent structure but not
    for a patched site, because a CHARMM patch can say three things
    enumeration cannot know:

    * ``DELETE ANGLE``/``DELETE DIHE`` -- a term the connectivity implies
      but the parameterization deliberately excludes. Heme is the standard
      case: the four pyrrole nitrogens around the iron give six N-Fe-N
      angles by connectivity, but only the four *cis* ones are real; PHEM
      deletes the two *trans* (180 degree) ones.
    * ``ANGLE``/``DIHE``/``IMPR`` -- explicit terms the patch adds itself.
    * "do NOT use AUTOgenerate ANGLes DIHEdrals after this patch", which
      several patches state in as many words. Terms spanning such a
      patch's new bonds must come *only* from its own explicit cards, not
      from enumeration -- otherwise the one dihedral PHEM declares across
      the Fe-NE2 bond arrives as twenty.

    ``frozen_bonds`` carries that last case: bonds across which enumeration
    is suppressed.
    """

    __slots__ = ("delete_angles", "delete_dihedrals", "add_angles",
                 "add_dihedrals", "add_impropers", "frozen_bonds")

    def __init__(self) -> None:
        self.delete_angles: Set[frozenset] = set()
        self.delete_dihedrals: Set[frozenset] = set()
        self.add_angles: List[Tuple[int, int, int]] = []
        self.add_dihedrals: List[Tuple[int, int, int, int]] = []
        self.add_impropers: List[Tuple[int, int, int, int]] = []
        self.frozen_bonds: Set[frozenset] = set()

    def __bool__(self) -> bool:
        return bool(self.delete_angles or self.delete_dihedrals or self.add_angles
                    or self.add_dihedrals or self.add_impropers or self.frozen_bonds)


def _angle_key(i: int, j: int, k: int) -> frozenset:
    # the central atom distinguishes an angle; the outer pair is unordered
    return frozenset(((i, k) if i < k else (k, i), j))


def _dihedral_key(i: int, j: int, k: int, l: int) -> frozenset:
    return frozenset((min((i, j, k, l), (l, k, j, i)),))


def enumerate_angles(topology) -> List[Tuple[int, int, int]]:
    """Every i-j-k angle in the bond graph (two bonds sharing a central
    atom) -- the same enumeration psfgen's ``regenerate angles`` performs."""
    adj: Dict[int, Set[int]] = {a.index: set() for a in topology.atoms()}
    for bond in topology.bonds():
        adj[bond[0].index].add(bond[1].index)
        adj[bond[1].index].add(bond[0].index)
    angles: List[Tuple[int, int, int]] = []
    for centre in sorted(adj):
        nbrs = sorted(adj[centre])
        for x in range(len(nbrs)):
            for y in range(x + 1, len(nbrs)):
                angles.append((nbrs[x], centre, nbrs[y]))
    return angles


def enumerate_dihedrals(topology) -> List[Tuple[int, int, int, int]]:
    """Every i-j-k-l proper dihedral in the bond graph (a path of three
    consecutive bonds), de-duplicated by direction -- the same enumeration
    psfgen's ``regenerate dihedrals`` performs."""
    adj: Dict[int, Set[int]] = {a.index: set() for a in topology.atoms()}
    for bond in topology.bonds():
        adj[bond[0].index].add(bond[1].index)
        adj[bond[1].index].add(bond[0].index)
    seen: Set[Tuple[int, int, int, int]] = set()
    out: List[Tuple[int, int, int, int]] = []
    for bond in topology.bonds():
        j, k = bond[0].index, bond[1].index
        for i in sorted(adj[j]):
            if i == k:
                continue
            for l in sorted(adj[k]):
                if l == j or l == i:
                    continue
                key = (i, j, k, l) if (i, j) < (l, k) else (l, k, j, i)
                if key in seen:
                    continue
                seen.add(key)
                out.append(key)
    return out


def _resolve_card(card, residue, neighbours, names_by_residue) -> Optional[List[object]]:
    """Resolve one IMPR/CMAP card's ``(offset, name)`` refs to real atoms,
    or ``None`` if any atom is missing (a terminal residue's ``+N``, a
    chain break, or an atom a patch deleted) -- in which case the term
    genuinely should not exist.

    Lookup goes through ``names_by_residue`` -- the *CHARMM canonical*
    atom name for each atom, recovered by
    :func:`openmm_typer.capture_charmm_types` -- not the name the OpenMM
    topology carries. The two disagree exactly where it matters here:
    ``Modeller.addHydrogens()`` names a backbone amide hydrogen ``H`` while
    every CHARMM card calls it ``HN``, so resolving against topology names
    silently drops each residue's ``IMPR N -C CA HN`` and keeps only its
    all-heavy-atom partner ``IMPR C CA +N O`` -- an exactly-half improper
    count, with no error anywhere.
    """
    prev_r, next_r = neighbours
    atoms = []
    for offset, name in card:
        target = residue if offset == _SELF else (prev_r if offset == _PREV else next_r)
        if target is None:
            return None
        atom = names_by_residue.get(id(target), {}).get(name)
        if atom is None:
            return None
        atoms.append(atom)
    return atoms


def build_structure(topology, system, types_by_index, positions,
                    segid_for_chain=None, overrides=None):
    """Build a PSF-writable ParmEd ``Structure`` from an OpenMM topology and
    the ``System`` built from it.

    ``types_by_index`` is :func:`openmm_typer.capture_charmm_types`' second
    return value. Charges and masses are taken from the ``System`` (the
    force field's own values, exactly as it resolved them) rather than
    re-derived; the bonded sections are built as described in this module's
    docstring.
    """
    import openmm as mm
    from openmm import unit

    struct = parmed.openmm.load_topology(topology)
    struct.positions = positions

    nonbonded = next((f for f in system.getForces()
                      if isinstance(f, mm.NonbondedForce)), None)
    omm_atoms = list(topology.atoms())
    for i, (omm_atom, atom) in enumerate(zip(omm_atoms, struct.atoms)):
        charmm_type, canonical_name = types_by_index[omm_atom.index]
        atom.type = charmm_type
        atom.name = canonical_name
        atom.mass = system.getParticleMass(i).value_in_unit(unit.dalton)
        if nonbonded is not None:
            charge, _sigma, _eps = nonbonded.getParticleParameters(i)
            atom.charge = charge.value_in_unit(unit.elementary_charge)

    struct_atoms = list(struct.atoms)
    ov = overrides if overrides is not None else BondedOverrides()

    def _spans_frozen(*pairs) -> bool:
        return any(frozenset(p) in ov.frozen_bonds for p in pairs)

    for i, j, k in enumerate_angles(topology):
        if _angle_key(i, j, k) in ov.delete_angles:
            continue
        if _spans_frozen((i, j), (j, k)):
            continue
        struct.angles.append(Angle(struct_atoms[i], struct_atoms[j], struct_atoms[k]))
    for i, j, k, l in enumerate_dihedrals(topology):
        if _dihedral_key(i, j, k, l) in ov.delete_dihedrals:
            continue
        if _spans_frozen((i, j), (j, k), (k, l)):
            continue
        struct.dihedrals.append(
            Dihedral(struct_atoms[i], struct_atoms[j], struct_atoms[k], struct_atoms[l]))

    seen_angles = {_angle_key(*t) for t in
                   ((a.atom1.idx, a.atom2.idx, a.atom3.idx) for a in struct.angles)}
    for i, j, k in ov.add_angles:
        if _angle_key(i, j, k) in seen_angles:
            continue
        seen_angles.add(_angle_key(i, j, k))
        struct.angles.append(Angle(struct_atoms[i], struct_atoms[j], struct_atoms[k]))
    seen_dihedrals = {_dihedral_key(d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx)
                      for d in struct.dihedrals}
    for i, j, k, l in ov.add_dihedrals:
        if _dihedral_key(i, j, k, l) in seen_dihedrals:
            continue
        seen_dihedrals.add(_dihedral_key(i, j, k, l))
        struct.dihedrals.append(
            Dihedral(struct_atoms[i], struct_atoms[j], struct_atoms[k], struct_atoms[l]))

    # impropers + CMAP, per residue, from the topology-file cards
    resnames = {r.name.upper() for r in topology.residues()}
    terms = load_residue_terms(resnames)
    neighbours = _residue_neighbours(topology)
    index_of = {id(a): n for n, a in enumerate(omm_atoms)}

    # CHARMM-canonical atom names per residue (see _resolve_card): the cards
    # are written against these, not against whatever names the topology has.
    names_by_residue: Dict[int, Dict[str, object]] = {}
    for omm_atom in omm_atoms:
        canonical = types_by_index[omm_atom.index][1]
        names_by_residue.setdefault(id(omm_atom.residue), {})[canonical] = omm_atom

    for residue in topology.residues():
        entry = terms.get(residue.name.upper())
        if entry is None:
            continue
        nb = neighbours[id(residue)]
        cards = list(entry.impropers)
        # A chain end gets its terminal patch's impropers too. Nothing here
        # needs to know which patch is right for which residue -- the
        # topology files declare that themselves (see
        # _terminal_patch_names) -- and a patch whose atoms don't resolve
        # (a ligand that inherited a file-level DEFA it has no atoms for)
        # contributes nothing rather than a wrong term.
        if nb[0] is None and entry.first_patch:
            cards += patch_improper_cards(entry.first_patch)
        if nb[1] is None and entry.last_patch:
            cards += patch_improper_cards(entry.last_patch)
        for card in cards:
            atoms = _resolve_card(card, residue, nb, names_by_residue)
            if atoms is None:
                continue
            a, b, c, d = (struct_atoms[index_of[id(x)]] for x in atoms)
            struct.impropers.append(Improper(a, b, c, d))
        for card in entry.cmaps:
            atoms = _resolve_card(card, residue, nb, names_by_residue)
            if atoms is None:
                continue
            mapped = [struct_atoms[index_of[id(x)]] for x in atoms]
            try:
                struct.cmaps.append(Cmap.extended(*mapped))
            except NotImplementedError:
                # non-consecutive coupled torsions: CHARMM allows the card
                # form, ParmEd's Cmap only models the consecutive case that
                # every real CHARMM36 CMAP actually uses
                continue

    for i, j, k, l in ov.add_impropers:
        struct.impropers.append(Improper(struct_atoms[i], struct_atoms[j],
                                         struct_atoms[k], struct_atoms[l]))

    if segid_for_chain is not None:
        for residue, omm_residue in zip(struct.residues, topology.residues()):
            residue.segid = segid_for_chain(omm_residue.chain)
    return struct
