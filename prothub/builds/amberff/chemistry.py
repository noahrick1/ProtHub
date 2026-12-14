"""Translate ProtHub's force-field-agnostic protonation/disulfide/metal
state into what tleap needs: resname rewrites, explicit disulfide ``bond``
commands, PDB ``TER`` records, and a simple/complex metal-site split.

tleap's own conventions differ from CHARMM/psfgen's in ways that matter here:

* **Protonation is always a resname, never a patch.** CHARMM encodes
  Asp/Glu/Lys protonation as a ``PRES`` patch applied on top of the default
  residue (:mod:`prothub.builds.charmm.patches`); AMBER's ff14SB has no patch
  mechanism at all -- every titratable state (``ASH``/``GLH``/``LYN``/
  ``HID``/``HIE``/``HIP``) is its own residue template, selected purely by
  the name in the input PDB. So a confirmed :class:`prothub.builds.charmm.protonation.Verdict`
  becomes a plain resname rewrite here, uniformly across all four groups --
  simpler than the CHARMM side, which has to special-case HIS (a resname
  swap) against ASP/GLU/LYS (patches).

* **A "default" (unconfirmed) verdict needs no rename at all**, exactly
  mirroring how the CHARMM path leaves an unconfirmed HIS as plain "HIS"
  for autopsf's own aliasing to resolve (see
  :mod:`prothub.builds.charmm.protonation`'s module docstring). Verified directly
  against AmberTools' ``leaprc.protein.ff14SB`` (``HIS = HIE``) and
  confirmed with a live ``tleap`` run: an un-renamed "HIS" comes out HIE,
  ff14SB's own default tautomer -- **not** the same tautomer CHARMM
  defaults to (autopsf's default is HSD, the delta tautomer; ff14SB's is
  HIE, the epsilon one). This is a genuine, force-field-native difference,
  not a bug to paper over: forcing AMBER's default to match CHARMM's would
  mean overriding ff14SB's own convention for the *unconfirmed* case, while
  every *confirmed* PropKa verdict already gets an explicit, force-field-
  correct rename regardless of either default.

* **Disulfides need an explicit ``CYX`` rename and a ``bond`` command** --
  tleap does not read PDB ``SSBOND`` records the way psfgen's ``autopsf``
  auto-detects SG-SG contacts. The ``bond unit.N.SG unit.M.SG`` command
  addresses residues by tleap's own internal "residue sequence number",
  which is **not** load-order position and **not** each residue's own PDB
  ``resid`` -- it is a single counter running across the *whole* loaded
  unit (chain breaks included) that starts at the **first-loaded
  residue's own deposited resid** and increments by exactly 1 per residue
  from there, discarding every later residue's own resid entirely. First
  measured wrong: an early validation run happened to use a structure
  whose first residue was resid 1, where this scheme is indistinguishable
  from plain ``resindex + 1`` -- the coincidence masked the real rule
  until a structure with a realistic, non-1 starting resid (3PTB's mature
  chain begins at residue 16) produced a live ``bond: Argument #1 ... must
  be of type: [atom]`` failure. Confirmed directly with ``tleap``'s own
  ``desc`` command on both structures: ``x.<first resid>`` always
  resolves to the first-loaded residue, and every subsequent residue is
  ``<first resid> + <0-based load-order offset>``, independent of ``TER``
  records (they are not residues, so do not advance the counter) and
  independent of any individual residue's own resid past the first.

* **Water/ion resnames need no translation for the common cases.**
  AmberTools' ``atomic_ions.lib`` ships PDB-convention short names ("CA",
  "NA", "CL", "ZN", "MG", "K", ...) as direct aliases for its own ion
  templates ("Ca2+", "Na+", ...) -- verified by reading the library file
  directly. ``leaprc.water.tip3p`` aliases both "HOH" (the deposited-PDB
  convention) and "WAT" to its own "TP3" water residue. So, unlike
  protonation and disulfides, there is no rename table to maintain here.

* **``TER`` records are required, and CHARMM/psfgen never needed them.**
  VMD's ``autopsf`` splits a structure into segments from its own
  chain/segid logic; :mod:`prothub.core.io_pdb`'s writer accordingly never
  emits ``TER`` at all (confirmed by reading it). ``tleap``'s ``loadpdb``
  has no equivalent: it infers polymer chain breaks (and which residues
  get N-/C-terminal variants, e.g. an ``OXT`` atom slot) from ``TER``
  records, and otherwise treats consecutive residues as one continuous,
  bonded polymer -- discovered concretely when a structure's last protein
  residue, immediately followed by a metal ion sharing the same PDB chain
  letter with no ``TER`` between them, produced a fatal "atom does not
  have a type" error (the ion swallowed into the polymer chain, and the
  real C-terminal residue never got its ``OXT`` template slot). This module
  computes where ``TER`` belongs; a gap in an otherwise-continuous chain
  (a missing loop) is not specially detected here, same as the equivalent,
  already-accepted risk on the OpenMM/CHARMM side documented in
  :mod:`prothub.builds.charmm.validate` -- :mod:`prothub.builds.amberff.validate`'s
  bond-length sanity check is the safety net for both.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Set, Tuple

# Standard PDB-loaded amino acid names, plus every AMBER titratable/
# disulfide variant this module itself can produce -- the membership test
# for "is this residue part of the protein polymer" that TER placement and
# chain-break detection needs. Deliberately not reused from
# prothub.builds.charmm.validate._is_protein_residue: that set includes CHARMM's own
# HSD/HSE/HSP spellings, which never appear on this module's input (a
# fresh load of the canonical model, always plain PDB names) or output
# (always the AMBER spellings below) -- carrying CHARMM spellings here
# would be dead weight, not shared behavior.
_STANDARD_PROTEIN = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
})
_AMBER_PROTEIN_VARIANTS = frozenset({"ASH", "GLH", "LYN", "HID", "HIE", "HIP", "CYX"})
PROTEIN_RESNAMES = _STANDARD_PROTEIN | _AMBER_PROTEIN_VARIANTS

# CHARMM-state -> AMBER resname, for every confirmed non-default Verdict.
# "default" is intentionally absent -- see the module docstring.
_STATE_TO_AMBER_RESNAME = {"ASPP": "ASH", "GLUP": "GLH", "LSN": "LYN", "HSP": "HIP"}


def verdict_to_amber_resname(verdict) -> Optional[str]:
    """The AMBER resname a confirmed protonation Verdict implies, or
    ``None`` if no rename is needed (the default state, left for ff14SB's
    own aliasing to resolve -- see module docstring)."""
    return _STATE_TO_AMBER_RESNAME.get(verdict.state)


def apply_confirmed_chemistry(universe, verdicts=None, disulfide_pairs=None):
    """A copy of ``universe`` with every confirmed protonation-state and
    disulfide rename applied as a resname rewrite -- the AMBER analogue of
    :func:`prothub.builds.charmm.protonation.apply_his_states`, but covering all four
    titratable groups (AMBER has no patch mechanism, so Asp/Glu/Lys
    protonation is a resname here too) plus the ``CYX`` rename a confirmed
    disulfide needs.

    Declined/unconfirmed verdicts and pairs need no action. Returns
    ``universe`` unchanged (no copy) if nothing needs rewriting. Callers
    must pass ``verdicts``/``disulfide_pairs`` detected on this exact
    ``universe`` -- like the CHARMM path's own patch-gathering step, this
    trusts resindex/atom-index identity, not a re-match by chain/resid.
    """
    renames: Dict[int, str] = {}
    for v in (verdicts or []):
        if not v.include:
            continue
        new_name = verdict_to_amber_resname(v)
        if new_name:
            renames[v.resindex] = new_name
    for p in (disulfide_pairs or []):
        if not p.include:
            continue
        renames[universe.atoms[p.index_a].resindex] = "CYX"
        renames[universe.atoms[p.index_b].resindex] = "CYX"
    if not renames:
        return universe
    u2 = universe.copy()
    for ri, name in renames.items():
        u2.residues[ri].resname = name
    return u2


def _residue_chain_key(residue) -> Tuple[str, str]:
    """``(segid, chainID)`` identity for chain-break detection -- mirrors
    the pattern prothub.core.metals/disulfides already use (tracking both
    independently), safe against either being unset."""
    try:
        chain = str(residue.atoms.chainIDs[0]).strip()
    except Exception:
        chain = ""
    try:
        segid = str(residue.segid).strip()
    except Exception:
        segid = ""
    return segid, chain


def tleap_positions(universe) -> Dict[Tuple[str, int], int]:
    """``{(chain, resid): tleap residue-sequence-number}`` for every residue
    in ``universe``.

    tleap's own internal residue-sequence-number (what ``x.N`` addresses)
    is a counter across the whole loaded unit that starts at the *first*
    residue's own ``resid`` and increments by exactly 1 per residue from
    there -- **not** 1-based load-order position, and **not** each
    residue's own ``resid`` past the first, and unaffected by ``TER``
    records (they are not residues). Confirmed directly with a live
    ``tleap`` run's own ``desc`` command against two real structures: one
    whose first residue happened to be ``resid`` 1 (where this scheme is
    indistinguishable from plain load-order position -- the coincidence
    that first hid the real rule) and one starting at ``resid`` 16 (3PTB's
    mature chain), where only this formula resolves correctly. The one
    shared source of truth both :func:`disulfide_bond_lines` and
    :func:`prothub.builds.amberff.backend.generate_amber`'s own
    ``resid_map`` are built from, so the two can never drift apart.
    """
    residues = list(universe.residues)
    if not residues:
        return {}
    base = int(residues[0].resid)
    return {(_residue_chain_key(res)[1], int(res.resid)): base + i
           for i, res in enumerate(residues)}


def disulfide_bond_lines(universe, disulfide_pairs) -> List[str]:
    """tleap ``bond x.N.SG x.M.SG`` lines for each confirmed pair.

    ``N``/``M`` come from :func:`tleap_positions` (see its docstring for
    what tleap's own addressing scheme actually is). Each pair is matched
    into ``universe`` by ``(chain, resid)`` identity (``DisulfidePair``
    already carries both), **not** by resindex/atom index: ``universe``
    may be a ligand-stripped, freshly re-indexed copy of whatever
    ``disulfide_pairs`` was originally detected on --
    :func:`prothub.builds.amberff.backend.generate_amber` builds the protein-only
    PDB tleap actually loads that way when a ligand is present, since a
    bare ``loadmol2``-loaded unit is not itself searchable by
    ``loadpdb``, and the ligand's own residue must come out of the PDB
    tleap parses (see that module's docstring). A rename (protonation,
    CYX) never changes ``resid``, only stripping/reordering atoms would,
    which is exactly the case this identity-based lookup is for.
    """
    pos_by_key = tleap_positions(universe)

    lines = []
    for p in disulfide_pairs:
        if not p.include:
            continue
        pos_a = pos_by_key.get((p.chain_a, p.resid_a))
        pos_b = pos_by_key.get((p.chain_b, p.resid_b))
        if pos_a is None or pos_b is None:
            continue    # residue not present in this universe -- shouldn't
                        # happen for a confirmed disulfide Cys, but never
                        # emit a bond command tleap can't resolve correctly
        lines.append(f"bond x.{pos_a}.SG x.{pos_b}.SG")
    return lines


def ter_after_resindices(universe) -> Set[int]:
    """Residue indices that need an explicit PDB ``TER`` record written
    immediately after them for a correct ``tleap`` ``loadpdb`` -- every
    protein residue whose next residue either isn't part of the protein
    polymer or belongs to a different chain. See the module docstring for
    why this is required at all (unlike the CHARMM/psfgen path) and its one
    known limitation (a gap within an otherwise-continuous chain is not
    detected as a break).
    """
    residues = list(universe.residues)
    out: Set[int] = set()
    for i, res in enumerate(residues):
        if res.resname.upper() not in PROTEIN_RESNAMES:
            continue
        nxt = residues[i + 1] if i + 1 < len(residues) else None
        if (nxt is None or nxt.resname.upper() not in PROTEIN_RESNAMES
                or _residue_chain_key(nxt) != _residue_chain_key(res)):
            out.add(res.resindex)
    return out


def classify_metal_sites(sites) -> Tuple[list, list]:
    """Split confirmed :class:`prothub.core.metals.MetalSite` objects into
    ``(simple, complex)``.

    A "complex" site is one with at least one confirmed, bonded ligand
    contact (``ligand.bond and ligand.include``) -- the same flag the
    CHARMM path already uses to decide whether a metal needs an explicit
    patch bond at all (it defaults ``False`` for everything except a
    canonical heme's axial His; see :mod:`prothub.core.metals`). A simple
    site (the common case: a catalytic Zn2+/Mg2+/Ca2+ with no bonded
    ligand) gets AMBER's standard nonbonded ion treatment, identical in
    spirit to what CHARMM already does for the same site. A complex site
    has no AMBER bonded-metal parameterization available in this
    sub-phase -- ``MCPB.py`` needs Gaussian or GAMESS-US, neither
    conda-installable nor free/open -- so the caller blocks the build for
    any site returned here, naming it rather than silently building a
    wrong topology.
    """
    simple, complex_ = [], []
    for site in sites:
        if not site.include:
            continue
        is_complex = any(l.bond and l.include for l in site.ligands)
        (complex_ if is_complex else simple).append(site)
    return simple, complex_
