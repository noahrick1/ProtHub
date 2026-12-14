"""Protein-ligand interaction detection via ProLIF
(https://github.com/chemosim-lab/ProLIF).

:func:`detect_interactions` finds H-bonds, hydrophobic contacts, pi-stacking,
pi-cation/cation-pi, salt bridges (ionic), and water-bridged interactions
between a ligand and its receptor, operating directly on an already-loaded
MDAnalysis ``Universe`` (no file round-trip). Requires real, explicit
hydrogens on both the ligand and protein selections — H-bond/salt-bridge
geometry genuinely depends on H positions, so this needs a protonated
structure (psfgen output, or after Protonation scan), not a raw crystal PDB.

The 2D interaction diagram built from an :class:`InteractionResult` lives in
:mod:`prothub.core.interaction_diagram`.

One load-bearing fact about ProLIF drives a workaround below: ``Fingerprint.
generate()`` raises a ``KeyError`` deep inside its own residue lookup when the
input ``Universe`` has no ``chainIDs`` topology attribute at all (psfgen-built
universes never carry one). Deriving one from ``segid`` (falling back to a
constant "A") before building the ProLIF ``Molecule``s fixes this.
"""
from __future__ import annotations

import importlib.util
import json
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

from MDAnalysis.core.topologyattrs import Elements

from . import labels as LBL
from .bonds import guess_elements, perceive_bonds

# A real `import prolif` pulls in prolif.fingerprint/prolif.plotting and
# rdkit.Chem.Draw -- noticeably slow (hundreds of ms), and otherwise paid at
# every startup regardless of whether this session ever detects an
# interaction. find_spec answers "is it installed" without executing any of
# that; the real import happens inside detect_interactions() instead, right
# before it's used.
HAVE_PROLIF = importlib.util.find_spec("prolif") is not None

# Same water-resname convention already used for RESNAME_ALIASES/ligand-selection
# fallbacks elsewhere in this codebase (prothub.builds.charmm.toppar, prothub.core.io_mol2).
_DEFAULT_WATER_SEL = "resname HOH WAT TIP3 TIP4 TIP5 SOL"

# Å. A protein residue with any atom this close to any ligand atom lines the
# pocket -- reported as a PocketResidue whether or not ProLIF flagged an
# interaction, so the 2D diagram can show the whole binding site (Maestro-style).
from prothub.core import tunables as _t  # Settings → Analysis & refinement (restart to apply)
_POCKET_CUTOFF = _t.value("interactions.pocket_cutoff")

_DEFAULT_INTERACTIONS = ["HBDonor", "HBAcceptor", "Hydrophobic",
                          "PiStacking", "PiCation", "CationPi",
                          "Anionic", "Cationic", "WaterBridge"]


@dataclass
class Interaction:
    interaction_type: str        # ProLIF interaction name, e.g. "HBAcceptor", "PiStacking"
    lig_resname: str
    lig_resid: int
    lig_chain: Optional[str]
    lig_atom_indices: List[int]  # GLOBAL indices into the original universe
    prot_resname: str
    prot_resid: int
    prot_chain: Optional[str]
    prot_atom_indices: List[int] # GLOBAL indices into the original universe
    # Residue numbers as the deposition writes them (prothub.core.labels). The
    # resid fields carry the topology's own numbering, which psfgen's
    # insertion-code renumbering can shift by one or two from the number the
    # literature uses -- these are what to show.
    lig_label: str = ""
    prot_label: str = ""
    water_atom_indices: List[int] = field(default_factory=list)  # non-empty only for
                                                                   # WaterBridge -- the
                                                                   # bridging water(s)
    distance: Optional[float] = None
    extra: Dict[str, float] = field(default_factory=dict)  # angle/plane_angle/etc,
                                                              # field names vary per type
    lig_atom_mol_indices: List[int] = field(default_factory=list)
    # Positions into result.lig_mol[0] (the RDKit ligand mol) -- the depiction-
    # atom seed for the 2D interaction diagram. Distinct from lig_atom_indices
    # (global universe indices); these are ProLIF-local and so unaffected by the
    # negative-resid working-copy shift.


@dataclass
class PocketResidue:
    """A protein residue lining the ligand pocket -- within
    :data:`_POCKET_CUTOFF` of any ligand atom -- whether or not ProLIF flagged
    a specific interaction. Feeds the 2D diagram's "full binding site" view
    (Maestro shows every nearby residue, not just the interacting ones)."""
    resname: str
    resid: int
    chain: Optional[str]
    label: str
    nearest_lig_mol_index: int   # position into result.lig_mol[0] of the closest ligand atom
    min_distance: float          # Å, to that atom


@dataclass
class InteractionResult:
    ok: bool
    resname: str = ""
    interactions: List[Interaction] = field(default_factory=list)
    lig_mol: Any = None    # the prolif.Molecule -- kept so the 2D interaction
                            # diagram doesn't redo the MDAnalysis->RDKit conversion
    fp: Any = None          # the prolif.Fingerprint, with .ifp already populated
    error: str = ""
    pocket_residues: List[PocketResidue] = field(default_factory=list)

    def protein_atom_indices(self) -> List[int]:
        """The union of every interaction's protein-side atoms, as sorted
        global indices into the universe detection ran on -- the seed for a
        "show the residues that interact" representation."""
        seen = set()
        for x in self.interactions:
            seen.update(x.prot_atom_indices)
        return sorted(seen)


@dataclass
class InteractionExportResult:
    ok: bool
    path: Optional[Path] = None
    n_interactions: int = 0
    error: str = ""


def _label_for(universe, indices, residue_id) -> str:
    """Deposition-numbered label for a reported residue, from the universe the
    interaction was found in. Falls back to ProLIF's own number when the atom
    indices do not resolve, so a label is always present."""
    try:
        return LBL.resid_label(universe.atoms[int(indices[0])])
    except Exception:
        return str(getattr(residue_id, "number", ""))


def _flatten_ints(x):
    """ProLIF's per-interaction parent_indices values are plain ints for
    ordinary interactions but nested tuples for WaterBridge (one or more
    bridging waters) -- flatten either shape into a stream of ints."""
    if isinstance(x, int):
        yield x
    elif hasattr(x, "__iter__"):
        for item in x:
            yield from _flatten_ints(item)


def _pocket_residues(universe, lig_ag) -> List[PocketResidue]:
    """Every protein residue within :data:`_POCKET_CUTOFF` of any ligand atom,
    with its closest ligand atom (as a position into ``lig_ag`` == the RDKit
    ligand mol) and that distance. Best-effort: an empty list on any failure,
    so it can never break interaction detection itself."""
    from MDAnalysis.analysis.distances import distance_array

    try:
        near = universe.select_atoms(
            f"protein and byres (around {_POCKET_CUTOFF} group _lig)", _lig=lig_ag)
        lig_pos = lig_ag.positions
        out: List[PocketResidue] = []
        for res in near.residues:
            d = distance_array(res.atoms.positions, lig_pos)
            flat = int(d.argmin())
            out.append(PocketResidue(
                resname=str(res.resname), resid=int(res.resid),
                chain=(str(res.atoms.chainIDs[0])
                       if hasattr(res.atoms, "chainIDs") and len(res.atoms) else None),
                label=_label_for(universe, res.atoms.indices, None),
                nearest_lig_mol_index=flat % d.shape[1],
                min_distance=round(float(d.min()), 2)))
        out.sort(key=lambda p: (p.chain or "", p.resid))
        return out
    except Exception:
        return []


def _ensure_chain_ids(universe) -> None:
    """ProLIF's internal residue lookup needs a chain identity that's
    unique enough to keep same-resname/same-resid residues in different
    chains/segments apart. Two situations break that: a psfgen-built
    universe with no chainIDs attribute at all makes Fingerprint.generate()
    raise a KeyError deep inside its own residue dict; and (a bare PDB
    loaded without going through psfgen's own PSF, e.g. a plain "Load
    structure" of psfgen's own multi-segment *output*) a *present* but
    uselessly flat chainIDs column (every atom "A", psfgen's PDB writer
    doesn't preserve real segmentation there) causes the exact same
    collision once two different segments both have e.g. an "ALA 59" --
    ProLIF can't tell them apart and the same KeyError follows.

    Segid is the closest equivalent psfgen output actually carries and
    reliably distinguishes segments the flat chainID column doesn't, so:
    prefer segid-derived chain identity whenever it's more granular than
    whatever chainIDs already exists (or none exists at all); otherwise
    leave a genuinely-informative existing chainIDs column alone (e.g. a
    real multi-chain crystal structure with no meaningful segid)."""
    segids = universe.atoms.segids if hasattr(universe.atoms, "segids") else None
    has_chain = hasattr(universe.atoms, "chainIDs")
    if segids is not None and any(str(s).strip() for s in segids):
        n_segid = len(set(segids))
        n_chain = len(set(universe.atoms.chainIDs)) if has_chain else 1
        if not has_chain or n_segid > n_chain:
            universe.add_TopologyAttr(
                "chainIDs", [str(s) if str(s).strip() else "A" for s in segids])
            return
    if not has_chain:
        universe.add_TopologyAttr("chainIDs", ["A"] * universe.atoms.n_atoms)


def _restore_residue_numbers(fp, shift: int) -> None:
    """Undo :func:`detect_interactions`' residue-number shift on a finished
    fingerprint, in place.

    Rewriting the fingerprint itself rather than only the parsed output keeps
    every downstream number consistent: the parsed :class:`Interaction` records
    read their residue numbers straight out of this object, and so does
    ``fp.to_dataframe()`` in the CSV/JSON exports.
    """
    from prolif.residue import ResidueId

    def original(rid):
        return ResidueId(rid.name, rid.number - shift, rid.chain)

    for frame, mapping in list(fp.ifp.items()):
        restored = [((original(lig), original(prot)), value)
                    for (lig, prot), value in mapping.items()]
        try:
            fp.ifp[frame] = type(mapping)(restored)
        except Exception:
            fp.ifp[frame] = dict(restored)


def _describe_exception(exc: BaseException) -> str:
    """A one-line error that still says where it came from.

    A bare message is routinely useless for failures raised deep inside
    RDKit/ProLIF -- "Python integer -1 out of bounds for uint32" names a dtype
    and not a cause -- and the traceback that would explain it is discarded
    the moment the exception is turned into a status string. Keeping the
    innermost frame costs one line and makes the next report diagnosable.
    """
    tb, innermost = exc.__traceback__, None
    while tb is not None:
        innermost, tb = tb, tb.tb_next
    if innermost is None:
        return f"{type(exc).__name__}: {exc}"
    code = innermost.tb_frame.f_code
    return (f"{type(exc).__name__}: {exc} "
            f"[{Path(code.co_filename).name}:{innermost.tb_lineno} in {code.co_name}]")


def detect_interactions(universe, resname: str,
                        interaction_types: Optional[List[str]] = None,
                        water_selection: str = _DEFAULT_WATER_SEL) -> InteractionResult:
    """Detect protein-ligand interactions for the first ``resname`` residue
    in ``universe`` against ``protein``, via ProLIF.

    ``interaction_types`` defaults to :data:`_DEFAULT_INTERACTIONS`
    (H-bond/hydrophobic/pi-stacking/pi-cation/ionic/water-bridge). Water
    bridges are silently skipped (not an error) if ``water_selection``
    matches no atoms -- nothing to bridge through.
    """
    if not HAVE_PROLIF:
        return InteractionResult(False, resname=resname, error="ProLIF is not installed.")
    # ProLIF's own dependency chain still imports MDAnalysis.topology.tables
    # (moved to MDAnalysis.guesser.tables in 2.8.0, removed in 3.0.0) -- not
    # our code to fix, just noise from a library we don't control; scope the
    # suppression to this import alone so it doesn't hide a real warning
    # anywhere else.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        import prolif as plf
    sel = universe.select_atoms(f"resname {resname}")
    if sel.n_atoms == 0:
        return InteractionResult(False, resname=resname, error=f"no residue named {resname}")
    if universe.select_atoms("protein").n_atoms == 0:
        return InteractionResult(False, resname=resname, error="no protein atoms found")

    elements = guess_elements(universe)
    try:
        has_bonds = len(universe.bonds) > 0
    except Exception:
        has_bonds = False
    copied = False
    if not has_bonds:
        # A bare PDB loaded without its PSF ("Attach PSF…", or Generate PSF)
        # has no bond topology at all -- ProLIF's RDKit-based converter
        # needs one to verify hydrogens are actually attached, and fails
        # deep inside with a confusing, RDKit-internal error otherwise (a
        # real case: prothub's own Structures panel doesn't auto-attach a
        # same-stem PSF when you open a .pdb, so this is easy to hit).
        # Perceive bonds from geometry as a fallback -- the same
        # coordinate-based perception io_pdb.py uses for CONECT records --
        # on a COPY, since unlike the chainIDs/Elements attrs added further
        # down, bonds are meaningful state other parts of the app (Clashes,
        # docking) rely on and shouldn't silently appear on the caller's
        # live structure.
        universe = universe.copy()
        copied = True
        pairs = perceive_bonds(universe, elements)
        if len(pairs):
            universe.add_bonds(pairs)

    # ProLIF holds residue numbers in an unsigned array (ResidueGroup), so a
    # negative one aborts the whole conversion with a message naming a dtype
    # rather than a cause ("Python integer -1 out of bounds for uint32").
    # Numbering below 1 is ordinary in deposited structures -- expression-tag
    # and cloning residues precede the first real one -- so shift the working
    # copy up instead of refusing the structure, and undo it afterwards so
    # every number reported is the structure's own.
    resid_shift = 0
    resids = universe.residues.resids
    if len(resids) and int(resids.min()) < 0:
        resid_shift = int(-resids.min())
        if not copied:
            universe = universe.copy()
            copied = True
        universe.residues.resids = universe.residues.resids + resid_shift

    # first copy, same convention as infer_docking_box/prepare_ligand_pdbqt
    lig_ag = universe.select_atoms(f"resname {resname}").residues[0].atoms
    prot_ag = universe.select_atoms("protein")

    if "H" not in elements[lig_ag.indices]:
        return InteractionResult(False, resname=resname, error=
            "The ligand has no explicit hydrogens -- generate a PSF (Sim prep "
            "tab) or run Protonation scan first, then detect interactions on "
            "the resulting protonated structure.")
    if "H" not in elements[prot_ag.indices]:
        return InteractionResult(False, resname=resname, error=
            "The protein has no explicit hydrogens -- generate a PSF (Sim prep "
            "tab) or run Protonation scan first, then detect interactions on "
            "the resulting protonated structure.")
    existing_elements_ok = (hasattr(universe.atoms, "elements")
                            and all(str(e).strip() for e in universe.atoms.elements))
    if not existing_elements_ok:
        # Not just "missing" -- a plain PDB's element column is commonly
        # blank for added hydrogens specifically (psfgen output routinely
        # comes back with elements=="" for exactly the H atoms), which
        # leaves a *present but wrong* Elements attr that a bare hasattr
        # check would wrongly trust as-is. RDKit's converter then sees no
        # explicit hydrogens and fails ProLIF outright. `elements` (from
        # guess_elements, above) is already the reliable one -- always
        # prefer it over an incomplete existing attr.
        universe.add_TopologyAttr(Elements(elements))
    _ensure_chain_ids(universe)

    pocket = _pocket_residues(universe, lig_ag)

    types = list(interaction_types) if interaction_types is not None else list(_DEFAULT_INTERACTIONS)
    params: Dict[str, dict] = {}
    water_ag = None
    if "WaterBridge" in types:
        water_ag = universe.select_atoms(water_selection) if water_selection else universe.atoms[[]]
        if water_ag.n_atoms == 0:
            types = [t for t in types if t != "WaterBridge"]
            water_ag = None

    try:
        if water_ag is not None:
            # WaterBridge needs an already-converted Molecule here, not a raw
            # AtomGroup -- passing the AtomGroup through raises deep inside
            # multiprocessing (pickling breaks on an unconverted AtomGroup
            # mid-pool). Converted inside this handler because it fails for
            # exactly the reasons the ligand/protein conversions below do:
            # outside it, a structure whose bonds had to be guessed raised
            # straight out of this function instead of reporting an error.
            params["WaterBridge"] = {"water": plf.Molecule.from_mda(water_ag)}
        lig_mol = plf.Molecule.from_mda(lig_ag)
        prot_mol = plf.Molecule.from_mda(prot_ag)
        fp = plf.Fingerprint(types, parameters=params) if params else plf.Fingerprint(types)
        # NOT fp.generate() -- generate() (see Fingerprint.generate vs.
        # _run_bridged_analysis in ProLIF's source) only ever computes the
        # ordinary per-(ligand-residue, protein-residue) interactions;
        # WaterBridge (a BridgedInteraction, whose real logic
        # lives entirely in .run()/.run_from_iterable()'s graph-based
        # combination step) is silently never invoked by generate() at all
        # -- not a geometry/parameter issue, WaterBridge just isn't in that
        # call path. run_from_iterable() with a single-element ligand list
        # is the single-structure (non-trajectory) equivalent that actually
        # runs both. n_jobs=1 since there's exactly one "frame" here --
        # multiprocessing has nothing to parallelize and is also what
        # triggers the AtomGroup-pickling failure above.
        fp.run_from_iterable([lig_mol], prot_mol, progress=False, n_jobs=1)
        if resid_shift:
            _restore_residue_numbers(fp, resid_shift)
        ifp = fp.ifp[0]
    except Exception as exc:
        return InteractionResult(False, resname=resname,
                                 error=_describe_exception(exc))

    out: List[Interaction] = []
    for (lig_rid, prot_rid), by_type in ifp.items():
        for itype, metas in by_type.items():
            for m in metas:
                parent = m.get("parent_indices", {})
                lig_local = [int(i) for i in _flatten_ints(parent.get("ligand", ()))]
                lig_idx = [int(lig_ag.indices[i]) for i in lig_local]
                prot_idx = [int(prot_ag.indices[i]) for i in _flatten_ints(parent.get("protein", ()))]
                water_local = parent.get("water")
                water_idx = ([int(water_ag.indices[i]) for i in _flatten_ints(water_local)]
                            if water_local is not None and water_ag is not None else [])
                extra = {k: v for k, v in m.items()
                         if k not in ("indices", "parent_indices") and isinstance(v, (int, float))}
                out.append(Interaction(
                    interaction_type=itype,
                    lig_resname=lig_rid.name, lig_resid=lig_rid.number, lig_chain=lig_rid.chain,
                    lig_atom_indices=lig_idx,
                    prot_resname=prot_rid.name, prot_resid=prot_rid.number, prot_chain=prot_rid.chain,
                    prot_atom_indices=prot_idx,
                    lig_label=_label_for(universe, lig_idx, lig_rid),
                    prot_label=_label_for(universe, prot_idx, prot_rid),
                    water_atom_indices=water_idx,
                    distance=extra.pop("distance", None), extra=extra,
                    lig_atom_mol_indices=lig_local,
                ))
    return InteractionResult(True, resname=resname, interactions=out, lig_mol=lig_mol,
                             fp=fp, pocket_residues=pocket)


def export_interactions_json(result: InteractionResult, path) -> InteractionExportResult:
    """Write ProLIF's own interaction fingerprint -- ``Fingerprint.
    to_dataframe()``, one column per detected (ligand residue, protein
    residue, interaction type) triplet -- as a flat JSON list. This is the
    same IFP ProLIF itself builds ``to_bitvectors()``/``to_countvectors()``
    from for fingerprint similarity (e.g. RDKit Tanimoto) between different
    ligands/structures, just reshaped out of pandas' MultiIndex columns
    into something plain ``json.load`` can read back without pandas."""
    if not result.ok or result.fp is None:
        return InteractionExportResult(False, error=result.error or "no interaction result to export")
    path = Path(path)
    df = result.fp.to_dataframe()
    records = [{"ligand": lig, "protein": prot, "interaction": itype}
               for lig, prot, itype in df.columns]
    payload = {"resname": result.resname, "n_interactions": len(records), "interactions": records}
    try:
        path.write_text(json.dumps(payload, indent=2))
    except OSError as exc:
        return InteractionExportResult(False, error=str(exc))
    return InteractionExportResult(True, path=path, n_interactions=len(records))


def export_interactions_csv(result: InteractionResult, path) -> InteractionExportResult:
    """ProLIF's native fingerprint dataframe (``Fingerprint.to_dataframe()``)
    written out as-is via pandas' own ``to_csv`` -- a boolean interaction-
    presence matrix keyed by (ligand residue, protein residue, interaction
    type). Reload with ``pandas.read_csv(path, header=[0, 1, 2],
    index_col=0)`` to compare column sets against another ligand's export."""
    if not result.ok or result.fp is None:
        return InteractionExportResult(False, error=result.error or "no interaction result to export")
    path = Path(path)
    df = result.fp.to_dataframe()
    try:
        df.to_csv(path)
    except OSError as exc:
        return InteractionExportResult(False, error=str(exc))
    return InteractionExportResult(True, path=path, n_interactions=int(df.shape[1]))
