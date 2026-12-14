"""Receptor and ligand PDBQT preparation for AutoDock/Vina docking, via Meeko.

Two independent entry points:

* :func:`prepare_receptor_pdbqt` — a rigid receptor from an
  already-protonated structure (typically psfgen's own output, restricted to
  whatever atom selection the caller wants — so it reflects whatever
  PropKa/metal-conflict protonation decisions were already made for MD,
  rather than Meeko/RDKit re-deriving protonation independently). Ligands
  and metal ions aren't in Meeko's ~800 built-in residue templates, but its
  ``Polymer`` builder can auto-build a template for an unrecognized residue
  by fetching its definition from the RCSB Chemical Component Dictionary —
  so including them is possible, but needs network access and a residue
  name that's a valid PDB chemical-component code (a custom/non-PDB ligand
  name will fail).
* :func:`prepare_ligand_pdbqt` — a single small-molecule ligand, reusing the
  same bond-order-perception + hydrogen-placement step already used for
  CGenFF MOL2 export (:mod:`prothub.core.io_mol2`), but sourced via SDF rather
  than MOL2 — see that function's docstring for why.

A third, independent pair — :func:`infer_docking_box` and
:func:`write_vina_config` — turns a ligand's own geometry into an AutoDock
Vina search box (center + size) and writes it out as a plain Vina config
file. Neither needs Meeko/RDKit/OpenBabel; they only need atom positions.

Receptor prep needs a few CHARMM/psfgen-specific translations before Meeko
will accept the structure, since its 812 default residue templates use
AMBER-style naming:

* Protonation-variant resnames: CHARMM's ``HSD``/``HSE``/``HSP`` (His),
  ``ASPP`` (protonated Asp), ``GLUP`` (protonated Glu), ``LSN`` (neutral Lys)
  have no template under those names — only their AMBER equivalents
  ``HID``/``HIE``/``HIP``, ``ASH``, ``GLH``, ``LYN`` do.
* Disulfide-bonded Cys: psfgen's DISU patch removes the thiol hydrogen and
  adds the SG-SG bond but leaves the resname as plain ``CYS`` (CHARMM
  encodes the bond via a patch, not a residue rename) — Meeko's ``CYS``
  template expects a free thiol, so a disulfide-bonded instance needs
  renaming to ``CYX`` (checked per-residue via an actual SG-SG bond, not by
  name, so a real free Cys is never mistakenly renamed).
* Water: CHARMM's ``TIP3`` (and friends — ``TIP``, ``TP3``, ``SPC``) has no
  Meeko template under those names either. Meeko doesn't fall back to its
  own built-in ``HOH`` template by geometry — it instead tries to auto-fetch
  an unrecognized-name template from rcsb.org's Chemical Component
  Dictionary and fails outright (no network, or no CCD entry under the
  truncated/abbreviated name). Renaming to ``HOH`` first fixes it — the
  residue's actual atom names (CHARMM's ``OH2``/``H1``/``H2`` vs. the
  template's own ``OW``/``HW1``/``HW2``) don't need to match, since Meeko's
  template matching is graph/element-based
  (:func:`prothub.core.docking.estimate_binding_site_waters` is what decides
  *which* waters are worth keeping in the first place).

Also needs a real PDB element column (columns 77-78): MDAnalysis's PDB
writer only fills it in when an ``elements`` topology attribute is present,
which a CHARMM PSF/PDB pair doesn't carry — Meeko's own PDB reader errors
out on a blank element rather than guessing one from the atom name.

Receptor prep also builds its own inter-residue bond graph
(:func:`_real_inter_residue_bonds`) instead of using Meeko's
``Polymer.from_pdb_string``/``find_inter_mols_bonds`` default, which infers
ALL bonding from pure 3D distance with no sequence awareness and
misidentifies two residues that are merely close in space in a tightly
packed fold as bonded, which crashes Meeko's later peptide-capping step.
Backbone links are built from real sequence adjacency + atom name (C-N),
disulfides from real S-S distance — chemistry, not geometry.
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import MDAnalysis as mda
from MDAnalysis.core.topologyattrs import Elements

from .bonds import guess_elements
from . import io_mol2 as IM
from . import interactions as INT
from . import tunables as _t  # Settings → Docking (restart to apply)

_VINA_EXHAUSTIVENESS = _t.value("docking.vina_exhaustiveness")
_VINA_NUM_MODES = _t.value("docking.vina_num_modes")
_SITE_WATER_CUTOFF = _t.value("docking.site_water_cutoff")

# A real `import meeko` pulls in prody (ENM/dynamics, scipy.stats and all) --
# well over a second, and otherwise paid at every startup just to populate
# the build-target picker's availability check, regardless of whether this
# session ever prepares a PDBQT. find_spec answers "is it installed" without
# executing any of that; the real imports happen inside the functions that
# actually use meeko/rdkit, right before they're used.
HAVE_MEEKO = importlib.util.find_spec("meeko") is not None

DISULFIDE_MAX_DIST = 2.5  # Angstrom, generous S-S bond cutoff (real ~2.05 A)

HAVE_RDKIT = importlib.util.find_spec("rdkit") is not None

# CHARMM (psfgen) protonation-variant resname -> Meeko/AMBER equivalent. Only
# needed when the receptor's chemistry was realized via psfgen -- an
# AMBER/tleap-realized universe already carries these names natively (that's
# the whole point of preferring tleap when it's available, see
# _meeko_ready_pdb's own source_ff parameter).
_CHARMM_PROTONATION_TO_MEEKO_RESNAME = {
    "HSD": "HID", "HSE": "HIE", "HSP": "HIP",
    "ASPP": "ASH", "GLUP": "GLH", "LSN": "LYN",
}
# Water naming, unlike the protonation-variant table above, is independent of
# which builder realized the protein's chemistry -- it depends only on
# whatever the current universe's water already happens to be called, so this
# is applied regardless of source_ff.
_WATER_TO_MEEKO_RESNAME = {"TIP3": "HOH", "TIP": "HOH", "TP3": "HOH", "SPC": "HOH"}


@dataclass
class ReceptorPdbqtResult:
    ok: bool
    path: Optional[Path] = None
    n_atoms: int = 0        # atoms actually in the PDBQT (nonpolar H merged, so
                             # lower than the input's atom count -- expected)
    n_residues: int = 0
    renamed: List[str] = field(default_factory=list)   # e.g. "CYS 42 -> CYX"
    error: str = ""


def _is_disulfide_bonded(residue) -> bool:
    sg = residue.atoms.select_atoms("name SG")
    if len(sg) == 0:
        return False
    return any(b.partner(sg[0]).name == "SG" for b in sg[0].bonds)


def _meeko_ready_pdb(universe, source_ff: str = "charmm") -> tuple:
    """Merge to a fresh Universe, guess elements (for the PDB element column
    Meeko requires), and translate resnames Meeko wouldn't otherwise
    recognize. Returns (pdb_text, renamed_labels).

    ``source_ff``: "charmm" (default) also translates protonation-variant
    resnames and re-derives disulfide CYX renames from real S-S bond
    geometry -- needed because psfgen's chemistry realization leaves those
    in CHARMM's own vocabulary. "amber" skips both: a universe whose
    chemistry was realized via tleap already carries Meeko-native names
    (HID/HIE/HIP, ASH/GLH/LYN, CYX, ...) applied directly from the
    confirmed protonation/disulfide state
    (:func:`prothub.builds.amberff.chemistry.apply_confirmed_chemistry`),
    which is more trustworthy than re-deriving a disulfide from geometry
    after the fact -- geometry can't distinguish "confirmed" from
    "coincidentally close". Water naming is translated either way, since it
    depends only on the current universe's own naming, not on which builder
    realized the protein's chemistry.
    """
    sub = mda.Merge(universe.atoms)
    sub.add_TopologyAttr(Elements(guess_elements(sub)))

    resnames = sub.residues.resnames.copy()
    renamed = []
    for i, res in enumerate(sub.residues):
        rn = res.resname
        new = None
        if rn in _WATER_TO_MEEKO_RESNAME:
            new = _WATER_TO_MEEKO_RESNAME[rn]
        elif source_ff == "charmm":
            if rn == "CYS" and _is_disulfide_bonded(res):
                new = "CYX"
            elif rn in _CHARMM_PROTONATION_TO_MEEKO_RESNAME:
                new = _CHARMM_PROTONATION_TO_MEEKO_RESNAME[rn]
        if new:
            resnames[i] = new
            renamed.append(f"{rn} {res.resid} -> {new}")
    sub.residues.resnames = resnames

    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sub.atoms.write(tmp)
        return Path(tmp).read_text(), renamed
    finally:
        os.unlink(tmp)


def _atom_index_by_name(mol, name: str) -> Optional[int]:
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is not None and info.GetName().strip() == name:
            return atom.GetIdx()
    return None


def _real_inter_residue_bonds(parsed: dict) -> dict:
    """Build ONLY the chemically-real inter-residue links for a polypeptide —
    the backbone bond between sequence-adjacent residues in the same chain,
    and Cys-Cys disulfides — identified by real atom NAME and, for
    disulfides, true S-S bonding distance.

    This deliberately avoids Meeko's own ``find_inter_mols_bonds``, which
    infers ALL bonding (not just backbone links) from pure 3D distance with
    no sequence awareness and misfires on tightly packed folds — e.g. a
    multi-helix membrane receptor — where two residues merely close in 3D
    space, not actually bonded, get treated as linked. That corrupts the
    residue graph Polymer builds peptide "padding" caps from and crashes
    with "adjacent_mol doesn't contain the mapped atoms in
    adjacent_smartsmol". ``parsed``: {residue_id -> (Chem.Mol, resname)},
    residue_id like "A:42" (Polymer's own reskey format).
    """
    by_chain: dict = {}
    for rid in parsed:
        chain, rest = rid.split(":", 1)
        i = 0
        while i < len(rest) and rest[i].isdigit():
            i += 1
        by_chain.setdefault(chain, []).append((int(rest[:i]), rest[i:], rid))

    bonds = {}
    for entries in by_chain.values():
        entries.sort(key=lambda e: (e[0], e[1]))
        for (resnum1, _ic1, rid1), (resnum2, _ic2, rid2) in zip(entries, entries[1:]):
            if resnum2 - resnum1 != 1:
                continue  # a real gap in the chain -- don't bridge it
            i_c = _atom_index_by_name(parsed[rid1][0], "C")
            i_n = _atom_index_by_name(parsed[rid2][0], "N")
            if i_c is not None and i_n is not None:
                bonds[(rid1, rid2)] = [(i_c, i_n)]

    cys_ids = [rid for rid, (_mol, resname) in parsed.items() if resname in ("CYS", "CYX")]
    for i, rid1 in enumerate(cys_ids):
        for rid2 in cys_ids[i + 1:]:
            mol1, mol2 = parsed[rid1][0], parsed[rid2][0]
            i_sg1 = _atom_index_by_name(mol1, "SG")
            i_sg2 = _atom_index_by_name(mol2, "SG")
            if i_sg1 is None or i_sg2 is None:
                continue
            p1 = mol1.GetConformer().GetAtomPosition(i_sg1)
            p2 = mol2.GetConformer().GetAtomPosition(i_sg2)
            if p1.Distance(p2) < DISULFIDE_MAX_DIST:
                bonds[(rid1, rid2)] = [(i_sg1, i_sg2)]
    return bonds


def residue_template_from_mol2(mol2_path, resname: str) -> Optional["ResidueTemplate"]:
    """Build a Meeko ``ResidueTemplate`` directly from a cached GAFF2 mol2
    (:mod:`prothub.builds.amberff.ligand`'s own antechamber output), for
    injecting into a ``Polymer``'s template registry before construction --
    ``resname``'s entry there then satisfies ``Polymer.__init__``'s own
    lookup directly, so its fallback for an unrecognized resname never
    triggers.

    That fallback matters more than it first looks: confirmed directly by
    reading Meeko's own ``Polymer.__init__`` -- a resname with no matching
    built-in template (Meeko ships ~800, standard amino/nucleic acids
    only) triggers a **live network call** to RCSB's Chemical Component
    Dictionary (``build_noncovalent_CC``), succeeding only if that
    resname happens to be a real, already-registered PDB chemical-
    component code *and* the network is reachable. A user's own novel
    docking ligand is exactly the case least likely to satisfy either.
    Building the template locally from what antechamber already computed
    keeps receptor prep fully offline-capable, matching every other build
    target in this app.

    Can't read antechamber's own mol2 via RDKit's native mol2 parser --
    confirmed directly: GAFF2 atom types (``ca``, ``os``, ...) sit in the
    SYBYL atom-type column, and RDKit's parser tries to resolve that
    column as an element symbol, raising a hard C++-level postcondition
    violation. Reads element/name/position via MDAnalysis instead (the
    same reliable path :func:`prothub.builds.amberff.ligand`'s own
    ``_summarize()`` already uses for this exact file) and re-perceives
    bonds from bare 3D coordinates via :func:`prothub.core.io_mol2.infer_net_charge`
    -- the same ``rdDetermineBonds`` mechanism CGenFF/PDBQT ligand export
    already use -- rather than translating GAFF's own bond-order/type
    strings, which turned out to be the wrong path anyway: a naive
    element + GAFF-bond-order reconstruction produced an over-valent
    nitrogen on BEN's delocalized amidinium group (confirmed directly);
    geometry-based perception with a real net charge handles that
    resonance correctly, the same as it already does for CGenFF.
    """
    if not (HAVE_MEEKO and HAVE_RDKIT):
        return None
    from rdkit import Chem
    from meeko import ResidueTemplate
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = mda.Universe(str(mol2_path))
    names = list(u.atoms.names)
    elements = guess_elements(u.atoms)
    xyz_lines = [str(len(elements)), resname]
    for el, (x, y, z) in zip(elements, u.atoms.positions):
        xyz_lines.append(f"{el} {x:.4f} {y:.4f} {z:.4f}")
    mol = Chem.MolFromXYZBlock("\n".join(xyz_lines) + "\n")
    if mol is None:
        return None
    inferred = IM.infer_net_charge(mol)
    if inferred is None:
        return None
    _charge, mol = inferred
    smiles = Chem.MolToSmiles(mol, canonical=False, allHsExplicit=True)
    try:
        return ResidueTemplate(smiles, link_labels={}, atom_names=names)
    except Exception:
        return None


def prepare_receptor_pdbqt(universe, path, remarks: str = "",
                           source_ff: str = "charmm",
                           ligand_mol2_paths: Optional[Dict[str, "Path"]] = None) -> ReceptorPdbqtResult:
    """Write a rigid receptor PDBQT for ``universe`` (already restricted to
    the protein atoms the caller wants included — this makes no selection
    decisions of its own).

    ``remarks``, if given, is pre-formatted REMARK-record text (see
    prothub.core.provenance) prepended to the file — PDBQT is PDB-derived and
    AutoDock tools already write REMARK lines before ATOM records, so this
    follows the same convention as :func:`prothub.core.io_pdb.write_pdb`.

    ``source_ff``: which builder realized ``universe``'s confirmed
    protonation/disulfide chemistry -- see :func:`_meeko_ready_pdb`.

    ``ligand_mol2_paths``: ``{resname: cached GAFF2 mol2 path}`` for any
    non-standard residue (typically a co-crystallized ligand) present in
    ``universe`` -- built into a local Meeko template via
    :func:`residue_template_from_mol2` and injected before matching, so
    Meeko's own unrecognized-resname fallback (a live RCSB CCD network
    fetch, see that function's docstring) never triggers for it. A
    residue present in ``universe`` but absent from this dict still goes
    through Meeko's own template lookup unchanged -- exactly today's
    behavior for a name Meeko already recognizes on its own."""
    if not HAVE_MEEKO:
        return ReceptorPdbqtResult(False, error="Meeko is not installed.")
    from meeko import (
        MoleculePreparation,
        PDBQTWriterLegacy,
        Polymer,
        PolymerCreationError,
        ResidueChemTemplates,
    )
    path = Path(path)
    if universe.atoms.n_atoms == 0:
        return ReceptorPdbqtResult(False, error="No atoms to prepare.")

    pdb_text, renamed = _meeko_ready_pdb(universe, source_ff=source_ff)

    raw_mols = Polymer._pdb_to_residue_mols(pdb_text, None, None)
    parsed = {rid: (mol, resname) for rid, (mol, resname, _missed, _needed) in raw_mols.items()
             if mol is not None}
    bonds = _real_inter_residue_bonds(parsed)

    templates = ResidueChemTemplates.create_from_defaults()
    for resname, mol2_path in (ligand_mol2_paths or {}).items():
        tmpl = residue_template_from_mol2(mol2_path, resname)
        if tmpl is not None:
            templates.residue_templates[resname] = tmpl
    mk_prep = MoleculePreparation.from_config({})
    try:
        polymer = Polymer(parsed, bonds, templates, mk_prep, set_template={}, blunt_ends=[])
    except PolymerCreationError as exc:
        return ReceptorPdbqtResult(False, error=str(exc))

    rigid_pdbqt, _flex = PDBQTWriterLegacy.write_from_polymer(polymer)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(remarks + rigid_pdbqt)
    # Meeko merges nonpolar hydrogens into their heavy atom (standard AutoDock
    # united-atom convention), so the PDBQT's own atom count is lower than the
    # input's -- report what's actually in the file, not the source count.
    n_atoms = sum(1 for line in rigid_pdbqt.splitlines()
                 if line.startswith("ATOM") or line.startswith("HETATM"))
    return ReceptorPdbqtResult(True, path, n_atoms, len(polymer.monomers), renamed)


@dataclass
class LigandPdbqtResult:
    ok: bool
    path: Optional[Path] = None
    resname: str = ""
    n_atoms: int = 0
    net_charge: Optional[int] = None
    tool: str = ""
    note: str = ""
    error: str = ""


def _ligand_mol_via_obabel(pdb_path: Path, do_h: bool, pH: float):
    """PDB -> SDF -> RDKit. SDF, not MOL2: OpenBabel's MOL2 writer encodes a
    protonated/charged group (e.g. an amidinium, as in benzamidine) in a way
    RDKit's strict sanitizer rejects outright ('Explicit valence ... greater
    than permitted'), and Meeko's own MOL2 reader
    (``rdkitutils.Mol2MolSupplier``) hits the very same error, since it also
    builds an RDKit mol internally. SDF's explicit bond orders sidestep the
    issue entirely."""
    from rdkit import Chem
    obabel = IM.find_obabel()
    if not obabel:
        return None, "", ""
    fd, sdf_path = tempfile.mkstemp(suffix=".sdf")
    os.close(fd)
    try:
        cmd = [obabel, str(pdb_path), "-O", sdf_path]
        if do_h:
            cmd += ["-p", f"{pH:g}"]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        except Exception as exc:
            return None, "", f"obabel failed: {exc}"
        log = proc.stdout + proc.stderr
        if not Path(sdf_path).exists() or "0 molecules converted" in log:
            return None, "", "obabel produced no SDF:\n" + log[:300]
        mol = Chem.SDMolSupplier(sdf_path, removeHs=False)[0]
        if mol is None:
            return None, "", "RDKit could not parse OpenBabel's SDF output."
        note = f"added H at pH {pH:g}" if do_h else "kept existing hydrogens"
        return mol, "openbabel", note
    finally:
        if os.path.exists(sdf_path):
            os.unlink(sdf_path)


def _ligand_mol_via_rdkit(sub, els, do_h: bool):
    """Fallback when OpenBabel is absent — same bond-order-perception
    approach as io_mol2.py's own RDKit fallback (rdDetermineBonds from 3D
    coordinates), but returning the in-memory Mol directly rather than
    serializing through MOL2."""
    from rdkit import Chem
    pos = sub.atoms.positions
    xyz = [f"{len(els)}", "LIG"]
    for e, (x, y, z) in zip(els, pos):
        xyz.append(f"{e} {x:.4f} {y:.4f} {z:.4f}")
    mol = Chem.MolFromXYZBlock("\n".join(xyz) + "\n")
    if mol is None:
        return None, "", ""
    inferred = IM.infer_net_charge(mol)
    if inferred is None:
        return None, "", ("RDKit could not perceive bond orders — install OpenBabel "
                          "for a more robust fallback, or complete the molecule first.")
    charge, m = inferred
    if do_h:
        m = Chem.AddHs(m, addCoords=True)
        note = f"added H (perceived net charge {charge:+d})"
    else:
        note = f"kept existing hydrogens (net charge {charge:+d})"
    return m, "rdkit", note


def prepare_ligand_pdbqt(universe, resname: str, path, pH: float = 7.0,
                        add_h: Optional[bool] = None, remarks: str = "") -> LigandPdbqtResult:
    """Write a flexible ligand PDBQT (with its full rotatable-bond torsion
    tree) for the first ``resname`` residue in ``universe``.

    ``add_h`` defaults to adding hydrogens only when the ligand has none —
    same convention as :func:`prothub.core.io_mol2.export_mol2`.

    ``remarks``, if given, is pre-formatted REMARK-record text (see
    prothub.core.provenance) prepended to the file — same convention as
    :func:`prepare_receptor_pdbqt`.
    """
    path = Path(path)
    if not HAVE_MEEKO:
        return LigandPdbqtResult(False, resname=resname, error="Meeko is not installed.")
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    sel = universe.select_atoms(f"resname {resname}")
    if sel.n_atoms == 0:
        return LigandPdbqtResult(False, resname=resname, error=f"no residue named {resname}")
    ag = sel.residues[0].atoms
    sub = mda.Merge(ag)
    els = guess_elements(sub)
    sub.add_TopologyAttr(Elements(els))
    has_h = any(e == "H" for e in els)
    do_h = (not has_h) if add_h is None else bool(add_h)

    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sub.atoms.write(tmp)
        mol, tool, note = _ligand_mol_via_obabel(Path(tmp), do_h, pH)
        errors = [note] if (mol is None and note) else []
        if mol is None and HAVE_RDKIT:
            mol, tool, note = _ligand_mol_via_rdkit(sub, els, do_h)
            if mol is None and note:
                errors.append(note)
    finally:
        os.unlink(tmp)

    if mol is None:
        if not errors:
            errors.append("Need OpenBabel (obabel) or RDKit to prepare a ligand.")
        return LigandPdbqtResult(False, resname=resname, error="\n".join(errors))

    mk_prep = MoleculePreparation.from_config({})
    try:
        molsetups = mk_prep.prepare(mol)
    except Exception as exc:
        return LigandPdbqtResult(False, resname=resname, tool=tool, error=str(exc))
    if not molsetups:
        return LigandPdbqtResult(False, resname=resname, tool=tool,
                                 error="Meeko produced no molecule setup.")

    pdbqt_string, success, error_msg = PDBQTWriterLegacy.write_string(molsetups[0])
    if not success:
        return LigandPdbqtResult(False, resname=resname, tool=tool, error=error_msg)

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(remarks + pdbqt_string)
    charge = sum(a.GetFormalCharge() for a in mol.GetAtoms())
    return LigandPdbqtResult(True, path, resname, mol.GetNumAtoms(), charge, tool, note)


@dataclass
class DockingBoxResult:
    ok: bool
    resname: str = ""
    center: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    size: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    n_atoms: int = 0
    error: str = ""


def infer_docking_box(universe, resname: str, padding: float = 5.0) -> DockingBoxResult:
    """A Vina-style search box centered on the first ``resname`` residue's
    own bounding box, padded ``padding`` Å on every side — same bounding-
    box-midpoint / per-side-padding convention already used for the
    periodic-box preview (see ``hpc_workflow.box_dims_from_universe`` and
    ``main_window._on_sim_draw_box``), just computed from a single ligand's
    atoms instead of the whole structure."""
    sel = universe.select_atoms(f"resname {resname}")
    if sel.n_atoms == 0:
        return DockingBoxResult(False, resname=resname, error=f"no residue named {resname}")
    atoms = sel.residues[0].atoms  # first copy, same convention as prepare_ligand_pdbqt
    pos = atoms.positions
    lo, hi = pos.min(axis=0), pos.max(axis=0)
    center = tuple(((lo + hi) / 2).tolist())
    size = tuple((hi - lo + 2 * padding).tolist())
    return DockingBoxResult(True, resname, center, size, atoms.n_atoms)


def write_vina_config(path, center, size, receptor: Optional[Path] = None,
                      ligand: Optional[Path] = None, exhaustiveness: int = _VINA_EXHAUSTIVENESS,
                      num_modes: int = _VINA_NUM_MODES) -> None:
    """Write a plain AutoDock Vina config file (``vina --config <path>``) for
    the given search box. ``receptor``/``ligand`` are optional PDBQT paths,
    included only if given — a box can be inferred before either PDBQT is
    actually generated."""
    lines = []
    if receptor is not None:
        lines.append(f"receptor = {receptor}")
    if ligand is not None:
        lines.append(f"ligand = {ligand}")
    lines += [
        f"center_x = {center[0]:.3f}",
        f"center_y = {center[1]:.3f}",
        f"center_z = {center[2]:.3f}",
        f"size_x = {size[0]:.3f}",
        f"size_y = {size[1]:.3f}",
        f"size_z = {size[2]:.3f}",
        f"exhaustiveness = {exhaustiveness}",
        f"num_modes = {num_modes}",
    ]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


@dataclass
class WaterCandidate:
    chain: Optional[str]
    resid: int
    n_hbonds: int             # distinct ligand<->protein H-bond bridges this water
                               # makes (prothub.core.interactions' WaterBridge detection)
    distance: float            # Å, this water's oxygen to the nearest ligand atom
    occupancy: Optional[float] = None   # None if the structure carries no occupancy data
    b_factor: Optional[float] = None    # None if the structure carries no B-factor data
    atom_indices: List[int] = field(default_factory=list)  # global indices into the
                                                             # universe passed in


@dataclass
class WaterSelectionResult:
    ok: bool
    resname: str = ""
    candidates: List[WaterCandidate] = field(default_factory=list)
    error: str = ""


def estimate_binding_site_waters(universe, resname: str, cutoff: float = _SITE_WATER_CUTOFF,
                                 water_selection: str = INT._DEFAULT_WATER_SEL
                                 ) -> WaterSelectionResult:
    """Crystallographic waters near ``resname``'s binding pocket, ranked by
    how likely they are to be structurally important rather than bulk
    solvent — for deciding which ones to keep as rigid receptor atoms when
    preparing a docking receptor (see :func:`prepare_receptor_pdbqt`).

    AutoDock Vina has no equivalent to AutoDock4's "hydrated docking" (a
    displaceable-water pseudoatom scheme attached to the *ligand*) — Vina's
    own documentation explicitly advises against using that protocol with
    Vina/Vinardo scoring. The established alternative for Vina is simpler:
    a kept water is just included as an ordinary rigid receptor atom (Meeko
    already ships a plain ``HOH`` residue template for exactly this), which
    is what this function's candidates are meant to feed into.

    Ranking signal is real hydrogen-bond bridging to the protein/ligand —
    reusing :func:`prothub.core.interactions.detect_interactions`'s own
    ``WaterBridge`` detection rather than separate H-bond geometry — plus
    proximity, occupancy, and B-factor as secondary/displayed metadata
    (literature-supported but largely redundant with the H-bond signal, so
    shown for review rather than used as a hard filter). Only a proximity
    cutoff is a hard filter; everything else is left for the user to decide
    on, same "detect candidates, let the user confirm" pattern as the
    mutation/metal/protonation/disulfide scans elsewhere in this app.
    """
    if not INT.HAVE_PROLIF:
        return WaterSelectionResult(False, resname=resname,
                                    error="ProLIF is not installed (needed to score water H-bonds).")
    sel = universe.select_atoms(f"resname {resname}")
    if sel.n_atoms == 0:
        return WaterSelectionResult(False, resname=resname, error=f"no residue named {resname}")
    lig_ag = sel.residues[0].atoms

    nearby = universe.select_atoms(
        f"byres (({water_selection}) and around {cutoff} (resname {resname}))")
    if nearby.n_atoms == 0:
        return WaterSelectionResult(True, resname=resname, candidates=[])

    # Reuses the exact same WaterBridge detection the Analysis tab's own
    # "Detect interactions" already offers -- this also has the side effect
    # of ensuring `elements`/`chainIDs` topology attrs exist on `universe`
    # (see interactions.detect_interactions), which the chain-identity read
    # below depends on.
    interaction_result = INT.detect_interactions(
        universe, resname, interaction_types=["WaterBridge"], water_selection=water_selection)
    hbond_counts: Dict[int, int] = {}
    if interaction_result.ok:
        for x in interaction_result.interactions:
            bridging_residues = {universe.atoms[idx].residue.resindex
                                 for idx in x.water_atom_indices}
            for ridx in bridging_residues:
                hbond_counts[ridx] = hbond_counts.get(ridx, 0) + 1

    occ = universe.atoms.occupancies if hasattr(universe.atoms, "occupancies") else None
    bfac = universe.atoms.tempfactors if hasattr(universe.atoms, "tempfactors") else None
    lig_pos = lig_ag.positions

    candidates: List[WaterCandidate] = []
    for res in nearby.residues:
        atoms = res.atoms
        o_atom = next((a for a in atoms if a.name.strip().upper().startswith("O")), atoms[0])
        dist = float(np.min(np.linalg.norm(lig_pos - o_atom.position, axis=1)))
        chain = str(atoms.chainIDs[0]).strip() or None if hasattr(atoms, "chainIDs") else None
        candidates.append(WaterCandidate(
            chain=chain, resid=int(res.resid),
            n_hbonds=hbond_counts.get(res.resindex, 0),
            distance=dist,
            occupancy=float(occ[o_atom.index]) if occ is not None else None,
            b_factor=float(bfac[o_atom.index]) if bfac is not None else None,
            atom_indices=[int(i) for i in atoms.indices],
        ))
    candidates.sort(key=lambda c: (-c.n_hbonds, c.distance))
    return WaterSelectionResult(True, resname=resname, candidates=candidates)


def _resolve_by_identity(universe, identities, base_selection: str):
    """Re-resolve (chain, resid) identities against ``universe`` —
    deliberately by identity, not by trusting stale atom indices from a
    different Universe instance, since receptor prep (see
    main_window._on_generate_pdbqt) runs its own fresh psfgen pass and
    therefore builds its own new Universe every time. Same
    re-resolution-by-identity convention already used for engineered-
    mutation targets elsewhere in this app.

    Tries chainID+resid first, but falls back to resid alone if that
    matches nothing: psfgen's auto-generated segment id for "other"
    residues is not stable across independent runs (the same physical
    residue can come back under a different segid from one psfgen build to
    the next, e.g. when receptor prep re-protonates an already-protonated
    structure), while its resid stays the same. Resids are typically unique
    across a whole structure (not just per chain), so this fallback is
    reliable in practice, not just a hack.

    Identities that match nothing in ``universe`` even after the fallback
    are silently skipped (an empty AtomGroup contributes nothing to the
    union at the call site) rather than raising — e.g. a water/metal site
    checked against one structure that no longer applies to a
    since-changed one."""
    INT._ensure_chain_ids(universe)
    out = universe.atoms[[]]
    for chain, resid in identities:
        match = universe.atoms[[]]
        if chain:
            match = universe.select_atoms(f"({base_selection}) and chainID {chain} and resid {resid}")
        if match.n_atoms == 0:
            match = universe.select_atoms(f"({base_selection}) and resid {resid}")
        out = out | match
    return out


def select_waters_by_identity(universe, identities,
                              water_selection: str = INT._DEFAULT_WATER_SEL):
    """Re-resolve (chain, resid) water identities (as returned by
    WaterCandidate.chain/.resid) against ``universe`` — see
    :func:`_resolve_by_identity` for the identity-resolution convention."""
    return _resolve_by_identity(universe, identities, water_selection)


def select_residues_by_identity(universe, identities):
    """Re-resolve (chain, resid) identities against ``universe`` with no
    residue-kind filter — see :func:`_resolve_by_identity` for the
    identity-resolution convention. For carrying non-protein, non-water
    residues (e.g. metal ions) into a receptor PDBQT by identity, since a
    resname alone can't distinguish between two same-element sites."""
    return _resolve_by_identity(universe, identities, "all")
