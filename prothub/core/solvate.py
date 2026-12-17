"""Water-box solvation and charge-neutralizing ionization.

Solvation uses GROMACS's ``gmx solvate`` directly on a plain ``Universe`` (a
pure geometry tool: it fills a box with pre-equilibrated water and needs no
topology), so it runs before any force field is chosen. A lipid bilayer is
solvated differently (:func:`solvate_membrane`): water above and below the
membrane only, in the membrane's own periodic box, with water removed from
the hydrophobic core.

Neutralization needs the system's exact net charge, which only a built
topology knows: lipids, ligands, glycans and patched residues all carry
charges that no residue-name table covers reliably. :func:`topology_charge`
reads it from the PSF/prmtop's per-atom charges, and :func:`neutralize`
places the counter-ions by replacing waters (:mod:`prothub.core.ion_placement`,
pure geometry). The ions are not in the topology afterwards, so the caller
rebuilds it.
"""
from __future__ import annotations

import subprocess
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import MDAnalysis as mda

from scipy.spatial import cKDTree

from .toolfind import find_binary
from . import mda_selections as MS
from . import ion_placement as IP
from prothub.core import tunables as _t  # Settings → Structure prep (restart to apply)

_DEFAULT_PADDING = _t.value("solvate.padding")
_DEFAULT_CATION = _t.value("solvate.cation")
_DEFAULT_ANION = _t.value("solvate.anion")
_DEFAULT_MEMBRANE_LAYER = _t.value("solvate.membrane_layer")
_DEFAULT_CORE_MARGIN = _t.value("solvate.membrane_core_margin")

# A non-standard residue name counts as a lipid when it occurs at least this
# often and each copy has at least this many heavy atoms -- catches every
# lipid a membrane preset can hold (PAPE, PAPS, NSM, ...) without a hand-kept
# name list, while a ligand or a few detergent molecules stay below it.
_LIPID_MIN_COPIES = 8
_LIPID_MIN_HEAVY_ATOMS = 20
# A lipid atom is "tail-adjacent" when this close; water this near a lipid
# inside the bilayer slab is a packing void, not a hydration site.
_LIPID_CLEARANCE = 6.0
# A water inside the bilayer slab is kept only as a cavity water: at least
# _LIPID_CLEARANCE from every lipid and within this distance of a non-lipid
# solute atom (a channel or receptor pocket lined by protein).
_CAVITY_LINING = 6.0
# Smallest / middle principal variance of the lipid atoms above which they no
# longer look like a flat sheet.
_PLANARITY_RATIO = 0.5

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
    n_core_waters_removed: int = 0   # membrane mode: packing-void waters dropped from the bilayer


@dataclass
class MembraneLayout:
    """A lipid bilayer found in a structure, in the structure's own frame."""
    normal: np.ndarray            # unit vector perpendicular to the bilayer
    center: np.ndarray            # a point on the midplane, Å
    half_core: float              # Å from the midplane to the edge of the water-free core
    n_lipids: int
    box_xy: Tuple[float, float]   # periodic repeat in the membrane plane, Å
    box_source: str               # "cell" (the structure's own box) or "estimated"
    lipid_indices: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=int))


@dataclass
class IonizeResult:
    ok: bool
    universe: Optional["mda.Universe"] = None
    n_atoms: int = 0
    n_ions_added: int = 0
    charge_before: float = 0.0
    charge_after: float = 0.0
    warnings: List[str] = field(default_factory=list)
    error: str = ""
    keep_indices: Optional[np.ndarray] = None    # see ion_placement.IonPlacementResult
    ion_indices: Optional[np.ndarray] = None
    ion_resname: str = ""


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


def lipid_atoms(universe):
    """The lipid atoms of ``universe``: every residue whose name is a known
    lipid (:data:`mda_selections.LIPID_RESNAMES`), plus any other non-polymer
    residue name that occurs many times with lipid-sized copies -- so a
    membrane preset's PAPE/PAPS/NSM-style lipids count without a hand-kept
    list. Waters, ions, protein and nucleic residues never do."""
    atoms = universe.atoms
    names = np.asarray(atoms.resnames)
    mask = MS._resname_mask(atoms, MS.LIPID_RESNAMES)
    other = atoms[~MS._resname_mask(atoms, MS._NON_LIGAND_RESNAMES)]
    if other.n_atoms:
        heavy = np.asarray([not n.startswith("H") for n in other.names])
        for resname in np.unique(other.resnames):
            residues = other[other.resnames == resname].residues
            if len(residues) < _LIPID_MIN_COPIES:
                continue
            n_heavy = np.mean([int(heavy[np.isin(other.ix, r.atoms.ix)].sum())
                               for r in residues[:20]])
            if n_heavy >= _LIPID_MIN_HEAVY_ATOMS:
                mask |= names == resname
    return atoms[mask]


def _lipid_heavy(universe):
    lip = lipid_atoms(universe)
    if lip.n_atoms == 0:
        return lip
    return lip[[not n.startswith("H") for n in lip.names]]


def detect_membrane(universe, core_margin: float = _DEFAULT_CORE_MARGIN
                    ) -> Optional[MembraneLayout]:
    """The lipid bilayer in ``universe``, or ``None`` when there is none (too
    few lipids, or lipids that do not form a flat sheet).

    The bilayer normal is the direction along which the lipid heavy atoms vary
    least. The water-free core runs from the midplane out to ``core_margin`` Å
    inside the two phosphate planes (the mean z of P atoms in each leaflet);
    lipids without phosphorus fall back to 70 % of the 5th-95th percentile
    spread. The periodic repeat in the membrane plane is the structure's own
    box when it has one that fits, else the lipid centroids' extent plus one
    mean lipid spacing (N lipids across a lattice span (N-1) spacings between
    centroids but fill N of them)."""
    heavy = _lipid_heavy(universe)
    n_lipids = len(heavy.residues) if heavy.n_atoms else 0
    if n_lipids < 2 * _LIPID_MIN_COPIES:
        return None

    pos = np.asarray(heavy.positions, dtype=float)
    centroid = pos.mean(axis=0)
    evals, vecs = np.linalg.eigh(np.cov((pos - centroid).T))
    if evals[0] > _PLANARITY_RATIO * evals[1]:
        return None
    normal = vecs[:, 0] / np.linalg.norm(vecs[:, 0])

    d = (pos - centroid) @ normal
    phos = np.asarray([n == "P" for n in heavy.names])
    mid = float(d.mean())
    if phos.sum() >= 4:
        dp = d[phos]
        mid = float(dp.mean())
        up, dn = dp[dp > mid], dp[dp <= mid]
        if len(up) and len(dn):
            half_core = (up.mean() - dn.mean()) / 2.0 - core_margin
        else:
            half_core = 0.0
    else:
        half_core = 0.7 * (np.percentile(d, 95) - np.percentile(d, 5)) / 2.0
    half_core = max(float(half_core), 5.0)
    center = centroid + normal * mid

    box_xy, source = _membrane_box(universe, heavy, normal)
    return MembraneLayout(normal, center, half_core, n_lipids, box_xy, source,
                          np.asarray(lipid_atoms(universe).ix, dtype=int))


def _align_to_z(normal: np.ndarray) -> np.ndarray:
    from .membrane_embed import _rotation_to_align
    return _rotation_to_align(np.asarray(normal, dtype=float), np.array([0.0, 0.0, 1.0]))


def _membrane_box(universe, heavy, normal) -> Tuple[Tuple[float, float], str]:
    dims = universe.dimensions
    if dims is not None and np.all(np.asarray(dims)[:3] > 0) \
            and np.allclose(np.asarray(dims)[3:], 90.0, atol=0.5) \
            and abs(float(normal[2])) > 0.99:
        pos = np.asarray(heavy.positions, dtype=float)
        extent = pos.max(axis=0) - pos.min(axis=0)
        if dims[0] >= extent[0] - 1.0 and dims[1] >= extent[1] - 1.0:
            return (float(dims[0]), float(dims[1])), "cell"

    rot = _align_to_z(normal)
    cents = np.asarray([r.atoms.center_of_geometry() for r in heavy.residues], dtype=float)
    cents = cents @ rot.T
    xy = cents[:, :2]
    # Spacing is measured inside each leaflet: a lipid in the opposite leaflet
    # can sit almost directly above, which would read as a zero spacing.
    upper = cents[:, 2] > cents[:, 2].mean()
    gaps = []
    for leaflet in (upper, ~upper):
        pts = xy[leaflet]
        if len(pts) >= 3:
            gaps.append(cKDTree(pts).query(pts, k=2)[0][:, 1])
    spacing = float(np.median(np.concatenate(gaps))) if gaps else 0.0
    ext = xy.max(axis=0) - xy.min(axis=0) + spacing
    return (float(ext[0]), float(ext[1])), "estimated"


def solvate_membrane(universe, water_layer: float = _DEFAULT_MEMBRANE_LAYER,
                     water_resname: str = "HOH",
                     core_margin: float = _DEFAULT_CORE_MARGIN) -> SolvateResult:
    """A copy of ``universe`` -- a protein-in-bilayer system -- with water above
    and below the membrane only, in a box whose x/y is the membrane's own
    periodic repeat (so lipids continue across the box edge, with no lateral
    water band) and whose z spans the outermost solute atoms plus
    ``water_layer`` Å each way.

    The copy is rotated so the bilayer normal is +Z. ``gmx solvate`` fills the
    box and only avoids atom overlaps, so water also lands in voids between
    lipid tails; those are removed: any water inside the hydrophobic core slab
    (:func:`detect_membrane`) that sits within :data:`_LIPID_CLEARANCE` Å of a
    lipid atom, or that no protein/ligand atom lines (:data:`_CAVITY_LINING`).
    Water inside the slab that is clear of the lipids and lined by the solute --
    a channel or receptor lumen -- is kept. Never raises."""
    layout = detect_membrane(universe, core_margin)
    if layout is None:
        return SolvateResult(False, error="no flat lipid bilayer found in this structure")
    gmx = find_gmx()
    if not gmx:
        return SolvateResult(False, error="gmx (GROMACS) not found (needed for solvate). "
                             "conda install -c conda-forge gromacs")

    rot = _align_to_z(layout.normal)
    pos = (np.asarray(universe.atoms.positions, dtype=float) - layout.center) @ rot.T
    lx, ly = layout.box_xy
    lip_xy = pos[layout.lipid_indices][:, :2]
    xy_center = (lip_xy.max(axis=0) + lip_xy.min(axis=0)) / 2.0
    z_lo, z_hi = pos[:, 2].min() - water_layer, pos[:, 2].max() + water_layer
    box = np.array([lx, ly, z_hi - z_lo])
    shift = np.array([lx / 2.0 - xy_center[0], ly / 2.0 - xy_center[1], -z_lo])
    pos = pos + shift
    mid_z = float(shift[2])

    msgs: List[str] = []
    non_lipid = np.setdiff1d(np.arange(len(pos)), layout.lipid_indices)
    p_xy = pos[non_lipid][:, :2]
    outside = int(((p_xy[:, 0] < 0) | (p_xy[:, 0] > lx) | (p_xy[:, 1] < 0) | (p_xy[:, 1] > ly)).sum())
    if outside:
        msgs.append(f"{outside} protein/ligand atom(s) lie outside the membrane's periodic box "
                    f"({lx:.0f} × {ly:.0f} Å) -- the membrane patch is smaller than the protein.")
    if layout.box_source == "estimated":
        msgs.append(f"Membrane box estimated from the lipid spacing ({lx:.0f} × {ly:.0f} Å); "
                    "the structure carries no periodic box.")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        placed = universe.copy()
        placed.atoms.positions = pos
        tmp = Path(tempfile.mkdtemp(prefix="prothub_solvate_"))
        solute_pdb, out_pdb = tmp / "solute.pdb", tmp / "solvated.pdb"
        placed.atoms.write(solute_pdb)

    box_nm = [f"{v / 10.0:.4f}" for v in box]
    try:
        proc = subprocess.run(
            [gmx, "solvate", "-cp", str(solute_pdb), "-o", str(out_pdb), "-box", *box_nm],
            cwd=str(tmp), capture_output=True, text=True, timeout=1800)
    except subprocess.TimeoutExpired:
        return SolvateResult(False, error="gmx solvate timed out")
    log = proc.stdout + "\n" + proc.stderr
    if not out_pdb.exists():
        return SolvateResult(False, error=extract_gmx_error(log), log=log)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        full = mda.Universe(str(out_pdb))
        n_solute = int(universe.atoms.n_atoms)
        sol = full.select_atoms("resname SOL")
        keep = np.ones(full.atoms.n_atoms, dtype=bool)
        n_removed = 0
        oxy = sol.select_atoms("name OW")
        if oxy.n_atoms:
            solute_ix = np.arange(n_solute)
            lipid_xyz = np.asarray(full.atoms[layout.lipid_indices].positions, dtype=float)
            lining_ix = np.setdiff1d(solute_ix, layout.lipid_indices)
            ow = np.asarray(oxy.positions, dtype=float)
            in_core = np.abs(ow[:, 2] - mid_z) < layout.half_core
            drop = np.zeros(len(ow), dtype=bool)
            if in_core.any():
                core_ow = ow[in_core]
                near_lipid = cKDTree(lipid_xyz).query(core_ow)[0] < _LIPID_CLEARANCE
                lined = np.zeros(len(core_ow), dtype=bool)
                if len(lining_ix):
                    lining_xyz = np.asarray(full.atoms[lining_ix].positions, dtype=float)
                    lined = cKDTree(lining_xyz).query(core_ow)[0] <= _CAVITY_LINING
                drop[in_core] = near_lipid | ~lined
            for res in oxy.residues[drop]:
                keep[res.atoms.ix] = False
            n_removed = int(drop.sum())
        solvated = mda.Merge(full.atoms[keep]) if n_removed else full
        waters = solvated.select_atoms("resname SOL")
        n_waters = len(waters.residues)
        if n_waters:
            waters.names = [_WATER_ATOM_RENAME.get(n, n) for n in waters.names]
            waters.residues.resnames = water_resname
        solvated.dimensions = np.array([box[0], box[1], box[2], 90.0, 90.0, 90.0])

    if n_waters == 0:
        msgs.append("gmx solvate added no water -- the box may be too small for its layer.")
    return SolvateResult(True, solvated, int(solvated.atoms.n_atoms), n_waters,
                         tuple(round(float(v), 1) for v in box), warnings=msgs, log=log,
                         n_core_waters_removed=n_removed)


# Water naming per topology: (resname, oxygen atom name). A built PSF names
# water TIP3/OH2; an AMBER prmtop WAT/O; a plain structure HOH/O.
_WATER_NAMINGS = (("TIP3", "OH2"), ("WAT", "O"), ("HOH", "O"), ("SOL", "OW"))

# Counter-ion residue names each build target's topology builder accepts.
_ION_NAMES = {"charmm": {"SOD": "SOD", "POT": "POT", "CLA": "CLA"},
              "amber": {"SOD": "NA", "POT": "K", "CLA": "CL"}}


_ION_VALENCE = {"CAL": 2, "MG": 2, "ZN2": 2}


def topology_charge(universe) -> Optional[float]:
    """The sum of the per-atom partial charges a loaded PSF/prmtop carries, or
    ``None`` when the universe has no charges (no topology built yet)."""
    try:
        charges = np.asarray(universe.atoms.charges, dtype=float)
    except Exception:
        return None
    return float(charges.sum()) if charges.size else None


def find_water_naming(universe) -> Optional[Tuple[str, str]]:
    """``(resname, oxygen name)`` of the water in ``universe``, or ``None``."""
    for resname, oxygen in _WATER_NAMINGS:
        if universe.select_atoms(f"resname {resname} and name {oxygen}").n_atoms:
            return resname, oxygen
    return None


def neutralize(universe, net_charge: float, target: str = "charmm",
               cation: str = _DEFAULT_CATION, anion: str = _DEFAULT_ANION) -> IonizeResult:
    """A copy of ``universe`` with enough ``cation``/``anion`` ions to cancel
    ``net_charge`` (the topology's own total, see :func:`topology_charge`),
    placed by replacing waters. ``target`` ("charmm" or "amber") picks the
    ion residue names that build target's topology builder recognises. Never
    raises."""
    msgs: List[str] = []
    ion_name = anion if net_charge > 0 else cation
    valence = _ION_VALENCE.get(ion_name, 1)
    count = int(round(abs(net_charge) / valence))
    leftover = abs(net_charge) - count * valence
    if abs(leftover) > 0.1:
        msgs.append(f"the topology's net charge is {net_charge:+.3f}; {count} {ion_name} "
                    f"ion(s) of charge {valence} leaves {np.sign(net_charge) * leftover:+.2f} e.")
    if count == 0:
        return IonizeResult(True, universe, int(universe.atoms.n_atoms), 0,
                            net_charge, net_charge, warnings=msgs)

    naming = find_water_naming(universe)
    if naming is None:
        return IonizeResult(False, error="no water found to replace with ions -- solvate first",
                            charge_before=net_charge, warnings=msgs)
    names = _ION_NAMES.get(target, _ION_NAMES["charmm"])
    ion_resname = names.get(ion_name, ion_name)
    placed = IP.place_ions(universe, count, ion_resname,
                           water_resname=naming[0], water_oxygen_name=naming[1])
    if not placed.ok:
        return IonizeResult(False, error=placed.error, charge_before=net_charge, warnings=msgs)

    sign = -1 if net_charge > 0 else 1
    return IonizeResult(True, placed.universe, int(placed.universe.atoms.n_atoms),
                        placed.n_placed, net_charge,
                        net_charge + sign * placed.n_placed * valence,
                        warnings=msgs, keep_indices=placed.keep_indices,
                        ion_indices=placed.ion_indices, ion_resname=ion_resname)


def extract_gmx_error(log: str) -> str:
    """The last few error-ish lines of a ``gmx`` subprocess's combined
    stdout+stderr -- shared with :mod:`prothub.builds.gromacsprep.native`,
    which shells out to ``gmx pdb2gmx``/``gmx editconf`` the same way."""
    lines = [l.strip() for l in log.splitlines()
             if any(k in l.lower() for k in
                    ("error", "fatal", "failed", "can't", "couldn't"))]
    return "\n".join(dict.fromkeys(lines[-8:])) or "gmx did not produce output (see log)."
