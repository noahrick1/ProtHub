"""Implicit-membrane generalized-Born model, plus offline inference of the
membrane plane from a structure.

Minimizing a membrane protein in vacuum lets its exposed polar surface collapse;
plain Generalized Born (OBC) fixes that but then treats the lipid-buried helix
exterior as if it were water (dielectric ~78), weakening the low-dielectric
interior contacts that hold a transmembrane bundle together and mis-scoring
buried charges.

:func:`apply_membrane_dielectric` layers a low-dielectric slab onto an OpenMM
OBC ``CustomGBForce`` that was already added to a ``System`` (by
``loop_minimize._load_charmm_system(..., implicit_solvent=True)``): the constant
solvent dielectric in the GB self-energy and screened-Coulomb terms is replaced
by a value that switches smoothly from ``water_dielectric`` in bulk solvent to
``core_dielectric`` inside the membrane, based on each atom's signed distance to
the membrane midplane. This is the dielectric-slab-on-GB idea of GBSW (Im, Feig
& Brooks 2003), a coarse approximation of the heterogeneous-dielectric model
HDGB (Tanizaki & Feig 2005) -- enough to keep a bounded minimization or a short
dynamics burst physically sane for a canonical transmembrane fold, not a
substitute for explicit lipids or a membrane free-energy calculation.

:func:`infer_membrane` places that plane offline (no network / no OPM lookup):
the membrane normal is one of the Ca principal axes, chosen together with a slab
offset that maximises the contrast between lipid-facing hydrophobic residues
inside the slab and charged residues outside it. Reliable for a 7-transmembrane
bundle; not for multidomain or peripheral membrane proteins -- the caller is
expected to surface ``confidence`` and offer a manual override.

See ``docs/IMPLICIT_MEMBRANE.md`` for the full method write-up.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

# Residue classes for the inference contrast score. Hydrophobic = the residues
# that predominate on the lipid-facing surface of a transmembrane helix; charged
# = the residues essentially excluded from the bilayer core (bar the occasional
# snorkelling one).
_HYDROPHOBIC = frozenset("ALA VAL LEU ILE PHE MET TRP PRO CYS".split())
_CHARGED = frozenset("ARG LYS ASP GLU HIS".split())

# Defaults editable in Settings → Analysis & refinement (the first three seed the
# Implicit-membrane dialog, so they are live; the rest apply on the next launch).
from prothub.core import tunables as _t
_DEFAULT_HALF_THICKNESS = _t.value("membrane.half_thickness")   # Å — a ~30 Å hydrophobic core
_DEFAULT_SWITCH_WIDTH = _t.value("membrane.switch_width")       # Å — dielectric transition sharpness
_DEFAULT_CORE_DIELECTRIC = _t.value("membrane.core_dielectric") # membrane interior; ~alkane
_WATER_DIELECTRIC = _t.value("membrane.water_dielectric")

_CHARGED_PENALTY = 2.0             # weight of buried-charge penalty in the contrast score
_MIN_CA_FOR_INFERENCE = _t.value("membrane.min_ca_for_inference")  # fewer Cα → inference meaningless
_OFFSET_STEPS = 61                 # slab-centre positions scanned along each candidate axis
_MIN_SLAB_RESIDUES = 12


def _unit(v: np.ndarray) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-12 else np.array([0.0, 0.0, 1.0])


@dataclass
class MembraneModel:
    """A flat implicit-membrane slab. Distances are in Ångström (the unit the
    rest of ProtHub and MDAnalysis use); :func:`apply_membrane_dielectric`
    converts to nm for OpenMM."""

    normal: np.ndarray                                  # unit vector ⟂ the bilayer
    center: np.ndarray                                  # a point on the midplane, Å
    half_thickness: float = _DEFAULT_HALF_THICKNESS     # Å
    switch_width: float = _DEFAULT_SWITCH_WIDTH         # Å
    core_dielectric: float = _DEFAULT_CORE_DIELECTRIC
    water_dielectric: float = _WATER_DIELECTRIC
    confidence: float = 0.0                             # 0..1 from the inference contrast
    description: str = ""

    def __post_init__(self) -> None:
        self.normal = _unit(self.normal)
        self.center = np.asarray(self.center, dtype=float)

    def signed_distance(self, coords: np.ndarray) -> np.ndarray:
        """Signed distance(s) from the midplane along the normal, Å.
        ``coords`` is ``(3,)`` or ``(N, 3)``."""
        return (np.asarray(coords, dtype=float) - self.center) @ self.normal

    def summary(self) -> str:
        axis = "XYZ"[int(np.argmax(np.abs(self.normal)))]
        return (f"normal ≈ {axis}, {2 * self.half_thickness:g} Å core"
                + (f" — {self.description}" if self.description else "")
                + f" (confidence {self.confidence:.2f})")


# --------------------------------------------------------------- inference
def _slab_score(d: np.ndarray, offset: float, half: float,
                hydrophobic: np.ndarray, charged: np.ndarray) -> float:
    """Contrast for a slab of half-width ``half`` centred at ``offset`` along a
    candidate axis (``d`` = each residue's projection onto that axis):
    hydrophobic enrichment inside minus charged enrichment inside plus charged
    enrichment outside. A canonical bilayer-spanning bundle scores high; a
    globular protein scores near-flat for every axis and offset."""
    inside = np.abs(d - offset) <= half
    n_in = int(inside.sum())
    if n_in < _MIN_SLAB_RESIDUES:
        return -np.inf
    outside = ~inside
    n_out = max(int(outside.sum()), 1)
    frac_hyd_in = hydrophobic[inside].sum() / n_in
    frac_chg_in = charged[inside].sum() / n_in
    frac_chg_out = charged[outside].sum() / n_out
    return float(frac_hyd_in - _CHARGED_PENALTY * frac_chg_in + frac_chg_out)


def infer_membrane(universe) -> Optional[MembraneModel]:
    """Best-guess :class:`MembraneModel` for ``universe`` from residue identity
    and geometry alone, or ``None`` when the structure has too few residues or
    looks nothing like a membrane protein.

    The normal is whichever Cα principal axis, paired with a slab offset,
    maximises :func:`_slab_score`; ``confidence`` scales that best contrast
    against the spread of scores over all axes/offsets, so a structure with no
    membrane-like axis lands near zero even though some slab always wins."""
    ca = universe.select_atoms("protein and name CA")
    if ca.n_atoms < _MIN_CA_FOR_INFERENCE:
        return None
    coords = ca.positions.astype(float)
    resnames = np.asarray(ca.resnames)
    hydrophobic = np.array([r in _HYDROPHOBIC for r in resnames])
    charged = np.array([r in _CHARGED for r in resnames])

    centroid = coords.mean(axis=0)
    centred = coords - centroid
    # Principal axes (columns of `vecs`, ascending eigenvalue).
    _evals, vecs = np.linalg.eigh(centred.T @ centred)
    half = _DEFAULT_HALF_THICKNESS

    all_scores = []
    best = None  # (score, axis, offset)
    for k in range(3):
        axis = _unit(vecs[:, k])
        d = centred @ axis
        lo, hi = d.min() + half, d.max() - half
        if hi <= lo:
            continue
        for offset in np.linspace(lo, hi, _OFFSET_STEPS):
            s = _slab_score(d, offset, half, hydrophobic, charged)
            if not np.isfinite(s):
                continue
            all_scores.append(s)
            if best is None or s > best[0]:
                best = (s, axis, float(offset))
    if best is None or not all_scores:
        return None

    score, axis, offset = best
    spread = float(np.std(all_scores)) or 1.0
    median = float(np.median(all_scores))
    confidence = float(np.clip((score - median) / (3.0 * spread), 0.0, 1.0))
    # An absolute floor: a genuine bilayer slab is strongly hydrophobic-enriched.
    if score < 0.35:
        confidence = min(confidence, 0.2)

    normal = _unit(axis)
    center = centroid + axis * offset
    axis_name = "XYZ"[int(np.argmax(np.abs(normal)))]
    if confidence >= 0.5:
        desc = f"auto, {axis_name} axis"
    elif confidence > 0.0:
        desc = f"auto (low confidence), {axis_name} axis — check or set manually"
    else:
        desc = "no membrane-like axis found — set manually or use plain GB"
    return MembraneModel(normal=normal, center=center,
                         confidence=confidence, description=desc)


# ------------------------------------------------------- OpenMM force patch
def _iter_forces(system):
    return (system.getForce(i) for i in range(system.getNumForces()))


def apply_membrane_dielectric(system, model: MembraneModel) -> None:
    """Turn the OBC ``CustomGBForce`` already on ``system`` into an
    implicit-membrane GB force: its constant solvent dielectric becomes a
    position-dependent value (``core_dielectric`` inside the slab,
    ``water_dielectric`` outside, a logistic transition of width
    ``switch_width`` between).

    Adds a ``wMem`` per-particle computed value (0 in the membrane core, 1 in
    bulk water) and the ``mem*`` global parameters, then rewrites every energy
    term carrying ``1/solventDielectric`` — the GB self-energy (SingleParticle)
    and the screened-Coulomb pair term. Raises if no OBC ``CustomGBForce`` is
    present (build the system with ``implicit_solvent=True`` first) or if the
    expected terms can't be found."""
    import openmm as mm

    gb = next((f for f in _iter_forces(system)
               if isinstance(f, mm.CustomGBForce)), None)
    if gb is None:
        raise ValueError("system has no CustomGBForce — build it with "
                         "implicit_solvent=True before applying the membrane")

    single = mm.CustomGBForce.SingleParticle
    # wMem(z): 0 inside |d| < half, 1 in bulk water, logistic over `switch`.
    gb.addComputedValue(
        "wMem",
        "1/(1+exp(-(abs(dMem)-memHalf)/memSwitch));"
        "dMem=(x-memCx)*memNx+(y-memCy)*memNy+(z-memCz)*memNz",
        single)

    rewrote = 0
    for i in range(gb.getNumEnergyTerms()):
        expr, term_type = gb.getEnergyTermParameters(i)
        if "1/solventDielectric" not in expr:
            continue
        if term_type == single:
            expr = (expr.replace("1/solventDielectric", "1/epsMem")
                    + ";epsMem=memCore+(memWater-memCore)*wMem")
        else:  # pair term — average the two atoms' membrane fractions
            expr = (expr.replace("1/solventDielectric", "1/epsMem12")
                    + ";epsMem12=memCore+(memWater-memCore)*0.5*(wMem1+wMem2)")
        gb.setEnergyTermParameters(i, expr, term_type)
        rewrote += 1
    if rewrote == 0:
        raise ValueError("could not find the GB dielectric energy terms to patch")

    n = _unit(model.normal)
    c = np.asarray(model.center, dtype=float) / 10.0                # Å → nm
    for name, value in (
        ("memCore", model.core_dielectric),
        ("memWater", model.water_dielectric),
        ("memHalf", model.half_thickness / 10.0),
        ("memSwitch", max(model.switch_width, 0.1) / 10.0),
        ("memCx", c[0]), ("memCy", c[1]), ("memCz", c[2]),
        ("memNx", n[0]), ("memNy", n[1]), ("memNz", n[2]),
    ):
        gb.addGlobalParameter(name, float(value))
