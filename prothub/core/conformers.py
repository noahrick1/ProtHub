"""Short in-process MD "burst" producing a small conformational ensemble for
an already-PSF-prepared structure, plus a quantitative signal for how much a
region of interest moved relative to the starting (deposited) pose.

A single relaxed structure (what :mod:`prothub.core.loop_minimize`'s
minimizers produce) only ever answers "what's the nearest local minimum."
This answers a different question -- useful when deciding whether a static
crystal pose is representative enough to use as-is, or whether an ensemble
should be carried forward instead: does the pose stay put under real
thermal motion, or does it relax into something visibly different?

Reuses :mod:`prothub.core.loop_minimize`'s CHARMM-loading and warmup-burst
machinery directly rather than duplicating it (:func:`build_conformer_burst`
is a sibling of that module's ``build_clash_minimizer``/
``build_hydrogen_minimizer``, not a replacement) -- the one addition
threaded through is ``implicit_solvent=True`` (OBC2 GBSA), since real
dynamics -- unlike a short local minimization -- needs *some* solvent
treatment to avoid uncompensated vacuum electrostatics collapsing exposed
surface residues over even a brief burst.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np

try:
    import openmm as mm
    from openmm import unit
    HAVE_OPENMM = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_OPENMM = False

from prothub.core import loop_minimize as LM
from prothub.core.align import kabsch

# Real sampling temperature once the gentle (WARMUP_TEMPERATURE_K, 50 K)
# pre-cleanup burst + a bounded minimize have removed any psfgen-fresh
# clashes -- same physiological value loop_minimize.py's hydrogen warmup
# already uses (HYDROGEN_WARMUP_TEMPERATURE_K), reused here as the genuine
# sampling temperature rather than just a barrier-crossing kick. The same
# Context/Integrator built for the warmup burst is reused in place (just
# retuned via setTemperature) -- no reason to pay for a second Context.
from prothub.core import tunables as _t  # Settings → Analysis & refinement (restart to apply)
PRODUCTION_TEMPERATURE_K = _t.value("conformers.temperature_k")
PRECLEANUP_MINIMIZE_ITERATIONS = 200


@dataclass
class ConformerEnsembleSummary:
    ok: bool
    n_frames: int = 0
    rmsd_per_frame: List[float] = field(default_factory=list)
    mean_rmsd: float = 0.0
    max_rmsd: float = 0.0
    pocket_description: str = ""
    still_relaxing: bool = False
    error: str = ""


class ConformerBurst:
    """A prepared conformer burst, advanced one saved frame at a time (same
    "step a bit, let the caller stream it" shape as
    :class:`prothub.core.loop_minimize.LoopMinimizer`, but driving real
    dynamics rather than minimization)."""

    def __init__(self, context, reference_positions, fit_idx, measure_idx,
                 steps_per_frame: int, n_frames: int, pocket_description: str):
        self._ctx = context
        self.reference_positions = np.asarray(reference_positions, dtype=float)
        self.fit_idx = np.asarray(fit_idx, dtype=int)
        self.measure_idx = np.asarray(measure_idx, dtype=int)
        self.steps_per_frame = int(steps_per_frame)
        self.n_frames = int(n_frames)
        self.pocket_description = pocket_description
        self.frames: List[np.ndarray] = []
        self.rmsd_per_frame: List[float] = []

    def _positions_angstrom(self) -> np.ndarray:
        return np.asarray(self._ctx.getState(getPositions=True)
                          .getPositions(asNumpy=True).value_in_unit(unit.angstrom))

    def step(self) -> bool:
        """Advance one frame (``steps_per_frame`` dynamics steps), capture
        and score it. Returns True once ``n_frames`` have been captured."""
        self._ctx.getIntegrator().step(self.steps_per_frame)
        pos = self._positions_angstrom()
        self.frames.append(pos.copy())

        # Kabsch-fit this frame onto the reference using the whole-protein
        # backbone (removes rigid-body drift/rotation -- no periodic box
        # constrains overall tumbling), then measure RMSD over
        # measure_idx *after* that fit -- reported positions/self.frames
        # stay the raw, unaligned dynamics output (what a real trajectory
        # should show); only the RMSD bookkeeping uses the fitted copy.
        matrix, _ = kabsch(pos[self.fit_idx], self.reference_positions[self.fit_idx])
        fitted = pos @ matrix[:3, :3].T + matrix[:3, 3]
        diff = fitted[self.measure_idx] - self.reference_positions[self.measure_idx]
        rmsd = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))
        self.rmsd_per_frame.append(rmsd)
        return len(self.frames) >= self.n_frames

    def positions_angstrom(self) -> np.ndarray:
        """Most recently captured frame (or the reference, before the first
        one) -- feeds the live viewer update each tick."""
        return self.frames[-1] if self.frames else self.reference_positions

    def summary(self) -> ConformerEnsembleSummary:
        n = len(self.rmsd_per_frame)
        if n == 0:
            return ConformerEnsembleSummary(True, pocket_description=self.pocket_description)
        mean_rmsd = float(np.mean(self.rmsd_per_frame))
        max_rmsd = float(np.max(self.rmsd_per_frame))
        still_relaxing = False
        if n >= 4:
            half = n // 2
            first_half = float(np.mean(self.rmsd_per_frame[:half]))
            second_half = float(np.mean(self.rmsd_per_frame[half:]))
            # Heuristic trend check, not a rigorous convergence test: a
            # second half meaningfully higher than the first suggests the
            # burst hasn't plateaued yet, not that it necessarily will.
            still_relaxing = second_half > first_half * 1.2 + 0.1
        return ConformerEnsembleSummary(
            True, n_frames=n, rmsd_per_frame=list(self.rmsd_per_frame),
            mean_rmsd=mean_rmsd, max_rmsd=max_rmsd,
            pocket_description=self.pocket_description, still_relaxing=still_relaxing)


def build_conformer_burst(universe, psf_path, ligand_resname: Optional[str] = None,
                          n_frames: int = 15, steps_per_frame: int = 1000,
                          pocket_cutoff: float = 5.0, *,
                          membrane=None) -> Optional[ConformerBurst]:
    """Prepare a :class:`ConformerBurst` for ``universe`` (already carrying
    a real, generated ``psf_path``). ``ligand_resname``, if given, focuses
    the RMSD signal on residues within ``pocket_cutoff`` Å of it (``byres``,
    same pattern :func:`prothub.core.docking.estimate_binding_site_waters`
    uses); otherwise the signal is the whole backbone's own RMSD after
    optimal superposition -- the standard "backbone RMSD from the starting
    structure" metric, not a degenerate case, since the Kabsch fit and the
    RMSD measurement being over the same atom set is exactly what that
    metric means.

    ``membrane`` (a :class:`prothub.core.implicit_membrane.MembraneModel`)
    adds a low-dielectric implicit-membrane slab on top of the OBC2 GB term,
    for a transmembrane fold whose lipid-buried exterior plain GB over-solvates.

    Returns None on any failure (missing OpenMM, no PSF coverage, fewer
    than 3 backbone atoms to fit on, ...) -- caller keeps the structure
    untouched, same convention as every builder in
    :mod:`prothub.core.loop_minimize`.
    """
    if not HAVE_OPENMM:
        return None
    try:
        reference_positions = universe.atoms.positions.copy()

        fit_ag = universe.select_atoms("protein and name CA")
        if fit_ag.n_atoms < 3:
            return None
        fit_idx = fit_ag.indices

        if ligand_resname:
            # The outer parens around byres(...) are load-bearing: MDAnalysis's
            # selection-language precedence otherwise binds "and name CA"
            # inside the byres(...) argument rather than after it, silently
            # selecting far more than the intended pocket residues.
            pocket_ag = universe.select_atoms(
                f"(byres (protein and around {pocket_cutoff} "
                f"(resname {ligand_resname}))) and name CA")
            if pocket_ag.n_atoms > 0:
                measure_idx = pocket_ag.indices
                pocket_description = (
                    f"pocket-lining residues around {ligand_resname} "
                    f"({pocket_cutoff:g} Å, {pocket_ag.n_residues} residue(s))")
            else:
                measure_idx = fit_idx
                pocket_description = (
                    f"whole backbone ({fit_ag.n_residues} residues) -- no residues "
                    f"found within {pocket_cutoff:g} Å of {ligand_resname}")
        else:
            measure_idx = fit_idx
            pocket_description = f"whole backbone ({fit_ag.n_residues} residues)"

        system, _psf = LM._load_charmm_system(universe, psf_path, rigid_water=True,
                                              implicit_solvent=True, membrane=membrane)
        positions = unit.Quantity(reference_positions / 10.0, unit.nanometer)
        context = LM._warmup_context(system, positions, LM.WARMUP_TEMPERATURE_K,
                                     LM.WARMUP_FRICTION_PER_PS, LM.WARMUP_TIMESTEP_FS,
                                     LM.WARMUP_STEPS)
        # One bounded, blocking cleanup pass before real sampling starts --
        # same rationale as build_clash_minimizer's warmup, just also
        # minimized: real dynamics from a still-imperfect starting geometry
        # is far more prone to numerical blowup than a short minimization is.
        mm.LocalEnergyMinimizer.minimize(context, maxIterations=PRECLEANUP_MINIMIZE_ITERATIONS)
        # Reuse the same Context/Integrator for production sampling --
        # LangevinMiddleIntegrator supports retuning temperature in place,
        # no need to rebuild (expensive) just to sample warmer than the
        # cleanup stage did.
        context.getIntegrator().setTemperature(PRODUCTION_TEMPERATURE_K * unit.kelvin)

        return ConformerBurst(context, reference_positions, fit_idx, measure_idx,
                              steps_per_frame, n_frames, pocket_description)
    except Exception:
        return None
