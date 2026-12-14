"""Local energy minimization of newly built residues, clashing atoms, and
mis-oriented hydrogens.

:func:`build_minimizer` refines newly-built loop residues (from
:mod:`prothub.core.rebuild`'s PDBFixer-based gap filling) with AMBER ff14SB —
this runs *before* psfgen, so there's no real PSF yet to build a CHARMM
system from:

* Prepare an amber-ready copy of the structure: drop heterogens (amber has no
  templates for arbitrary ligands/lipids/metals), complete any partial
  sidechains, and add hydrogens — protonation states from **PropKa** at the
  target pH when available, else pH-based defaults. This amber-side
  protonation is purely an internal detail of building a fast vacuum system
  for this local refinement; it is unrelated to (and not a substitute for)
  the CHARMM protonation patches applied at PSF-generation time (see
  :mod:`prothub.builds.charmm.protonation`) — psfgen decides the real simulated
  protonation state from residue name/patches, not from these amber
  hydrogens.
* Build an ``amber14-all.xml`` system in vacuum (fast enough to stream) with
  ``ignoreExternalBonds`` so unfilled-gap chain breaks are tolerated.
* Minimize the new residues plus a surrounding shell; freeze everything else
  (still exerts forces) and restrain the existing shell toward its crystal
  positions so the experimental structure is preserved.
* Map the minimized heavy-atom coordinates back onto the app's (H-free) universe.

:func:`build_clash_minimizer` and :func:`build_hydrogen_minimizer`, by
contrast, both run on a structure that already has a real PSF — so they load
prothub's own generated PSF plus its toppar pool's real parameter files
directly (``openmm.app.CharmmPsfFile``/``CharmmParameterSet``), the exact
CHARMM force field the structure was actually built with, ligand included.
No PDBFixer, no re-protonation, no heterogen-stripping.

``run()`` minimizes in one uninterrupted L-BFGS pass, streaming intermediate
coordinates to a callback so the caller can animate it. This is a local/vacuum
refinement only; NAMD re-minimizes the whole system with the real CHARMM force
field downstream.
"""
from __future__ import annotations

import contextlib
import io
import logging
import os
import tempfile
import warnings

import numpy as np
from scipy.spatial import cKDTree

try:
    import openmm as mm
    from openmm import unit
    from openmm.app import CharmmParameterSet, CharmmPsfFile, CutoffNonPeriodic, ForceField, Modeller, OBC2, PDBFile
    from pdbfixer import PDBFixer
    HAVE_OPENMM = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_OPENMM = False

try:
    from propka.run import single as _propka_single
    HAVE_PROPKA = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_PROPKA = False

from prothub.builds.charmm import toppar

AMBER_FF = "amber14-all.xml"
# Numeric defaults editable in Settings → Analysis & refinement (restart to apply).
from prothub.core import tunables as _t
SHELL_RADIUS = _t.value("minimize.shell_radius")  # Å: residues within this of a new atom also relax
RESTRAINT_K = _t.value("minimize.restraint_k")    # kJ/mol/nm² restraint holding the shell near crystal
DEFAULT_PH = _t.value("protonation.default_ph")
CUTOFF_NM = _t.value("minimize.nonbonded_cutoff_nm")  # nonbonded cutoff for a vacuum local system
GB_CUTOFF_NM = _t.value("minimize.gb_cutoff_nm")  # nonbonded/GB cutoff once implicit solvent is on — the
                          # Born-radius integral and GB pair sum need ~2 nm to
                          # converge; 0.9 nm (the vacuum value) truncates both.
REGION_BUFFER = 9.0       # Å of frozen context extracted beyond the shell

# A brief low-temperature Langevin burst before minimizing — standard MD-prep
# practice, and it lets a mildly-overlapping structure settle out of a shallow
# local minimum rather than descending straight into it. Deliberately
# best-effort: on a severely-clashing start (forces ~1e9 kJ/mol/nm) the burst
# itself goes unstable and _warmup_context falls back to the raw coordinates.
# That costs nothing, because a full-length minimization resolves overlaps
# that severe from the raw start unaided (see LoopMinimizer.run) — the warmup
# is an optimization, never a precondition. build_minimizer's PDBFixer
# starting point doesn't need one and doesn't use a warmup at all.
WARMUP_TEMPERATURE_K = 50.0
WARMUP_FRICTION_PER_PS = 5.0
WARMUP_TIMESTEP_FS = 0.5
WARMUP_STEPS = 500
WARMUP_SEED = 20260705    # fixed: a reproducible result beats a random one here

# Å. What a genuinely diverged warmup looks like, checked explicitly in
# _warmup_context rather than trusted to raise -- see that function's own
# docstring for the real case (a 4.1 Å cryo-EM structure with several
# psfgen-guessed heavy atoms landing sub-Å from a real neighbour) that
# exposed the gap: a force in the 1e8-1e9 kJ/mol/nm range sent this
# fixed-timestep integrator's first step to a position tens of thousands of
# Å away -- numerically finite throughout, so no exception was ever raised.
# 50 Å is far beyond anything a 50 K/2000-fs-or-less burst should ever
# legitimately move an atom (real thermal motion there is Å-scale at most),
# so it flags a blown-up integration without ever mistaking real relaxation
# of an ordinary clash for one.
WARMUP_MAX_DISPLACEMENT_A = 50.0

# build_hydrogen_minimizer needs a warmup for a different, stronger reason:
# psfgen's IC-table hydrogen placement can be on the wrong side of a real
# rotational barrier, and a bare local minimization only descends to the
# NEAREST local minimum -- crossing that barrier needs real thermal energy,
# not just enough to nudge out of a numerical stall. Since only massless-
# excluded (frozen heavy atoms) hydrogens actually move, a stronger kick is
# safe here in a way it wouldn't be for a whole live structure (nothing
# else can become numerically unstable).
HYDROGEN_WARMUP_TEMPERATURE_K = 300.0
HYDROGEN_WARMUP_FRICTION_PER_PS = 5.0
HYDROGEN_WARMUP_TIMESTEP_FS = 0.5
HYDROGEN_WARMUP_STEPS = 2000

# L-BFGS iterations per LoopMinimizer.run(). minimize() returns as soon as its
# gradient tolerance is met, so this is a ceiling, not a cost: a ~7k-atom
# structure carrying three sub-0.5 Å overlaps converges inside it (4EIY, 71 ->
# 11 clashes, all severe contacts resolved, backbone RMSD 0.31 Å — the fold is
# preserved, not pried apart), and further iterations on an already-converged
# system return immediately.
MIN_ITERATIONS = _t.value("minimize.iterations")

# Iterations between streamed frames. Attaching a reporter at all costs real
# time (OpenMM marshals the full position vector into Python on every
# iteration, and its outer constraint loop calls back several times per
# requested iteration) — a ~7k-atom run measured ~20 s bare against ~36 s
# streamed. Sampling controls only what is spent on top of that, so this
# trades animation smoothness against the coordinate copy: at 25 the 4EIY run
# yields ~100 frames, one every ~350 ms.
STREAM_EVERY = 25


def _mda_selection(filled_residues) -> str:
    """MDAnalysis selection covering the given (chainID, resid) residues."""
    from collections import defaultdict
    by_chain = defaultdict(list)
    for chain, resid in filled_residues:
        by_chain[str(chain)].append(int(resid))
    return " or ".join(
        f"(chainID {c} and resid {' '.join(str(r) for r in sorted(rs))})"
        for c, rs in by_chain.items())


class LoopMinimizer:
    """A prepared local minimization, advanced a few L-BFGS steps at a time."""

    def __init__(self, context, uni_idx, amber_idx, base_positions,
                 mobile_amber, n_shell_residues, note):
        self._ctx = context
        self._uni_idx = np.asarray(uni_idx, dtype=int)
        self._amber_idx = np.asarray(amber_idx, dtype=int)
        self._base = np.asarray(base_positions, dtype=float)
        self._mobile = np.asarray(mobile_amber, dtype=int)
        self.n_atoms = len(self._base)
        self.n_shell_residues = int(n_shell_residues)
        self.note = note

    def _amber_positions(self) -> np.ndarray:
        return self._ctx.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(unit.angstrom)

    def positions_angstrom(self) -> np.ndarray:
        """Full universe-order coordinates: crystal atoms fixed, refined atoms
        updated from the current amber state."""
        out = self._base.copy()
        out[self._uni_idx] = self._amber_positions()[self._amber_idx]
        return out

    def step(self, iterations: int = 2) -> float:
        """One bounded L-BFGS call; returns the largest distance a mobile atom
        moved.

        Do NOT drive a minimization by calling this in a loop -- see
        :meth:`run`, which exists because that does not converge.
        """
        before = self._amber_positions()[self._mobile]
        mm.LocalEnergyMinimizer.minimize(self._ctx, maxIterations=int(iterations))
        after = self._amber_positions()[self._mobile]
        if len(before) == 0:
            return 0.0
        return float(np.linalg.norm(after - before, axis=1).max())

    def _frame_positions(self, flat_nm) -> np.ndarray:
        """Universe-order coordinates from a reporter's flat nm position
        vector — the streaming equivalent of :meth:`positions_angstrom`."""
        amber = np.asarray(flat_nm, dtype=float).reshape(-1, 3) * 10.0
        out = self._base.copy()
        out[self._uni_idx] = amber[self._amber_idx]
        return out

    def run(self, max_iterations: int = MIN_ITERATIONS, on_frame=None,
            every: int = STREAM_EVERY) -> int:
        """Minimize in ONE uninterrupted L-BFGS pass, streaming intermediate
        coordinates. Returns the number of frames handed to ``on_frame``.

        ``on_frame(positions_angstrom)`` is called roughly every ``every``
        iterations with a full universe-order coordinate array; returning
        False aborts the minimization and returns early.

        This is deliberately not a loop over :meth:`step`. Every
        ``LocalEnergyMinimizer.minimize()`` call restarts L-BFGS from scratch,
        discarding the curvature approximation it had built, and below roughly
        50 iterations that restart lands before the line search has escaped a
        severe overlap's 1/r^12 wall. Short repeated calls therefore converge
        to zero displacement no matter how many are made: on a structure with
        a 0.26 Å contact, 100 calls of 10 iterations left a 4.1e8 kJ/mol
        system untouched (0.05 Å moved, 53 s), while the same 1000 iterations
        in a single call reached 1.5e4 kJ/mol in 20 s.

        Falls back to a plain uninterrupted minimize() when no callback is
        given, or on an OpenMM predating MinimizationReporter — the minimized
        result is identical either way, only the animation is lost.
        """
        max_iterations = int(max_iterations)
        if on_frame is None or not hasattr(mm, "MinimizationReporter"):
            mm.LocalEnergyMinimizer.minimize(self._ctx, maxIterations=max_iterations)
            return 0

        outer, state = self, {"frames": 0, "error": None, "stop": False}

        class _Stream(mm.MinimizationReporter):
            def report(self, iteration, x, grad, args):
                # Aborting ends the current L-BFGS pass, but minimize() runs an
                # outer loop that raises the constraint-restraint weight and
                # starts another one -- and `iteration` restarts with it. The
                # latch keeps a callback that asked to stop from being called
                # again by the next cycle.
                if state["stop"]:
                    return True
                if iteration % every:
                    return False
                # Raising through a SWIG virtual call is not reliably
                # propagated, so failures are captured and turned into an
                # ordinary abort.
                try:
                    state["frames"] += 1
                    state["stop"] = on_frame(outer._frame_positions(x)) is False
                except Exception as exc:
                    state["error"], state["stop"] = exc, True
                return state["stop"]

        mm.LocalEnergyMinimizer.minimize(
            self._ctx, maxIterations=max_iterations, reporter=_Stream())
        if state["error"] is not None:
            raise state["error"]
        return state["frames"]


def _variant_for(residue, pka, pH):
    """OpenMM protonation variant for ``residue`` from PropKa pKa values."""
    chain = residue.chain.id
    try:
        num = int(residue.id)
    except (TypeError, ValueError):
        return None
    name = residue.name
    if name in ("ASP", "ASH"):
        p = pka.get((chain, num, "ASP"))
        return "ASH" if p is not None and pH < p else None
    if name in ("GLU", "GLH"):
        p = pka.get((chain, num, "GLU"))
        return "GLH" if p is not None and pH < p else None
    if name in ("LYS", "LYN"):
        p = pka.get((chain, num, "LYS"))
        return "LYN" if p is not None and pH > p else None
    if name in ("HIS", "HID", "HIE", "HIP"):
        p = pka.get((chain, num, "HIS"))
        if p is not None and pH < p:
            return "HIP"
        return "HIE"                       # neutral tautomer (Nε-H) default
    return None


def _propka_variants(topology, positions, pH):
    """Per-residue protonation variants from a PropKa run (or None list)."""
    logging.getLogger("propka").setLevel(logging.CRITICAL)
    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        with open(tmp, "w") as fh:
            PDBFile.writeFile(topology, positions, fh, keepIds=True)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            mol = _propka_single(tmp, optargs=["--pH", str(pH)], write_pka=False)
    finally:
        os.unlink(tmp)
    pka = {}
    for g in mol.conformations["AVR"].groups:
        val = getattr(g, "pka_value", None)
        if val is None:
            continue
        try:
            pka[(g.atom.chain_id, int(g.atom.res_num), g.type)] = float(val)
        except Exception:
            pass
    return [_variant_for(res, pka, pH) for res in topology.residues()]


def _protonate(fixer, forcefield, pH, use_propka):
    """Add hydrogens to the fixer's structure; return (topology, positions, note)."""
    variants = None
    note = f"pH {pH:g}"
    if use_propka and HAVE_PROPKA:
        try:
            variants = _propka_variants(fixer.topology, fixer.positions, pH)
            note = f"PropKa @ pH {pH:g}"
        except Exception:
            variants, note = None, f"pH {pH:g} (PropKa failed)"
    modeller = Modeller(fixer.topology, fixer.positions)
    try:
        modeller.addHydrogens(forcefield, pH=pH, variants=variants)
    except Exception:
        modeller = Modeller(fixer.topology, fixer.positions)
        modeller.addHydrogens(forcefield, pH=pH)
        note += " · default states"
    return modeller.topology, modeller.positions, note


def build_minimizer(universe, filled_residues, pH: float = DEFAULT_PH,
                    shell_radius: float = SHELL_RADIUS,
                    restraint_k: float = RESTRAINT_K, use_propka: bool = True):
    """Prepare a :class:`LoopMinimizer` refining ``filled_residues`` (a list of
    ``(chainID, resid)``) of ``universe`` with amber14. Returns None on any
    failure (caller keeps the un-minimized structure)."""
    if not HAVE_OPENMM or not filled_residues:
        return None
    filled = {(str(c), int(r)) for c, r in filled_residues}
    try:
        # Work on a LOCAL region around the loop (loop + shell + a frozen buffer),
        # so PropKa/addHydrogens/minimization stay fast and scale-independent.
        fsel = _mda_selection(filled_residues)
        region_radius = float(shell_radius) + REGION_BUFFER
        region = universe.select_atoms(
            f"byres (({fsel}) or (around {region_radius} ({fsel})))")
        if region.n_atoms == 0:
            return None

        fd, tmp = tempfile.mkstemp(suffix=".pdb")
        os.close(fd)
        try:
            region.write(tmp)
            fixer = PDBFixer(filename=tmp)
        finally:
            os.unlink(tmp)

        # amber-ready structure: no heterogens, complete sidechains, add H.
        fixer.removeHeterogens(keepWater=False)
        fixer.findMissingResidues()
        fixer.missingResidues = {}                 # don't rebuild unfilled gaps
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        forcefield = ForceField(AMBER_FF)
        topology, positions, note = _protonate(fixer, forcefield, pH, use_propka)

        system = forcefield.createSystem(
            topology, nonbondedMethod=CutoffNonPeriodic,
            nonbondedCutoff=CUTOFF_NM * unit.nanometer, constraints=None,
            ignoreExternalBonds=True)

        atoms = list(topology.atoms())
        pos_nm = np.asarray(positions.value_in_unit(unit.nanometer))

        def _rid(residue):
            v = residue.id
            return int(v) if str(v).lstrip("-").isdigit() else None

        new_idx = [a.index for a in atoms
                   if (a.residue.chain.id, _rid(a.residue)) in filled]
        if not new_idx:
            return None

        # Resids present per chain, to detect chain breaks (unfilled gaps / the
        # region-extraction edge). A crystal residue at a break has a dangling
        # backbone (ignoreExternalBonds) — no peptide bond holds its C=O/N-H — so
        # if it were mobile amber would drag it unphysically toward the new loop.
        present = {}
        for r in topology.residues():
            v = _rid(r)
            if v is not None:
                present.setdefault(r.chain.id, set()).add(v)

        def is_break_end(r):
            v = _rid(r)
            if v is None:
                return True
            s = present.get(r.chain.id, ())
            return (v - 1) not in s or (v + 1) not in s

        tree = cKDTree(pos_nm)
        near = set()
        for i in new_idx:
            near.update(tree.query_ball_point(pos_nm[i], float(shell_radius) / 10.0))
        mobile_res = {atoms[i].residue for i in near}
        # Keep the filled residues mobile; freeze existing residues sitting at a
        # chain break so their unbonded ends stay put.
        mobile_res = {r for r in mobile_res
                      if (r.chain.id, _rid(r)) in filled or not is_break_end(r)}
        mobile = {a.index for r in mobile_res for a in r.atoms()} | set(new_idx)
        shell = mobile - set(new_idx)

        for a in atoms:
            if a.index not in mobile:
                system.setParticleMass(a.index, 0.0)
        if shell:
            restraint = mm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
            restraint.addGlobalParameter("k", float(restraint_k))
            for p in ("x0", "y0", "z0"):
                restraint.addPerParticleParameter(p)
            for i in shell:
                restraint.addParticle(i, [float(x) for x in pos_nm[i]])
            system.addForce(restraint)

        context = mm.Context(system, mm.VerletIntegrator(1.0 * unit.femtosecond))
        context.setPositions(positions)

        # Map amber heavy atoms back onto the universe (by chain/resid/name).
        amber_of = {(a.residue.chain.id, str(a.residue.id), a.name): a.index
                    for a in atoms
                    if a.element is not None and a.element.symbol != "H"}
        uni_idx, amber_idx = [], []
        for i, a in enumerate(universe.atoms):
            k = (str(a.chainID), str(a.resid), a.name)
            if k in amber_of:
                uni_idx.append(i)
                amber_idx.append(amber_of[k])

        return LoopMinimizer(context, uni_idx, amber_idx,
                             universe.atoms.positions.copy(), sorted(mobile),
                             len(mobile_res), note)
    except Exception:
        return None


def _env_label(implicit_solvent: bool, membrane) -> str:
    """The parenthetical appended to a minimizer's note / a history entry."""
    if membrane is not None:
        return " (implicit solvent + membrane)"
    if implicit_solvent:
        return " (implicit solvent)"
    return ""


def _load_charmm_system(universe, psf_path, *, rigid_water=True,
                        implicit_solvent=False, membrane=None):
    """Load ``psf_path`` (a real, already-generated CHARMM PSF) plus the
    real parameter files prothub's toppar pool resolves for this structure's
    resnames, and build an OpenMM System from it directly — no PDBFixer, no
    re-protonation, no heterogen-stripping. The ligand, water, disulfides,
    everything is already correctly represented in the PSF exactly as
    psfgen built it.

    Returns ``(system, psf)`` (the un-frozen System; callers freeze/restrain
    particles as needed) or raises on any failure -- callers wrap this in
    their own try/except and return None, matching every other builder in
    this module. Raises (rather than returning None) if
    ``universe.atoms.n_atoms`` doesn't match the PSF's own atom count --
    the structure has diverged from ``psf_path`` (e.g. edited after the PSF
    was written) and the identity-by-index assumption below no longer
    holds.

    ``rigid_water=False`` builds water's O-H bonds/H-O-H angle as ordinary
    harmonic forces instead of rigid constraints -- OpenMM refuses to build
    a ``Context`` at all if any constraint touches a massless (frozen)
    particle, and :func:`build_hydrogen_minimizer` freezes water's oxygen
    while leaving its hydrogens mobile.

    ``implicit_solvent=True`` adds an OBC2 GBSA term (``CharmmPsfFile.
    createSystem``'s own ``implicitSolvent=`` kwarg) and widens the nonbonded
    cutoff to :data:`GB_CUTOFF_NM`. The bundled clash / hydrogen minimizers run
    a short *local* relaxation where bare vacuum is an established, cheap
    approximation; it matters for real dynamics (:mod:`prothub.core.conformers`)
    and for a whole-structure minimization of a protein with a large charged
    surface, where uncompensated vacuum electrostatics collapse exposed
    residues.

    ``membrane`` (a :class:`prothub.core.implicit_membrane.MembraneModel`)
    additionally layers a low-dielectric slab onto the GB force
    (:func:`~prothub.core.implicit_membrane.apply_membrane_dielectric`) -- for a
    transmembrane fold, where plain GB over-solvates the lipid-buried exterior.
    It implies ``implicit_solvent=True``.
    """
    psf = CharmmPsfFile(str(psf_path))
    if psf.topology.getNumAtoms() != universe.atoms.n_atoms:
        raise ValueError("structure has diverged from its PSF (atom count mismatch)")

    param_files, _unmatched = toppar.select_parameters(set(universe.atoms.resnames))
    if not param_files:
        raise ValueError("no CHARMM parameter files resolved for this structure")
    with warnings.catch_warnings():
        # CharmmParameterSet warns whenever the same improper-dihedral atom-type
        # quadruplet is redefined across the combined files (routine when a
        # broad-coverage CGenFF .str legitimately overlaps the base CHARMM36
        # set) -- it just keeps the last-loaded value, same as psfgen's own
        # topology/parameter precedence elsewhere in this app.
        warnings.simplefilter("ignore")
        params = CharmmParameterSet(*[str(p) for p in param_files])

    use_gb = implicit_solvent or membrane is not None
    cutoff_nm = GB_CUTOFF_NM if use_gb else CUTOFF_NM
    system = psf.createSystem(
        params, nonbondedMethod=CutoffNonPeriodic,
        nonbondedCutoff=cutoff_nm * unit.nanometer, rigidWater=rigid_water,
        implicitSolvent=(OBC2 if use_gb else None))
    if membrane is not None:
        from prothub.core.implicit_membrane import apply_membrane_dielectric
        apply_membrane_dielectric(system, membrane)
    return system, psf


def _warmup_context(system, positions, temperature_k, friction_per_ps, timestep_fs, steps):
    """A Context whose positions have already been advanced through a brief
    Langevin burst -- see the module-level WARMUP_*/HYDROGEN_WARMUP_*
    comments for why (severe clashes / crossing a real rotational barrier)
    and why the two callers use different strengths.

    The intent (see WARMUP_TEMPERATURE_K's own comment) is that a severely-
    clashing start makes this burst go unstable, harmlessly, since the
    caller then falls back to minimizing the raw, un-warmed-up positions --
    which a real minimizer can do unaided. That fallback only fires on an
    actual exception, but a fixed-timestep integrator given a force in the
    1e8-1e9 kJ/mol/nm range (confirmed for real: a cryo-EM structure with
    several psfgen-guessed heavy atoms sub-Å from a real neighbour) doesn't
    raise one -- it silently advances an atom to a position tens of
    thousands of Å away and keeps going, numerically finite the whole time.
    Checked explicitly instead: any atom moving more than
    WARMUP_MAX_DISPLACEMENT_A is treated the same as a raised exception.
    """
    integrator = mm.LangevinMiddleIntegrator(
        temperature_k * unit.kelvin,
        friction_per_ps / unit.picosecond,
        timestep_fs * unit.femtosecond)
    integrator.setRandomNumberSeed(WARMUP_SEED)   # deterministic, reproducible result
    context = mm.Context(system, integrator)
    context.setPositions(positions)
    start = positions.value_in_unit(unit.angstrom)
    try:
        integrator.step(steps)
        end = context.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(unit.angstrom)
        diverged = (not np.isfinite(end).all()
                   or float(np.abs(end - start).max()) > WARMUP_MAX_DISPLACEMENT_A)
    except Exception:
        diverged = True
    if diverged:
        context.setPositions(positions)   # warmup diverged — fall back to the raw start
    return context


def build_clash_minimizer(universe, psf_path, clash_atom_indices, *,
                          implicit_solvent=False, membrane=None):
    """Prepare a :class:`LoopMinimizer` relaxing the ENTIRE structure with
    its real CHARMM parameters — a global minimization, not a shell-based
    local one.

    ``implicit_solvent`` / ``membrane`` pick the electrostatic environment
    (vacuum by default; OBC2 GB; or GB plus a low-dielectric membrane slab) —
    see :func:`_load_charmm_system`. Vacuum is right for a targeted clash
    cleanup; the whole-structure pass benefits from GB (and, for a
    transmembrane fold, the membrane) so a large charged surface doesn't
    collapse inward.

    A shell-based approach (freeze everything outside a radius around the
    clashing atoms, restrain a surrounding shell toward its starting
    position) often introduces NEW clashes: atoms just outside the
    extracted region are entirely invisible to the force field (no
    repulsion from them at all), and a restrained/frozen atom at the
    boundary can't get out of the way when something needs to move toward
    it. Minimizing every atom removes both boundary effects, at the cost of
    building/minimizing a bigger system.

    Loads ``psf_path`` directly (see :func:`_load_charmm_system`) — the
    real PSF `universe` was itself built from, so atom order corresponds
    1:1 to `universe`'s, no position-matching needed, and the ligand/water/
    disulfides are all already correctly represented exactly as psfgen
    built them, unlike an AMBER proxy system.

    Returns None on any failure (caller keeps the un-minimized structure).
    """
    if not HAVE_OPENMM or len(clash_atom_indices) == 0:
        return None
    try:
        system, psf = _load_charmm_system(
            universe, psf_path, implicit_solvent=implicit_solvent, membrane=membrane)
        positions = unit.Quantity(universe.atoms.positions / 10.0, unit.nanometer)
        context = _warmup_context(system, positions, WARMUP_TEMPERATURE_K,
                                  WARMUP_FRICTION_PER_PS, WARMUP_TIMESTEP_FS, WARMUP_STEPS)

        idx = list(range(universe.atoms.n_atoms))   # identity map -- same PSF, same order
        return LoopMinimizer(context, idx, idx, universe.atoms.positions.copy(),
                             idx, 0,
                             "Global CHARMM minimization" + _env_label(implicit_solvent, membrane))
    except Exception:
        return None


# Å. Below this the Lennard-Jones repulsion between two atoms rises as 1/r^13
# into the ~1e5 kJ/mol/nm range. build_clash_minimizer is built for exactly
# that (its warmup exists to escape it) because there every atom can move out
# of the way. build_hydrogen_minimizer is not: it freezes the heavy atoms, so
# a contact this close has no way to relax, and its far stronger thermal kick
# ejects the mobile hydrogens instead of resolving anything.
SEVERE_CONTACT_A = 0.5


def severe_contacts(universe, cutoff: float = SEVERE_CONTACT_A):
    """``[(i, j, distance), ...]`` for atom pairs closer than ``cutoff`` Å,
    worst first.

    Bonded pairs need no exclusion: the shortest real covalent bond (O-H,
    ~0.96 Å) is well above this, so any pair this close is a build artefact --
    typically two sidechains rebuilt independently of each other -- rather
    than chemistry. Returns [] if SciPy is unavailable, so this can only
    withhold a warning, never block a minimization that would have worked.
    """
    try:
        from scipy.spatial import cKDTree
    except Exception:
        return []
    pos = np.asarray(universe.atoms.positions, dtype=float)
    if len(pos) < 2:
        return []
    pairs = cKDTree(pos).query_pairs(r=float(cutoff), output_type="ndarray")
    if not len(pairs):
        return []
    out = [(int(i), int(j), float(np.linalg.norm(pos[i] - pos[j]))) for i, j in pairs]
    return sorted(out, key=lambda t: t[2])


_WATER_RESNAMES = {"HOH", "WAT", "TIP3", "TIP4", "TIP5", "SOL"}   # same set
                    # interactions._DEFAULT_WATER_SEL uses


def build_hydrogen_minimizer(universe, psf_path):
    """Prepare a :class:`LoopMinimizer` that relaxes ONLY hydrogen positions
    (plus water oxygens, restrained not frozen — see below) — every other
    heavy atom (protein, ligand: everything covalently locked into a larger
    structure that already had a resolved/real position) frozen exactly
    where it is, every hydrogen free to move under the structure's real
    CHARMM force field.

    psfgen places every hydrogen it adds (water H1/H2, polar sidechain H,
    etc.) from CHARMM's internal-coordinate table: correct bond length/
    angle, but an essentially arbitrary rotation about the parent heavy
    atom — it has no knowledge of nearby real H-bond donors/acceptors. That
    makes geometric H-bond/water-bridge analysis (see
    :mod:`prothub.core.interactions`) unreliable right out of psfgen. This
    lets every hydrogen relax to its true local-energy-minimum orientation
    (pointing at real nearby donors/acceptors) without perturbing a single
    heavy-atom position — unlike :func:`build_clash_minimizer`, which also
    moves heavy atoms.

    Loads ``psf_path`` directly (see :func:`_load_charmm_system`), so the
    ligand participates in the minimization exactly as it does in the real
    simulation — unlike an AMBER proxy system, which would drop it
    entirely and leave nearby waters reorienting with no awareness it's
    even there. No re-protonation either: the PSF's hydrogens are exactly
    the ones psfgen itself placed, so a mis-rotated starting position is
    genuinely what's being minimized, not silently replaced first.

    **Water oxygens are restrained, not frozen** (a soft position restraint
    back toward their crystallographic position, the same
    ``CustomExternalForce``/``RESTRAINT_K`` mechanism :func:`build_minimizer`'s
    shell already uses) — every *other* heavy atom's mass is hard-zeroed.
    A fully-frozen oxygen would force both of a water's hydrogens to rotate
    around a fixed external pivot, a much harder optimization landscape to
    escape a bad starting orientation from than letting the whole water
    reorient as a quasi-rigid body (a small positional wobble plus free
    rotation about its own center) — closer to how real "water flip"
    refinement works, since a water's *orientation* is fundamentally
    unresolved information in the crystal structure to begin with, unlike a
    protein/ligand heavy atom's position. This doesn't generalize to e.g. a
    sidechain hydroxyl or backbone amide, whose heavy atom is covalently
    locked into the rest of the sidechain/backbone — there's no analogous
    "let the whole group rotate" move available there, so those heavy atoms
    stay frozen with only the H moving, same as any other heavy atom — a
    smaller-amplitude, single-bond rotation anyway, not the "whole isolated
    molecule pointing the wrong way" problem water has. Atoms are
    classified by mass (< 2 amu -> hydrogen) rather than
    element, since that's reliably available straight from the System
    regardless of how the topology was built; water oxygens are identified
    by residue name (``_WATER_RESNAMES``, the same set
    :mod:`prothub.core.interactions` uses).

    A hydrogen's own real starting orientation isn't always close to its
    true minimum -- psfgen's IC-table placement is arbitrary, so it can be
    on the wrong side of a real rotational barrier (steric/electrostatic
    repulsion from its own partner H, a neighboring atom, etc.), and plain
    L-BFGS energy minimization only descends to the NEAREST local minimum,
    not the global one -- it can't cross that barrier on its own. The same
    warmup-burst technique :func:`build_clash_minimizer` uses for a
    different pathology (severe atom overlap stalling the minimizer
    numerically) also helps here, at a deliberately stronger setting
    (``HYDROGEN_WARMUP_*``): a thermal kick lets hydrogens (and now,
    restrained water oxygens) explore past a nearby barrier before
    minimization settles them.

    Returns None on any failure, or if nothing ends up mobile (e.g. an
    empty/degenerate universe) — caller keeps the un-minimized structure.
    """
    if not HAVE_OPENMM:
        return None
    try:
        system, psf = _load_charmm_system(universe, psf_path, rigid_water=False)
        atoms = list(psf.topology.atoms())
        pos_nm = universe.atoms.positions / 10.0

        h_idx, water_o_idx = [], []
        for i in range(system.getNumParticles()):
            if system.getParticleMass(i).value_in_unit(unit.dalton) < 2.0:
                h_idx.append(i)
            elif atoms[i].residue.name in _WATER_RESNAMES:
                water_o_idx.append(i)   # mobile, but restrained below -- not frozen
            else:
                system.setParticleMass(i, 0.0)
        if not h_idx:
            return None

        if water_o_idx:
            restraint = mm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
            restraint.addGlobalParameter("k", float(RESTRAINT_K))
            for p in ("x0", "y0", "z0"):
                restraint.addPerParticleParameter(p)
            for i in water_o_idx:
                restraint.addParticle(i, [float(x) for x in pos_nm[i]])
            system.addForce(restraint)

        positions = unit.Quantity(pos_nm, unit.nanometer)
        context = _warmup_context(system, positions, HYDROGEN_WARMUP_TEMPERATURE_K,
                                  HYDROGEN_WARMUP_FRICTION_PER_PS,
                                  HYDROGEN_WARMUP_TIMESTEP_FS, HYDROGEN_WARMUP_STEPS)

        idx = list(range(universe.atoms.n_atoms))   # identity map -- same PSF, same order
        mobile = h_idx + water_o_idx   # both tracked for the streaming convergence metric
        note = ("Hydrogen-only (heavy atoms frozen, water O restrained, real "
                "CHARMM params)" if water_o_idx else
                "Hydrogen-only (heavy atoms frozen, real CHARMM params)")
        return LoopMinimizer(context, idx, idx, universe.atoms.positions.copy(), mobile, 0, note)
    except Exception:
        return None
