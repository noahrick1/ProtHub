"""Headless tests for the donor-hydrogen H-bond-allowance fix in clash
detection, and CHARMM clash-minimization (the Clashes tab's "Minimize
clashing atoms" action).

The H-bond-allowance part is Qt-free and always runs. The minimizer part
needs OpenMM/PDBFixer and (to get a real post-psfgen structure to minimize)
VMD — skips gracefully if either is missing.
Run: .venv/bin/python tests/test_clash_minimize.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from _charmm36 import have_pool, POOL_SKIP
from prothub.core.assembly import Assembly, Component
from prothub.builds.charmm import psfbuilder as PB
from prothub.core import clashes as CL
from prothub.core import loop_minimize as LM

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _water_and_asp(carbon_close: bool):
    """A water molecule and an ASP stand-in, positioned so the water's H1 is
    1.90 Å (a normal O-H...O hydrogen-bond distance) from either the ASP's
    carboxylate oxygen (``carbon_close=False``) or its nonpolar CG
    (``carbon_close=True``, no H-bond acceptor nearby)."""
    u = mda.Universe.empty(5, n_residues=2, atom_resindex=[0, 0, 0, 1, 1], trajectory=True)
    u.add_TopologyAttr("names", ["OH2", "H1", "H2", "OD1", "CG"])
    u.add_TopologyAttr("elements", ["O", "H", "H", "O", "C"])
    u.add_TopologyAttr("resnames", ["TIP3", "ASP"])
    u.add_TopologyAttr("resids", [1, 2])
    # H1 sits at [0.96, 0, 0] — offset the close partner from THERE, not the origin.
    other = [2.86, 0.0, 0.0] if carbon_close else [10.0, 10.0, 10.0]
    acceptor = [10.0, 10.0, 10.0] if carbon_close else [2.86, 0.0, 0.0]
    u.atoms.positions = [
        [0.0, 0.0, 0.0],    # water O
        [0.96, 0.0, 0.0],   # water H1 — bonded to O (0.96 Å) -> a donor H
        [-0.3, 0.9, 0.0],   # water H2 — bonded to O, out of the way
        acceptor,           # ASP OD1
        other,              # ASP CG
    ]
    return Component("t", u)


def _assert_nothing_frozen(mzr) -> None:
    """The old shell-based build_clash_minimizer froze (mass=0) every atom
    outside the shell -- exactly the boundary effect that caused new
    clashes. Directly checking every particle's mass (rather than a
    position-delta heuristic, which is noisy for an atom already near its
    force-field minimum) proves the replacement global minimization leaves
    nothing frozen."""
    from openmm import unit as _unit
    system = mzr._ctx.getSystem()
    masses = [system.getParticleMass(i).value_in_unit(_unit.dalton)
              for i in range(system.getNumParticles())]
    assert all(m > 0 for m in masses), "global minimization must not freeze any atom"


def main():
    # --- donor-H...acceptor allowance: a normal H-bond isn't a clash, but
    # the same H at the same distance from a nonpolar carbon still is ---
    hbond = _water_and_asp(carbon_close=False)
    _, _, n_hbond = CL.find_clashes([hbond], tolerance=0.6)
    assert n_hbond == 0, (
        "a normal water-H...carboxylate-O distance (1.90 A) should not be "
        "flagged as a clash", n_hbond)
    print("donor-H...acceptor H-bond allowance OK (1.90 A O-H...O not flagged)")

    clash = _water_and_asp(carbon_close=True)
    _, _, n_clash = CL.find_clashes([clash], tolerance=0.6)
    assert n_clash >= 1, (
        "the same H that close to a nonpolar carbon (no H-bond acceptor) "
        "should still be flagged")
    print("non-donor contact at the same distance still flagged OK")

    if not LM.HAVE_OPENMM:
        print("SKIP: OpenMM/PDBFixer not installed — clash minimizer unverified")
        print("CLASH MINIMIZE OK (skipped)")
        return
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real PSF first")
        print("CLASH MINIMIZE OK (skipped)")
        return
    if not have_pool():
        print(POOL_SKIP)
        print("CLASH MINIMIZE OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())

    # --- 1UBQ: psfgen's guessed-hydrogen clashes drop sharply after
    # minimizing (verified manually: ~23 -> ~3 on this structure) ---
    asm = Assembly(); c = asm.load(D / "1UBQ.pdb")
    res = PB.generate_psf(c.universe, td / "ubq.psf")
    assert res.ok, res.error
    u = mda.Universe(str(res.psf_path), str(res.pdb_path))
    ubq = Component("ubq_psf", u)

    _, hl, n0 = CL.find_clashes([ubq], tolerance=0.6)
    idx = hl.get("ubq_psf", [])
    assert n0 > 5, "test assumes psfgen's raw output has real clashes to fix"

    mzr = LM.build_clash_minimizer(u, res.psf_path, idx)
    assert mzr is not None, "expected a prepared clash minimizer"
    assert mzr.n_atoms == ubq.n_atoms
    _assert_nothing_frozen(mzr)
    mzr.run()
    u.atoms.positions = mzr.positions_angstrom()
    # a relaxed (e.g. un-stretched) bond needs fresh perception to register —
    # the clash cache is deliberately sticky across in-place position changes
    CL.invalidate_bonds(ubq)
    _, _, n1 = CL.find_clashes([ubq], tolerance=0.6)
    assert n1 < n0 // 2, (
        "expected the AMBER minimization to resolve most guessed-hydrogen "
        "clashes", n0, n1)
    print(f"1UBQ post-PSF clash minimize OK ({n0} -> {n1} clashes)")

    # --- implicit-solvent variant: the whole-structure minimize offers an
    # OBC2 GB environment. The system carries a GB force and the run still
    # converges without diverging. ---
    import openmm as _mm
    gb_mzr = LM.build_clash_minimizer(u, res.psf_path, list(range(u.atoms.n_atoms)),
                                      implicit_solvent=True)
    assert gb_mzr is not None and "implicit solvent" in gb_mzr.note
    assert any(isinstance(f, _mm.CustomGBForce) for f in gb_mzr._ctx.getSystem().getForces())
    before = u.atoms.positions.copy()
    gb_mzr.run(max_iterations=120)
    after = gb_mzr.positions_angstrom()
    assert np.isfinite(after).all() and float(np.abs(after).max()) < 500.0
    print("1UBQ whole-structure minimize with implicit solvent (GB) OK")

    # --- 3PTB: disulfide-bonded Cys must not break the minimizer. Under the
    # old AMBER/PDBFixer path this needed a CYX/CYM template override
    # (ignoreExternalBonds=True blinded PDBFixer's own template-matching to
    # the real S-S bond) -- CHARMM-native loading has no such ambiguity,
    # the PSF already encodes the DISU patch as explicit bonds, so this is
    # now just a straightforward regression check, not a workaround test. ---
    asm2 = Assembly(); c2 = asm2.load(D / "3PTB.pdb")
    res2 = PB.generate_psf(c2.universe, td / "trp.psf")
    assert res2.ok, res2.error
    u2 = mda.Universe(str(res2.psf_path), str(res2.pdb_path))
    trp = Component("trp_psf", u2)

    _, hl2, n0b = CL.find_clashes([trp], tolerance=0.6)
    idx2 = hl2.get("trp_psf", [])
    assert n0b > 0

    ca = u2.select_atoms("resname CAL"); ben = u2.select_atoms("resname BEN")
    ca_before, ben_before = ca.positions.copy(), ben.positions.copy()

    mzr2 = LM.build_clash_minimizer(u2, res2.psf_path, idx2)
    assert mzr2 is not None, (
        "a disulfide-bonded protein (3PTB has several) must not break the minimizer")
    _assert_nothing_frozen(mzr2)
    mzr2.run()
    u2.atoms.positions = mzr2.positions_angstrom()
    CL.invalidate_bonds(trp)
    _, _, n1b = CL.find_clashes([trp], tolerance=0.6)
    assert n1b < n0b, (n0b, n1b)
    # Ca2+/benzamidine now have real CHARMM/CGenFF parameters and actively
    # participate in the global minimization (unlike the old AMBER path,
    # which had no template for either and silently excluded them
    # entirely) -- assert they're still present with the right atom count,
    # and that they only relax a small, bounded amount rather than the
    # "must be byte-identical" claim that used to hold only because they
    # were never in the system to move at all.
    assert ca.n_atoms == 1 and ben.n_atoms == 18, (ca.n_atoms, ben.n_atoms)
    ca_move = np.linalg.norm(ca.positions - ca_before, axis=1).max()
    ben_move = np.linalg.norm(ben.positions - ben_before, axis=1).max()
    assert ca_move < 2.0 and ben_move < 2.0, (
        "Ca2+/BEN should relax only a small amount, not fly away", ca_move, ben_move)
    print(f"3PTB (disulfide-bonded) clash minimize OK ({n0b} -> {n1b} clashes, "
          f"Ca2+ moved {ca_move:.2f} A, BEN moved {ben_move:.2f} A)")

    # -- run() vs. a loop over step(): why the UI streams ONE uninterrupted
    # pass. Each LocalEnergyMinimizer.minimize() call restarts L-BFGS and
    # discards the curvature approximation it had built; below roughly 50
    # iterations per call that restart lands before the line search has
    # escaped a severe overlap's 1/r^12 wall, so short repeated calls converge
    # to zero displacement however many are made. Translating a whole water
    # onto the protein reproduces that without distorting a single bond. ---
    def _overlapped():
        uu = mda.Universe(str(res.psf_path), str(res.pdb_path))
        water = uu.select_atoms("resname TIP3").residues[0].atoms
        target = uu.select_atoms("protein")[0]
        offset = target.position - water[0].position
        gap = float(np.linalg.norm(offset))
        water.positions = water.positions + offset * (1.0 - 0.30 / gap)
        return uu

    planted = _overlapped()
    n_before = len(LM.severe_contacts(planted))
    assert n_before >= 1, "the planted water overlap should be a severe contact"

    chunked = LM.build_clash_minimizer(planted, res.psf_path,
                                       list(range(planted.atoms.n_atoms)))
    for _ in range(30):                     # 300 iterations, 10 at a time
        chunked.step(iterations=10)
    planted.atoms.positions = chunked.positions_angstrom()
    n_stalled = len(LM.severe_contacts(planted))

    streamed = _overlapped()
    mzr3 = LM.build_clash_minimizer(streamed, res.psf_path,
                                    list(range(streamed.atoms.n_atoms)))
    frames = []
    mzr3.run(on_frame=lambda p: frames.append(p) or True)
    streamed.atoms.positions = mzr3.positions_angstrom()
    n_resolved = len(LM.severe_contacts(streamed))

    assert n_stalled > 0, (
        "this test is meaningless if chunked stepping already fixed the "
        "overlap -- it is here to prove it does not", n_before, n_stalled)
    assert n_resolved == 0, (
        "one uninterrupted run() must resolve what chunked stepping cannot",
        n_before, n_stalled, n_resolved)
    assert len(frames) > 1, "run() should stream intermediate frames"
    assert frames[0].shape == (streamed.atoms.n_atoms, 3), frames[0].shape
    print(f"run() vs chunked step() OK (severe contacts {n_before} -> "
          f"{n_stalled} chunked, -> {n_resolved} in one pass, "
          f"{len(frames)} frames streamed)")

    # returning False from the callback aborts, which is what backs Cancel
    aborting = _overlapped()
    mzr4 = LM.build_clash_minimizer(aborting, res.psf_path, [0])
    seen = []

    def _abort(pos):
        seen.append(pos)
        return False

    mzr4.run(on_frame=_abort)
    assert len(seen) == 1, ("on_frame returning False must stop the run", len(seen))
    print("run() abort-on-callback OK (backs the Cancel button)")

    # -- _warmup_context: whatever form a diverged burst takes, the caller
    # must never inherit it. The real case that motivated this (a 4.1 Å
    # cryo-EM structure with several psfgen-guessed heavy atoms sub-Å from a
    # real neighbour, forces ~1e9 kJ/mol/nm) sent the fixed-timestep
    # integrator's positions to tens of thousands of Å away *without* ever
    # raising an exception -- silently finite the whole way, on a ~4700-atom
    # system with several simultaneous severe contacts. A single planted
    # 0.02 Å overlap on this much smaller 1UBQ+water system instead raises a
    # real OpenMMException (still exercises the fallback, just via the path
    # that already worked); reproducing the exact silent/no-exception
    # numerics needs the real scale and multiplicity, verified directly
    # against the real structure instead (docs/DEVELOPMENT_NOTES.md M34: 154 -> 5
    # clashes, no divergence, after this fix). What this asserts either way
    # is the actual contract: whatever _warmup_context hands back is never
    # further from the start than a real 50 K/250 fs burst could move it. ---
    from openmm import unit as _u

    severe = mda.Universe(str(res.psf_path), str(res.pdb_path))
    water = severe.select_atoms("resname TIP3").residues[0].atoms
    target = severe.select_atoms("protein")[0]
    offset = target.position - water[0].position
    gap = float(np.linalg.norm(offset))
    water.positions = water.positions + offset * (1.0 - 0.02 / gap)   # planted at 0.02 A
    assert len(LM.severe_contacts(severe)) >= 1

    system, _psf = LM._load_charmm_system(severe, res.psf_path)
    positions = _u.Quantity(severe.atoms.positions / 10.0, _u.nanometer)
    ctx = LM._warmup_context(system, positions, LM.WARMUP_TEMPERATURE_K,
                             LM.WARMUP_FRICTION_PER_PS, LM.WARMUP_TIMESTEP_FS,
                             LM.WARMUP_STEPS)
    end = ctx.getState(getPositions=True).getPositions(
        asNumpy=True).value_in_unit(_u.angstrom)
    start = positions.value_in_unit(_u.angstrom)
    moved = float(np.abs(end - start).max())
    assert np.isfinite(end).all() and moved <= LM.WARMUP_MAX_DISPLACEMENT_A, (
        "a diverged warmup must fall back to the raw start, not silently "
        "hand on a wrecked-but-finite structure", moved)
    print(f"_warmup_context divergence fallback OK (max displacement "
          f"{moved:.2f} A, well under the raw start rather than blown up)")

    # -- severe_contacts: the gate on hydrogen refinement --------------------
    # Reverting two neighbouring mutations rebuilds each side chain from a
    # template independently, which can leave them overlapping. Hydrogen
    # refinement freezes heavy atoms, so such an overlap cannot relax and its
    # 300 K warmup ejects the mobile hydrogens instead (4EIY: MET1007:HE2 vs
    # ARG1106:HH11 at 0.26 A sent hydrogens to 3.7e7 A on the first step).
    u = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1], trajectory=True)
    u.add_TopologyAttr("names", ["CA", "HE2", "CA", "HH11"])
    u.add_TopologyAttr("resnames", ["MET", "ARG"])
    u.add_TopologyAttr("resids", [1007, 1106])
    u.atoms.positions = [[0, 0, 0], [1.50, 0, 0], [10, 0, 0], [1.76, 0, 0]]

    found = LM.severe_contacts(u)
    assert len(found) == 1, found
    i, j, dist = found[0]
    assert {i, j} == {1, 3} and abs(dist - 0.26) < 1e-6, found
    # a real covalent bond is never flagged: the shortest (O-H) is ~0.96 A,
    # well above the threshold, so no bonded-pair exclusion is needed
    assert LM.SEVERE_CONTACT_A < 0.96

    u.atoms.positions = [[0, 0, 0], [1.5, 0, 0], [10, 0, 0], [11.5, 0, 0]]
    assert LM.severe_contacts(u) == [], "a clean structure must report nothing"
    print("severe_contacts: flags a 0.26 A rebuild overlap, silent when clean, OK")

    print("\nCLASH MINIMIZE OK")


if __name__ == "__main__":
    main()
