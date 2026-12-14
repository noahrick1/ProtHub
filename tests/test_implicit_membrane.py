"""Headless tests for the implicit-membrane GB model and offline membrane-plane
inference (prothub.core.implicit_membrane).

The inference part is numpy-only and always runs. The force-patch part needs
OpenMM + (for a real CHARMM system) VMD — skips gracefully, same pattern as
test_conformers.py.
Run: .venv/bin/python tests/test_implicit_membrane.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from _charmm36 import have_pool, POOL_SKIP
from prothub.core import implicit_membrane as IM

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _ca_universe(coords, resnames):
    n = len(coords)
    u = mda.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n), trajectory=True)
    u.add_TopologyAttr("names", ["CA"] * n)
    u.add_TopologyAttr("resnames", list(resnames))
    u.add_TopologyAttr("resids", list(range(1, n + 1)))
    u.add_TopologyAttr("elements", ["C"] * n)
    u.atoms.positions = np.asarray(coords, dtype=float)
    return u


def _bundle(rng, n=180, normal=(0.0, 0.0, 1.0)):
    """A rough transmembrane bundle: a hydrophobic cylinder within ±15 Å of the
    midplane, charged/polar caps beyond it, then rotated so its normal is
    `normal` (to exercise the axis search, not just an axis-aligned case)."""
    z = rng.uniform(-32, 32, n)
    theta = rng.uniform(0, 2 * np.pi, n)
    r = rng.uniform(10, 20, n)
    coords = np.c_[r * np.cos(theta), r * np.sin(theta), z]
    hydro = rng.choice(["LEU", "ILE", "PHE", "VAL", "ALA", "MET"], n)
    polar = rng.choice(["ARG", "LYS", "GLU", "ASP", "SER", "ASN"], n)
    resnames = np.where(np.abs(z) < 15.0, hydro, polar)

    normal = np.asarray(normal, dtype=float)
    normal = normal / np.linalg.norm(normal)
    zc = np.array([0.0, 0.0, 1.0])
    v = np.cross(zc, normal)
    s = np.linalg.norm(v)
    if s > 1e-9:
        c = float(np.dot(zc, normal))
        vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        rot = np.eye(3) + vx + vx @ vx * ((1 - c) / (s ** 2))
        coords = coords @ rot.T
    return coords, resnames, normal


def test_inference():
    rng = np.random.default_rng(20260909)

    # --- axis-aligned bundle
    coords, resnames, true_n = _bundle(rng, normal=(0, 0, 1))
    m = IM.infer_membrane(_ca_universe(coords, resnames))
    assert m is not None, "expected a membrane for a transmembrane-like bundle"
    cos = abs(float(np.dot(m.normal, true_n)))
    assert cos > 0.9, f"normal off by acos({cos:.3f})"
    assert abs(m.signed_distance(coords).mean()) < 6.0, "midplane far from the bundle centre"
    assert m.confidence >= 0.5, f"confidence {m.confidence:.2f} too low for a clear bundle"
    print(f"axis-aligned bundle: normal·true={cos:.3f}, confidence {m.confidence:.2f} OK")

    # --- tilted bundle: the axis search, not just z
    coords, resnames, true_n = _bundle(rng, normal=(0.4, 0.2, 1.0))
    m = IM.infer_membrane(_ca_universe(coords, resnames))
    assert m is not None
    cos = abs(float(np.dot(m.normal, true_n)))
    assert cos > 0.9, f"tilted normal off by acos({cos:.3f})"
    print(f"tilted bundle: normal·true={cos:.3f}, confidence {m.confidence:.2f} OK")

    # --- globular: mixed composition, no membrane-like axis
    n = 180
    gcoords = rng.normal(0.0, 14.0, (n, 3))
    gres = rng.choice(["LEU", "ARG", "GLU", "SER", "ALA", "LYS", "PHE", "ASP", "THR", "VAL"], n)
    gm = IM.infer_membrane(_ca_universe(gcoords, gres))
    assert gm is None or gm.confidence < 0.5, (
        f"a globular blob should not read as a confident membrane (got {gm and gm.confidence})")
    print(f"globular blob: {'None' if gm is None else f'confidence {gm.confidence:.2f}'} OK")

    # --- guard: too few residues
    tiny = _ca_universe(rng.normal(0, 10, (12, 3)), ["ALA"] * 12)
    assert IM.infer_membrane(tiny) is None
    print("too-few-residues guard OK")


def test_force_patch():
    try:
        import openmm as mm
        from openmm import unit
    except Exception:
        print("SKIP: OpenMM not installed — force patch unverified")
        print("IMPLICIT MEMBRANE FORCE PATCH OK (skipped)")
        return

    from prothub.builds.charmm import psfbuilder as PB
    from prothub.core import loop_minimize as LM
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real PSF")
        print("IMPLICIT MEMBRANE FORCE PATCH OK (skipped)")
        return
    if not have_pool():
        print(POOL_SKIP)
        print("IMPLICIT MEMBRANE FORCE PATCH OK (skipped)")
        return

    from prothub.core.assembly import Assembly
    td = Path(tempfile.mkdtemp())
    asm = Assembly()
    c = asm.load(D / "1UBQ.pdb")
    res = PB.generate_psf(c.universe, td / "ubq.psf")
    assert res.ok, res.error
    u = mda.Universe(str(res.psf_path), str(res.pdb_path))

    model = IM.MembraneModel(normal=(0, 0, 1), center=u.atoms.positions.mean(axis=0),
                             half_thickness=15.0, switch_width=3.5)

    # plain GB (no membrane) still builds
    sys_gb, _ = LM._load_charmm_system(u, res.psf_path, implicit_solvent=True)
    assert any(isinstance(f, mm.CustomGBForce) for f in sys_gb.getForces())

    # with the membrane: the dielectric energy terms are rewritten
    system, _ = LM._load_charmm_system(u, res.psf_path, implicit_solvent=True, membrane=model)
    gb = next(f for f in system.getForces() if isinstance(f, mm.CustomGBForce))
    exprs = [gb.getEnergyTermParameters(i)[0] for i in range(gb.getNumEnergyTerms())]
    assert any("epsMem" in e for e in exprs), "self-energy term not patched"
    assert any("epsMem12" in e for e in exprs), "pair term not patched"
    assert any(gb.getComputedValueParameters(i)[0] == "wMem"
               for i in range(gb.getNumComputedValues())), "wMem computed value missing"

    pos = (u.atoms.positions - u.atoms.positions.mean(axis=0)) / 10.0
    ctx = mm.Context(system, mm.VerletIntegrator(1.0 * unit.femtosecond),
                     mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(pos)

    def energy():
        return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole)

    e_slab = energy()
    ctx.setParameter("memHalf", 1e-4)      # w → 1 everywhere: bulk water
    e_water = energy()
    ctx.setParameter("memHalf", 1e4)       # w → 0 everywhere: membrane core
    e_core = energy()
    assert np.isfinite([e_slab, e_water, e_core]).all()
    assert e_core > e_water + 1.0, (
        f"burying the whole protein in low dielectric must be less favourable: "
        f"core {e_core:.1f} vs water {e_water:.1f} kJ/mol")
    assert e_water - 1.0 <= e_slab <= e_core + 1.0, (
        f"a 30 Å slab should sit between the two limits: "
        f"water {e_water:.1f}, slab {e_slab:.1f}, core {e_core:.1f}")

    ctx.setParameter("memHalf", 1.5)
    forces = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer)
    assert np.isfinite(forces).all(), "membrane GB produced non-finite forces"
    print(f"force patch OK (water {e_water:.0f}, 30Å slab {e_slab:.0f}, "
          f"all-core {e_core:.0f} kJ/mol)")

    # a real whole-structure minimization with the membrane still converges
    # without diverging and keeps the backbone fold (Cα barely moves — the
    # "fold preserved" signal test_clash_minimize.py checks).
    idx = list(range(u.atoms.n_atoms))
    mzr = LM.build_clash_minimizer(u, res.psf_path, idx, membrane=model)
    assert mzr is not None, "build_clash_minimizer(membrane=…) returned None"
    assert "membrane" in mzr.note
    before = u.atoms.positions.copy()
    mzr.run(max_iterations=200)
    after = mzr.positions_angstrom()
    assert np.isfinite(after).all() and float(np.abs(after).max()) < 500.0, "diverged"
    ca = u.select_atoms("protein and name CA").indices
    ca_rmsd = float(np.sqrt(np.mean(np.sum((after[ca] - before[ca]) ** 2, axis=1))))
    assert ca_rmsd < 1.5, f"backbone moved too much ({ca_rmsd:.2f} Å Cα RMSD) — fold not preserved"
    print(f"whole-structure minimization with implicit membrane converges OK "
          f"(Cα RMSD {ca_rmsd:.2f} Å)")


def main():
    test_inference()
    test_force_patch()
    print("\nIMPLICIT MEMBRANE OK")


if __name__ == "__main__":
    main()
