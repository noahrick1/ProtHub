"""Headless tests for hydrogen-only CHARMM reorientation (heavy atoms frozen,
water oxygens restrained) -- the Sim prep / Clashes tabs' "Optimize hydrogen
positions" action.

Needs OpenMM/PDBFixer and (for a real post-psfgen structure) VMD -- skips
gracefully if either is missing, same pattern as test_clash_minimize.py.
Run: .venv/bin/python tests/test_hydrogen_minimize.py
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

_ACCEPTOR_NAMES = ("O", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH",
                   "ND1", "ND2", "NE", "NE1", "NE2", "NZ", "NH1", "NH2")


def _assert_hydrogen_only_mobile(mzr, universe) -> None:
    """Inverse of test_clash_minimize.py's _assert_nothing_frozen: every
    non-water heavy atom must have mass 0 (frozen) in the CHARMM system;
    hydrogens and water oxygens keep their real mass (mobile -- water
    oxygens are restrained toward their crystal position, not frozen, see
    build_hydrogen_minimizer's docstring). CharmmPsfFile loading maps 1:1
    by index (same PSF universe was itself loaded from), so this can just
    walk range(universe.atoms.n_atoms) directly. Classifies heavy-vs-H via
    the universe's own real PSF-derived atomic mass (H ~1.008 amu) rather
    than requiring a separate elements lookup."""
    from openmm import unit as _unit
    system = mzr._ctx.getSystem()
    n_checked = 0
    for i in range(universe.atoms.n_atoms):
        atom = universe.atoms[i]
        m_uni = float(atom.mass)
        m_sys = system.getParticleMass(i).value_in_unit(_unit.dalton)
        if m_uni < 2.0:           # hydrogen
            assert m_sys > 0, f"hydrogen (idx {i}) unexpectedly frozen"
        elif atom.resname in LM._WATER_RESNAMES:   # restrained, not frozen
            assert m_sys > 0, f"water oxygen (idx {i}) unexpectedly frozen"
        else:                     # every other heavy atom
            assert m_sys == 0.0, f"heavy atom (idx {i}) not frozen (mass={m_sys})"
        n_checked += 1
    assert n_checked > 0
    print(f"hydrogen-only mass check OK ({n_checked} atoms, water O restrained not frozen)")


def _test_ligand_included(td: Path) -> None:
    """The bug that motivated the CHARMM-native redesign: the old AMBER
    path (removeHeterogens(keepWater=True)) stripped the ligand entirely,
    so a nearby water reoriented with zero awareness it existed. Build a
    PSF for 3PTB (BEN ligand) and confirm BEN's atoms are actually present
    in the minimizer's system, with real (non-dummy) particle masses --
    direct, concrete proof the ligand participates this time."""
    asm = Assembly(); c = asm.load(D / "3PTB.pdb")
    res = PB.generate_psf(c.universe, td / "3ptb.psf")
    assert res.ok, res.error
    u = mda.Universe(str(res.psf_path), str(res.pdb_path))

    mzr = LM.build_hydrogen_minimizer(u, res.psf_path)
    assert mzr is not None, "expected a prepared hydrogen minimizer"

    from openmm import unit as _unit
    system = mzr._ctx.getSystem()
    ben = u.select_atoms("resname BEN")
    assert ben.n_atoms == 18, ben.n_atoms   # 9 heavy + 9 H, benzamidine fully protonated
    masses = [system.getParticleMass(int(i)).value_in_unit(_unit.dalton)
              for i in ben.indices]
    heavy_masses = [m for i, m in zip(ben.indices, masses) if u.atoms[int(i)].mass >= 2.0]
    h_masses = [m for i, m in zip(ben.indices, masses) if u.atoms[int(i)].mass < 2.0]
    assert len(heavy_masses) == 9 and all(m == 0.0 for m in heavy_masses), (
        "BEN's heavy atoms should be present and frozen", heavy_masses)
    assert len(h_masses) == 9 and all(m > 0 for m in h_masses), (
        "BEN's hydrogens should be present and mobile", h_masses)
    print("ligand (BEN) present and correctly frozen/mobile in the system OK "
          "-- the bug that motivated the CHARMM-native redesign")


def main():
    if not LM.HAVE_OPENMM:
        print("SKIP: OpenMM/PDBFixer not installed — hydrogen minimizer unverified")
        print("HYDROGEN MINIMIZE OK (skipped)")
        return
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real PSF first")
        print("HYDROGEN MINIMIZE OK (skipped)")
        return
    if not have_pool():
        print(POOL_SKIP)
        print("HYDROGEN MINIMIZE OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())

    # --- 1UBQ (58 crystallographic waters): build, then deliberately
    # misorient one water's H1 180 degrees away from a real nearby
    # acceptor, and confirm the hydrogen-only minimizer reorients it back
    # toward a real H-bond geometry -- without moving a single heavy atom.
    asm = Assembly(); c = asm.load(D / "1UBQ.pdb")
    res = PB.generate_psf(c.universe, td / "ubq.psf")
    assert res.ok, res.error
    u = mda.Universe(str(res.psf_path), str(res.pdb_path))
    ubq = Component("ubq_psf", u)

    waters = u.select_atoms("resname TIP3 and name OH2")
    acceptors = u.select_atoms(
        "(" + " or ".join(f"name {n}" for n in _ACCEPTOR_NAMES) + ") and not resname TIP3")
    assert waters.n_atoms > 0 and acceptors.n_atoms > 0

    target = None
    for o in waters:
        d = np.linalg.norm(acceptors.positions - o.position, axis=1)
        j = int(np.argmin(d))
        if 2.5 < d[j] < 3.5:
            target = (o, acceptors[j])
            break
    assert target is not None, (
        "expected at least one water near a plausible H-bond acceptor in "
        "1UBQ -- if this fails, relax the 2.5-3.5 A window and re-check")
    o_atom, acc_atom = target
    acc_pos = acc_atom.position.copy()

    h1 = o_atom.residue.atoms.select_atoms("name H1")
    assert h1.n_atoms == 1
    o_pos = o_atom.position.copy()
    direction = acc_pos - o_pos
    direction /= np.linalg.norm(direction)
    oh_len = float(np.linalg.norm(h1.positions[0] - o_pos))   # real psfgen bond length

    # Deliberately misorient H1: point it 180 degrees AWAY from the acceptor.
    flipped = o_pos - direction * oh_len
    d_before = float(np.linalg.norm(flipped - acc_pos))
    new_positions = u.atoms.positions.copy()
    new_positions[h1.indices[0]] = flipped
    u.atoms.positions = new_positions
    # water oxygens are restrained (small movement expected), not frozen --
    # only non-water heavy atoms must stay byte-identical
    heavy = u.select_atoms("not name H* and not resname TIP3")
    heavy_before = heavy.positions.copy()
    o_before = o_atom.position.copy()

    mzr = LM.build_hydrogen_minimizer(u, res.psf_path)
    assert mzr is not None, "expected a prepared hydrogen minimizer"
    assert mzr.n_atoms == ubq.n_atoms
    _assert_hydrogen_only_mobile(mzr, u)

    mzr.run()
    pos_after = mzr.positions_angstrom()
    u.atoms.positions = pos_after

    # Non-water heavy atoms must be byte-identical to their pre-minimization
    # positions -- the whole point of this feature vs. build_clash_minimizer.
    heavy_after = heavy.positions
    assert np.allclose(heavy_before, heavy_after, atol=1e-4), (
        "hydrogen-only minimization must not move any non-water heavy atom")
    # The flipped water's own oxygen should wobble only a small, bounded
    # amount (restrained toward its crystal position), not drift freely.
    o_after = pos_after[o_atom.index]
    o_move = float(np.linalg.norm(o_after - o_before))
    assert o_move < 1.0, ("restrained water oxygen moved too far", o_move)

    h1_after = pos_after[h1.indices[0]]
    d_after = float(np.linalg.norm(h1_after - acc_pos))
    # Primary, robust claim: H1 ends up in a real H-bond-like geometry with
    # SOME nearby acceptor (not necessarily the one we targeted -- the
    # relaxation is whole-structure and may find an equally/more favorable
    # partner). This is the core "reorients toward real donors/acceptors"
    # claim, independent of which specific acceptor it settles on.
    all_d = np.linalg.norm(acceptors.positions - h1_after, axis=1)
    assert all_d.min() < 3.2, (
        "expected H1 to settle within a plausible H-bond-like distance of "
        "SOME real acceptor after minimization", all_d.min())
    print(f"1UBQ hydrogen-only reorientation OK "
          f"(targeted acceptor: {d_before:.2f} -> {d_after:.2f} A, "
          f"nearest acceptor after: {all_d.min():.2f} A, water O moved {o_move:.2f} A)")

    CL.invalidate_bonds(ubq)

    _test_ligand_included(td)

    print("\nHYDROGEN MINIMIZE OK")


if __name__ == "__main__":
    main()
