"""Headless tests for Kabsch superposition.

Qt-free. Run: .venv/bin/python tests/test_align.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np

from prothub.core.assembly import Assembly
from prothub.core.history import UndoStack
from prothub.core import align as AL, commands as C, selections as S, transforms as T

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    asm = Assembly(); stack = UndoStack()
    c1 = asm.load(D / "3PTB.pdb")           # reference (stays put)
    c2 = asm.load(D / "3PTB.pdb")           # 3PTB_2 (mobile, will be displaced)

    # displace the second copy by a known rigid transform
    M = T.translation_matrix([12, -5, 8]) @ T.rotation_matrix(T.AXES["z"], 40.0, center=(0, 0, 0))
    stack.push(C.TransformCommand([(c2, np.arange(c2.n_atoms))], M, "displace"))

    ref = S.make_selection(asm, "protein and name CA", "current:3PTB", "ref")
    mob = S.make_selection(asm, "protein and name CA", "current:3PTB_2", "mob")

    cmd, rb, ra = AL.build_align_command(asm, mob, ref, scope="structure")
    print(f"RMSD before {rb:.2f} Å  ->  after {ra:.4f} Å")
    assert rb > 5, "displaced copy should start far from reference"
    assert ra < 0.01, "identical structure should superpose ~perfectly"

    stack.push(cmd)
    ca1 = c1.universe.select_atoms("protein and name CA").positions
    ca2 = c2.universe.select_atoms("protein and name CA").positions
    assert np.allclose(ca1, ca2, atol=1e-3), "CA atoms should coincide after align"
    print("aligned CA atoms coincide with reference: OK")

    # whole structure moved (not just the CA subset)
    assert np.allclose(c1.universe.atoms.positions, c2.universe.atoms.positions, atol=1e-3), \
        "scope=structure should move the whole component"

    # undo restores the displaced pose
    stack.undo()
    ca2b = c2.universe.select_atoms("protein and name CA").positions
    assert not np.allclose(ca1, ca2b, atol=0.1), "undo should restore displaced position"
    print("undo restores pre-align pose: OK")

    # mismatched atom counts are rejected
    ben = S.make_selection(asm, "resname BEN", "current:3PTB_2", "ben")
    try:
        AL.build_align_command(asm, ben, ref, "structure")
        assert False, "should have raised"
    except ValueError as e:
        print("count mismatch rejected:", str(e)[:45], "...")

    # --- sequence-based alignment: mobile and reference genuinely have
    # different atom counts (a truncated-construct stand-in — same protein,
    # only a subset of residues selected on the mobile side), which the
    # order-based path above cannot handle at all.
    stack2 = UndoStack()
    d1 = asm.load(D / "3PTB.pdb")            # full reference, stays put
    d2 = asm.load(D / "3PTB.pdb")             # mobile, displaced + truncated

    M2 = T.translation_matrix([-7, 15, 3]) @ T.rotation_matrix(T.AXES["y"], -25.0, center=(0, 0, 0))
    stack2.push(C.TransformCommand([(d2, np.arange(d2.n_atoms))], M2, "displace"))

    full_ref = S.make_selection(asm, "protein and name CA", f"current:{d1.name}", "full_ref")
    trunc_mob = S.make_selection(asm, "protein and resid 16-150 and name CA",
                                  f"current:{d2.name}", "trunc_mob")

    n_full = full_ref.count(asm)
    n_trunc = trunc_mob.count(asm)
    assert 0 < n_trunc < n_full, (n_trunc, n_full)  # genuinely different counts

    try:
        AL.build_align_command(asm, trunc_mob, full_ref, "structure")
        assert False, "order-based align should reject unequal counts"
    except ValueError:
        print(f"order-based align correctly rejects {n_trunc} vs {n_full} atoms")

    cmd2, rb2, ra2, n_used = AL.build_align_command_by_sequence(
        asm, trunc_mob, full_ref, scope="structure")
    print(f"sequence align: {n_used} residues matched, RMSD {rb2:.2f} -> {ra2:.4f} Å")
    assert n_used == n_trunc, "every truncated residue should find its match"
    assert rb2 > 5, "displaced copy should start far from reference"
    assert ra2 < 0.01, "identical underlying structure should superpose ~perfectly"

    stack2.push(cmd2)
    assert np.allclose(
        d1.universe.atoms.positions, d2.universe.atoms.positions, atol=1e-3), \
        "scope=structure should move the whole component, not just the matched residues"
    print("sequence-based align moves whole structure and coincides with reference: OK")

    print("\nM6 ALIGN CORE OK")


if __name__ == "__main__":
    main()
