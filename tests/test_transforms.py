"""Headless tests for rigid-body transforms + exact undo.

Qt-free. Run: .venv/bin/python tests/test_transforms.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np

from prothub.core.assembly import Assembly
from prothub.core.history import UndoStack
from prothub.core import commands as C
from prothub.core import transforms as T

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    asm = Assembly(); stack = UndoStack()
    comp = asm.load(D / "3PTB.pdb")

    lig = comp.select_indices("resname BEN")
    other = comp.select_indices("protein")[:1]           # a control atom
    lig_before = comp.universe.atoms[lig].positions.copy()
    other_before = comp.universe.atoms[other].positions.copy()
    c0 = T.targets_centroid([(comp, lig)])

    # translate ligand by +10 in x
    stack.push(C.TransformCommand([(comp, lig)], T.translation_matrix([10, 0, 0]),
                                   "Translate BEN +10x"))
    after = comp.universe.atoms[lig].positions
    assert np.allclose(after - lig_before, [10, 0, 0]), "translation wrong"
    assert np.allclose(comp.universe.atoms[other].positions, other_before), \
        "non-target atoms moved!"
    print("translate ligand +10x (others unchanged):", np.round(after.mean(0) - lig_before.mean(0), 3))

    # undo -> EXACT restore
    stack.undo()
    assert np.array_equal(comp.universe.atoms[lig].positions, lig_before), \
        "undo not exact"
    print("undo translate is exact: OK")
    stack.redo()
    assert np.allclose(comp.universe.atoms[lig].positions - lig_before, [10, 0, 0])
    stack.undo()  # back to original

    # rotate 120 deg x3 about centroid == identity
    m120 = T.rotation_matrix(T.AXES["z"], 120.0, center=c0)
    for _ in range(3):
        stack.push(C.TransformCommand([(comp, lig)], m120, "Rotate 120z"))
    assert np.allclose(comp.universe.atoms[lig].positions, lig_before, atol=1e-4), \
        "3x120deg rotation should return to start"
    print("rotate 120° x3 about centroid returns to start: OK")

    # undo all three rotations exactly
    for _ in range(3):
        stack.undo()
    assert np.array_equal(comp.universe.atoms[lig].positions, lig_before)
    print("undo rotations exact: OK")

    # centroid is invariant under rotation about it
    stack.push(C.TransformCommand([(comp, lig)], T.rotation_matrix(T.AXES["y"], 37.0, center=c0), "rot"))
    c1 = T.targets_centroid([(comp, lig)])
    assert np.allclose(c0, c1, atol=1e-4), "centroid moved under rotation about itself"
    print("centroid invariant under rotation about it: OK")

    # center of mass: translating by -COM puts COM at the origin, and (being
    # mass-weighted, not a plain centroid) differs from targets_centroid for
    # a real, chemically heterogeneous atom group
    whole = [(comp, np.arange(comp.n_atoms))]
    com0 = T.targets_center_of_mass(whole)
    centroid0 = T.targets_centroid(whole)
    assert not np.allclose(com0, centroid0, atol=1e-3), (
        "mass-weighted COM should differ from the unweighted centroid", com0, centroid0)
    stack.push(C.TransformCommand(whole, T.translation_matrix(-com0), "Center at origin"))
    com1 = T.targets_center_of_mass(whole)
    assert np.allclose(com1, 0, atol=1e-6), "COM should sit at the origin after centering"
    stack.undo()
    assert np.allclose(T.targets_center_of_mass(whole), com0, atol=1e-6), "undo should restore COM"
    print("center of mass -> origin (mass-weighted, undo exact): OK")

    # orient to principal axes: long axis -> Z should leave a diagonal,
    # descending-off-Z-then-X-then-Y... concretely spread(Z) >= spread(X) >=
    # spread(Y) once reduced to a 1-atom-per-residue CA set (enough atoms to
    # have a non-degenerate spread, unlike the single-ligand group above)
    ca = [(comp, comp.select_indices("protein and name CA"))]
    com_before = T.targets_center_of_mass(ca)
    m = T.principal_axes_matrix(ca, long_axis="z")
    stack.push(C.TransformCommand(ca, m, "Orient long axis -> Z"))
    pos = comp.universe.atoms[ca[0][1]].positions
    center = pos.mean(axis=0)
    gyration = np.diag((pos - center).T @ (pos - center))
    assert gyration[2] >= gyration[0] - 1e-6 and gyration[0] >= gyration[1] - 1e-6, (
        "long axis should land on Z, mid on X, short on Y", gyration)
    off_diag = (pos - center).T @ (pos - center) - np.diag(gyration)
    # float32 coordinates over ~220 atoms at this tensor's ~1e5 scale leave
    # ~1e-3 of rounding noise on the diagonal -- atol=1 (Å²) comfortably
    # clears that while still catching a real off-diagonal term (not
    # diagonalized at all would be ~1e2-1e3 here, as with the CA+Ca-ion
    # selection this test deliberately avoids).
    assert np.allclose(off_diag, 0, atol=1.0), ("gyration tensor should be diagonal after orienting", off_diag)
    assert np.allclose(T.targets_center_of_mass(ca), com_before, atol=1e-6), \
        "orienting should not move the center"
    stack.undo()
    assert np.allclose(T.targets_center_of_mass(ca), com_before, atol=1e-6), "undo should restore COM"
    print("orient to principal axes (long axis -> Z, diagonal, center preserved, undo exact): OK")

    print("\nM4 TRANSFORMS OK")


if __name__ == "__main__":
    main()
