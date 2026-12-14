"""Headless tests for trajectory playback (prothub.core.trajectory).

Qt-free. Run: .venv/bin/python tests/test_trajectory.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda
from MDAnalysis.coordinates.DCD import DCDWriter

from prothub.core import trajectory as TR

N_ATOMS = 5
N_FRAMES = 4


def _synthetic_universe():
    u = mda.Universe.empty(N_ATOMS, n_residues=N_ATOMS,
                           atom_resindex=list(range(N_ATOMS)), trajectory=True)
    u.add_TopologyAttr("names", [f"C{i}" for i in range(N_ATOMS)])
    u.add_TopologyAttr("resnames", ["ALA"] * N_ATOMS)
    u.add_TopologyAttr("resids", list(range(1, N_ATOMS + 1)))
    u.add_TopologyAttr("chainIDs", ["A"] * N_ATOMS)
    u.add_TopologyAttr("elements", ["C"] * N_ATOMS)
    u.atoms.positions = np.zeros((N_ATOMS, 3), dtype=float)
    return u


def _write_synthetic_traj(tmp: Path):
    """A tiny topology PDB + a DCD with N_FRAMES distinct, known frames.
    Returns (pdb_path, dcd_path, frames) — frames is the list of ground-truth
    (N_ATOMS x 3) arrays each frame should read back as."""
    u = _synthetic_universe()
    pdb_path = tmp / "top.pdb"
    u.atoms.write(str(pdb_path))

    frames = [np.full((N_ATOMS, 3), float(i), dtype=np.float32) for i in range(N_FRAMES)]
    dcd_path = tmp / "traj.dcd"
    with DCDWriter(str(dcd_path), n_atoms=N_ATOMS) as w:
        for f in frames:
            u.atoms.positions = f
            w.write(u.atoms)
    return pdb_path, dcd_path, frames


def test_open_and_read_frames():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        pdb_path, dcd_path, frames = _write_synthetic_traj(tmp)

        res = TR.open_trajectory(pdb_path, dcd_path, expected_n_atoms=N_ATOMS)
        assert res.ok, res.error
        handle = res.handle
        assert handle.n_frames == N_FRAMES, handle.n_frames
        assert handle.n_atoms == N_ATOMS, handle.n_atoms

        for i, expected in enumerate(frames):
            got = handle.positions(i)
            assert np.allclose(got, expected, atol=1e-3), (i, got, expected)
        handle.close()
        print(f"open + frame round-trip OK ({N_FRAMES} frames, {N_ATOMS} atoms)")


def test_atom_count_mismatch_rejected():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        pdb_path, dcd_path, _ = _write_synthetic_traj(tmp)

        res = TR.open_trajectory(pdb_path, dcd_path, expected_n_atoms=N_ATOMS + 1)
        assert not res.ok, "atom-count mismatch must be rejected"
        assert res.handle is None
        assert str(N_ATOMS + 1) in res.error and str(N_ATOMS) in res.error, res.error
        print("atom-count mismatch rejected OK")


def test_unreadable_path_rejected():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        pdb_path, _dcd_path, _ = _write_synthetic_traj(tmp)

        bogus = tmp / "not_a_trajectory.dcd"
        bogus.write_text("this is not a DCD file")
        res = TR.open_trajectory(pdb_path, bogus, expected_n_atoms=N_ATOMS)
        assert not res.ok, "a corrupt/unreadable trajectory must be rejected, not raise"
        assert res.handle is None and res.error

        missing = tmp / "does_not_exist.dcd"
        res2 = TR.open_trajectory(pdb_path, missing, expected_n_atoms=N_ATOMS)
        assert not res2.ok and res2.error
        print("unreadable/missing trajectory rejected OK (no raise)")


def main():
    test_open_and_read_frames()
    test_atom_count_mismatch_rejected()
    test_unreadable_path_rejected()
    print("\nTRAJECTORY CORE OK")


if __name__ == "__main__":
    main()
