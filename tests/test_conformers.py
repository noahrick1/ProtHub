"""Headless tests for the conformer-burst ensemble generator
(prothub.core.conformers) -- the Geometry optimization tab's "Conformational
ensemble" action.

Needs OpenMM and (for a real post-psfgen structure) VMD -- skips gracefully
if either is missing, same pattern as test_hydrogen_minimize.py. Bursts here
use deliberately tiny n_frames/steps_per_frame -- enough to exercise the
real CHARMM+OBC2 dynamics path without a slow test.
Run: .venv/bin/python tests/test_conformers.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from _charmm36 import have_pool, POOL_SKIP
from prothub.core.assembly import Assembly
from prothub.builds.charmm import psfbuilder as PB
from prothub.core import conformers as CONF

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    if not CONF.HAVE_OPENMM:
        print("SKIP: OpenMM not installed — conformer burst unverified")
        print("CONFORMERS OK (skipped)")
        return

    # guard clause: too few backbone atoms to Kabsch-fit on (an empty/
    # ligand-only universe has zero "protein and name CA" atoms)
    empty = mda.Universe.empty(0)
    burst = CONF.build_conformer_burst(empty, "/tmp/should_not_be_read.psf")
    assert burst is None
    print("degenerate-universe guard clause OK")

    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real PSF first")
        print("CONFORMERS OK (skipped)")
        return
    if not have_pool():
        print(POOL_SKIP)
        print("CONFORMERS OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())

    # guard clause: a real universe but a bogus/missing PSF path
    asm = Assembly(); c = asm.load(D / "1UBQ.pdb")
    res = PB.generate_psf(c.universe, td / "ubq.psf")
    assert res.ok, res.error
    u = mda.Universe(str(res.psf_path), str(res.pdb_path))
    bad = CONF.build_conformer_burst(u, td / "does_not_exist.psf")
    assert bad is None
    print("missing-PSF guard clause OK")

    # --- 1UBQ, no ligand selected: whole-backbone RMSD signal.
    reference_before = u.atoms.positions.copy()
    burst = CONF.build_conformer_burst(u, res.psf_path, n_frames=3, steps_per_frame=100)
    assert burst is not None, "expected a prepared conformer burst for 1UBQ"
    assert "whole backbone" in burst.pocket_description, burst.pocket_description
    assert np.allclose(burst.reference_positions, reference_before), (
        "reference_positions must be the pre-burst pose, not a post-cleanup one")

    n_ca = u.select_atoms("protein and name CA").n_atoms
    assert len(burst.fit_idx) == n_ca and len(burst.measure_idx) == n_ca

    done = False
    for _ in range(10):   # generous cap -- should finish in exactly n_frames steps
        done = burst.step()
        if done:
            break
    assert done, "burst did not finish within a generous step cap"
    assert len(burst.frames) == 3 and len(burst.rmsd_per_frame) == 3
    for f in burst.frames:
        assert f.shape == (u.atoms.n_atoms, 3)
    assert all(np.isfinite(r) and r >= 0.0 for r in burst.rmsd_per_frame), burst.rmsd_per_frame
    assert np.allclose(burst.positions_angstrom(), burst.frames[-1])

    summary = burst.summary()
    assert summary.ok and summary.n_frames == 3
    assert summary.rmsd_per_frame == burst.rmsd_per_frame
    assert summary.mean_rmsd >= 0.0 and summary.max_rmsd >= summary.mean_rmsd - 1e-9
    print(f"1UBQ whole-backbone burst OK (3 frames, mean RMSD {summary.mean_rmsd:.3f} A, "
          f"max {summary.max_rmsd:.3f} A)")

    # --- 3PTB + BEN: pocket-focused RMSD signal, a real, strictly smaller
    # residue subset than the whole backbone.
    asm2 = Assembly(); c2 = asm2.load(D / "3PTB.pdb")
    res2 = PB.generate_psf(c2.universe, td / "3ptb.psf")
    assert res2.ok, res2.error
    u2 = mda.Universe(str(res2.psf_path), str(res2.pdb_path))
    ben = u2.select_atoms("resname BEN")
    assert ben.n_atoms > 0, "expected 3PTB's BEN ligand to survive psfgen"

    burst2 = CONF.build_conformer_burst(u2, res2.psf_path, ligand_resname="BEN",
                                        n_frames=2, steps_per_frame=100, pocket_cutoff=5.0)
    assert burst2 is not None, "expected a prepared conformer burst for 3PTB+BEN"
    assert "BEN" in burst2.pocket_description, burst2.pocket_description
    assert 0 < len(burst2.measure_idx) < len(burst2.fit_idx), (
        "pocket residues should be a real, strictly smaller subset of the whole backbone",
        len(burst2.measure_idx), len(burst2.fit_idx))
    # BEN itself is a ligand, not "protein" -- must never appear in either
    # atom-index set built from a "protein and name CA" selection.
    assert not (set(burst2.fit_idx.tolist()) & set(ben.indices.tolist()))

    done2 = False
    for _ in range(10):
        done2 = burst2.step()
        if done2:
            break
    assert done2 and len(burst2.frames) == 2
    print(f"3PTB+BEN pocket-focused burst OK ({len(burst2.measure_idx)} pocket residues "
          f"of {len(burst2.fit_idx)} total, mean RMSD {burst2.summary().mean_rmsd:.3f} A)")

    print("\nCONFORMERS OK")


if __name__ == "__main__":
    main()
