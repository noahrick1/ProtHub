"""Headless tests for prothub.core.normal_modes (ANM normal-mode analysis).

numpy + scipy only -- no OpenMM, VMD, RDKit or network, so this always runs.
Run: .venv/bin/python tests/test_normal_modes.py
"""
import os
import tempfile
import warnings
from pathlib import Path

warnings.simplefilter("ignore")

import numpy as np
import MDAnalysis as mda

from prothub.core import normal_modes as NM

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _ubq():
    return mda.Universe(str(D / "1UBQ.pdb"))


def _ca_idx(u):
    return u.select_atoms("protein and name CA").indices


def _ca_rmsd(a, b, ca):
    d = a[ca] - b[ca]
    return float(np.sqrt(np.mean(np.sum(d ** 2, axis=1))))


def test_compute_modes_both_node_sets():
    u = _ubq()
    n_res = u.select_atoms("protein and name CA").n_residues
    results = {}
    for nodes in ("heavy", "ca"):
        r = NM.compute_modes(u, nodes=nodes, n_modes=10)
        assert r.ok, (nodes, r.error)
        assert r.n_modes == 10, (nodes, r.n_modes)
        assert np.all(np.diff(r.eigenvalues) >= -1e-9), "eigenvalues must be ascending"
        assert np.all(r.eigenvalues > 0), "non-trivial eigenvalues must be positive"
        assert np.all((r.collectivity > 0) & (r.collectivity <= 1.0 + 1e-9)), r.collectivity
        assert len(r.msf) == n_res and np.all(r.msf >= 0)
        # determinism: sign-canonicalised eigenvectors are identical on a re-run
        r2 = NM.compute_modes(u, nodes=nodes, n_modes=10)
        assert np.allclose(r.eigenvectors, r2.eigenvectors), f"{nodes}: not deterministic"
        results[nodes] = r

    # the two node sets agree on the dominant collective motion
    def ca_vec(r):
        ids = np.array([r.ca_node_by_resix[k] for k in sorted(r.ca_node_by_resix)])
        v = r.eigenvectors[0][ids].ravel()
        return v / np.linalg.norm(v)
    cos = abs(float(np.dot(ca_vec(results["heavy"]), ca_vec(results["ca"]))))
    assert cos > 0.8, f"heavy vs ca mode-1 direction |cos|={cos:.3f}"
    print(f"compute_modes: heavy + ca OK (mode-1 agreement |cos|={cos:.2f}, "
          f"collectivity {results['ca'].collectivity[0]:.2f}..{results['ca'].collectivity.max():.2f})")


def test_msf_and_bfactor_correlation():
    u = _ubq()
    r = NM.compute_modes(u, nodes="ca", n_modes=12)
    assert len(r.msf) == r.msf_resix.size and np.all(np.isfinite(r.msf))
    corr = NM.bfactor_correlation(u, r)
    assert corr is not None and np.isfinite(corr), corr
    assert corr > 0.3, f"1UBQ predicted mobility should track its B-factors, got r={corr:.2f}"
    print(f"msf / bfactor_correlation OK (1UBQ predicted mobility vs crystallographic B r={corr:.2f})")


def test_cross_correlation():
    u = _ubq()
    r = NM.compute_modes(u, nodes="ca", n_modes=12)
    ccm = NM.cross_correlation(r)
    n = r.msf_resix.size
    assert ccm.shape == (n, n)
    assert np.allclose(ccm, ccm.T, atol=1e-6), "must be symmetric"
    assert np.allclose(np.diag(ccm), 1.0, atol=1e-6), "diagonal must be 1"
    assert ccm.min() >= -1.0 - 1e-6 and ccm.max() <= 1.0 + 1e-6
    print(f"cross_correlation OK ({n}x{n}, range {ccm.min():.2f}..{ccm.max():.2f})")


def test_perturb_and_ensemble():
    u = _ubq()
    ca = _ca_idx(u)
    r = NM.compute_modes(u, nodes="heavy", n_modes=8)
    base = u.atoms.positions.copy()

    plus = NM.perturb(u, r, 0, rmsd=1.5, direction=1)
    minus = NM.perturb(u, r, 0, rmsd=1.5, direction=-1)
    assert plus.shape == (u.atoms.n_atoms, 3)
    assert abs(_ca_rmsd(plus, base, ca) - 1.5) < 0.075, _ca_rmsd(plus, base, ca)
    # + and - are mirror images about the reference
    assert np.allclose((plus + minus) / 2.0, base, atol=1e-6)
    assert np.allclose(u.atoms.positions, base), "perturb must not mutate the universe"

    ens = NM.generate_ensemble(u, r, mode_indices=[0, 1, 2], rmsd=1.5)
    assert len(ens) == 2 * 3 + 1
    assert np.allclose(ens[0], base), "frame 0 is the reference"
    for i in range(len(ens)):
        for j in range(i + 1, len(ens)):
            assert not np.allclose(ens[i], ens[j]), (i, j)

    traj = NM.mode_trajectory(u, r, 0, n_frames=24, rmsd=1.5)
    assert len(traj) == 24
    assert np.allclose(traj[0], base, atol=1e-6), "mode animation starts at the reference"
    peak = max(_ca_rmsd(f, base, ca) for f in traj)
    assert abs(peak - 1.5) < 0.1, peak
    print("perturb / generate_ensemble / mode_trajectory OK")


def test_transition_analysis_and_ensemble():
    u = _ubq()
    ca = _ca_idx(u)
    r = NM.compute_modes(u, nodes="ca", n_modes=10)

    # synthesise the "other state": 1UBQ displaced 3 A Ca-RMSD along its own mode 1
    disp = NM.perturb(u, r, 0, rmsd=3.0, direction=1)
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    try:
        snap = u.copy(); snap.atoms.positions = disp; snap.atoms.write(tmp)
        ref = mda.Universe(tmp)

        ta = NM.transition_analysis(u, ref, r)
        assert ta.ok, ta.error
        assert abs(ta.delta_rmsd - 3.0) < 0.15, ta.delta_rmsd
        assert ta.overlap[0] > 0.98, f"mode 1 must dominate the overlap, got {ta.overlap[0]:.3f}"
        assert int(np.argmax(ta.overlap)) == 0
        assert ta.cumulative_overlap[0] > 0.95
        assert ta.activation_modes[0] == 0 and isinstance(ta.activation_modes[0], int)

        te = NM.transition_ensemble(u, ref, r, mode_indices=ta.activation_modes, n_steps=5)
        assert len(te) == 5
        assert np.allclose(te[0], u.atoms.positions), "frame 0 == the loaded state"
        assert _ca_rmsd(te[-1], ref.atoms.positions, ca) < ta.delta_rmsd - 1.0, \
            "the last frame moves toward the reference state"
        print(f"transition_analysis / transition_ensemble OK (delta {ta.delta_rmsd:.1f} A, "
              f"mode-1 overlap {ta.overlap[0]:.2f})")
    finally:
        os.unlink(tmp)


def test_svg_builders():
    u = _ubq()
    r = NM.compute_modes(u, nodes="ca", n_modes=10)
    for dark in (False, True):
        s1 = NM.msf_profile_svg(r, u, dark=dark)
        s2 = NM.cross_correlation_svg(NM.cross_correlation(r), dark=dark)
        assert s1 and s1.startswith("<svg") and s1.rstrip().endswith("</svg>")
        assert s2 and s2.startswith("<svg") and s2.rstrip().endswith("</svg>")
    assert NM.msf_profile_svg(r, u) == NM.msf_profile_svg(r, u), "deterministic"
    print("msf_profile_svg / cross_correlation_svg OK (both themes, well-formed, deterministic)")


def test_guards():
    empty = mda.Universe.empty(0)
    assert not NM.compute_modes(empty).ok
    u = _ubq()
    tiny = mda.Merge(u.select_atoms("resid 1-4"))
    assert not NM.compute_modes(tiny, nodes="ca").ok, "under 20 nodes -> not ok"
    assert not NM.compute_modes(u, nodes="bogus").ok

    r = NM.compute_modes(u, nodes="ca", n_modes=6)
    # a region selection matching nothing -> region_msf stays zero, still ok
    r2 = NM.compute_modes(u, nodes="ca", n_modes=6, region_selection="resname ZZZ")
    assert r2.ok and np.allclose(r2.region_msf, 0.0)

    # transition against a structure too short to align (no correspondence)
    other = mda.Merge(u.select_atoms("resid 1-2"))
    ta = NM.transition_analysis(u, other, r)
    assert not ta.ok and ta.error
    assert NM.transition_ensemble(u, other, r, mode_indices=[0]) == []
    # transition against an identical structure -> "identical" guard
    assert not NM.transition_analysis(u, u.copy(), r).ok
    assert not NM.transition_analysis(u, u, NM.NormalModeResult(ok=False)).ok
    print("guards OK (empty / <20 nodes / bad nodes / empty region / no shared sequence)")


def main():
    test_compute_modes_both_node_sets()
    test_msf_and_bfactor_correlation()
    test_cross_correlation()
    test_perturb_and_ensemble()
    test_transition_analysis_and_ensemble()
    test_svg_builders()
    test_guards()
    print("\nNORMAL MODES OK")


if __name__ == "__main__":
    main()
