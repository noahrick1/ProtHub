"""Headless tests for force-field-independent net-charge estimation
(prothub.core.residue_charge) and geometric ion placement
(prothub.core.ion_placement) -- no VMD/tleap/gmx needed, Qt-free.

Run: .venv/bin/python tests/test_residue_charge.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from prothub.core import residue_charge as RC
from prothub.core import ion_placement as IP
from prothub.builds.charmm.protonation import Verdict
from prothub.core.metals import MetalSite, Ligand

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _universe(positions, resindex, resnames, resids, chains=None, names=None):
    n = len(positions)
    n_res = len(resnames)
    u = mda.Universe.empty(n, n_residues=n_res, atom_resindex=np.asarray(resindex),
                           trajectory=True)
    u.add_TopologyAttr("names", names or ["X"] * n)
    u.add_TopologyAttr("resnames", list(resnames))
    u.add_TopologyAttr("resids", list(resids))
    u.add_TopologyAttr("chainIDs", chains or ["A"] * n)
    u.atoms.positions = np.asarray(positions, dtype=float)
    return u


def test_real_structure_baseline():
    # 1UBQ: 5 ASP + 6 GLU (each -1 default) vs 4 ARG + 7 LYS (each +1
    # default), one HIS (0 default), one continuous protein chain (N-term
    # +1, C-term -1 cancel), plus 58 waters (0 each) -- net charge should
    # come out to exactly 0 with no confirmed state at all.
    u = mda.Universe(D / "1UBQ.pdb")
    est = RC.estimate_net_charge(u)
    assert est.unaccounted == [], est.unaccounted
    assert est.net_charge == 0, est.net_charge
    print(f"1UBQ baseline net charge: {est.net_charge} (expected 0, no confirmed state)")


def test_verdict_shifts():
    u = mda.Universe(D / "1UBQ.pdb")
    baseline = RC.estimate_net_charge(u).net_charge

    asp = next(r for r in u.residues if r.resname == "ASP")
    glu = next(r for r in u.residues if r.resname == "GLU")
    lys = next(r for r in u.residues if r.resname == "LYS")
    his = next(r for r in u.residues if r.resname == "HIS")

    def verdict(res, state):
        return Verdict(resindex=res.resindex, index=0, segid="", chain="A",
                       resid=int(res.resid), resname=res.resname, group=res.resname,
                       pka=None, state=state, include=True)

    # ASPP/GLUP neutralize an acid (-1 -> 0, i.e. +1 shift); LSN neutralizes
    # a base (+1 -> 0, i.e. -1 shift); HSP protonates a neutral His (+1 shift).
    for res, state, shift in ((asp, "ASPP", 1), (glu, "GLUP", 1),
                               (lys, "LSN", -1), (his, "HSP", 1)):
        est = RC.estimate_net_charge(u, verdicts=[verdict(res, state)])
        assert est.net_charge == baseline + shift, (res.resname, state, est.net_charge)
    print("ASPP/GLUP/LSN/HSP verdict shifts: each applies the correct +-1 OK")

    # a "default" or not-included verdict changes nothing.
    est_default = RC.estimate_net_charge(u, verdicts=[verdict(asp, "default")])
    est_unconfirmed = RC.estimate_net_charge(
        u, verdicts=[Verdict(resindex=asp.resindex, index=0, segid="", chain="A",
                             resid=int(asp.resid), resname="ASP", group="ASP",
                             pka=3.0, state="ASPP", include=False)])
    assert est_default.net_charge == baseline
    assert est_unconfirmed.net_charge == baseline
    print("unconfirmed/default verdicts leave net charge unchanged OK")


def test_metal_ligand_deprotonation_shift():
    u = mda.Universe(D / "1UBQ.pdb")
    baseline = RC.estimate_net_charge(u).net_charge
    target = next(r for r in u.residues if r.resname == "GLY")  # any real residue works;
                                                                 # the shift logic trusts
                                                                 # (chain, resid), not the
                                                                 # real resname

    def site_with_ligand(resname, deprotonate=True, include=True, site_include=True):
        lig = Ligand(index=0, segid="", chain="A", resid=int(target.resid),
                    resname=resname, name="X", element="X", distance=2.0,
                    include=include, deprotonate=deprotonate)
        return MetalSite(index=1, segid="", chain="A", resid=99, resname="ZN",
                         name="ZN", element="ZN", ligands=[lig], include=site_include)

    # CYS/SER/THR/TYR/LYS ligand deprotonation each shift -1 (a new anion);
    # HIS shifts 0 (tautomer choice only, not a real protonation change).
    for resname, shift in (("CYS", -1), ("SER", -1), ("THR", -1), ("TYR", -1),
                           ("LYS", -1), ("HIS", 0)):
        est = RC.estimate_net_charge(u, metal_sites=[site_with_ligand(resname)])
        assert est.net_charge == baseline + shift, (resname, est.net_charge)
    print("metal-ligand deprotonation shifts: CYS/SER/THR/TYR/LYS -1, HIS 0 OK")

    # not included (site or ligand) -> no shift.
    est1 = RC.estimate_net_charge(u, metal_sites=[site_with_ligand("CYS", site_include=False)])
    est2 = RC.estimate_net_charge(u, metal_sites=[site_with_ligand("CYS", include=False)])
    est3 = RC.estimate_net_charge(u, metal_sites=[site_with_ligand("CYS", deprotonate=False)])
    assert est1.net_charge == est2.net_charge == est3.net_charge == baseline
    print("unconfirmed metal-ligand deprotonation leaves net charge unchanged OK")


def test_unaccounted_ligand_and_override():
    u = mda.Universe(D / "1UBQ.pdb")
    baseline = RC.estimate_net_charge(u)

    ligand_u = _universe([(0, 0, 0), (1, 0, 0)], [0, 0], ["LIG"], [500])
    combined = mda.Merge(u.atoms, ligand_u.atoms)

    est_no_override = RC.estimate_net_charge(combined)
    assert est_no_override.net_charge == baseline.net_charge, (
        "an unknown resname must not silently shift net_charge")
    assert any("LIG500" in label for label in est_no_override.unaccounted), \
        est_no_override.unaccounted
    print(f"unknown ligand resname correctly surfaced as unaccounted: "
          f"{est_no_override.unaccounted}")

    est_override = RC.estimate_net_charge(combined, ligand_charges={"LIG": -2})
    assert est_override.net_charge == baseline.net_charge - 2, est_override.net_charge
    assert est_override.unaccounted == []
    print("ligand_charges override correctly folds a known ligand charge into net_charge OK")


def test_terminal_shifts_two_chains():
    # Two separate 2-residue protein "chains" (different chainIDs) -- each
    # chain's first residue is an N-terminus (+1) and last is a C-terminus
    # (-1); a 2-residue chain nets to exactly 0 (one of each), same as a
    # real continuous chain would, but now verifiable on an exact, tiny,
    # fully-controlled structure instead of inferring it from a real one.
    positions = [(0, 0, 0)] * 4
    resindex = [0, 1, 2, 3]
    resnames = ["ALA", "ASP", "GLY", "GLU"]   # chain 1: ALA-ASP, chain 2: GLY-GLU
    resids = [1, 2, 1, 2]
    u = _universe(positions, resindex, resnames, resids, chains=["A", "A", "B", "B"])

    est = RC.estimate_net_charge(u)
    # ASP (-1) + its chain's N-term(+1)/C-term(-1) -> ASP is both the first
    # and last residue of chain A alone? No: chain A = [ALA, ASP] (2
    # residues) -> ALA is N-term(+1 to ALA's own 0 base), ASP is C-term(-1
    # to ASP's own -1 base, giving -2). Chain B = [GLY, GLU] likewise: GLY
    # N-term +1, GLU C-term -1 added to its -1 base -> -2.
    assert est.net_charge == (0 + 1) + (-1 - 1) + (0 + 1) + (-1 - 1), est.net_charge
    print(f"two-chain terminal adjustment: net charge {est.net_charge} "
          f"(ALA N-term +1, ASP C-term -2, GLY N-term +1, GLU C-term -2) OK")


def _solvated_universe(n_waters=40, box=40.0, seed=0):
    rng = np.random.default_rng(seed)
    solute_pos = np.array([[box / 2, box / 2, box / 2]])
    water_o = rng.uniform(0, box, size=(n_waters, 3))
    # push every water at least 1.5 A from the lone solute atom and from
    # each other's oxygen, just so positions are not degenerate -- real
    # geometric realism doesn't matter for exercising place_ions' own logic.
    all_pos = [solute_pos[0]]
    all_resindex = [0]
    resnames = ["LIG"]
    resids = [1]
    names = ["X"]
    for i, o in enumerate(water_o):
        h1 = o + np.array([0.3, 0.0, 0.0])
        h2 = o + np.array([0.0, 0.3, 0.0])
        for pos, name in ((o, "O"), (h1, "H1"), (h2, "H2")):
            all_pos.append(pos)
            all_resindex.append(i + 1)
            names.append(name)
        resnames.append("HOH")
        resids.append(i + 2)
    u = _universe(all_pos, all_resindex, resnames, resids,
                 chains=["A"] * len(all_pos), names=names)
    return u, solute_pos[0], box


def test_place_ions_respects_distances():
    u, solute_pos, box = _solvated_universe(n_waters=60, box=60.0, seed=1)
    result = IP.place_ions(u, count=4, ion_resname="CLA", water_resname="HOH",
                           water_oxygen_name="O", min_solute_distance=10.0,
                           min_ion_distance=8.0, seed=42)
    assert result.ok, result.error
    assert result.n_placed == 4

    new_u = result.universe
    ions = new_u.select_atoms("resname CLA")
    assert ions.n_atoms == 4, ions.n_atoms
    # every original water atom count: n_waters*3 atoms; after replacing 4
    # waters with single-atom ions, we lose 4*2 = 8 atoms total (2 H each).
    assert new_u.atoms.n_atoms == u.atoms.n_atoms - 8, (new_u.atoms.n_atoms, u.atoms.n_atoms)

    solute = new_u.select_atoms("not resname HOH and not resname CLA")
    dists_to_solute = np.linalg.norm(
        ions.positions[:, None, :] - solute.positions[None, :, :], axis=2).min(axis=1)
    assert (dists_to_solute >= 10.0 - 1e-6).all(), dists_to_solute
    pairwise = np.linalg.norm(ions.positions[:, None, :] - ions.positions[None, :, :], axis=2)
    np.fill_diagonal(pairwise, np.inf)
    assert (pairwise >= 8.0 - 1e-6).all(), pairwise.min()
    print(f"place_ions: 4 CLA placed, all >=10A from solute, >=8A apart, "
          f"atom count {u.atoms.n_atoms}->{new_u.atoms.n_atoms} OK")


def test_place_ions_zero_is_noop():
    u, _, _ = _solvated_universe(n_waters=5, box=20.0, seed=2)
    result = IP.place_ions(u, count=0, ion_resname="SOD")
    assert result.ok and result.n_placed == 0
    assert result.universe is u
    print("place_ions(count=0) is a true no-op OK")


def test_place_ions_fails_cleanly_when_box_too_small():
    u, _, _ = _solvated_universe(n_waters=5, box=20.0, seed=3)
    result = IP.place_ions(u, count=50, ion_resname="SOD", min_solute_distance=5.0)
    assert not result.ok
    assert result.error
    print(f"place_ions correctly refuses an impossible request: {result.error!r}")


def main():
    test_real_structure_baseline()
    test_verdict_shifts()
    test_metal_ligand_deprotonation_shift()
    test_unaccounted_ligand_and_override()
    test_terminal_shifts_two_chains()
    test_place_ions_respects_distances()
    test_place_ions_zero_is_noop()
    test_place_ions_fails_cleanly_when_box_too_small()
    print("\nRESIDUE_CHARGE OK")


if __name__ == "__main__":
    main()
