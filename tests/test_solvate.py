"""Headless tests for force-field-independent water-box solvation
(gmx solvate) and charge-neutralizing ionization (a topology's net charge +
prothub.core.ion_placement).

The "already neutral, 0 ions needed" ionize path needs no external tool at
all (it never calls place_ions) and always runs. Everything that actually
calls gmx solvate skips gracefully if gmx isn't installed.

Run: .venv/bin/python tests/test_solvate.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core import solvate as SV

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def test_neutralize_already_neutral_needs_no_tool():
    u = mda.Universe(D / "1UBQ.pdb")
    res = SV.neutralize(u, 0.0)
    assert res.ok, res.error
    assert res.n_ions_added == 0
    assert res.universe is u, "a true no-op should hand back the same universe"
    # an integer-within-rounding charge from a topology is still neutral
    assert SV.neutralize(u, 0.0004).n_ions_added == 0
    print("neutralize on a net-neutral topology: 0 ions, no tool needed, OK")


def test_topology_charge_reads_the_loaded_topology():
    import numpy as np
    u = mda.Universe(D / "1UBQ.pdb")
    assert SV.topology_charge(u) is None, "a plain PDB carries no charges"
    u.add_TopologyAttr("charges", np.full(u.atoms.n_atoms, 0.5))
    assert abs(SV.topology_charge(u) - 0.5 * u.atoms.n_atoms) < 1e-6
    print("topology_charge: None without charges, the per-atom sum with them OK")


def test_neutralize_refuses_when_no_water_far_enough():
    # 3PTB's own crystallographic waters all sit in the first hydration
    # shell -- nothing is far enough from the solute to replace with an ion,
    # and that must be a reported failure, not an ion in the wrong place.
    u = mda.Universe(D / "3PTB.pdb")
    res = SV.neutralize(u, 8.0)
    assert not res.ok
    assert res.error
    assert res.charge_before == 8.0
    print(f"neutralize correctly refuses on 3PTB's raw (too-close) crystal waters: {res.error!r}")


def test_neutralize_needs_water():
    res = SV.neutralize(_no_water_universe(), -2.0)
    assert not res.ok and "solvate first" in res.error, res.error
    print("neutralize with no water: asks to solvate first OK")


def _no_water_universe():
    import numpy as np
    u = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    u.add_TopologyAttr("name", ["CA", "CA"])
    u.add_TopologyAttr("resname", ["ALA", "ALA"])
    u.add_TopologyAttr("resid", [1, 2])
    u.atoms.positions = np.array([[0.0, 0, 0], [3.8, 0, 0]])
    return u


def test_water_naming_and_ion_names_follow_the_topology():
    import numpy as np
    def box(resname, oxygen, n=60, size=60.0):
        rng = np.random.default_rng(3)
        atoms = [("CA", "ALA", (size / 2,) * 3)]
        for i in range(n):
            o = rng.uniform(0, size, 3)
            atoms += [(oxygen, resname, o), ("H1", resname, o + (0.3, 0, 0)),
                      ("H2", resname, o + (0, 0.3, 0))]
        resindex = [0] + [1 + i // 3 for i in range(3 * n)]
        u = mda.Universe.empty(len(atoms), n_residues=n + 1, atom_resindex=resindex,
                               trajectory=True)
        u.add_TopologyAttr("name", [a[0] for a in atoms])
        u.add_TopologyAttr("resname", ["ALA"] + [resname] * n)
        u.add_TopologyAttr("resid", list(range(1, n + 2)))
        u.atoms.positions = np.array([a[2] for a in atoms], dtype=float)
        return u

    assert SV.find_water_naming(box("TIP3", "OH2")) == ("TIP3", "OH2")
    assert SV.find_water_naming(box("WAT", "O")) == ("WAT", "O")
    assert SV.find_water_naming(box("HOH", "O")) == ("HOH", "O")

    psf_like = box("TIP3", "OH2")
    res = SV.neutralize(psf_like, +3.0, target="charmm")
    assert res.ok and res.n_ions_added == 3 and abs(res.charge_after) < 1e-9, (res.error, res.charge_after)
    assert res.universe.select_atoms("resname CLA").n_atoms == 3
    res = SV.neutralize(box("WAT", "O"), -2.0, target="amber")
    assert res.ok and res.universe.select_atoms("resname NA").n_atoms == 2, res.error
    res = SV.neutralize(box("WAT", "O"), +2.0, target="amber")
    assert res.universe.select_atoms("resname CL").n_atoms == 2
    # a divalent cation neutralises two units of charge per ion
    res = SV.neutralize(box("TIP3", "OH2"), -4.0, cation="MG")
    assert res.ok and res.n_ions_added == 2 and abs(res.charge_after) < 1e-9, res
    res = SV.neutralize(box("TIP3", "OH2"), +2.4)
    assert res.ok and any("leaves" in w for w in res.warnings), res.warnings
    print("neutralize: TIP3/WAT/HOH water found, CHARMM vs AMBER ion names, valence, "
          "fractional-charge warning OK")


def _synthetic_bilayer(rotate_x_deg=0.0):
    """200 POPC-named lipids on a 10x10 grid per leaflet (8.5 A spacing, P at
    +/-19 A, 18-atom tails running to the midplane) around a ring of ALA
    residues standing in for a channel, with the lipids cleared around it."""
    import numpy as np
    spacing, n, tail = 8.5, 10, 18
    atoms, resnames, resids = [], [], []
    rid = 0
    for leaflet in (+1, -1):
        for i in range(n):
            for j in range(n):
                x, y = (i - (n - 1) / 2) * spacing, (j - (n - 1) / 2) * spacing
                if np.hypot(x, y) < 13.0:
                    continue
                rid += 1
                atoms.append(("P", (x, y, leaflet * 19.0), rid, "POPC"))
                for k in range(tail):
                    atoms.append((f"C{k + 1}", (x, y, leaflet * (17.0 - k)), rid, "POPC"))
    for layer, z in enumerate(np.arange(-12.0, 13.0, 4.0)):
        for m in range(8):
            ang = 2 * np.pi * m / 8
            rid += 1
            for name, dr in (("N", 0.0), ("CA", 0.3), ("C", 0.6), ("O", 0.9), ("CB", 1.2)):
                r = 5.0 + dr
                atoms.append((name, (r * np.cos(ang), r * np.sin(ang), z), rid, "ALA"))
    pos = np.array([a[1] for a in atoms], dtype=float)
    if rotate_x_deg:
        t = np.radians(rotate_x_deg)
        rot = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
        pos = pos @ rot.T
    resids_arr = np.array([a[2] for a in atoms])
    _, first = np.unique(resids_arr, return_index=True)
    res_of_atom = np.searchsorted(resids_arr[np.sort(first)], resids_arr)
    n_res = int(res_of_atom.max()) + 1
    u = mda.Universe.empty(len(atoms), n_residues=n_res, atom_resindex=res_of_atom,
                           trajectory=True)
    u.add_TopologyAttr("name", [a[0] for a in atoms])
    u.add_TopologyAttr("resname", [atoms[list(res_of_atom).index(r)][3] for r in range(n_res)])
    u.add_TopologyAttr("resid", list(range(1, n_res + 1)))
    u.atoms.positions = pos
    return u


def test_membrane_detection():
    import numpy as np
    u = _synthetic_bilayer()
    layout = SV.detect_membrane(u)
    assert layout is not None
    assert layout.n_lipids == 2 * (100 - sum(
        1 for i in range(10) for j in range(10)
        if np.hypot((i - 4.5) * 8.5, (j - 4.5) * 8.5) < 13.0)), layout.n_lipids
    assert abs(layout.normal[2]) > 0.99, layout.normal
    assert abs(layout.half_core - (19.0 - SV._DEFAULT_CORE_MARGIN)) < 1.0, layout.half_core
    assert layout.box_source == "estimated"
    assert abs(layout.box_xy[0] - 85.0) < 3.0 and abs(layout.box_xy[1] - 85.0) < 3.0, layout.box_xy

    tilted = SV.detect_membrane(_synthetic_bilayer(rotate_x_deg=90.0))
    assert tilted is not None and abs(tilted.normal[1]) > 0.99, tilted.normal
    assert abs(tilted.box_xy[0] - 85.0) < 3.0 and abs(tilted.box_xy[1] - 85.0) < 3.0, tilted.box_xy

    assert SV.detect_membrane(mda.Universe(D / "1UBQ.pdb")) is None
    assert not SV.solvate_membrane(mda.Universe(D / "1UBQ.pdb")).ok
    print("membrane detection: lipids, normal, core, box (also rotated); none for a soluble protein OK")


def test_membrane_solvation():
    import numpy as np
    from scipy.spatial import cKDTree
    from prothub.core import ion_placement as IP

    layer = 15.0
    for rot in (0.0, 90.0):
        u = _synthetic_bilayer(rotate_x_deg=rot)
        res = SV.solvate_membrane(u, water_layer=layer)
        assert res.ok, res.error
        v = res.universe
        assert abs(res.box_dims[0] - 85.0) < 3.0 and abs(res.box_dims[1] - 85.0) < 3.0, res.box_dims
        # z = outermost solute atoms (+/-19 A P planes, 17 A + a little for tails) + layer each side
        assert abs(res.box_dims[2] - (2 * 19.0 + 2 * layer)) < 3.0, res.box_dims
        assert np.allclose(v.dimensions, [*res.box_dims, 90, 90, 90], atol=0.2), v.dimensions

        layout = SV.detect_membrane(v)
        assert abs(layout.normal[2]) > 0.99, ("result is rotated onto Z", layout.normal)
        assert res.n_waters_added > 0 and res.n_core_waters_removed > 0, (
            res.n_waters_added, res.n_core_waters_removed)
        assert any("estimated" in w for w in res.warnings), res.warnings

        ow = v.select_atoms("resname HOH and name O").positions
        in_core = np.abs(ow[:, 2] - layout.center[2]) < layout.half_core
        assert (ow[:, 2] > layout.center[2] + layout.half_core).any()
        assert (ow[:, 2] < layout.center[2] - layout.half_core).any(), "water on both sides"
        # whatever stays inside the core must line the protein ring, never sit among tails
        if in_core.any():
            lining = v.select_atoms("resname ALA").positions
            assert cKDTree(lining).query(ow[in_core])[0].max() <= SV._CAVITY_LINING + 1e-6
        lip = SV.lipid_atoms(v).positions
        assert cKDTree(lip).query(ow[in_core])[0].min() >= SV._LIPID_CLEARANCE - 1e-6 if in_core.any() else True

        ions = IP.place_ions(v, 4, "SOD", seed=1)
        assert ions.ok, ions.error
        sod = ions.universe.select_atoms("resname SOD").positions
        assert (np.abs(sod[:, 2] - layout.center[2]) > layout.half_core).all(), (
            "ions must land in the water layers, never in the bilayer core")
        print(f"membrane solvation (rotated {rot:g} deg): box {res.box_dims}, "
              f"+{res.n_waters_added} waters, {res.n_core_waters_removed} dropped from the core, "
              f"{int(in_core.sum())} cavity waters kept, ions outside the core OK")

    # no-lipid input keeps the old padded behaviour untouched
    assert SV.solvate_box(mda.Universe(D / "1UBQ.pdb"), padding=5.0).ok


def main():
    test_neutralize_already_neutral_needs_no_tool()
    test_topology_charge_reads_the_loaded_topology()
    test_neutralize_refuses_when_no_water_far_enough()
    test_neutralize_needs_water()
    test_water_naming_and_ion_names_follow_the_topology()
    test_membrane_detection()

    if SV.find_gmx() is None:
        print("SKIP: gmx not found — solvate/ionize-after-solvate unverified")
        print("SOLVATE OK (skipped)")
        return

    # --- solvate: 1UBQ, exact atom-count arithmetic, positive box ---
    u = mda.Universe(D / "1UBQ.pdb")
    n_before = u.atoms.n_atoms
    res = SV.solvate_box(u, padding=6.0)
    assert res.ok, res.error
    assert res.n_waters_added > 0, "expected at least one water to fit"
    assert res.n_atoms == n_before + 3 * res.n_waters_added, (
        res.n_atoms, n_before, res.n_waters_added)
    assert all(d > 0 for d in res.box_dims), res.box_dims
    water = res.universe.select_atoms("resname HOH")
    assert len(water.residues) >= res.n_waters_added
    assert set(water.names) <= {"O", "H1", "H2"}, (
        "added water should be renamed to this project's O/H1/H2 convention, "
        f"not left as gmx's own OW/HW1/HW2: {sorted(set(water.names))}")
    print(f"solvate 1UBQ: +{res.n_waters_added} waters ({n_before} -> {res.n_atoms} atoms), "
          f"box {res.box_dims} OK")

    # --- solvate then neutralize: 3PTB's +8 net charge (the charge a built
    # topology would report) is cancelled by 8 CLA ---
    u3 = mda.Universe(D / "3PTB.pdb")
    solv3 = SV.solvate_box(u3, padding=10.0)
    assert solv3.ok, solv3.error

    ion_res = SV.neutralize(solv3.universe, 8.0)
    assert ion_res.ok, ion_res.error
    assert ion_res.n_ions_added == 8, ion_res.n_ions_added
    assert abs(ion_res.charge_after) < 1e-9, ion_res.charge_after
    ions = ion_res.universe.select_atoms(f"resname {SV._DEFAULT_ANION}")
    assert ions.n_atoms == 8, ions.n_atoms
    print(f"solvate-then-neutralize 3PTB: charge {ion_res.charge_before:+.0f} -> "
          f"{ion_res.charge_after:+.0f} (+{ion_res.n_ions_added} {SV._DEFAULT_ANION}) OK")

    test_membrane_solvation()

    print("\nSOLVATE OK")


if __name__ == "__main__":
    main()
