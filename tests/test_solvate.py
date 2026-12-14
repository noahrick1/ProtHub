"""Headless tests for force-field-independent water-box solvation
(gmx solvate) and charge-neutralizing ionization (prothub.core.residue_charge +
prothub.core.ion_placement) -- no PSF/prmtop needed for either.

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


def test_ionize_already_neutral_needs_no_tool():
    # 1UBQ is net-neutral by confirmed state alone (see
    # test_residue_charge.py) -- 0 ions needed, so this never calls
    # place_ions and needs no external tool at all.
    u = mda.Universe(D / "1UBQ.pdb")
    res = SV.ionize_neutralize(u)
    assert res.ok, res.error
    assert res.n_ions_added == 0
    assert res.charge_before == 0 and res.charge_after == 0
    assert res.universe is u, "a true no-op should hand back the same universe"
    print("ionize on an already-neutral structure: 0 ions, no tool needed, OK")


def test_ionize_refuses_when_no_water_far_enough():
    # 3PTB's own crystallographic waters all sit in the first hydration
    # shell (within a few A of the protein) -- there is nothing far enough
    # from the solute to safely replace with an ion, and this must be
    # reported as a failure, not silently place one somewhere unsafe.
    u = mda.Universe(D / "3PTB.pdb")
    res = SV.ionize_neutralize(u)
    assert not res.ok
    assert res.error
    assert res.charge_before == 8, (
        "3PTB (protein + Ca2+, BEN ligand unaccounted) should estimate net +8", res.charge_before)
    assert any("BEN" in w for w in res.warnings), res.warnings
    print(f"ionize correctly refuses on 3PTB's raw (too-close) crystal waters: {res.error!r}")


def main():
    test_ionize_already_neutral_needs_no_tool()
    test_ionize_refuses_when_no_water_far_enough()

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

    # --- solvate then ionize: 3PTB, net +8 (BEN unaccounted), 8 ions, net 0 ---
    u3 = mda.Universe(D / "3PTB.pdb")
    solv3 = SV.solvate_box(u3, padding=10.0)
    assert solv3.ok, solv3.error

    ion_res = SV.ionize_neutralize(solv3.universe)
    assert ion_res.ok, ion_res.error
    assert ion_res.charge_before == 8, ion_res.charge_before
    assert ion_res.n_ions_added == 8, ion_res.n_ions_added
    assert ion_res.charge_after == 0, ion_res.charge_after
    assert any("BEN" in w for w in ion_res.warnings), ion_res.warnings
    ions = ion_res.universe.select_atoms(f"resname {SV._DEFAULT_ANION}")
    assert ions.n_atoms == 8, ions.n_atoms
    print(f"solvate-then-ionize 3PTB: charge {ion_res.charge_before:+d} -> "
          f"{ion_res.charge_after:+d} (+{ion_res.n_ions_added} {SV._DEFAULT_ANION}) OK")

    print("\nSOLVATE OK")


if __name__ == "__main__":
    main()
