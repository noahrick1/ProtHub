"""Headless tests for the antechamber/parmchk2 ligand-parameterization
pipeline (sub-phase 3c): GAFF2 atom typing, AM1-BCC charges, content-hash
caching, and the full protein+ligand tleap build.

Skips gracefully if AmberTools isn't installed. Qt-free.
Run: .venv/bin/python tests/test_amber_ligand.py
"""
import shutil
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.builds.amberff import backend as BACK
from prothub.builds.amberff import ligand as LIG
from prothub.builds.amberff import pool as POOL
from prothub.builds.amberff import validate as AVAL
from prothub.core import disulfides as DIS
from prothub.core import io_mol2 as IM

HAVE_AMBERTOOLS = POOL.ambertools_available()[0]

D = Path(__file__).resolve().parent
SYSTEM_PDB = D / "system.pdb"     # 3PTB: bovine trypsin, 6 disulfides, Ca2+, BEN ligand


def main():
    test_infer_net_charge_shared()

    if not HAVE_AMBERTOOLS:
        print("SKIP: AmberTools not found — conda install -c conda-forge ambertools")
        print("\nAMBER LIGAND OK (tleap-dependent tests skipped)")
        return

    shutil.rmtree(LIG.LIGAND_CACHE_DIR, ignore_errors=True)
    test_parameterize_ligand()
    test_content_hash_cache()
    test_full_protein_ligand_build()

    print("\nAMBER LIGAND OK")


def test_infer_net_charge_shared():
    """The RDKit charge-inference probe is one function, used by both
    io_mol2.py's own MOL2 writer and docking.py's ligand-PDBQT prep --
    not two independent copies. A complete (H-added) benzamidinium cation
    is correctly perceived as net charge +1 from bare coordinates."""
    if not IM.HAVE_RDKIT:
        print("SKIP: RDKit not installed — infer_net_charge unavailable")
        return
    from rdkit import Chem
    import MDAnalysis as _mda
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = _mda.Universe(str(SYSTEM_PDB))
    with tempfile.TemporaryDirectory() as tmp:
        mol2_path = Path(tmp) / "ben.mol2"
        exp = IM.export_mol2(u, "BEN", mol2_path)
        assert exp.ok, exp.error
        mol = Chem.MolFromMol2File(str(mol2_path), sanitize=False, removeHs=False)
        conf = mol.GetConformer()
        xyz = [f"{mol.GetNumAtoms()}", "BEN"]
        for atom in mol.GetAtoms():
            p = conf.GetAtomPosition(atom.GetIdx())
            xyz.append(f"{atom.GetSymbol()} {p.x:.4f} {p.y:.4f} {p.z:.4f}")
        bare = Chem.MolFromXYZBlock("\n".join(xyz) + "\n")
        result = IM.infer_net_charge(bare)
        assert result is not None and result[0] == 1, result
    print("infer_net_charge: correctly perceives benzamidinium net charge +1 "
         "(shared by io_mol2.py and docking.py, verified via io_mol2's own import)")


def _load_protein_ca():
    u = mda.Universe(str(SYSTEM_PDB))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return mda.Merge(u.select_atoms("not resname BEN"))


def test_parameterize_ligand():
    """A real antechamber/parmchk2 run on benzamidine (BEN): correct
    inferred net charge, real GAFF2 atom types (aromatic ring + the
    delocalized amidinium system), no parmchk2 "ATTN, need revision"
    flags for this well-behaved ligand, and a cold build followed by a
    cache hit that returns the identical cached files."""
    u = mda.Universe(str(SYSTEM_PDB))
    result = LIG.parameterize_ligand(u, "BEN")
    assert result.ok, result.error
    assert result.net_charge == 1, result.net_charge
    assert result.n_atoms == 18, result.n_atoms       # 9 heavy + 9 H
    assert not result.needs_revision, result.needs_revision
    assert not result.cached

    import parmed
    struct = parmed.load_file(str(result.mol2_path))
    types = {a.type for a in struct.atoms}
    placeholder = {"du", "DU"}          # antechamber's own "dummy/unassigned" markers
    assert not (types & placeholder), types
    print(f"parameterize_ligand: BEN -> net charge {result.net_charge:+d}, "
         f"{result.n_atoms} atoms, GAFF2 types {sorted(types)}, "
         f"0 revision flags")

    result2 = LIG.parameterize_ligand(u, "BEN")
    assert result2.cached
    assert result2.mol2_path == result.mol2_path
    assert result2.frcmod_path == result.frcmod_path
    print("cache hit: second call with identical input reuses the cached files")


def test_content_hash_cache():
    """A different net charge is a different cache entry -- the content
    hash includes the charge inputs, not just the ligand's atoms. Uses
    -1 rather than the chemically "obvious" 0 as the alternate charge:
    an electron-count-parity check inside sqm rejects 0 for this
    (H-added) molecule outright (a real, separate finding from
    development -- see amberff/ligand.py's own antechamber invocation),
    so -1 is the smallest override that both differs from the real +1
    and still has a chance of actually running."""
    u = mda.Universe(str(SYSTEM_PDB))
    r1 = LIG.parameterize_ligand(u, "BEN", net_charge=1)
    r2 = LIG.parameterize_ligand(u, "BEN", net_charge=-1)
    assert r1.ok and r2.ok, (r1.error, r2.error)
    assert r1.mol2_path != r2.mol2_path, \
        "different net charges must not collide on the same cache entry"
    print(f"content-hash cache: net_charge=1 and net_charge=-1 land in "
         f"distinct cache entries ({r1.mol2_path.parent.name} != "
         f"{r2.mol2_path.parent.name})")


def test_full_protein_ligand_build():
    """End-to-end: 3PTB's full complex (protein, 6 disulfides, Ca2+, and
    the parameterized BEN ligand) builds through tleap as one combined
    unit -- a bare loadmol2-loaded ligand unit is not itself searchable by
    loadpdb, so the real backend strips the ligand out of the PDB tleap
    parses, loads it separately, and combines the two units before
    saveamberparm (see amberff/backend.py's module docstring). Passes
    amberff.validate with no errors and round-trips through OpenMM."""
    u = mda.Universe(str(SYSTEM_PDB))
    pairs = DIS.detect_pairs(u)
    assert len(pairs) == 6

    lig_result = LIG.parameterize_ligand(u, "BEN")
    assert lig_result.ok, lig_result.error

    with tempfile.TemporaryDirectory() as tmp:
        out_prmtop, out_inpcrd = Path(tmp) / "full.prmtop", Path(tmp) / "full.inpcrd"
        result = BACK.generate_amber(u, out_prmtop, out_inpcrd,
                                     disulfide_pairs=pairs, ligands=[lig_result])
        assert result.ok, result.error
        assert not result.unmatched, result.unmatched
        assert len(result.disulfides_applied) == 6
        print(f"generate_amber (protein+ligand): {result.n_atoms} atoms, "
             f"net charge {result.total_charge:+.3f}")

        import parmed
        struct = parmed.load_file(str(out_prmtop))
        ben_atoms = [a for a in struct.atoms if a.residue.name == "BEN"]
        assert len(ben_atoms) == 18, len(ben_atoms)
        sg_bonds = [1 for b in struct.bonds if b.atom1.name == "SG" and b.atom2.name == "SG"]
        assert len(sg_bonds) == 6, len(sg_bonds)
        ca_atoms = [a for a in struct.atoms if a.residue.name == "CA"]
        assert len(ca_atoms) == 1 and ca_atoms[0].type == "Ca2+"
        print("structural check: 18 BEN atoms, 6/6 SG-SG bonds, Ca2+ correctly typed "
             "-- all present in the same combined topology")

        findings = AVAL.validate_amber(out_prmtop, out_inpcrd, universe=u)
        errors = [f for f in findings if f.severity == "error"]
        assert not errors, [str(f) for f in errors]
        print(f"amberff.validate: {len(findings)} finding(s), 0 errors "
             "(net-charge tolerance loosened for real GAFF2 charge-rounding noise "
             "-- see validate.py's own comment)")

        import openmm
        from openmm import app, unit
        prmtop = app.AmberPrmtopFile(str(out_prmtop))
        inpcrd = app.AmberInpcrdFile(str(out_inpcrd))
        system = prmtop.createSystem(nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
        integrator = openmm.LangevinMiddleIntegrator(
            300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
        sim = app.Simulation(prmtop.topology, system, integrator)
        sim.context.setPositions(inpcrd.positions)
        e0 = sim.context.getState(getEnergy=True).getPotentialEnergy()
        sim.minimizeEnergy(maxIterations=100)
        e1 = sim.context.getState(getEnergy=True).getPotentialEnergy()
        import math
        e1_val = e1.value_in_unit(unit.kilojoule_per_mole)
        assert math.isfinite(e1_val)
        assert e1_val < e0.value_in_unit(unit.kilojoule_per_mole)
        print(f"OpenMM round-trip (protein+ligand): {e0} -> {e1}, finite and lower")


if __name__ == "__main__":
    main()
