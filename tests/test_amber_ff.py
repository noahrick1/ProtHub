"""Headless tests for the tleap-based AMBER build backend (sub-phase 3b):
protein(+water+simple-ion) structures only -- no ligand parameterization
yet (antechamber/parmchk2 are sub-phase 3c).

Skips gracefully if AmberTools isn't installed. The protonation-rename
integration test additionally skips if PropKa isn't installed. Qt-free.
Run: .venv/bin/python tests/test_amber_ff.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.builds.amberff import backend as BACK
from prothub.builds.amberff import chemistry as CHEM
from prothub.builds.amberff import pool as POOL
from prothub.builds.amberff import resync as RESYNC        # noqa: F401 -- registers "amber" ArtifactKind
from prothub.builds.amberff import validate as AVAL
from prothub.core import artifacts as AK
from prothub.core import commands as C
from prothub.core import disulfides as DIS
from prothub.core import metals as MET
from prothub.core.assembly import Assembly, Component
from prothub.core.history import UndoStack

HAVE_AMBERTOOLS = POOL.ambertools_available()[0]

D = Path(__file__).resolve().parent
SYSTEM_PDB = D / "system.pdb"     # 3PTB: bovine trypsin, 6 real disulfides, Ca2+, BEN ligand


def _load_protein_ca() -> "mda.Universe":
    """3PTB with the BEN ligand stripped -- out of scope until sub-phase 3c
    adds ligand parameterization; the build backend correctly refuses an
    unrecognized residue rather than silently dropping or mis-building it,
    which is exactly what still including BEN here would exercise instead
    of the protein+ion path this sub-phase covers."""
    u = mda.Universe(str(SYSTEM_PDB))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return mda.Merge(u.select_atoms("not resname BEN"))


# ---------------------------------------------------------------------------
# pure unit tests -- no tleap needed
# ---------------------------------------------------------------------------
def test_classify_metal_sites():
    """A confirmed bonded ligand makes a site 'complex' (blocks the AMBER
    target); everything else -- unconfirmed sites, unconfirmed ligands, or
    a confirmed site with no bonded ligand -- is 'simple'."""
    def ligand(bond, include=True):
        return MET.Ligand(index=0, segid="", chain="A", resid=1, resname="HIS",
                          name="NE2", element="N", distance=2.1, bond=bond, include=include)

    simple_site = MET.MetalSite(index=0, segid="", chain="A", resid=10, resname="ZN",
                                name="ZN", element="ZN", ligands=[ligand(bond=False)])
    complex_site = MET.MetalSite(index=1, segid="", chain="A", resid=20, resname="FE",
                                 name="FE", element="FE", ligands=[ligand(bond=True)])
    unconfirmed_bond_site = MET.MetalSite(index=2, segid="", chain="A", resid=30, resname="CA",
                                          name="CA", element="CA",
                                          ligands=[ligand(bond=True, include=False)])
    excluded_site = MET.MetalSite(index=3, segid="", chain="A", resid=40, resname="MG",
                                  name="MG", element="MG", ligands=[ligand(bond=True)],
                                  include=False)

    simple, complex_ = CHEM.classify_metal_sites(
        [simple_site, complex_site, unconfirmed_bond_site, excluded_site])
    assert simple == [simple_site, unconfirmed_bond_site], \
        "an unconfirmed ligand's bond flag must not count toward 'complex'"
    assert complex_ == [complex_site]
    print("classify_metal_sites: simple/complex split correct, "
          "unconfirmed sites and unconfirmed ligand bonds excluded")


def test_verdict_to_amber_resname():
    """Every confirmed CHARMM state maps to its AMBER resname; 'default'
    maps to None (no rename -- ff14SB's own leaprc aliasing decides, same
    as an unconfirmed HIS on the CHARMM side)."""
    class V:
        def __init__(self, state):
            self.state = state

    assert CHEM.verdict_to_amber_resname(V("ASPP")) == "ASH"
    assert CHEM.verdict_to_amber_resname(V("GLUP")) == "GLH"
    assert CHEM.verdict_to_amber_resname(V("LSN")) == "LYN"
    assert CHEM.verdict_to_amber_resname(V("HSP")) == "HIP"
    assert CHEM.verdict_to_amber_resname(V("default")) is None
    print("verdict_to_amber_resname: ASPP/GLUP/LSN/HSP -> ASH/GLH/LYN/HIP, default -> None")


def test_ter_after_resindices():
    """3PTB (minus BEN) needs exactly two TER insertions: after chain A's
    last residue, and after chain B's last residue (immediately before the
    Ca2+ ion, which shares chain B's letter with no TER of its own in the
    source file -- the exact case that produced a real tleap fatal error
    during development, see prothub.builds.amberff.chemistry's module docstring)."""
    u = _load_protein_ca()
    ter_after = CHEM.ter_after_resindices(u)
    residues = list(u.residues)
    labelled = sorted((residues[ri].resname, int(residues[ri].resid),
                       str(residues[ri].atoms.chainIDs[0])) for ri in ter_after)
    assert labelled == [("ASN", 245, "B"), ("GLY", 76, "A")], labelled
    print(f"ter_after_resindices: {labelled}")


def test_disulfide_bond_lines():
    """Bond-line residue positions are 1-based sequential load-order
    position (resindex + 1), not PDB resid -- verified against a live
    tleap run during development (a real 6-disulfide structure, 3PTB)."""
    u = _load_protein_ca()
    pairs = DIS.detect_pairs(u)
    assert len(pairs) == 6, f"expected 6 real disulfides in 3PTB, got {len(pairs)}"
    lines = CHEM.disulfide_bond_lines(u, pairs)
    assert len(lines) == 6
    expected = {"bond x.83.SG x.213.SG", "bond x.101.SG x.117.SG",
               "bond x.185.SG x.286.SG", "bond x.192.SG x.259.SG",
               "bond x.224.SG x.238.SG", "bond x.249.SG x.273.SG"}
    assert set(lines) == expected, (set(lines), expected)
    print(f"disulfide_bond_lines: all 6 positions match the validated reference "
          "(1-based resindex, not PDB resid)")


def main():
    test_classify_metal_sites()
    test_verdict_to_amber_resname()
    test_ter_after_resindices()
    test_disulfide_bond_lines()

    if not HAVE_AMBERTOOLS:
        print("SKIP: AmberTools not found — conda install -c conda-forge ambertools")
        print("\nAMBER FF OK (tleap-dependent tests skipped)")
        return

    test_build_protein_disulfides_ion()
    test_metal_site_blocks_build()
    test_water_alias()
    test_resync()
    test_protonation_renames()

    print("\nAMBER FF OK")


# ---------------------------------------------------------------------------
# tleap-dependent tests
# ---------------------------------------------------------------------------
def test_build_protein_disulfides_ion():
    """End-to-end: 3PTB minus BEN builds a real prmtop/inpcrd with all 6
    disulfides applied, the Ca2+ ion carried through with zero renaming
    (verified directly: AmberTools' atomic_ions.lib already aliases the
    PDB-convention "CA" residue/atom name to its own Ca2+ template), passes
    amberff.validate with no errors, and round-trips through OpenMM without
    a NaN/blown-up minimization."""
    u = _load_protein_ca()
    pairs = DIS.detect_pairs(u)
    assert len(pairs) == 6

    with tempfile.TemporaryDirectory() as tmp:
        out_prmtop = Path(tmp) / "system.prmtop"
        out_inpcrd = Path(tmp) / "system.inpcrd"
        result = BACK.generate_amber(u, out_prmtop, out_inpcrd, disulfide_pairs=pairs)
        assert result.ok, result.error
        assert out_prmtop.exists() and out_inpcrd.exists()
        assert len(result.disulfides_applied) == 6
        assert result.n_atoms > u.atoms.n_atoms, \
            "tleap should have added hydrogens/lone pairs"
        # net charge: trypsin + Ca2+, unneutralized -- a real, expected
        # non-zero integer, not a defect (see amberff.validate's own
        # "near-integer, not near-zero" philosophy)
        assert abs(result.total_charge - round(result.total_charge)) < 1e-2, \
            result.total_charge
        print(f"generate_amber: {u.atoms.n_atoms} -> {result.n_atoms} atoms, "
             f"net charge {result.total_charge:+.3f}, "
             f"{len(result.disulfides_applied)} disulfides applied")

        import parmed
        struct = parmed.load_file(str(out_prmtop))
        sg_bonds = [(b.atom1.residue, b.atom2.residue) for b in struct.bonds
                   if b.atom1.name == "SG" and b.atom2.name == "SG"]
        assert len(sg_bonds) == 6, f"expected 6 SG-SG bonds in the built topology, got {len(sg_bonds)}"
        ca_atoms = [a for a in struct.atoms if a.residue.name == "CA"]
        assert len(ca_atoms) == 1 and ca_atoms[0].type == "Ca2+" and ca_atoms[0].charge == 2.0, \
            "Ca2+ ion must carry through with no rename and its real +2 charge"
        print("structural check: 6/6 SG-SG bonds present, Ca2+ ion correctly typed")

        findings = AVAL.validate_amber(out_prmtop, out_inpcrd, universe=u)
        errors = [f for f in findings if f.severity == "error"]
        assert not errors, [str(f) for f in errors]
        print(f"amberff.validate: {len(findings)} finding(s), 0 errors")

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
        assert math.isfinite(e1_val), f"minimization produced a non-finite energy: {e1}"
        assert e1_val < e0.value_in_unit(unit.kilojoule_per_mole), \
            "minimization should lower the potential energy"
        print(f"OpenMM round-trip: {e0} -> {e1}, finite and lower")


def test_metal_site_blocks_build():
    """A confirmed, bonded ('complex') metal site blocks the AMBER build
    outright, naming the site rather than producing a wrong topology --
    the CHARMM path's own heme-His default is the real-world case this
    covers (MCPB.py, the only real AMBER bonded-metal parameterizer, needs
    Gaussian/GAMESS-US, neither free/open)."""
    u = _load_protein_ca()
    ligand = MET.Ligand(index=0, segid="", chain="A", resid=1, resname="HIS",
                        name="NE2", element="N", distance=2.1, bond=True, include=True)
    complex_site = MET.MetalSite(index=0, segid="", chain="B", resid=480, resname="CA",
                                 name="CA", element="CA", ligands=[ligand])
    with tempfile.TemporaryDirectory() as tmp:
        result = BACK.generate_amber(u, Path(tmp) / "x.prmtop", Path(tmp) / "x.inpcrd",
                                     metal_sites=[complex_site])
    assert not result.ok
    assert "CA" in result.error and "480" in result.error, result.error
    print(f"metal-site gating: build correctly blocked — {result.error!r}")


def test_water_alias():
    """A single crystallographic water (PDB convention 'HOH') needs no
    rename -- verified directly against AmberTools' own leaprc.water.tip3p
    ('HOH = TP3'). Built standalone (no protein) as the smallest possible
    check of this specific alias."""
    pdb_text = (
        "HETATM    1  O   HOH A   1      10.000  10.000  10.000  1.00  0.00           O\n"
        "HETATM    2  H1  HOH A   1      10.957  10.000  10.000  1.00  0.00           H\n"
        "HETATM    3  H2  HOH A   1       9.686  10.921  10.000  1.00  0.00           H\n"
        "END\n")
    with tempfile.TemporaryDirectory() as tmp:
        pdb_path = Path(tmp) / "water.pdb"
        pdb_path.write_text(pdb_text)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(pdb_path))
        out_prmtop, out_inpcrd = Path(tmp) / "water.prmtop", Path(tmp) / "water.inpcrd"
        result = BACK.generate_amber(u, out_prmtop, out_inpcrd)
        assert result.ok, result.error
        assert result.n_atoms == 3, f"TIP3P water is 3 atoms, got {result.n_atoms}"
        assert abs(result.total_charge) < 1e-2, result.total_charge
        import parmed
        struct = parmed.load_file(str(out_prmtop))
        assert {r.name for r in struct.residues} == {"WAT"}, \
            "tleap's own HOH->TP3 alias should name the output residue WAT"
        print(f"water alias: HOH -> WAT with no rename needed, {result.n_atoms} atoms, "
             f"charge {result.total_charge:+.3f}")


def test_resync():
    """component.artifacts["amber"] stays in lockstep with an atom-removing
    edit, through the real Component/UndoStack/prune_command machinery --
    mirrors test_core.py's own PSF-sync regression test, for the "amber"
    kind Phase 0 predicted would need almost no new logic."""
    u = _load_protein_ca()
    with tempfile.TemporaryDirectory() as tmp:
        out_prmtop, out_inpcrd = Path(tmp) / "x.prmtop", Path(tmp) / "x.inpcrd"
        result = BACK.generate_amber(u, out_prmtop, out_inpcrd)
        assert result.ok, result.error

        asm = Assembly()
        stack = UndoStack()
        comp = Component("trypsin_amber", u)
        comp.artifacts["amber"] = AK.Artifact(
            kind="amber", paths={"prmtop": result.prmtop_path, "inpcrd": result.inpcrd_path})
        stack.push(C.AddComponent(asm, comp))

        n_before = comp.n_atoms
        old_artifact = comp.artifacts["amber"]
        drop = comp.universe.select_atoms("resname CA and not protein").indices
        assert drop.size == 1, "expected exactly the one Ca2+ ion"
        keep = C.keep_indices_from_drop(comp, drop)
        stack.push(C.prune_command(asm, comp, keep, "Strip Ca2+"))

        assert comp.n_atoms == n_before - 1
        new_artifact = comp.artifacts.get("amber")
        assert new_artifact is not None, "amber artifact should re-sync, not detach"
        assert new_artifact is not old_artifact
        import parmed
        struct = parmed.load_file(str(new_artifact.paths["prmtop"]),
                                  xyz=str(new_artifact.paths["inpcrd"]))
        assert len(struct.atoms) == comp.n_atoms, "re-synced prmtop atom count mismatch"

        stack.undo()
        assert comp.artifacts["amber"] is old_artifact
        assert comp.n_atoms == n_before
        stack.redo()
        assert comp.n_atoms == n_before - 1
        print(f"amber artifact re-sync on prune: {n_before}->{comp.n_atoms} atoms, "
             "undo/redo restore/reapply correctly")


def test_protonation_renames():
    """A real PropKa scan at an extreme pH forces confirmed non-default
    verdicts; every one of them shows up in the built topology under its
    AMBER resname (ASH/GLH/HIP/LYN), and an unconfirmed HIS is left for
    ff14SB's own default (HIE) -- the real, end-to-end version of
    test_verdict_to_amber_resname's pure translation-table check."""
    from prothub.builds.charmm import protonation as PR
    if not PR.HAVE_PROPKA:
        print("SKIP: PropKa not installed — protonation-rename integration unavailable")
        return

    u = _load_protein_ca()
    scan = PR.predict(u, pH=0.0)
    assert scan.ok, scan.error
    confirmed = [v for v in scan.verdicts if v.state != "default"]
    for v in confirmed:
        v.include = True
    assert confirmed, "expected at least one non-default verdict at pH 0"

    with tempfile.TemporaryDirectory() as tmp:
        out_prmtop, out_inpcrd = Path(tmp) / "x.prmtop", Path(tmp) / "x.inpcrd"
        result = BACK.generate_amber(u, out_prmtop, out_inpcrd, protonation_verdicts=confirmed)
        assert result.ok, result.error
        assert len(result.renames_applied) == len(confirmed)

        import parmed
        struct = parmed.load_file(str(out_prmtop))
        got_names = {r.name for r in struct.residues}
        expected_names = {CHEM.verdict_to_amber_resname(v) for v in confirmed}
        assert expected_names <= got_names, (expected_names, got_names)
        print(f"protonation renames @ pH 0: {len(confirmed)} confirmed verdict(s) "
             f"applied, resnames {sorted(expected_names)} present in the built topology")


if __name__ == "__main__":
    main()
