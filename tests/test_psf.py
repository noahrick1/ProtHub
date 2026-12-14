"""Headless test for PSF generation (via VMD autopsf/psfgen).

Skips gracefully if VMD isn't installed. Qt-free.
Run: .venv/bin/python tests/test_psf.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda
import numpy as np

from prothub.core.assembly import Assembly
from prothub.builds.charmm import psfbuilder as PB
from prothub.builds.charmm import toppar as TP

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _renumber_icodes_unit_test():
    """Qt/VMD-free unit test of _renumber_insertion_codes's pure logic:
    residue order 183, "184A", 184, 185 (icode residue placed *before* the
    bare-numbered one it collides with, as in real chymotrypsin numbering —
    see 3PTB) must become 183, 184, 185, 186 with nothing added or removed."""
    u = mda.Universe.empty(4, n_residues=4, atom_resindex=[0, 1, 2, 3], trajectory=True)
    u.add_TopologyAttr("names", ["CA"] * 4)
    u.add_TopologyAttr("resnames", ["ALA", "GLY", "TYR", "LEU"])
    u.add_TopologyAttr("resids", [183, 184, 184, 185])
    u.add_TopologyAttr("icodes", ["", "A", "", ""])
    u.add_TopologyAttr("chainIDs", ["A"] * 4)
    u.atoms.positions = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]]

    u2, warnings_out, resid_map = PB._renumber_insertion_codes(u)
    assert u2 is not u, "renumbering should return a copy, not mutate in place"
    assert list(u.residues.resids) == [183, 184, 184, 185], "original must be untouched"
    assert list(u2.residues.resids) == [183, 184, 185, 186], (
        "expected 184A -> 184, then 184/185 shifted by one", list(u2.residues.resids))
    assert len(warnings_out) == 1 and "184A" in warnings_out[0]

    # no insertion codes at all -> unchanged, no copy, no warnings
    u3 = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    u3.add_TopologyAttr("names", ["CA", "CA"])
    u3.add_TopologyAttr("resnames", ["ALA", "GLY"])
    u3.add_TopologyAttr("resids", [1, 2])
    u3.add_TopologyAttr("icodes", ["", ""])
    u3.atoms.positions = [[0, 0, 0], [1, 0, 0]]
    u3_out, warnings3, map3 = PB._renumber_insertion_codes(u3)
    assert u3_out is u3 and warnings3 == [], "no icodes present -> returned unchanged"
    print("insertion-code renumbering unit test OK (184A/184/185 -> 184/185/186)")


def _ion_alias_unit_test():
    """Qt/VMD-free unit test of _alias_ion_names. autopsf keys its sodium and
    chloride aliases on INA/ICL, a convention the wwPDB never used, so a
    deposited structure's NA/CL reach psfgen unrenamed and abort the build
    with "unknown residue type" (4EIY)."""
    u = mda.Universe.empty(6, n_residues=4, atom_resindex=[0, 1, 2, 3, 3, 3],
                           trajectory=True)
    u.add_TopologyAttr("names", ["CA", "NA", "CL", "C1", "C2", "C3"])
    u.add_TopologyAttr("resnames", ["ALA", "NA", "CL", "CL"])
    u.add_TopologyAttr("resids", [1, 2, 3, 4])
    u.atoms.positions = [[i, 0, 0] for i in range(6)]

    u2, warns = PB._alias_ion_names(u)
    assert u2 is not u, "renaming should return a copy, not mutate in place"
    assert list(u.residues.resnames) == ["ALA", "NA", "CL", "CL"], "original must be untouched"
    # the 3-atom residue merely sharing the name CL is not an ion, so it stays
    assert list(u2.residues.resnames) == ["ALA", "SOD", "CLA", "CL"], list(u2.residues.resnames)
    # the atom name has to move with the residue: CHARMM names a monatomic
    # ion's single atom after its residue, so renaming only the residue builds
    # the right topology and then fails to place its one atom
    assert list(u2.atoms.names) == ["CA", "SOD", "CLA", "C1", "C2", "C3"], list(u2.atoms.names)
    assert len(warns) == 2, warns

    # an AtomGroup indexes into its own residues, not the parent universe's --
    # residue.ix is a universe-wide index that lands on an unrelated residue,
    # and AtomGroup.copy() shares the caller's universe rather than detaching
    ag = u.select_atoms("not resname ALA")
    ag2, _ = PB._alias_ion_names(ag)
    assert list(ag2.residues.resnames) == ["SOD", "CLA", "CL"], list(ag2.residues.resnames)
    assert list(u.residues.resnames) == ["ALA", "NA", "CL", "CL"], \
        "an AtomGroup caller's own universe must not be edited"

    # nothing to rename -> returned unchanged, no copy
    plain = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    plain.add_TopologyAttr("names", ["CA"])
    plain.add_TopologyAttr("resnames", ["ALA"])
    plain.add_TopologyAttr("resids", [1])
    plain.atoms.positions = [[0, 0, 0]]
    out, warns_none = PB._alias_ion_names(plain)
    assert out is plain and warns_none == [], "nothing to rename -> unchanged"
    print("ion alias unit test OK (NA->SOD, CL->CLA, atom names moved with them)")


def _negative_resid_unit_test():
    """MDAnalysis' PSF parser puts the residue number through lib.util.atoi,
    which returns 0 for anything not starting with a digit -- so every negative
    residue number in a PSF loads as 0. Deposited structures number
    expression-tag residues below 1 (4EIY opens GLY -1, ALA 0), and flattening
    the first onto the second gives one number carrying two residue names:
    enough to fail a Meeko receptor build outright, and to misreport every
    residue downstream. io_pdb recovers the numbers from the PSF text, which
    always held them."""
    import os

    from MDAnalysis.lib.util import atoi

    from prothub.core import io_pdb as IO
    assert atoi("-1") == 0, "if this ever returns -1, the workaround can go"

    psf_text = (
        "PSF\n\n"
        "       1 !NTITLE\n REMARKS test\n\n"
        "       3 !NATOM\n"
        "       1 SEG      -1       GLY      N    NH3   -0.30  14.0070  0\n"
        "       2 SEG      -1       GLY      CA   CT2    0.00  12.0110  0\n"
        "       3 SEG      0        ALA      N    NH1   -0.47  14.0070  0\n")
    fd, path = tempfile.mkstemp(suffix=".psf")
    os.close(fd)
    Path(path).write_text(psf_text)
    try:
        # A universe in the state the parser leaves behind: the residues are
        # grouped correctly (squashing keys on resname too), only mislabelled.
        u = mda.Universe.empty(3, n_residues=2, atom_resindex=[0, 0, 1],
                               trajectory=True)
        u.add_TopologyAttr("names", ["N", "CA", "N"])
        u.add_TopologyAttr("resnames", ["GLY", "ALA"])
        u.add_TopologyAttr("resids", [0, 0])
        u.atoms.positions = [[0, 0, 0], [1, 0, 0], [2, 0, 0]]

        changed = IO._restore_negative_resids(u, path)
        assert changed == 1, changed
        assert list(u.residues.resids) == [-1, 0], list(u.residues.resids)
        assert len({(r.resname, r.resid) for r in u.residues}) == 2, (
            "the two residues must stop sharing a number")

        # A PSF whose numbers are already fine must not be touched at all.
        clean = Path(path).read_text().replace("-1  ", " 5  ")
        Path(path).write_text(clean)
        u2 = mda.Universe.empty(3, n_residues=2, atom_resindex=[0, 0, 1],
                                trajectory=True)
        u2.add_TopologyAttr("resids", [5, 0])
        assert IO._restore_negative_resids(u2, path) == 0
    finally:
        os.unlink(path)
    print("negative-resid recovery OK (PSF -1 survives MDAnalysis' atoi)")


def main():
    _renumber_icodes_unit_test()
    _ion_alias_unit_test()
    _negative_resid_unit_test()

    if PB.find_vmd() is None:
        print("SKIP: VMD not found — PSF generation unavailable")
        print("M7 PSF OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())

    # protein + crystallographic waters -> valid CHARMM36 PSF
    asm = Assembly(); c = asm.load(D / "1UBQ.pdb")
    orig_positions = c.universe.atoms.positions.copy()
    r = PB.generate_psf(c.universe, td / "ubq.psf")
    assert r.ok, f"PSF generation failed: {r.error}"
    assert r.n_atoms > 660, "hydrogens should have been added"
    assert (td / "ubq.psf").exists() and (td / "ubq.pdb").exists()
    print(f"1UBQ -> PSF ok: {r.n_atoms} atoms, charge {r.total_charge:+.2f}")

    # the produced PSF is a real CHARMM topology
    u = mda.Universe(str(td / "ubq.psf"))
    assert len(u.bonds) > 1000 and hasattr(u.atoms, "charges")
    assert set(u.atoms.types[:3]) - {"", None}, "atoms should have CHARMM types"
    print(f"  PSF valid: {len(u.bonds)} bonds, {len(u.angles)} angles")

    # generate_psf must not mutate the caller's universe...
    assert np.allclose(c.universe.atoms.positions, orig_positions), (
        "generate_psf must not mutate the input universe's coordinates")
    # ...and PSF generation must preserve the input's coordinate frame (it
    # used to force-center every structure at the origin for the NAMD
    # engine's cellOrigin=(0,0,0) default; that's now the Transform tab's
    # "Center at origin" button's job on demand, not something Generate PSF
    # does silently -- see prothub.builds.charmm.psfbuilder.generate_psf).
    in_center = (orig_positions.max(axis=0) + orig_positions.min(axis=0)) / 2
    u_coords = mda.Universe(str(td / "ubq.psf"), str(td / "ubq.pdb"))
    out_center = (u_coords.atoms.positions.max(axis=0) + u_coords.atoms.positions.min(axis=0)) / 2
    assert np.max(np.abs(out_center - in_center)) < 2.0, (
        "Generate PSF should preserve the input's coordinate frame, not "
        "recenter it", in_center, out_center)
    print(f"  output preserves input's coordinate frame: bbox midpoint "
          f"{out_center.round(2).tolist()} (input: {in_center.round(2).tolist()})")

    # --- beta/occupancy columns (real crystallographic B-factors, and the
    # FEP alchemical/restraint/pressure-exclusion flags in selections.py's
    # _SCALAR_COLUMNS) must survive psfgen -- it only round-trips
    # coordinates, so without explicit restoration these silently reset to
    # whatever autopsf's own writepdb defaults to. Loaded back the same way
    # the app itself does (io_pdb.load_psf_pdb_universe), not a bare
    # mda.Universe(psf, pdb) -- the PSF topology parser has no notion of
    # beta/occupancy at all, so that loader is what actually promotes them
    # from raw per-frame timestep data into real atom attributes. ---
    from prothub.core import io_pdb as IO
    asm3b = Assembly(); c3b = asm3b.load(D / "1UBQ.pdb")
    u3b = c3b.universe
    flagged = u3b.select_atoms("resid 1-5 and name CA")
    assert flagged.n_atoms == 5
    flagged.tempfactors = 42.0     # a user-set FEP flag value, distinct from
    flagged.occupancies = 0.5      # any real crystallographic B-factor/occupancy
    r_beta = PB.generate_psf(u3b, td / "ubq_beta.psf")
    assert r_beta.ok, f"PSF generation failed: {r_beta.error}"
    u_beta = IO.load_psf_pdb_universe(td / "ubq_beta.psf", td / "ubq_beta.pdb")
    assert u_beta is not None
    got = u_beta.select_atoms("resid 1-5 and name CA")
    assert got.n_atoms == 5
    assert np.allclose(got.tempfactors, 42.0), (
        "beta values set before psfgen should survive it", got.tempfactors)
    assert np.allclose(got.occupancies, 0.5), (
        "occupancy values set before psfgen should survive it", got.occupancies)
    # an atom the user never touched should keep its real, original
    # crystallographic B-factor/occupancy, not get zeroed by psfgen either
    untouched_before = u3b.select_atoms("resid 10 and name CA")
    untouched_after = u_beta.select_atoms("resid 10 and name CA")
    assert untouched_after.n_atoms == 1
    assert abs(float(untouched_after.tempfactors[0]) - float(untouched_before.tempfactors[0])) < 1e-3, (
        "an untouched atom's original beta should also survive psfgen")
    print(f"  beta/occupancy columns survive psfgen: flagged CA atoms keep "
          f"beta=42.0/occ=0.5, untouched atoms keep their original B-factor")

    # benzamidine now has a user-imported CGenFF topology (BEN.str), so the full
    # 3PTB (protein + Ca + BEN) builds cleanly and BEN is no longer unmatched
    asm2 = Assembly(); c2 = asm2.load(D / "3PTB.pdb")
    r2 = PB.generate_psf(c2.universe, td / "trp.psf")
    assert r2.ok, f"PSF generation failed: {r2.error}"
    assert "BEN" not in r2.unmatched
    u2 = mda.Universe(str(td / "trp.psf"))
    ben = u2.select_atoms("resname BEN")
    assert ben.n_atoms == 18, f"benzamidine (CGenFF) should have 18 atoms, got {ben.n_atoms}"
    print(f"  benzamidine parameterised via CGenFF import: {ben.n_atoms} atoms")

    # an unparameterised ligand is still reported, not silently dropped
    asm2b = Assembly(); c2b = asm2b.load(D / "3PTB.pdb")
    fake = c2b.universe.select_atoms("resname BEN")
    fake.residues.resnames = "ZZZ"  # not in the topology pool
    r2b = PB.generate_psf(c2b.universe, td / "trp_fake.psf")
    assert not r2b.ok and "ZZZ" in r2b.unmatched, "unrecognised ligand should be flagged"
    print(f"  unparameterised ligand flagged: unmatched={r2b.unmatched}")

    # --- PDB insertion codes (3PTB's chymotrypsin-family numbering: residue
    # 184, then an *inserted* extra residue "184A", then 185 continues as
    # normal) must not corrupt the residues they collide with. psfgen keys
    # residues by (segid, resid) alone, with no concept of the insertion-code
    # letter, so "184" and "184A" collide from its point of view and (before
    # the fix) silently lost their sidechains rather than erroring cleanly ---
    assert any(ic for ic in c2.universe.residues.icodes), (
        "test assumes 3PTB has insertion-coded residues (184A/188A/221A)")
    before_res = {(int(r.resid), r.resname) for r in c2.universe.residues
                 if r.resname not in ("HOH", "TIP3")}
    assert r2.warnings and any("insertion code" in w for w in r2.warnings), (
        "insertion codes should be flagged as a warning", r2.warnings)
    after_res = {(int(r.resid), r.resname) for r in u2.residues
                if r.resname not in ("HOH", "TIP3")}
    assert len(after_res) == len(before_res), (
        "no residue should be gained or lost by renumbering",
        len(before_res), len(after_res))
    tyr = u2.select_atoms("resname TYR and resid 185")   # was 184, collided with 184A
    lys = u2.select_atoms("resname LYS and resid 190")   # was 188, collided with 188A
    gln = u2.select_atoms("resname GLN and resid 224")   # was 221, collided with 221A
    assert tyr.n_atoms == 21, f"TYR sidechain lost to the insertion-code collision: {tyr.n_atoms}"
    assert lys.n_atoms == 22, f"LYS sidechain lost to the insertion-code collision: {lys.n_atoms}"
    assert gln.n_atoms == 17, f"GLN sidechain lost to the insertion-code collision: {gln.n_atoms}"
    print(f"  insertion codes (184A/188A/221A) renumbered, no residues lost "
          f"({len(before_res)} -> {len(after_res)}); full sidechains present")

    # --- metal coordination: the Ca site in trypsin gets patched into the PSF ---
    from prothub.core import metals as MET
    from prothub.builds.charmm import patches as PA
    strip = c2.universe.select_atoms("protein or resname CA or resname HOH")
    sp = td / "3ptb_ca.pdb"; strip.write(str(sp))
    cu = mda.Universe(str(sp))
    sites = MET.detect_sites(cu)
    assert sites and sites[0].element == "CA", "Ca site not detected"
    # detect_sites() defaults every non-heme-His ligand unbonded now (CHARMM36
    # has no generic bonded parameters for a metal-donor bond -- see
    # prothub.core.metals' module docstring); opt all of Ca's ligands in here to
    # exercise the "user has confirmed matching parameters" path end-to-end.
    for L in sites[0].ligands:
        L.bond = True
    ps = PA.build_patches(sites)
    r3 = PB.generate_psf(cu, td / "3ptb_ca.psf", patches=ps)
    assert r3.ok, f"metal PSF failed: {r3.error}"
    assert r3.patches_applied, "no metal patch was applied"
    up = mda.Universe(str(td / "3ptb_ca.psf"))
    ca = up.select_atoms("resname CAL")
    assert ca.n_atoms == 1, "calcium missing/renamed unexpectedly"
    idx = ca.atoms[0].index
    ca_bonds = [b for b in up.bonds if idx in (b.atoms[0].index, b.atoms[1].index)]
    assert len(ca_bonds) == 6, f"expected 6 Ca coordination bonds, got {len(ca_bonds)}"
    print(f"  metal patch: Ca coordinated by {len(ca_bonds)} ligands in the PSF "
          f"({', '.join(r3.patches_applied)})")

    # --- disulfides: autopsf already auto-patches these on its own (verified
    # separately); manage_disulfides=True lets a confirmed user selection
    # override that — including *excluding* a candidate autopsf would
    # otherwise bond, which is the one behavior that actually needs testing
    # here (rendering a DISU patch was already covered Qt-free in
    # test_toppar.py) ---
    from prothub.core import disulfides as DIS
    pairs = DIS.detect_pairs(c2.universe)
    assert len(pairs) == 6, f"expected 6 real disulfides in 3PTB, got {len(pairs)}"

    ps4 = PA.build_disulfide_patches(pairs)
    r4 = PB.generate_psf(c2.universe, td / "3ptb_disu.psf", patches=ps4,
                         manage_disulfides=True)
    assert r4.ok, f"disulfide PSF failed: {r4.error}"
    assert sum(1 for a in r4.patches_applied if "DISU" in a) == 6, r4.patches_applied
    up4 = mda.Universe(str(td / "3ptb_disu.psf"))
    assert up4.select_atoms("resname CYS and name HG1").n_atoms == 0, (
        "trypsin has no free Cys - all 12 should lose HG1")

    # the test that actually proves suppression works, not just that DISU
    # rendering works: exclude one pair and confirm its two Cys are NOT
    # bonded and keep their free thiol -- without this, a regression that
    # silently drops the find_ssbonds-suppression wiring (autopsf's own
    # auto-detect staying always-on) would pass every assertion above while
    # "exclude a candidate" quietly does nothing.
    pairs2 = DIS.detect_pairs(c2.universe)
    excluded = next(p for p in pairs2 if {p.resid_a, p.resid_b} == {42, 58})
    excluded.include = False
    ps5 = PA.build_disulfide_patches(pairs2)
    r5 = PB.generate_psf(c2.universe, td / "3ptb_disu5.psf", patches=ps5,
                         manage_disulfides=True)
    assert r5.ok, f"disulfide PSF (5 confirmed) failed: {r5.error}"
    assert sum(1 for a in r5.patches_applied if "DISU" in a) == 5, r5.patches_applied
    up5 = mda.Universe(str(td / "3ptb_disu5.psf"))
    hg1 = up5.select_atoms("resname CYS and name HG1")
    assert hg1.n_atoms == 2, (
        "excluding one pair must leave exactly that pair's two Cys with a free thiol",
        hg1.n_atoms)
    ss5 = {frozenset((int(b.atoms[0].resid), int(b.atoms[1].resid)))
          for b in up5.bonds if b.atoms[0].name == "SG" and b.atoms[1].name == "SG"}
    assert len(ss5) == 5 and frozenset({42, 58}) not in ss5, ss5

    # backward-compat guard: the plain call above (r2, no patches/
    # manage_disulfides args) must still show autopsf's own automatic
    # disulfide behavior -- proving the new parameter is a no-op unless used.
    up2 = mda.Universe(str(td / "trp.psf"))
    assert up2.select_atoms("resname CYS and name HG1").n_atoms == 0, (
        "autopsf's own automatic disulfide detection must be unaffected "
        "when generate_psf is called without manage_disulfides")
    print(f"  disulfides: 6/6 confirmed -> 6 DISU applied, 0 free thiols; "
          f"5/6 confirmed -> 5 DISU applied, excluded pair (CYS 42-58) kept free")

    # --- resname aliasing: PDB's 4-char resName field truncates a real 5+
    # character topology name (cardiolipin's TOCL1/TOCL2/... in a real
    # CHARMM-GUI structure, confirmed empirically this session) -- exercised
    # here with a synthetic (unlicensed, portable) fixture: two residues
    # ("ZORB1"/"ZORB2") that both truncate to "ZORB". Covers both the normal
    # case (aliased residue alongside a real structure -- goes through
    # autopsf for everything else, then a second psfgen pass adds ZORB) and
    # the edge case that broke on the first attempt (the *whole* input needs
    # aliasing, so there's no autopsf pass to resume from at all).
    zorb_path = TP.USER_TOPPAR_DIR / "_zorb_test.str"
    TP.USER_TOPPAR_DIR.mkdir(parents=True, exist_ok=True)
    zorb_path.write_text(
        "read rtf card append flex\n\n"
        "RESI ZORB1        1.00 ! synthetic test fixture\n"
        "GROUP\nATOM SOD  SOD  1.00\nPATCHING FIRST NONE LAST NONE\n\n"
        "RESI ZORB2        2.00 ! synthetic test fixture\n"
        "GROUP\nATOM SOD  SOD  2.00\nPATCHING FIRST NONE LAST NONE\n\nEND\n")
    TP.refresh()
    try:
        candidates = TP.find_truncation_candidates(["ZORB"])
        assert candidates == {"ZORB": ["ZORB1", "ZORB2"]}, candidates

        # combined: 1UBQ protein + one ZORB atom, well clear of the protein
        asm3 = Assembly(); c3 = asm3.load(D / "1UBQ.pdb")
        zorb_u = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
        zorb_u.add_TopologyAttr("names", ["SOD"])
        zorb_u.add_TopologyAttr("resnames", ["ZORB"])
        zorb_u.add_TopologyAttr("resids", [1])
        zorb_u.atoms.positions = [c3.universe.atoms.positions.max(axis=0) + 50.0]
        combined = mda.Merge(c3.universe.atoms, zorb_u.atoms)

        r3 = PB.generate_psf(combined, td / "ubq_zorb.psf", resname_aliases={"ZORB": "ZORB2"})
        assert r3.ok, f"aliased PSF generation failed: {r3.error}"
        u3 = mda.Universe(str(td / "ubq_zorb.psf"))
        assert u3.atoms.n_atoms > 660, "protein should still be there alongside ZORB"
        zorb_out = u3.select_atoms("resname ZORB")
        assert zorb_out.n_atoms == 1 and abs(zorb_out.charges[0] - 2.0) < 1e-6, (
            "ZORB should carry ZORB2's real charge (+2), not ZORB1's (+1) or a fallback",
            zorb_out.n_atoms, zorb_out.charges)
        print(f"  resname alias (combined with protein): ZORB -> ZORB2, "
              f"{u3.atoms.n_atoms} total atoms, alias charge {zorb_out.charges[0]:+.1f}")

        # edge case: nothing BUT the aliased residue -- no autopsf pass to
        # resume from at all (this crashed on the first implementation
        # attempt: writing an empty AtomGroup to PDB for an empty "main" side)
        r4 = PB.generate_psf(zorb_u, td / "zorb_only.psf", resname_aliases={"ZORB": "ZORB2"})
        assert r4.ok, f"alias-only PSF generation failed: {r4.error}"
        assert r4.n_atoms == 1
        u4 = mda.Universe(str(td / "zorb_only.psf"))
        assert abs(u4.atoms.charges[0] - 2.0) < 1e-6
        print(f"  resname alias (nothing else in the structure): OK, {r4.n_atoms} atom(s)")
    finally:
        zorb_path.unlink(missing_ok=True)
        TP.refresh()

    print("\nM7 PSF OK")


if __name__ == "__main__":
    main()
