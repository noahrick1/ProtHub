"""Headless tests for receptor and ligand PDBQT preparation
(prothub.core.docking), via Meeko.

Ligand prep only needs Meeko + (OpenBabel or RDKit) -- no psfgen involved --
so it's tested independently of VMD. Receptor prep needs a real
psfgen-protonated structure, so those tests skip gracefully without VMD.
Qt-free. Run: .venv/bin/python tests/test_docking.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core.assembly import Assembly
from prothub.core import docking as DOCK
from prothub.core import io_mol2 as IM
from prothub.builds.charmm import psfbuilder as PB

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    if not DOCK.HAVE_MEEKO:
        print("SKIP: Meeko not installed")
        print("DOCKING OK (skipped)")
        return

    # guard clause: an empty selection is rejected cleanly, no Meeko call
    empty = mda.Universe.empty(0)
    res = DOCK.prepare_receptor_pdbqt(empty.atoms, "/tmp/should_not_be_written.pdbqt")
    assert not res.ok and "atoms" in res.error.lower(), res.error
    print("empty-selection guard clause OK")

    # guard clause: an unknown resname is rejected cleanly, no Meeko call
    lig_res = DOCK.prepare_ligand_pdbqt(empty, "NOTAREALRESIDUE", "/tmp/should_not_be_written.pdbqt")
    assert not lig_res.ok and "no residue" in lig_res.error.lower(), lig_res.error
    print("ligand unknown-resname guard clause OK")

    # -- docking box inference: pure geometry (atom positions only), so no
    # Meeko/VMD/OpenBabel dependency at all -- BEN (benzamidine) in the raw
    # 3PTB.pdb has 9 heavy atoms, no hydrogens.
    asm_box = Assembly(); c_box = asm_box.load(D / "3PTB.pdb")
    box = DOCK.infer_docking_box(c_box.universe, "BEN", padding=5.0)
    assert box.ok, box.error
    assert box.n_atoms == 9, box.n_atoms
    ben_pos = c_box.universe.select_atoms("resname BEN").positions
    lo, hi = ben_pos.min(axis=0), ben_pos.max(axis=0)
    expected_center = tuple(((lo + hi) / 2).tolist())
    expected_size = tuple((hi - lo + 10.0).tolist())  # 2 * padding, one side each
    for got, want in zip(box.center, expected_center):
        assert abs(got - want) < 1e-6, (box.center, expected_center)
    for got, want in zip(box.size, expected_size):
        assert abs(got - want) < 1e-6, (box.size, expected_size)
    assert all(s >= 10.0 for s in box.size), (
        "size must be at least 2*padding on every axis even for a tiny ligand", box.size)
    print(f"docking box inference OK (BEN, center {box.center}, size {box.size})")

    box_bad = DOCK.infer_docking_box(c_box.universe, "NOTAREALRESIDUE")
    assert not box_bad.ok and "no residue" in box_bad.error.lower(), box_bad.error
    print("docking box unknown-resname guard clause OK")

    # -- vina config writer --
    td_cfg = Path(tempfile.mkdtemp())
    cfg_path = td_cfg / "vina_config.txt"
    DOCK.write_vina_config(cfg_path, box.center, box.size,
                           receptor=Path("/tmp/rec.pdbqt"), ligand=Path("/tmp/lig.pdbqt"))
    text = cfg_path.read_text()
    assert "receptor = /tmp/rec.pdbqt" in text, text
    assert "ligand = /tmp/lig.pdbqt" in text, text
    for i, axis in enumerate("xyz"):
        assert f"center_{axis} = {box.center[i]:.3f}" in text, text
        assert f"size_{axis} = {box.size[i]:.3f}" in text, text
    assert "exhaustiveness = 8" in text and "num_modes = 9" in text, text
    print("vina config writer OK")

    # a box can be inferred/exported before either PDBQT exists -- no
    # receptor/ligand lines when those paths aren't given
    cfg_path2 = td_cfg / "vina_config_noref.txt"
    DOCK.write_vina_config(cfg_path2, box.center, box.size)
    text2 = cfg_path2.read_text()
    assert "receptor" not in text2 and "ligand" not in text2, text2
    print("vina config writer (no receptor/ligand refs) OK")

    if not IM.have_backend():
        print("SKIP: OpenBabel/RDKit not installed — ligand prep unverified")
        print("LIGAND DOCKING OK (skipped)")
    else:
        td_lig = Path(tempfile.mkdtemp())
        asm_lig = Assembly(); c_lig = asm_lig.load(D / "3PTB.pdb")

        # BEN (benzamidine) has a protonated amidinium group -- the exact
        # case that broke a naive MOL2->RDKit round trip (OpenBabel's MOL2
        # writer encodes the charged N in a way RDKit's strict sanitizer
        # rejects) and is why ligand prep goes through SDF instead; this is
        # the regression test for that fix.
        out_lig = td_lig / "ben_ligand.pdbqt"
        res_lig = DOCK.prepare_ligand_pdbqt(c_lig.universe, "BEN", out_lig)
        assert res_lig.ok, res_lig.error
        assert out_lig.exists() and out_lig.stat().st_size > 0
        assert res_lig.n_atoms == 18, res_lig.n_atoms   # 9 heavy + 9 H (fully protonated)
        assert res_lig.net_charge == 1, "benzamidine's amidinium group is +1"
        pdbqt_text = out_lig.read_text()
        assert "ROOT" in pdbqt_text and "TORSDOF" in pdbqt_text, (
            "a ligand PDBQT needs the ROOT/BRANCH/TORSDOF torsion tree, "
            "unlike the rigid receptor format")
        print(f"BEN ligand PDBQT OK ({res_lig.n_atoms} atoms, charge "
              f"{res_lig.net_charge:+d}, via {res_lig.tool})")

    if PB.find_vmd() is None:
        print("SKIP: VMD not found — needs a real psfgen-protonated structure")
        print("DOCKING OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())

    # --- 1UBQ: default CHARMM protonation (HSD) must translate to Meeko's
    # HID before Meeko will recognize the residue at all ---
    asm = Assembly(); c = asm.load(D / "1UBQ.pdb")
    psf_res = PB.generate_psf(c.universe, td / "ubq.psf")
    assert psf_res.ok, psf_res.error
    u = mda.Universe(str(psf_res.psf_path), str(psf_res.pdb_path))
    assert "HSD" in set(u.residues.resnames), "test assumes 1UBQ has a default-protonated His"

    n_protein_atoms = u.select_atoms("protein").n_atoms
    out = td / "ubq_receptor.pdbqt"
    res = DOCK.prepare_receptor_pdbqt(u.select_atoms("protein"), out)
    assert res.ok, res.error
    assert out.exists() and out.stat().st_size > 0
    assert res.n_residues == u.select_atoms("protein").residues.n_residues
    assert any(r.startswith("HSD") and r.endswith("-> HID") for r in res.renamed), res.renamed
    # a real AutoDock atom type column must be present (not blank/garbage)
    lines = out.read_text().splitlines()
    atom_lines = [l for l in lines if l.startswith("ATOM")]
    assert len(atom_lines) == res.n_atoms, (len(atom_lines), res.n_atoms)
    assert all(l.split()[-1] for l in atom_lines), "every atom needs an AutoDock type"
    # Meeko merges nonpolar H into their heavy atom (standard AutoDock
    # united-atom convention) -- fewer PDBQT atoms than the fully-explicit
    # psfgen input is expected, not a bug
    assert 0 < res.n_atoms < n_protein_atoms, (res.n_atoms, n_protein_atoms)
    print(f"1UBQ receptor PDBQT OK ({res.n_atoms} atoms, {res.n_residues} residues, "
          f"HSD->HID translated)")

    # --- 3PTB: disulfide-bonded Cys keeps resname "CYS" in psfgen's own
    # output (CHARMM encodes the bond via a patch, not a resname) but must
    # be recognized as CYX (no free thiol) for Meeko, not misread as CYS ---
    asm2 = Assembly(); c2 = asm2.load(D / "3PTB.pdb")
    psf_res2 = PB.generate_psf(c2.universe, td / "trp.psf")
    assert psf_res2.ok, psf_res2.error
    u2 = mda.Universe(str(psf_res2.psf_path), str(psf_res2.pdb_path))
    protein2 = u2.select_atoms("protein")

    # confirm the real bond graph: every Cys SG here is disulfide-bonded (no
    # free thiol H) -- this is the condition _is_disulfide_bonded checks
    cys_sg = protein2.select_atoms("resname CYS and name SG")
    assert cys_sg.n_atoms == 12, "test assumes 3PTB's 6 disulfides (12 Cys) are all bonded"
    assert all(any(b.partner(a).name == "SG" for b in a.bonds) for a in cys_sg), (
        "test assumes every Cys SG here is disulfide-bonded, none free")

    out2 = td / "trp_receptor.pdbqt"
    res2 = DOCK.prepare_receptor_pdbqt(protein2, out2)
    assert res2.ok, res2.error
    cyx_renames = [r for r in res2.renamed if r.startswith("CYS") and r.endswith("-> CYX")]
    assert len(cyx_renames) == 12, (len(cyx_renames), res2.renamed)
    print(f"3PTB receptor PDBQT OK ({res2.n_atoms} atoms, {res2.n_residues} residues, "
          f"{len(cyx_renames)} CYS->CYX disulfide renames)")

    # -- structural water candidates: 3PTB has real crystallographic waters
    # near the bound BEN ligand -- confirms the mechanism (proximity search,
    # WaterBridge-based ranking, occupancy/B-factor metadata where present)
    # works against a real, psfgen-protonated structure. ProLIF is a hard
    # dependency of this feature (used for H-bond bridging), same guard as
    # prothub.core.interactions itself.
    from prothub.core import interactions as INT
    if not INT.HAVE_PROLIF:
        print("SKIP: ProLIF not found — structural-water candidates unverified")
    else:
        water_res = DOCK.estimate_binding_site_waters(u2, "BEN", cutoff=5.0)
        assert water_res.ok, water_res.error
        assert water_res.candidates, "3PTB should have real waters within 5 Å of BEN"
        assert all(c.n_hbonds >= 0 for c in water_res.candidates)
        # sorted by (-n_hbonds, distance) -- with ties at n_hbonds==0 here,
        # this reduces to "closest first"
        dists = [c.distance for c in water_res.candidates]
        assert dists == sorted(dists), "expected closest-first ordering (no H-bond ties to break)"
        assert all(len(c.atom_indices) == 3 for c in water_res.candidates), (
            "every candidate should be a whole 3-atom (O+2H) water residue, "
            "not a partial match", [len(c.atom_indices) for c in water_res.candidates])
        print(f"structural water candidates OK ({len(water_res.candidates)} found near BEN, "
              f"closest {dists[0]:.2f} Å)")

        # unknown resname stays a clean error, same convention as
        # detect_interactions/infer_docking_box
        bad = DOCK.estimate_binding_site_waters(u2, "NOTAREALRESIDUE")
        assert not bad.ok and "no residue" in bad.error.lower(), bad.error

        # a cutoff too tight to catch anything is a clean empty result, not an error
        empty = DOCK.estimate_binding_site_waters(u2, "BEN", cutoff=0.01)
        assert empty.ok and not empty.candidates, empty

        # select_waters_by_identity round-trips correctly, and the kept
        # water(s) are genuinely usable as ordinary rigid receptor atoms in
        # a real Meeko PDBQT build -- this is the actual mechanism (no AD4
        # hydrated-docking/W-pseudoatom machinery) the whole feature relies on.
        ids = [(c.chain, c.resid) for c in water_res.candidates[:2]]
        water_ag = DOCK.select_waters_by_identity(u2, ids)
        expected_n = sum(len(c.atom_indices) for c in water_res.candidates[:2])
        assert water_ag.n_atoms == expected_n, (water_ag.n_atoms, expected_n)

        out_wet = td / "trp_receptor_with_waters.pdbqt"
        res_wet = DOCK.prepare_receptor_pdbqt(protein2 | water_ag, out_wet)
        assert res_wet.ok, res_wet.error
        assert res_wet.n_residues == res2.n_residues + len(ids), (
            "the kept waters should show up as extra residues in the receptor",
            res_wet.n_residues, res2.n_residues, len(ids))
        # CHARMM's TIP3 has no Meeko template under that name -- renamed to
        # HOH (Meeko's own built-in water template) the same way HSD->HID/
        # CYS->CYX already are, confirmed via the same `renamed` label list.
        tip3_renames = [r for r in res_wet.renamed if r.startswith("TIP3") and r.endswith("-> HOH")]
        assert len(tip3_renames) == len(ids), (tip3_renames, len(ids))
        assert "HOH" in out_wet.read_text()
        print(f"structural water inclusion in receptor PDBQT OK "
              f"(+{len(ids)} waters, {res2.n_residues} -> {res_wet.n_residues} residues, "
              f"TIP3->HOH renamed)")

        # regression: psfgen's auto-generated segid for "other"/water
        # residues is NOT stable across independent runs -- confirmed the
        # exact same physical water came back under a different segid when
        # psfgen ran a second time on top of its own first-pass output
        # (exactly what receptor prep does: re-protonating an
        # already-protonated structure). resid alone must still resolve it.
        td_re = Path(tempfile.mkdtemp())
        psf_res_re = PB.generate_psf(u2, td_re / "receptor_prep.psf")
        assert psf_res_re.ok, psf_res_re.error
        u2_re = mda.Universe(str(psf_res_re.psf_path), str(psf_res_re.pdb_path))
        first_id = (water_res.candidates[0].chain, water_res.candidates[0].resid)
        re_resolved = DOCK.select_waters_by_identity(u2_re, [first_id])
        assert re_resolved.n_atoms == 3, (
            "resid-alone fallback should still find the water across a second, "
            "independent psfgen pass even if its chain/segid changed",
            re_resolved.n_atoms, first_id)
        print("select_waters_by_identity survives segid churn across a second "
              "psfgen pass (resid-alone fallback) OK")

        # select_residues_by_identity is the same identity-resolution
        # convention with no residue-kind filter -- for e.g. an opted-in
        # ligand/metal ion, which select_waters_by_identity's water-only
        # selection can't reach. BEN isn't water, so this also confirms the
        # "no filter" behavior is real, not just water_selection="all" by
        # coincidence.
        ben_direct = u2.select_atoms("resname BEN")
        assert ben_direct.n_atoms > 0, "3PTB should have a BEN ligand"
        ben_id = [(ben_direct.chainIDs[0], int(ben_direct.resids[0]))]
        ben_by_identity = DOCK.select_residues_by_identity(u2, ben_id)
        assert ben_by_identity.n_atoms == ben_direct.n_atoms, (
            ben_by_identity.n_atoms, ben_direct.n_atoms)
        # and it survives the same segid churn across an independent psfgen
        # pass as select_waters_by_identity does above.
        ben_re_direct = u2_re.select_atoms("resname BEN")
        ben_re_by_identity = DOCK.select_residues_by_identity(u2_re, ben_id)
        assert ben_re_by_identity.n_atoms == ben_re_direct.n_atoms > 0, (
            ben_re_by_identity.n_atoms, ben_re_direct.n_atoms)
        print("select_residues_by_identity resolves a non-water residue (BEN) "
              "by identity, including across segid churn, OK")

    # --- 8E9Z (chain A, residues 120-150 -- a real, tightly packed GPCR
    # helix fragment): Meeko's own inter-residue bond detection
    # (find_inter_mols_bonds) infers bonds from pure 3D distance with no
    # sequence awareness. Two of these residues (136, 140) are simply close
    # in space, not actually bonded -- confirmed by reproducing the identical
    # crash against the raw, unprocessed RCSB coordinates with no prothub/
    # psfgen involvement at all, so it's a real structural feature, not a
    # gap or a guessed-hydrogen artifact. That false "bond" used to corrupt
    # Polymer's peptide-capping step and crash with "adjacent_mol doesn't
    # contain the mapped atoms in adjacent_smartsmol". This is the
    # regression test for building the inter-residue bond graph from real
    # sequence adjacency + atom names instead (_real_inter_residue_bonds).
    asm3 = Assembly(); c3 = asm3.load(D / "8E9Z_frag.pdb")
    psf_res3 = PB.generate_psf(c3.universe, td / "8e9z_frag.psf")
    assert psf_res3.ok, psf_res3.error
    u3 = mda.Universe(str(psf_res3.psf_path), str(psf_res3.pdb_path))
    protein3 = u3.select_atoms("protein")

    out3 = td / "8e9z_frag_receptor.pdbqt"
    res3 = DOCK.prepare_receptor_pdbqt(protein3, out3)
    assert res3.ok, res3.error
    assert res3.n_residues == protein3.residues.n_residues == 31, res3.n_residues
    print(f"8E9Z fragment receptor PDBQT OK ({res3.n_atoms} atoms, {res3.n_residues} "
          f"residues) -- tightly packed non-adjacent residues no longer misread as bonded")

    print("\nDOCKING OK")


if __name__ == "__main__":
    main()
