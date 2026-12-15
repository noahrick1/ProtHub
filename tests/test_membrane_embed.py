"""Headless tests for explicit membrane embedding (prothub.core.membrane_embed).

test_plan_geometry() is numpy/MDAnalysis-only (no subprocess) and always
runs: it checks plan_embed()'s patch-orientation transform and its
clash-based residue removal against tiny synthetic structures.

test_real_embed() exercises the full pipeline -- a real protein (no PSF
needed), a real bundled membrane patch, the mda.Merge-based trim, and the
merge via prothub.core.merge -- end to end. No subprocess or external tool
involved, only a bundled patch on disk; patches are gitignored (see
.gitignore, prothub/resources/membranes/), so on a fresh checkout this skips
with instructions rather than failing (same pattern as test_merge.py's own
PSF-merge phase).

Run: .venv/bin/python tests/test_membrane_embed.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from prothub.core import membrane_embed as ME
from prothub.core.implicit_membrane import MembraneModel

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _universe(atom_positions, atom_resindex, resnames, resids):
    n = len(atom_positions)
    n_res = len(resnames)
    u = mda.Universe.empty(n, n_residues=n_res, atom_resindex=np.asarray(atom_resindex),
                           trajectory=True)
    u.add_TopologyAttr("names", ["X"] * n)
    u.add_TopologyAttr("resnames", list(resnames))
    u.add_TopologyAttr("resids", list(resids))
    u.atoms.positions = np.asarray(atom_positions, dtype=float)
    return u


def test_plan_geometry():
    # --- transform: canonical normal (0,0,1) through the origin -> a plane
    # with normal (0,1,0) through (10,20,30). A point on the canonical
    # normal axis, e.g. (0,0,5) = 5*(0,0,1), must map to 5*(0,1,0) plus the
    # translation, exactly, regardless of which rotation implementation is
    # used to get there.
    patch = _universe([(0.0, 0.0, 5.0), (1.0, 0.0, 5.0)], [0, 1],
                      ["POPC", "POPC"], [1, 2])
    protein = _universe([(1000.0, 1000.0, 1000.0)], [0], ["ALA"], [1])  # far away, no clash
    plane = MembraneModel(normal=(0.0, 1.0, 0.0), center=(10.0, 20.0, 30.0))
    plan = ME.plan_embed(protein, patch, plane, boundary=2.0)
    assert plan.ok, plan.error
    pos = plan.patch_universe.atoms.positions
    on_axis = pos[0]  # (0,0,5) -> exactly on the canonical-normal axis
    expected = np.array([0.0, 5.0, 0.0]) + np.array([10.0, 20.0, 30.0])
    assert np.allclose(on_axis, expected, atol=1e-6), f"{on_axis} != {expected}"
    # off-axis point: a proper rotation preserves distance from the (now
    # translated) centre.
    off_axis = pos[1]
    d_before = float(np.linalg.norm(np.array([1.0, 0.0, 5.0]) - np.array([0.0, 0.0, 0.0])))
    d_after = float(np.linalg.norm(off_axis - np.array([10.0, 20.0, 30.0])))
    assert abs(d_before - d_after) < 1e-6, f"rotation did not preserve distance: {d_before} vs {d_after}"
    print("patch orientation transform: on-axis exact, off-axis distance-preserving OK")

    # --- clash trim: identity-ish plane (canonical frame unchanged) so the
    # patch stays put and clash geometry is trivial to reason about.
    patch = _universe(
        [(0.0, 0.0, 0.0),      # residue A (1 atom) -- will clash
         (50.0, 50.0, 0.0),    # residue B (1 atom) -- far away, kept
         (0.0, 0.0, 100.0),    # residue C atom 1 -- far away
         (0.0, 0.0, 0.5)],     # residue C atom 2 -- clashes; whole residue must go
        [0, 1, 2, 2],
        ["POPE", "POPE", "TIP3"], [1, 2, 3])
    protein = _universe([(0.0, 0.0, 1.0)], [0], ["ALA"], [1])
    plane = MembraneModel(normal=(0.0, 0.0, 1.0), center=(0.0, 0.0, 0.0))
    plan = ME.plan_embed(protein, patch, plane, boundary=2.0)
    assert plan.ok, plan.error
    assert plan.removed_by_resname == {"POPE": 1, "TIP3": 1}, plan.removed_by_resname
    assert plan.n_kept_residues == 1, plan.n_kept_residues
    assert plan.n_clash_residues == 2 and plan.n_oversize_residues == 0, \
        (plan.n_clash_residues, plan.n_oversize_residues)
    kept_mask_by_res = {}
    for atom_idx, keep in enumerate(plan.keep_mask):
        ri = int(plan.patch_universe.atoms.resindices[atom_idx])
        kept_mask_by_res.setdefault(ri, []).append(bool(keep))
    for ri, flags in kept_mask_by_res.items():
        assert len(set(flags)) == 1, "a residue was split between keep and drop"
    print(f"clash trim: removed {dict(plan.removed_by_resname)}, kept "
          f"{plan.n_kept_residues} residue(s), whole-residue grouping OK")

    # --- patch-size crop: same identity-ish plane, but now a half_x/half_y
    # footprint excludes residue B (at x=y=50) even though it never clashes,
    # while residue A (at the origin, well inside any footprint) survives
    # only because it *doesn't* clash here -- confirms the two removal
    # reasons (oversize vs clash) are independent and both tracked.
    patch = _universe(
        [(0.0, 0.0, 0.0),       # residue A -- inside the footprint, no clash: kept
         (50.0, 50.0, 0.0)],    # residue B -- outside a 10x10 footprint: dropped
        [0, 1], ["POPE", "POPE"], [1, 2])
    protein = _universe([(1000.0, 1000.0, 1000.0)], [0], ["ALA"], [1])  # far away, no clash
    plane = MembraneModel(normal=(0.0, 0.0, 1.0), center=(0.0, 0.0, 0.0))
    plan = ME.plan_embed(protein, patch, plane, boundary=2.0, half_x=10.0, half_y=10.0)
    assert plan.ok, plan.error
    assert plan.removed_by_resname == {"POPE": 1}, plan.removed_by_resname
    assert plan.n_oversize_residues == 1 and plan.n_clash_residues == 0, \
        (plan.n_oversize_residues, plan.n_clash_residues)
    assert plan.n_kept_residues == 1, plan.n_kept_residues
    print("patch-size crop: oversize residue dropped independent of clash, OK")

    # a real preset's own half-extent is a real, positive, finite pair
    presets = ME.available_presets()
    if presets:
        hx, hy = ME.patch_half_extent(ME.MEMBRANE_PRESETS[presets[0].key])
        assert hx > 0 and hy > 0 and np.isfinite([hx, hy]).all(), (hx, hy)
        print(f"patch_half_extent({presets[0].key}): {hx:.1f} x {hy:.1f} A OK")


def test_footprint():
    # Four atoms offset +-5 in x, +-2 in y, centered at the plane's own
    # center, well within a generous half_thickness -- footprint
    # half-extents should recover {2, 5} regardless of which in-plane axis
    # the implementation happens to call "u" vs "v".
    protein = _universe(
        [(5.0, 2.0, 0.0), (5.0, -2.0, 0.0), (-5.0, 2.0, 0.0), (-5.0, -2.0, 0.0)],
        [0, 1, 2, 3], ["ALA", "ALA", "ALA", "ALA"], [1, 2, 3, 4])
    plane = MembraneModel(normal=(0.0, 0.0, 1.0), center=(0.0, 0.0, 0.0), half_thickness=10.0)
    fp = ME.estimate_footprint(protein, plane)
    halves = sorted([round(fp.protein_half_x, 6), round(fp.protein_half_y, 6)])
    assert halves == [2.0, 5.0], halves
    assert np.allclose(fp.protein_center, (0.0, 0.0, 0.0), atol=1e-6), fp.protein_center
    print(f"footprint (centered, in-slab): half-extents {halves} OK")

    # Offset the same shape away from the plane's own center -- the
    # footprint's center should track the protein's own centroid, not stay
    # pinned to plane.center.
    protein2 = _universe(
        [(15.0, 12.0, 0.0), (15.0, 8.0, 0.0), (5.0, 12.0, 0.0), (5.0, 8.0, 0.0)],
        [0, 1, 2, 3], ["ALA", "ALA", "ALA", "ALA"], [1, 2, 3, 4])
    fp2 = ME.estimate_footprint(protein2, plane)
    assert np.allclose(fp2.protein_center, (10.0, 10.0, 0.0), atol=1e-6), fp2.protein_center
    halves2 = sorted([round(fp2.protein_half_x, 6), round(fp2.protein_half_y, 6)])
    assert halves2 == [2.0, 5.0], halves2
    print(f"footprint (off-center protein): center {fp2.protein_center} tracks centroid OK")

    # No atoms within the slab at all -- falls back to every atom rather
    # than returning an empty/undefined footprint.
    protein3 = _universe(
        [(5.0, 2.0, 100.0), (5.0, -2.0, 100.0), (-5.0, 2.0, 100.0), (-5.0, -2.0, 100.0)],
        [0, 1, 2, 3], ["ALA", "ALA", "ALA", "ALA"], [1, 2, 3, 4])
    fp3 = ME.estimate_footprint(protein3, plane)
    halves3 = sorted([round(fp3.protein_half_x, 6), round(fp3.protein_half_y, 6)])
    assert halves3 == [2.0, 5.0], "expected fallback to all atoms when none are in-slab"
    print("footprint (no atoms in slab): falls back to all atoms OK")


def test_embed_unifies_segid():
    # A membrane patch split across many internal bookkeeping segids
    # (confirmed real-world case: fungal_plasma_membrane has 55 segments,
    # mostly GLPA1..GLPA18-style glycolipid groups) must not surface as
    # dozens of chains in an embedded result -- core.merge.merge_universes
    # hands out one fresh chain letter per *segment*, so embed() collapses
    # the trimmed patch onto a single segid first (see ME._unify_segid).
    multi_segid_keys = [k for k in ("fungal_plasma_membrane", "mammalian_plasma_membrane")
                        if ME.MEMBRANE_PRESETS[k].available()]
    if not multi_segid_keys:
        print("SKIP: no multi-segid membrane preset downloaded "
              "(fungal_plasma_membrane / mammalian_plasma_membrane)")
        print("MEMBRANE EMBED SEGID UNIFICATION OK (skipped)")
        return
    preset = ME.MEMBRANE_PRESETS[multi_segid_keys[0]]
    patch_u = ME.load_patch(preset)
    n_segments_before = len(patch_u.segments)
    assert n_segments_before > 1, \
        f"test setup expected '{preset.key}' to have multiple segids"

    unified = ME._unify_segid(patch_u)
    assert len(unified.segments) == 1, len(unified.segments)
    assert unified.atoms.n_atoms == patch_u.atoms.n_atoms
    assert list(unified.residues.resnames) == list(patch_u.residues.resnames)
    assert len(set(unified.residues.resids)) == unified.residues.n_residues, \
        "resids must be unique within the single collapsed segid"
    print(f"_unify_segid('{preset.key}'): {n_segments_before} segments -> 1, "
          f"{unified.atoms.n_atoms} atoms preserved OK")


def test_real_embed():
    presets = ME.available_presets()
    if not presets:
        print("SKIP: no bundled membrane patch on disk -- run "
              "scripts/trim_membrane_patch.py to build one "
              "(prothub/resources/membranes/ is gitignored, not source)")
        print("MEMBRANE EMBED (real) OK (skipped)")
        return

    from prothub.core.assembly import Assembly
    from prothub.core.history import UndoStack

    preset = ME.MEMBRANE_PRESETS["pope_bilayer"]
    if not preset.available():
        print(f"SKIP: preset '{preset.key}' not built yet")
        print("MEMBRANE EMBED (real) OK (skipped)")
        return

    asm = Assembly()
    protein = asm.load(D / "1UBQ.pdb")  # plain structure, no PSF -- embed() needs none

    patch_u = ME.load_patch(preset)
    centroid = protein.universe.atoms.positions.mean(axis=0)
    plane = MembraneModel(normal=(0.0, 0.0, 1.0), center=centroid, half_thickness=15.0)
    plan = ME.plan_embed(protein.universe, patch_u, plane, preset_key=preset.key)
    assert plan.ok, plan.error
    assert plan.n_removed_residues() > 0, "expected some clashing lipids/waters near the protein"

    res = ME.embed(asm, protein, plan, preset, name="membrane_system")
    assert res.ok, res.error

    stack = UndoStack()
    stack.push(res.command)
    merged = asm.components[-1]
    assert merged.n_atoms == res.n_atoms
    assert merged.psf_path is None, \
        "neither side had a PSF, so the merge shouldn't have one either -- Generate PSF covers it"
    resnames = set(merged.universe.residues.resnames)
    assert "POPE" in resnames, f"expected POPE in the merged system, got {sorted(resnames)[:10]}"
    assert any(r in resnames for r in ("ALA", "GLY", "LEU")), "expected protein residues too"
    assert len(merged.universe.segments) <= 2, \
        ("expected at most 2 segments (protein + one unified lipid segment), "
         f"got {len(merged.universe.segments)}")
    memb_segs = [s for s in merged.universe.segments if s.segid == "MEMB"]
    assert len(memb_segs) == 1, f"expected exactly one MEMB segment, got {len(memb_segs)}"
    assert set(memb_segs[0].atoms.chainIDs) == {"M"}, \
        ("expected the membrane segment's chain ID to be reserved as 'M', got "
         f"{set(memb_segs[0].atoms.chainIDs)}")
    print(f"real embed (no VMD, no PSF needed): merged '{merged.name}' {merged.n_atoms} atoms "
          f"(removed {plan.n_removed_residues()} clashing patch residues), "
          f"{len(merged.universe.segments)} segment(s), lipid segid 'MEMB' -> chain 'M' OK")

    stack.undo()
    assert merged not in asm.components, "undo should remove the merged copy"
    print("undo removes the merged copy: OK")


def test_tiling():
    presets = ME.available_presets()
    if not presets:
        print("SKIP: no bundled membrane patch on disk -- run "
              "scripts/trim_membrane_patch.py to build one")
        print("MEMBRANE TILING OK (skipped)")
        return
    preset = ME.MEMBRANE_PRESETS["pope_bilayer"]
    if not preset.available():
        print(f"SKIP: preset '{preset.key}' not built yet")
        print("MEMBRANE TILING OK (skipped)")
        return

    # -- preset_box_xy: falls back to the bounding-box approximation when no
    # box.json exists (pope_bilayer never gets one -- it's hand-built, not
    # from either download pipeline).
    box_x, box_y = ME.preset_box_xy(preset)
    half_x, half_y = ME.patch_half_extent(preset)
    assert abs(box_x - 2.0 * half_x) < 1e-6 and abs(box_y - 2.0 * half_y) < 1e-6
    print(f"preset_box_xy bounding-box fallback: {box_x:.1f} x {box_y:.1f} A OK")

    # -- a recorded box.json overrides the fallback.
    import json
    box_file = preset.patch_dir / "box.json"
    had_box_file = box_file.exists()
    saved = box_file.read_text() if had_box_file else None
    try:
        box_file.write_text(json.dumps({"x": 79.79, "y": 79.79}))
        bx, by = ME.preset_box_xy(preset)
        assert bx == 79.79 and by == 79.79, (bx, by)
        print("preset_box_xy honours a recorded box.json OK")
    finally:
        if had_box_file:
            box_file.write_text(saved)
        else:
            box_file.unlink()

    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found (needed for the real merge_component_psfs call)")
        print("MEMBRANE TILING OK (skipped real tiling)")
        return

    # -- no-op: a target within one unit's extent never calls VMD.
    with tempfile.TemporaryDirectory() as td:
        res = ME.tile_patch(preset, 50.0, 50.0, td)
        assert res.ok and res.nx == 1 and res.ny == 1, res.error
        assert res.psf_path == preset.psf_path and res.pdb_path == preset.pdb_path
    print("tile_patch no-op (target within one unit) OK")

    # -- real 2x2 tiling: atom count multiplies exactly, and the result
    # feeds straight into plan_embed/embed -- plan_embed transforms whatever
    # patch_universe it's given (here the tiled one, 4x the atoms), so
    # embed()'s mda.Merge-based trim naturally operates on the tiled
    # topology with no separate PSF-sourcing step needed.
    with tempfile.TemporaryDirectory() as td:
        res = ME.tile_patch(preset, box_x * 1.5, box_y * 1.5, td)
        assert res.ok, res.error
        assert res.nx == 2 and res.ny == 2, (res.nx, res.ny)
        single = ME.load_patch(preset)
        tiled = ME.load_patch_files(res.psf_path, res.pdb_path)
        assert tiled.atoms.n_atoms == single.atoms.n_atoms * 4, \
            (tiled.atoms.n_atoms, single.atoms.n_atoms)
        print(f"tile_patch 2x2: {single.atoms.n_atoms} -> {tiled.atoms.n_atoms} atoms "
              "(exact 4x multiple) OK")

        from prothub.core.assembly import Assembly, Component
        from prothub.core.implicit_membrane import MembraneModel
        asm = Assembly()
        protein = asm.load(D / "1UBQ.pdb")
        r = PB.generate_psf(protein.universe, Path(td) / "protein.psf")
        assert r.ok, r.error
        protein.universe = mda.Universe(str(r.psf_path), str(r.pdb_path))
        protein.psf_path, protein.psf_pdb_path = r.psf_path, r.pdb_path

        centroid = protein.universe.atoms.positions.mean(axis=0)
        plane = MembraneModel(normal=(0.0, 0.0, 1.0), center=centroid, half_thickness=15.0)
        plan = ME.plan_embed(protein.universe, tiled, plane, preset_key=preset.key,
                             half_x=box_x * 0.7, half_y=box_y * 0.7)
        assert plan.ok, plan.error

        embed_res = ME.embed(asm, protein, plan, preset, name="tiled_membrane_system")
        assert embed_res.ok, embed_res.error
        print(f"tiled patch -> plan_embed -> embed round trip: {embed_res.n_atoms} "
              "atoms, embed() correctly operated on the tiled topology OK")

    # -- regression: a real user report -- tiling mammalian_plasma_membrane
    # to 150x150 A ("2x2") failed with "MOLECULE DESTROYED BY FATAL ERROR!".
    # Traced to that preset's PSF being in EXT (extended) format with real
    # segids over 4 characters (GLPA1..GLPA4), which any PDB writer must
    # collapse to an identical, ambiguous 4-char value -- fixed by renaming
    # the merged PDB's segid column positionally off the PSF's own per-atom
    # segid list (psfbuilder._rename_pdb_segids' psf_segids param) instead
    # of the PDB's own lossy text (see tests/test_merge.py for the isolated
    # mechanism test). This exercises the exact reported scenario end to end
    # through tile_patch() itself, not just the lower-level merge primitive.
    mammalian = ME.MEMBRANE_PRESETS.get("mammalian_plasma_membrane")
    if mammalian is None or not mammalian.available():
        print("SKIP: mammalian_plasma_membrane not downloaded -- "
              "extended-segid tiling regression untested")
    else:
        long_segids = [s for s in PB.read_psf_segids(mammalian.psf_path) if len(s) > 4]
        assert long_segids, "test setup expected this preset to have >4-char segids"
        with tempfile.TemporaryDirectory() as td:
            res = ME.tile_patch(mammalian, 150.0, 150.0, td)
            assert res.ok, res.error
            assert res.nx == 2 and res.ny == 2, (res.nx, res.ny)
            single = ME.load_patch(mammalian)
            tiled = ME.load_patch_files(res.psf_path, res.pdb_path)
            assert tiled.atoms.n_atoms == single.atoms.n_atoms * 4, \
                (tiled.atoms.n_atoms, single.atoms.n_atoms)
            print(f"tile_patch(mammalian_plasma_membrane, 150x150 A -- the exact "
                  f"user-reported failure): {single.atoms.n_atoms} -> "
                  f"{tiled.atoms.n_atoms} atoms OK")


def test_glycolipid_halves_are_trimmed_together():
    """A glycolipid is a sugar residue bonded to a ceramide residue; trimming
    whole residues must not keep one half and drop the other."""
    import numpy as np
    n = 8
    u = mda.Universe.empty(n, n_residues=4, n_segments=1,
                           atom_resindex=np.repeat(np.arange(4), 2),
                           residue_segindex=np.zeros(4, dtype=int), trajectory=True)
    u.add_TopologyAttr("names", ["A", "B"] * 4)
    u.add_TopologyAttr("resnames", ["BGAL", "CER160", "POPC", "POPC"])
    u.add_TopologyAttr("resids", [1, 2, 3, 4])
    u.add_TopologyAttr("segids", ["X"])
    # bonds: within each residue, plus sugar(0) - ceramide(1) across residues
    u.add_TopologyAttr("bonds", [(0, 1), (2, 3), (4, 5), (6, 7), (1, 2)])
    assert ME._bonded_partners(u, {0}) == {1}, "dropping the sugar must drop its ceramide"
    assert ME._bonded_partners(u, {1}) == {0}, "dropping the ceramide must drop its sugar"
    assert ME._bonded_partners(u, {2}) == set(), "an unbonded lipid takes nobody with it"
    assert ME._bonded_partners(u, set()) == set()
    print("a glycolipid's sugar and ceramide are trimmed together OK")


def main():
    test_plan_geometry()
    test_footprint()
    test_embed_unifies_segid()
    test_glycolipid_halves_are_trimmed_together()
    test_real_embed()
    test_tiling()
    print("\nMEMBRANE EMBED OK")


if __name__ == "__main__":
    main()
