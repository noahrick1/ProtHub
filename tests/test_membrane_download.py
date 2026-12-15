"""Headless tests for prothub.core.membrane_download.

test_no_download_url()/test_no_archive_type() are offline -- no VMD, no
network -- and always run.

test_import_zip_bytes()/test_import_charmmgui_archive_bytes() exercise the
network-free half of each real pipeline (bytes in, stripped+recentered
patch.psf/.pdb out) against a tiny synthetic system built via the same
psfgen path every other bundled preset uses, not a hand-crafted fake PSF --
mirrors tests/test_toppar.py's test_downloader_parse_and_extract, which
separates "bytes in, files out" (network-free, tested here) from the HTTP
fetch itself (download_toppar/download_limonada_patch/
download_charmmgui_archive_patch, deliberately untested directly -- there
is nothing left to verify once the two halves either side of the network
call are each covered). Needs VMD (both to build the synthetic PSF and for
the strip step); skips cleanly without it.

Run: .venv/bin/python tests/test_membrane_download.py
"""
import io
import tarfile
import tempfile
import warnings
import zipfile
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np
import MDAnalysis as mda

from prothub.core import membrane_download as MDL
from prothub.core.membrane_embed import MembranePreset


def test_no_download_url():
    preset = MembranePreset(key="no_url", label="No URL", description="",
                            patch_dir=Path("/tmp/unused"))
    res = MDL.download_limonada_patch(preset)
    assert not res.ok and "no download URL" in res.error, res.error
    print("no-download-url guard OK")


def test_no_archive_type():
    preset = MembranePreset(key="no_type", label="No type", description="",
                            patch_dir=Path("/tmp/unused"))
    res = MDL.download_charmmgui_archive_patch(preset)
    assert not res.ok and "no CHARMM-GUI archive type" in res.error, res.error
    print("no-archive-type guard OK")


def test_charmmgui_archive_urls():
    tar_url, pdb_url = MDL.charmmgui_archive_urls("G-IM")
    assert tar_url == "https://charmm-gui.org/archive/biomembrane/G-IM/G-IM.tar.gz", tar_url
    assert pdb_url == "https://charmm-gui.org/archive/biomembrane/G-IM/last.pdb", pdb_url
    print("charmmgui_archive_urls OK")


def test_source_urls():
    limonada = MembranePreset(key="lim", label="Limonada preset", description="",
                              patch_dir=Path("/tmp/unused"),
                              download_url="https://limonada.univ-reims.fr/media/x.zip")
    assert MDL.source_urls(limonada) == ["https://limonada.univ-reims.fr/media/x.zip"]

    archive = MembranePreset(key="arch", label="Archive preset", description="",
                             patch_dir=Path("/tmp/unused"), charmmgui_archive_type="G-IM")
    assert MDL.source_urls(archive) == [
        "https://charmm-gui.org/archive/biomembrane/G-IM/G-IM.tar.gz",
        "https://charmm-gui.org/archive/biomembrane/G-IM/last.pdb",
    ]

    neither = MembranePreset(key="none", label="No source", description="",
                             patch_dir=Path("/tmp/unused"))
    assert MDL.source_urls(neither) == []
    print("source_urls OK")


def _build_synthetic_system(td: Path):
    """A real (psfgen-built, not hand-crafted) tiny system: one "kept"
    amino acid residue plus water/ions to strip. The strip selection
    ("not (water or resname <ion list>)") has nothing lipid-specific about
    it, so a plain amino acid stands in for a real lipid here -- both real
    pipelines' actual behaviour against real lipid data (POPE, PCPG, SPCE,
    LPS, ...) is already verified end to end against the real Limonada and
    CHARMM-GUI-archive downloads; this only needs to prove the generic
    strip/recenter mechanics offline, without needing network access.
    Returns (psf_path, pdb_path)."""
    from prothub.builds.charmm import psfbuilder as PB

    kept = mda.Universe.empty(5, n_residues=1, atom_resindex=[0] * 5, trajectory=True)
    kept.add_TopologyAttr("names", ["N", "CA", "C", "O", "CB"])
    kept.add_TopologyAttr("resnames", ["ALA"])
    kept.add_TopologyAttr("resids", [1])
    kept.add_TopologyAttr("elements", ["N", "C", "C", "O", "C"])
    kept.atoms.positions = np.array([
        [10.0, 10.0, 10.0], [11.46, 10.0, 10.0], [12.0, 11.4, 10.0],
        [11.3, 12.4, 10.0], [12.0, 9.0, 11.2],
    ])

    wu = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 0, 1], trajectory=True)
    wu.add_TopologyAttr("names", ["OH2", "H1", "H2", "SOD"])
    wu.add_TopologyAttr("resnames", ["TIP3", "SOD"])
    wu.add_TopologyAttr("resids", [2, 3])
    wu.add_TopologyAttr("elements", ["O", "H", "H", "Na"])
    wu.atoms.positions = np.array([
        [100.0, 100.0, 100.0], [100.957, 100.0, 100.0], [99.761, 100.926, 100.0],
        [105.0, 100.0, 100.0],
    ])

    combined = mda.Merge(kept.atoms, wu.atoms)
    cres = PB.generate_psf(combined.atoms, td / "combined.psf")
    assert cres.ok, cres.error
    cu = mda.Universe(str(cres.psf_path))
    assert set(cu.residues.resnames) == {"ALA", "TIP3", "SOD"}, set(cu.residues.resnames)
    return cres.psf_path, cres.pdb_path


def _assert_stripped_and_centered(preset: MembranePreset, label: str,
                                  expected_box=None) -> None:
    assert preset.available()
    out = mda.Universe(str(preset.psf_path), str(preset.pdb_path))
    out_resnames = set(out.residues.resnames)
    assert out_resnames == {"ALA"}, out_resnames
    pos = out.atoms.positions
    center = (pos.max(axis=0) + pos.min(axis=0)) / 2.0
    assert np.allclose(center, 0.0, atol=1e-3), \
        f"expected the patch recentered to the origin, got centre {center}"

    box_file = preset.patch_dir / "box.json"
    if expected_box is None:
        assert not box_file.exists(), \
            "no box metadata was supplied -- box.json should not appear"
    else:
        import json
        data = json.loads(box_file.read_text())
        assert (data["x"], data["y"]) == expected_box, (data, expected_box)

    print(f"{label}: water/ion stripped, kept residue survived, "
          f"recentered to origin (centre {center.round(3)}), "
          f"box.json {'present as expected' if expected_box else 'correctly absent'} OK")


def test_parse_box_ab():
    crd_text = ("*  PSEUDOMONAS AERUGINOSA BIOFILM MEMBRANE.\n"
               "*  A = B = 55.3745306;  C = 87.8270708\n")
    assert MDL._parse_box_ab(crd_text) == (55.3745306, 55.3745306)

    size_str_text = (" SET A        = 79.7865904\n"
                     " SET B        = 79.7865904\n"
                     " SET C        = 100\n")
    assert MDL._parse_box_ab(size_str_text) == (79.7865904, 79.7865904)

    assert MDL._parse_box_ab("no box info in this text at all") is None
    print("_parse_box_ab: shorthand ('A = B = X') and separate ('SET A = X') "
          "forms, and a graceful miss OK")


def test_import_zip_bytes():
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found")
        print("MEMBRANE DOWNLOAD (import_zip_bytes) OK (skipped)")
        return

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        psf_path, pdb_path = _build_synthetic_system(td)

        zip_bytes = io.BytesIO()
        with zipfile.ZipFile(zip_bytes, "w") as zf:
            zf.write(psf_path, "supplementary/test.psf")
            zf.write(pdb_path, "supplementary/test.pdb")

        preset = MembranePreset(key="test_dl", label="Test", description="",
                                patch_dir=td / "dest")
        res = MDL.import_zip_bytes(zip_bytes.getvalue(), preset)
        assert res.ok, res.error
        _assert_stripped_and_centered(preset, "import_zip_bytes")

        # -- same zip, now with a .crd carrying real box metadata.
        zip_bytes2 = io.BytesIO()
        with zipfile.ZipFile(zip_bytes2, "w") as zf:
            zf.write(psf_path, "supplementary/test.psf")
            zf.write(pdb_path, "supplementary/test.pdb")
            zf.writestr("supplementary/test.crd",
                       "*  TEST MEMBRANE.\n*  A = B = 55.3745306;  C = 87.8270708\n*\n")
        preset2 = MembranePreset(key="test_dl_box", label="Test box", description="",
                                 patch_dir=td / "dest_box")
        res2 = MDL.import_zip_bytes(zip_bytes2.getvalue(), preset2)
        assert res2.ok, res2.error
        _assert_stripped_and_centered(preset2, "import_zip_bytes with .crd box",
                                      expected_box=(55.3745306, 55.3745306))


def test_import_charmmgui_archive_bytes():
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found")
        print("MEMBRANE DOWNLOAD (import_charmmgui_archive_bytes) OK (skipped)")
        return

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        psf_path, pdb_path = _build_synthetic_system(td)

        tar_bytes = io.BytesIO()
        with tarfile.open(fileobj=tar_bytes, mode="w:gz") as tf:
            tf.add(psf_path, arcname="tarball/step5_assembly.psf")
        last_pdb_data = pdb_path.read_bytes()

        preset = MembranePreset(key="test_dl2", label="Test2", description="",
                                patch_dir=td / "dest2")
        res = MDL.import_charmmgui_archive_bytes(tar_bytes.getvalue(), last_pdb_data, preset)
        assert res.ok, res.error
        _assert_stripped_and_centered(preset, "import_charmmgui_archive_bytes")

        # -- same tarball, now with step3_size.str carrying real box metadata.
        size_str_text = (" SET BOXTYPE  = RECT\n SET A        = 79.7865904\n"
                         " SET B        = 79.7865904\n SET C        = 100\n").encode()
        tar_bytes2 = io.BytesIO()
        with tarfile.open(fileobj=tar_bytes2, mode="w:gz") as tf:
            tf.add(psf_path, arcname="tarball/step5_assembly.psf")
            info = tarfile.TarInfo(name="tarball/step3_size.str")
            info.size = len(size_str_text)
            tf.addfile(info, io.BytesIO(size_str_text))
        preset_box = MembranePreset(key="test_dl2_box", label="Test2 box", description="",
                                    patch_dir=td / "dest2_box")
        res_box = MDL.import_charmmgui_archive_bytes(tar_bytes2.getvalue(), last_pdb_data, preset_box)
        assert res_box.ok, res_box.error
        _assert_stripped_and_centered(preset_box, "import_charmmgui_archive_bytes with step3_size.str",
                                      expected_box=(79.7865904, 79.7865904))

        # -- same tarball, now with a bundled toppar/*.str the pool doesn't
        # have yet -- a synthetic basename ("prothub_test_fixture") that can
        # never collide with a real MacKerell filename, so this is safe to
        # write into (and must clean up from) the real, shared
        # USER_TOPPAR_DIR, same caution test_ui_structure_repair.py's own
        # Download preset… wiring test already takes with real preset data.
        from prothub.builds.charmm import toppar as TP
        fixture_name = "toppar_all36_prothub_test_fixture.str"
        fixture_path = TP.USER_TOPPAR_DIR / fixture_name
        assert not fixture_path.exists(), \
            f"{fixture_path} unexpectedly already exists -- not this test's to touch"
        try:
            extras_text = b"* synthetic test-only stream file\nread rtf card append\nEND\n"
            tar_bytes3 = io.BytesIO()
            with tarfile.open(fileobj=tar_bytes3, mode="w:gz") as tf:
                tf.add(psf_path, arcname="tarball/step5_assembly.psf")
                info = tarfile.TarInfo(name=f"tarball/toppar/{fixture_name}")
                info.size = len(extras_text)
                tf.addfile(info, io.BytesIO(extras_text))
                # a base file under toppar/ must NOT be copied in (already
                # covered from elsewhere -- see _BASE_BASENAMES).
                base_text = b"* should not be copied\n"
                info2 = tarfile.TarInfo(name="tarball/toppar/top_all36_prot.rtf")
                info2.size = len(base_text)
                tf.addfile(info2, io.BytesIO(base_text))
            preset_extras = MembranePreset(key="test_dl2_extras", label="Test2 extras",
                                           description="", patch_dir=td / "dest2_extras")
            res_extras = MDL.import_charmmgui_archive_bytes(
                tar_bytes3.getvalue(), last_pdb_data, preset_extras)
            assert res_extras.ok, res_extras.error
            assert res_extras.added_toppar_files == [fixture_name], res_extras.added_toppar_files
            assert fixture_path.exists() and fixture_path.read_bytes() == extras_text
            assert not (TP.USER_TOPPAR_DIR / "top_all36_prot.rtf").exists(), \
                "a base .rtf under toppar/ should never be copied as a drop-in"

            # a second import with the SAME fixture already in the pool adds nothing more.
            res_extras2 = MDL.import_charmmgui_archive_bytes(
                tar_bytes3.getvalue(), last_pdb_data,
                MembranePreset(key="test_dl2_extras2", label="Test2 extras2",
                               description="", patch_dir=td / "dest2_extras2"))
            assert res_extras2.ok, res_extras2.error
            assert res_extras2.added_toppar_files == [], \
                "already-covered basename should not be re-added"
            print("import_charmmgui_archive_bytes: bundled toppar/*.str added to the "
                  "parameter pool (base files skipped, already-covered basenames not "
                  "re-added) OK")
        finally:
            fixture_path.unlink(missing_ok=True)
            TP.refresh()

        # missing step5_assembly.psf in the tarball -> a clear error, not a crash
        empty_tar = io.BytesIO()
        with tarfile.open(fileobj=empty_tar, mode="w:gz"):
            pass
        preset2 = MembranePreset(key="test_dl3", label="Test3", description="",
                                 patch_dir=td / "dest3")
        res2 = MDL.import_charmmgui_archive_bytes(empty_tar.getvalue(), last_pdb_data, preset2)
        assert not res2.ok and "step5_assembly.psf" in res2.error, res2.error
        print("import_charmmgui_archive_bytes: missing-PSF-in-tarball guard OK")


def test_toppar_extras_supersede_older_streams():
    """A tarball stream file replaces the pool's same-named one only when it
    keeps every residue/patch of that file and adds more (the real case: the
    miscellaneous-lipid stream gaining PAPE/PAPS); a same-named file that
    drops residues is left alone; a new basename is simply added."""
    from prothub.builds.charmm import toppar as TP
    from prothub.core import membrane_download as MD

    def stream(*resis):
        return "".join(f"RESI {r} 0.00\nATOM C1 CT1 0.0\n\n" for r in resis).encode()

    def tar_of(files):
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tf:
            for name, data in files.items():
                ti = tarfile.TarInfo(f"tarball/toppar/{name}")
                ti.size = len(data)
                tf.addfile(ti, io.BytesIO(data))
        buf.seek(0)
        return tarfile.open(fileobj=buf, mode="r:gz")

    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        pool, user = root / "charmm36", root / "user"
        (pool / "stream").mkdir(parents=True)
        (pool / "stream" / "old_misc.str").write_bytes(stream("AAA", "BBB"))
        (pool / "stream" / "narrow.str").write_bytes(stream("AAA", "BBB"))
        saved = (TP.CHARMM36_DIR, TP.USER_TOPPAR_DIR, TP._RES_DIR)
        TP.CHARMM36_DIR, TP.USER_TOPPAR_DIR, TP._RES_DIR = pool, user, root / "none"
        try:
            TP.refresh()
            assert {"AAA", "BBB"} <= TP.known_residues()
            tf = tar_of({"old_misc.str": stream("AAA", "BBB", "PAPE"),
                         "narrow.str": stream("AAA"),
                         "fresh.str": stream("CCC")})
            added = MD._import_charmmgui_toppar_extras(tf, tf.getnames())
            assert sorted(added) == ["fresh.str", "old_misc.str"], added
            known = TP.known_residues()
            assert {"AAA", "BBB", "PAPE", "CCC"} <= known
            # the superseded stream file is no longer loaded alongside its replacement
            names = [p.name for p in TP.topology_files()]
            assert names.count("old_misc.str") == 1, names
            assert sorted(f.name for f in TP.files_for_residue("AAA")) == ["narrow.str", "old_misc.str"]
            assert not (user / "narrow.str").exists()
        finally:
            TP.CHARMM36_DIR, TP.USER_TOPPAR_DIR, TP._RES_DIR = saved
            TP.refresh()
    print("tarball stream files supersede older same-named ones only as strict supersets OK")


def main():
    test_no_download_url()
    test_no_archive_type()
    test_charmmgui_archive_urls()
    test_source_urls()
    test_parse_box_ab()
    test_import_zip_bytes()
    test_import_charmmgui_archive_bytes()
    test_toppar_extras_supersede_older_streams()
    print("\nMEMBRANE DOWNLOAD OK")


if __name__ == "__main__":
    main()
