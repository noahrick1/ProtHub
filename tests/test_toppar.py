"""Headless tests for the topology pool, toppar downloader, metal detection and
patch rendering. Pure Python — no VMD needed (the psfgen integration lives in
test_psf.py). Run: .venv/bin/python tests/test_toppar.py
"""
import io
import os
import tarfile
import tempfile
import warnings
from pathlib import Path

warnings.simplefilter("ignore")

import MDAnalysis as mda

from prothub.builds.charmm import toppar as TP
from prothub.builds.charmm import toppar_download as TD
from prothub.builds.charmm import patches as PA
from prothub.core import metals as MET
from prothub.core import disulfides as DIS
from prothub.core import io_mol2 as IM
from prothub.core.metals import MetalSite, Ligand
from prothub.core.disulfides import DisulfidePair

from _charmm36 import have_topologies, TOPOLOGY_SKIP

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def test_toppar_index():
    if not have_topologies():
        print(TOPOLOGY_SKIP)
        return
    kr = TP.known_residues()
    assert "ALA" in kr and "TIP3" in kr, "base residues must index"
    # HEME resolves to a heme stream file if the pool is downloaded; either way
    # select_topologies must never crash and must flag unknowns.
    files, unmatched = TP.select_topologies(["ALA", "GLY", "HOH", "SOD"])
    assert files, "must pick at least the base files"
    assert unmatched == [], f"standard residues unexpectedly unmatched: {unmatched}"
    _, un2 = TP.select_topologies(["ALA", "ZZZ", "QQQ"])
    assert set(un2) == {"ZZZ", "QQQ"}, un2
    # the resolver dedups: it should never return more files than the pool has.
    assert len(files) <= len(TP.topology_files())
    print(f"toppar index/select OK ({len(kr)} residues; picked {len(files)} files)")


# Synthetic (not derived from any licensed CHARMM/MacKerell content) fixture
# for truncation-alias tests: two fake residues that both truncate to "ZORB"
# at PDB's 4-character resName width, mirroring the real case that motivated
# this feature (cardiolipin's TOCL1/-2, TMCL1/-2, ... — confirmed against a
# real CHARMM-GUI-generated PDB this session) without depending on any
# actual MacKerell-lab file being present in the local pool (it's licensed
# content the repo deliberately doesn't redistribute — see .gitignore).
_ZORB_STR = """read rtf card append flex

RESI ZORB1        1.00 ! synthetic test fixture -- fake ion, reuses SOD's atom type
GROUP
ATOM SOD  SOD  1.00
PATCHING FIRST NONE LAST NONE

RESI ZORB2        2.00 ! synthetic test fixture -- fake ion, reuses SOD's atom type
GROUP
ATOM SOD  SOD  2.00
PATCHING FIRST NONE LAST NONE

RESI TRIO1        1.00 ! synthetic test fixture -- atom-count disambiguation (1 atom)
GROUP
ATOM SOD  SOD  1.00
PATCHING FIRST NONE LAST NONE

RESI TRIO2        2.00 ! synthetic test fixture -- atom-count disambiguation (2 atoms)
GROUP
ATOM SOD  SOD  1.00
ATOM CLA  CLA  1.00
PATCHING FIRST NONE LAST NONE

RESI TRIO3        3.00 ! synthetic test fixture -- atom-count disambiguation (3 atoms)
GROUP
ATOM SOD  SOD  1.00
ATOM CLA  CLA  1.00
ATOM POT  POT  1.00
PATCHING FIRST NONE LAST NONE

END
"""


def _with_zorb_fixture(fn):
    """Drop _ZORB_STR into the real user-toppar dir for the duration of
    ``fn()``, then remove it and refresh the index either way."""
    path = TP.USER_TOPPAR_DIR / "_zorb_test.str"
    TP.USER_TOPPAR_DIR.mkdir(parents=True, exist_ok=True)
    path.write_text(_ZORB_STR)
    TP.refresh()
    try:
        fn()
    finally:
        path.unlink(missing_ok=True)
        TP.refresh()


def test_truncation_alias():
    """PDB's resName field is only 4 characters, so a real 5+ character
    topology name can only ever appear truncated in a PDB.
    find_truncation_candidates + resname_aliases threading is what lets a
    user resolve that instead of Generate PSF just failing on an "unknown"
    residue."""
    if not have_topologies():
        print(TOPOLOGY_SKIP)
        return
    def body():
        matched, unmatched = TP.check_residues(["ALA", "ZORB"])
        assert unmatched == ["ZORB"], unmatched

        candidates = TP.find_truncation_candidates(unmatched)
        assert candidates == {"ZORB": ["ZORB1", "ZORB2"]}, candidates

        # a name with no truncation candidates at all is simply omitted, not a KeyError
        none_found = TP.find_truncation_candidates(["ALA", "ZZZZ"])
        assert none_found == {}, none_found

        # a matched (non-truncated) name never reaches find_truncation_candidates
        # in the first place, but confirm the helper doesn't false-positive on one
        already_matched = TP.find_truncation_candidates(["ALA"])
        assert already_matched == {}, already_matched

        # resolving the ambiguity (as if the user picked ZORB2 in the UI) must
        # flow through check_residues/select_topologies/select_parameters
        aliases = {"ZORB": "ZORB2"}
        matched2, unmatched2 = TP.check_residues(["ZORB"], resname_aliases=aliases)
        assert unmatched2 == [] and matched2 == ["ZORB"], (matched2, unmatched2)

        tops, top_unmatched = TP.select_topologies({"ZORB"}, resname_aliases=aliases)
        assert not top_unmatched, top_unmatched
        assert any(t.name == "_zorb_test.str" for t in tops), [t.name for t in tops]

        # an ambiguous name with NO alias supplied stays genuinely unmatched --
        # guessing would silently build the wrong (charge-mismatched) structure
        tops_noalias, unmatched_noalias = TP.select_topologies({"ZORB"})
        assert unmatched_noalias == ["ZORB"], unmatched_noalias
        print(f"truncation-alias resolution OK (ZORB -> {candidates['ZORB']}, "
              f"resolved ZORB2 selects {[t.name for t in tops if t.name == '_zorb_test.str']})")

        # atom-count disambiguation: mirrors the real ubiquinol case
        # (UQOL1..UQOL10, one isoprene unit = 13 atoms apart, all truncating
        # to "UQOL" in a PDB) -- TRIO1/2/3 truncate to "TRIO" and have 1/2/3
        # atoms respectively.
        assert TP.resi_atom_count("ZORB1") == 1, TP.resi_atom_count("ZORB1")
        assert TP.resi_atom_count("TRIO2") == 2, TP.resi_atom_count("TRIO2")
        assert TP.resi_atom_count("TRIO3") == 3, TP.resi_atom_count("TRIO3")
        assert TP.resi_atom_count("NOPE") is None

        trio_unfiltered = TP.find_truncation_candidates(["TRIO"])
        assert trio_unfiltered == {"TRIO": ["TRIO1", "TRIO2", "TRIO3"]}, trio_unfiltered

        # knowing the real structure's atom count narrows a 3-way ambiguity
        # down to the one candidate that actually matches -- this is what
        # turns it into an auto-resolve upstream in main_window.py.
        trio_narrowed = TP.find_truncation_candidates(["TRIO"], atom_counts={"TRIO": 2})
        assert trio_narrowed == {"TRIO": ["TRIO2"]}, trio_narrowed

        # a count that matches nothing (e.g. missing hydrogens in the PDB)
        # must fall back to the full unfiltered list, not an empty one --
        # there should still be something to offer the user.
        trio_mismatch = TP.find_truncation_candidates(["TRIO"], atom_counts={"TRIO": 999})
        assert trio_mismatch == {"TRIO": ["TRIO1", "TRIO2", "TRIO3"]}, trio_mismatch
        print("atom-count disambiguation OK (TRIO narrows 3 -> 1 by real atom count, "
              "falls back to unfiltered on a mismatch)")

        # nearest-match suggestion: for a real instance that doesn't exactly
        # match ANY candidate (e.g. a deprotonated residue one atom short of
        # every pool variant), closest_candidate_by_atom_count picks the
        # nearest one as a hint -- but this is only ever a UI suggestion, it
        # must never get applied on its own (find_truncation_candidates
        # above already proved a mismatched count falls back to the full
        # unfiltered list, not a silent pick).
        closest = TP.closest_candidate_by_atom_count(trio_mismatch["TRIO"], 4)
        assert closest == "TRIO3", (
            "4 is closest to TRIO3's 3 atoms (diff 1) vs TRIO2's 2 (diff 2) "
            "vs TRIO1's 1 (diff 3)", closest)
        assert TP.closest_candidate_by_atom_count(["NOPE1", "NOPE2"], 5) is None, (
            "no candidate has a known atom count -- no hint to give")
        print("closest-by-atom-count suggestion OK (TRIO3 nearest to a 4-atom instance)")

    _with_zorb_fixture(body)


def test_downloader_parse_and_extract():
    # newest-tarball parser (year dominates month, ignores oddballs)
    html = ("toppar_c36_jul24.tgz toppar_c36_feb26.tgz "
            "toppar_c36_aug15.tgz toppar_c36_jul16_mass_orig.tgz")
    assert TD.latest_tarball_name(page_html=html) == "toppar_c36_feb26.tgz"
    assert TD.latest_tarball_name(page_html="junk") == TD.DEFAULT_TARBALL

    # selection guard
    assert TD._wanted("toppar/stream/lipid/x.str") == "stream/lipid/x.str"
    assert TD._wanted("toppar/top_all36_prot.rtf") == "top_all36_prot.rtf"
    assert TD._wanted("toppar/metals/CHARMM_METAL/y.inp") is None
    assert TD._wanted("toppar/stream/cphmd/z.str") is None
    assert TD._wanted("../evil.str") is None
    assert TD._wanted("/abs/evil.rtf") is None
    assert TD._wanted("toppar/stream/prot/a_for_new_psf_gen_code_2022.str") is None

    # build a tiny in-memory tarball and extract it
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        def add(name, body):
            data = body.encode()
            ti = tarfile.TarInfo(name); ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))
        add("toppar/top_all36_prot.rtf", "RESI FOO 0.0\n")
        add("toppar/stream/lipid/mylip.str", "RESI POPX 0.0\n")
        add("toppar/metals/CHARMM_METAL/skip.inp", "junk")
        add("../evil.str", "RESI EVIL 0.0\n")
    with tempfile.TemporaryDirectory() as tmp:
        written = TD.extract_tarball(buf.getvalue(), Path(tmp))
        got = set(written)
        assert "top_all36_prot.rtf" in got
        assert str(Path("stream", "lipid", "mylip.str")) in got
        assert not any("metal" in w.lower() or "evil" in w.lower() for w in written)
        assert (Path(tmp) / "stream" / "lipid" / "mylip.str").exists()
    print(f"downloader parse + extraction guard OK ({len(written)} files)")


def test_metal_detection():
    u = mda.Universe(D / "3PTB.pdb")
    sites = MET.detect_sites(u)
    assert len(sites) == 1, f"expected 1 metal site in 3PTB, got {len(sites)}"
    s = sites[0]
    assert s.element == "CA" and s.coordination == 6, s.label()
    donors = {L.resname for L in s.ligands}
    assert {"GLU", "ASN", "VAL", "HOH"} <= donors, donors
    # calcium ligands here are carboxylate/backbone O / water -> nothing to deprotonate
    assert not any(L.deprotonate for L in s.ligands)
    # Regression: CHARMM36 has no generic bonded parameters for a metal-donor
    # bond (a real NAMD failure this default was added after — Ca coordinating
    # Glu70 + a water in this exact structure, both unparameterized) — a
    # non-heme metal's ligands must all default un-*bonded*, not auto-bonded,
    # even though they're still confirmed (`include`) coordinating contacts
    # (used by e.g. protonation-conflict cross-checks) — see
    # prothub.core.metals' module docstring on why these are separate questions.
    assert all(L.include for L in s.ligands), (
        "a detected contact still counts as a confirmed ligand by default", s.ligands)
    assert not any(L.bond for L in s.ligands), (
        "generic (non-heme) metal ligands must default un-bonded", s.ligands)
    print("metal detection (3PTB Ca, 6 O donors) OK")


def test_metal_detection_heme_default_bond():
    """A canonical heme's axial His has real CHARMM parameters (the library
    PHEM patch) and must default bond=True; everything else at any metal
    site — including a second, non-His donor at the very same heme — has
    none and must default bond=False (though still include=True, a confirmed
    ligand). Exercises detect_sites() itself (not hand-built MetalSite/Ligand
    fixtures like test_patch_render below), since the default is computed
    there. resname="HEME" alone is enough to mark the site as a canonical
    heme (HEME_RESNAMES), no pyrrole nitrogens needed."""
    n = 3
    u = mda.Universe.empty(n, n_residues=n, atom_resindex=list(range(n)), trajectory=True)
    u.add_TopologyAttr("names", ["FE", "NE2", "OH2"])
    u.add_TopologyAttr("resnames", ["HEME", "HIS", "TIP3"])
    u.add_TopologyAttr("resids", [1, 50, 60])
    u.add_TopologyAttr("chainIDs", ["A"] * n)
    # axial His NE2 and a water O both within the Fe cutoff (2.8 A).
    u.atoms.positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 2.1], [0.0, 0.0, -2.2]]

    sites = MET.detect_sites(u)
    assert len(sites) == 1, sites
    site = sites[0]
    assert site.element == "FE" and site.is_heme, "resname HEME must be recognized as a heme site"

    his_lig = next(L for L in site.ligands if L.resname == "HIS")
    water_lig = next(L for L in site.ligands if L.resname == "TIP3")
    assert his_lig.include and water_lig.include, "both are confirmed coordinating contacts"
    assert his_lig.bond, "canonical heme's axial His must default to bonded (real PHEM parameters)"
    assert not water_lig.bond, (
        "a non-His donor at the same heme has no parameters either and must default un-bonded")
    print("metal detection heme-default-bond OK (axial His bonded, water confirmed but un-bonded)")


def test_patch_render():
    # synthetic Zn(His NE2 / Cys SG / Asp OD1); His & Cys should deprotonate.
    # bond=True here stands in for the user opting these in (has matching
    # parameters) -- detect_sites() itself would default all three False on
    # a generic (non-heme) site; build_patches() only emits a patch for the
    # ones actually flagged for bonding.
    site = MetalSite(index=100, segid="", chain="A", resid=300, resname="ZN",
                     name="ZN", element="ZN", ligands=[
        Ligand(10, "", "A", 50, "HIS", "NE2", "N", 2.1, bond=True, deprotonate=True, delete_atom="HE2"),
        Ligand(20, "", "A", 60, "CYS", "SG", "S", 2.3, bond=True, deprotonate=True, delete_atom="HG1"),
        Ligand(30, "", "A", 70, "ASP", "OD1", "O", 2.2, bond=True)])
    ps = PA.build_patches([site])
    names = {100: ("IHET", 300, "ZN2"), 10: ("AP1", 50, "NE2"),
             20: ("AP1", 60, "SG"), 30: ("AP1", 70, "OD1")}
    r = PA.render(ps, lambda i: names.get(i))
    assert r.regenerate is True
    assert r.patch_lines == ["patch MZ01 IHET:300 AP1:50 AP1:60 AP1:70"], r.patch_lines
    assert "BOND 1ZN2  2NE2" in r.pres_text
    assert "DELETE ATOM 2HE2" in r.pres_text and "DELETE ATOM 3HG1" in r.pres_text
    assert "DELETE ATOM 4" not in r.pres_text, "carboxylate must not be deprotonated"

    # dropping a ligand (user unchecked it) removes its bond
    site.ligands[1].include = False
    r2 = PA.render(PA.build_patches([site]), lambda i: names.get(i))
    assert "3SG" not in r2.pres_text and "2NE2" in r2.pres_text

    # canonical heme + His -> named PHEM patch, no regenerate
    heme = MetalSite(index=1, segid="", chain="A", resid=600, resname="HEME",
                     name="FE", element="FE", is_heme=True, ligands=[
        Ligand(2, "", "A", 90, "HIS", "NE2", "N", 2.0, bond=True, deprotonate=True, delete_atom="HE2")])
    ph = PA.build_patches([heme])
    assert ph.calls[0].name == "PHEM" and ph.calls[0].named and ph.calls[0].no_regenerate
    rh = PA.render(ph, lambda i: {1: ("HP1", 600, "FE"), 2: ("AP1", 90, "NE2")}.get(i))
    assert rh.patch_lines == ["patch PHEM AP1:90 HP1:600"], rh.patch_lines
    assert rh.regenerate is False, "library PHEM supplies its own angles"
    print("patch render (generic Zn deprotonation + named PHEM) OK")


def test_disulfide_detection():
    """3PTB (bovine trypsin) has 6 real SSBOND records — verified straight from
    the PDB file's own SSBOND lines: (22,157) 2.09, (42,58) 2.04, (128,232)
    2.04, (136,201) 2.04, (168,182) 2.06, (191,220) 2.08. detect_pairs must
    find exactly these, geometrically, with no PDB-header parsing involved."""
    u = mda.Universe(D / "3PTB.pdb")
    pairs = DIS.detect_pairs(u)
    assert len(pairs) == 6, f"expected 6 disulfides in 3PTB, got {len(pairs)}"
    got = {frozenset({p.resid_a, p.resid_b}) for p in pairs}
    expected = {frozenset(x) for x in
                [(22, 157), (42, 58), (128, 232), (136, 201), (168, 182), (191, 220)]}
    assert got == expected, (got, expected)
    assert all(1.9 <= p.distance <= 2.2 for p in pairs), [p.distance for p in pairs]
    assert all(p.include and not p.conflict for p in pairs)
    print(f"disulfide detection (3PTB, 6 real SSBONDs) OK "
          f"({[round(p.distance, 2) for p in pairs]})")


def test_disulfide_patch_render():
    pairs = [DisulfidePair(index_a=10, chain_a="A", resid_a=22,
                          index_b=20, chain_b="A", resid_b=157, distance=2.09)]
    ps = PA.build_disulfide_patches(pairs)
    assert ps.calls[0].name == "DISU" and ps.calls[0].named
    assert ps.calls[0].slots == [10, 20]

    names = {10: ("SEG1", 22, "SG"), 20: ("SEG1", 157, "SG")}
    r = PA.render(ps, lambda i: names.get(i))
    assert r.patch_lines == ["patch DISU SEG1:22 SEG1:157"], r.patch_lines
    assert r.regenerate is True
    assert r.pres_text == "", "named library patch must not auto-generate a PRES block"

    # excluding a pair means no patch call at all
    pairs[0].include = False
    ps2 = PA.build_disulfide_patches(pairs)
    assert ps2.calls == [] and len(ps2.notes) == 0
    print("disulfide patch render (named DISU, no auto-PRES) OK")


def test_disulfide_metal_conflict():
    pairs = [
        DisulfidePair(index_a=10, chain_a="A", resid_a=42,
                     index_b=20, chain_b="A", resid_b=58, distance=2.04),
        DisulfidePair(index_a=30, chain_a="A", resid_a=168,
                     index_b=40, chain_b="A", resid_b=182, distance=2.06),
    ]
    # a synthetic metal site claiming CYS 42's SG as a confirmed ligand
    site = MetalSite(index=100, segid="", chain="A", resid=300, resname="ZN",
                     name="ZN", element="ZN", ligands=[
        Ligand(10, "", "A", 42, "CYS", "SG", "S", 2.3, deprotonate=True, delete_atom="HG1")])

    newly = DIS.flag_metal_conflicts(pairs, [site])
    assert len(newly) == 1 and newly[0].resid_a == 42
    assert pairs[0].conflict and not pairs[0].include, (
        "conflicted pair must be auto-unconfirmed on first detection")
    assert not pairs[1].conflict, "unrelated pair must be untouched"

    # dropping the metal ligand clears the conflict (same as protonation's
    # metal-conflict cross-check)
    site.ligands[0].include = False
    DIS.flag_metal_conflicts(pairs, [site])
    assert not pairs[0].conflict, "conflict must clear when the metal ligand is dropped"
    print("disulfide/metal-conflict cross-check OK (CYS 42 flagged, clears when ligand dropped)")


def test_parameter_pool():
    """select_parameters mirrors select_topologies but for .prm files: base
    .rtf topology files get their correspondingly-named .prm; a .str/.top/
    .inp stream file's own bundled parameter block is extracted into a
    standalone .prm when it has real entries (see test_extract_param_section
    below) — BEN.str's own block is present but empty (every CGenFF term
    there is penalty=0.000, i.e. matched "by analogy" to an existing base
    entry rather than a new one), so its real parameters live in the base
    CGenFF set, always pulled in for any user-pool import regardless of
    whether anything else in the structure already needed it."""
    pool_files = TP.parameter_files()
    if not pool_files:
        print("SKIP parameter pool: CHARMM36 .prm files not downloaded "
              "(base_files()/select_parameters must still degrade gracefully)")
        files, unmatched = TP.select_parameters(["ALA", "GLY", "TIP3"])
        assert files == [], "no .prm pool -> no parameter files, not a crash"
        return

    # a protein + water + user-imported CGenFF ligand (BEN) structure
    files, unmatched = TP.select_parameters({"ALA", "GLY", "TIP3", "BEN"})
    names = {p.name for p in files}
    assert "par_all36m_prot.prm" in names, names
    assert "par_all36_cgenff.prm" in names, names
    assert "par_all36_cgenff_increments.prm" in names, (
        "increments must always accompany par_all36_cgenff.prm", names)
    # No raw .str ever shows up directly — genuinely self-contained streams
    # (or ones whose own parameter block is empty, like BEN.str) never
    # appear as-is; only a *derived* .prm (see test_extract_param_section)
    # or nothing at all.
    assert not any(n.endswith(".str") for n in names), (
        "raw .str files must never appear directly as parameter files", names)
    assert "BEN.prm" not in names and "BEN_extracted.prm" not in names, (
        "BEN.str's own parameter block is empty -- nothing to extract for it "
        "specifically; its coverage comes from the base CGenFF set", names)
    assert unmatched == [], unmatched

    # Base CGenFF pairing must not depend on some *other* residue coincidentally
    # needing it too -- a structure with only the CGenFF ligand still needs it.
    ben_only_files, ben_only_unmatched = TP.select_parameters({"BEN"})
    ben_only_names = {p.name for p in ben_only_files}
    assert "par_all36_cgenff.prm" in ben_only_names, ben_only_names
    assert ben_only_unmatched == [], ben_only_unmatched

    # an unrecognised residue is reported the same way select_topologies does
    _, un2 = TP.select_parameters(["ALA", "ZZZ"])
    assert un2 == ["ZZZ"], un2

    # never returns more files than the whole pool has
    assert len(files) <= len(pool_files)
    print(f"parameter pool select OK ({len(pool_files)} .prm in pool; "
          f"picked {sorted(names)})")


def test_extract_param_section():
    """_extract_param_section/_has_param_entries/_ensure_extracted_param_file
    — the machinery behind test_parameter_pool's BEN case above, exercised
    directly against synthetic stream files so both the "nothing to extract"
    and "has real content" paths are covered, not just BEN's empty one."""
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        empty_str = Path(td) / "EMPTY.str"
        empty_str.write_text(
            "read rtf card append\n"
            "RESI EMPTY 0.0\n"
            "ATOM C1 CG321 0.0\n"
            "END\n\n"
            "read param card flex append\n"
            "BONDS\n\n"
            "ANGLES\n\n"
            "END\n"
        )
        section = TP._extract_param_section(empty_str)
        assert not TP._has_param_entries(section), section
        assert TP._ensure_extracted_param_file(empty_str) is None

        real_str = Path(td) / "REAL.str"
        real_str.write_text(
            "read rtf card append\n"
            "RESI REAL 0.0\n"
            "ATOM C1 CG321 0.0\n"
            "END\n\n"
            "read param card flex append\n"
            "BONDS\n"
            "CG321  CG321   222.500     1.5300 ! made up, for this test only\n"
            "END\n"
        )
        section2 = TP._extract_param_section(real_str)
        assert TP._has_param_entries(section2), section2
        assert "CG321  CG321" in section2

        orig_dir = TP.EXTRACTED_PARAMS_DIR
        TP.EXTRACTED_PARAMS_DIR = Path(td) / "extracted"
        try:
            derived = TP._ensure_extracted_param_file(real_str)
            assert derived is not None and derived.exists()
            assert derived.parent == TP.EXTRACTED_PARAMS_DIR, (
                "must never be written alongside the source -- the source "
                "can live in a read-only/system location (e.g. VMD's own "
                "bundled toppar_water_ions_namd.str)")
            assert "CG321  CG321" in derived.read_text()

            # cached: unchanged source -> same mtime, not rewritten needlessly.
            first_mtime = derived.stat().st_mtime
            derived2 = TP._ensure_extracted_param_file(real_str)
            assert derived2 == derived and derived2.stat().st_mtime == first_mtime
        finally:
            TP.EXTRACTED_PARAMS_DIR = orig_dir
    print("param-section extraction OK (empty block -> None, real block -> cached derived .prm)")


def test_ligand_mol2():
    u = mda.Universe(D / "3PTB.pdb")
    groups = IM.ligand_groups(u)
    names = {g.resname for g in groups}
    assert "BEN" in names, f"benzamidine ligand not listed: {names}"
    ben = next(g for g in groups if g.resname == "BEN")
    assert ben.n_atoms == 9 and not ben.has_hydrogens, (ben.n_atoms, ben.has_hydrogens)

    if not IM.have_backend():
        print("SKIP mol2 export: no OpenBabel/RDKit backend")
        return
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "BEN.mol2"
        r = IM.export_mol2(u, "BEN", out, pH=7.0)
        assert r.ok, r.error
        assert out.exists() and "@<TRIPOS>ATOM" in out.read_text()
        # OpenBabel adds hydrogens and gets the amidinium (+1); RDKit fallback may
        # only manage connectivity — accept either but require a valid MOL2.
        if r.tool == "openbabel":
            assert r.n_atoms == 18 and r.net_charge == 1, (r.n_atoms, r.net_charge)
        readback = mda.Universe(str(out))
        assert readback.atoms.n_atoms == r.n_atoms
    print(f"ligand MOL2 export OK (BEN via {r.tool}: {r.n_atoms} atoms, "
          f"charge {r.net_charge})")


def main():
    test_toppar_index()
    test_truncation_alias()
    test_downloader_parse_and_extract()
    test_metal_detection()
    test_metal_detection_heme_default_bond()
    test_patch_render()
    test_disulfide_detection()
    test_disulfide_patch_render()
    test_disulfide_metal_conflict()
    test_parameter_pool()
    test_extract_param_section()
    test_ligand_mol2()
    print("\nTOPPAR / METALS / PATCHES OK")


if __name__ == "__main__":
    main()
