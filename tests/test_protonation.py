"""Headless tests for PropKa-based protonation state prediction and its
translation into CHARMM patches/resnames for PSF generation.

Skips gracefully if PropKa isn't installed. The PSF-integration part
additionally skips if VMD isn't installed. Qt-free.
Run: .venv/bin/python tests/test_protonation.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.builds.charmm import protonation as PR
from prothub.builds.charmm import patches as PA
from prothub.builds.charmm import psfbuilder as PB

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    if not PR.HAVE_PROPKA:
        print("SKIP: PropKa not installed")
        print("PROTONATION OK (skipped)")
        return

    u = mda.Universe(D / "1UBQ.pdb")

    # --- basic scan: one verdict per titratable residue, nothing raises ---
    scan = PR.predict(u, pH=7.0)
    assert scan.ok, scan.error
    n_asp = u.select_atoms("resname ASP").residues.n_residues
    n_glu = u.select_atoms("resname GLU").residues.n_residues
    n_lys = u.select_atoms("resname LYS").residues.n_residues
    n_his = u.select_atoms("resname HIS HSD HSE HSP").residues.n_residues
    got = {g: len([v for v in scan.verdicts if v.group == g])
           for g in ("ASP", "GLU", "LYS", "HIS")}
    assert got == {"ASP": n_asp, "GLU": n_glu, "LYS": n_lys, "HIS": n_his}, got
    print(f"scan @ pH 7: {len(scan.verdicts)} titratable residues "
          f"({len(scan.changed())} away from default)")

    # --- deterministic extremes: pH 0 must protonate every Asp/Glu with a
    # resolved pKa (ASPP/GLUP); pH 0 must NOT deprotonate Lys (needs pH > pKa) ---
    scan_lo = PR.predict(u, pH=0.0)
    asp_glu = [v for v in scan_lo.verdicts if v.group in ("ASP", "GLU") and v.pka is not None]
    assert asp_glu, "expected at least one Asp/Glu with a resolved pKa"
    assert all(v.state in ("ASPP", "GLUP") for v in asp_glu), \
        [(v.resname, v.resid, v.pka, v.state) for v in asp_glu]
    assert all(v.state == "default" for v in scan_lo.verdicts if v.group == "LYS"), \
        "pH 0 should never deprotonate a Lys"
    print(f"pH 0 forces {len(asp_glu)} Asp/Glu residue(s) to ASPP/GLUP, as expected")

    # --- His resname rewrite: HSP is applied to a copy, original untouched ---
    his = next(v for v in scan.verdicts if v.group == "HIS")
    forced = PR.Verdict(resindex=his.resindex, index=his.index, segid=his.segid,
                        chain=his.chain, resid=his.resid, resname=his.resname,
                        group="HIS", pka=None, state="HSP", include=True)
    u2 = PR.apply_his_states(u, [forced])
    assert u2 is not u, "a rename should return a copy, not mutate in place"
    assert u2.residues[his.resindex].resname == "HSP"
    assert u.residues[his.resindex].resname != "HSP", "original must be untouched"
    assert PR.apply_his_states(u, []) is u, "no verdicts -> no copy needed"
    print(f"His resname rewrite OK (resid {his.resid} -> HSP on a copy only)")

    # --- verdicts -> psfgen patches: only Asp/Glu/Lys, never HIS ---
    fake = [
        PR.Verdict(0, 0, "", "A", 10, "ASP", "ASP", 3.0, "ASPP", True),
        PR.Verdict(1, 1, "", "A", 20, "GLU", "GLU", 3.5, "GLUP", True),
        PR.Verdict(2, 2, "", "A", 30, "LYS", "LYS", 11.0, "LSN", True),
        PR.Verdict(3, 3, "", "A", 40, "HIS", "HIS", 6.5, "HSP", True),   # must be skipped
        PR.Verdict(4, 4, "", "A", 50, "ASP", "ASP", 4.0, "default", False),  # unconfirmed
    ]
    ps = PA.build_protonation_patches(fake)
    names = sorted(c.name for c in ps.calls)
    assert names == ["ASPP", "GLUP", "LSN"], names
    assert all(c.named for c in ps.calls), "protonation patches are library patches"
    print(f"build_protonation_patches: {names} (HIS/unconfirmed correctly excluded)")

    # --- metal-conflict cross-check: 3PTB's GLU 70 coordinates Ca2+ (via OE1)
    # and is independently PropKa-flagged for protonation at pH 7 (pKa 7.06) —
    # a real conflict PropKa can't see on its own, since it never looks at the
    # bound ion at all ---
    from prothub.core import metals as MET
    u3 = mda.Universe(D / "3PTB.pdb")
    sites = MET.detect_sites(u3)
    scan3 = PR.predict(u3, pH=7.0)
    glu70 = next(v for v in scan3.verdicts if v.resid == 70 and v.group == "GLU")
    assert glu70.state == "GLUP" and glu70.include, "test assumes GLU70 is flagged at pH 7"

    newly = PR.flag_metal_conflicts(scan3.verdicts, sites)
    assert glu70 in newly, "GLU 70 should be newly flagged as a metal-ligand conflict"
    assert glu70.conflict and not glu70.include, (
        "a metal-coordinating residue should be auto-unconfirmed on first detection")

    # re-flagging must not clobber a user's deliberate re-confirmation
    glu70.include = True
    newly2 = PR.flag_metal_conflicts(scan3.verdicts, sites)
    assert glu70 not in newly2, "an already-flagged conflict should not report again"
    assert glu70.include is True, "a persisting conflict must not override the user's re-confirmation"
    assert glu70.conflict, "the warning label should still be shown"

    # dropping the metal ligand confirmation clears the conflict
    for site in sites:
        for L in site.ligands:
            L.include = False
    PR.flag_metal_conflicts(scan3.verdicts, sites)
    assert glu70.conflict == "", "conflict should clear once the metal ligand is unconfirmed"
    print("metal-conflict cross-check OK (GLU 70 flagged, override respected, clears when ligand dropped)")

    if PB.find_vmd() is None:
        print("SKIP: VMD not found — PSF-integration part unverified")
        print("PROTONATION OK (skipped PSF integration)")
        return

    td = Path(tempfile.mkdtemp())

    # --- integration: an ASPP/GLUP patch actually changes the built PSF, not
    # just discarded like the old amber-hydrogens approach was ---
    base_res = PB.generate_psf(u, td / "base.psf")
    assert base_res.ok, base_res.error

    changed_patches = PA.build_protonation_patches(scan_lo.verdicts)
    assert changed_patches.calls, "expected at least one Asp/Glu patch at pH 0"
    patched_res = PB.generate_psf(u, td / "patched.psf", patches=changed_patches)
    assert patched_res.ok, patched_res.error
    assert patched_res.patches_applied, "no protonation patch was applied"
    # every applied patch here is ASPP/GLUP, each adding exactly one hydrogen
    assert patched_res.n_atoms == base_res.n_atoms + len(changed_patches.calls), (
        patched_res.n_atoms, base_res.n_atoms, len(changed_patches.calls))
    print(f"  ASPP/GLUP patch(es) applied: {patched_res.patches_applied} "
          f"({base_res.n_atoms} -> {patched_res.n_atoms} atoms)")

    # --- integration: a forced HSP resname rewrite survives autopsf unchanged
    # (autopsf's own aliasing only rewrites plain HIS -> HSD; it must leave an
    # already-valid HSP residue alone) ---
    u_hsp = PR.apply_his_states(u, [forced])
    hsp_res = PB.generate_psf(u_hsp, td / "hsp.psf")
    assert hsp_res.ok, hsp_res.error
    up = mda.Universe(str(td / "hsp.psf"))
    hsp_atoms = up.select_atoms(f"resname HSP and resid {his.resid}")
    assert hsp_atoms.n_atoms > 0, "the forced His should have built as HSP, not HSD"
    print(f"  forced His {his.resid} -> HSP survived autopsf intact "
          f"({hsp_atoms.n_atoms} atoms)")

    print("\nPROTONATION OK")


if __name__ == "__main__":
    main()
