"""Headless tests for rebuilding missing residues (PDBFixer).

Self-contained: synthesises internal/terminal gaps by dropping residues from a
stretch of 1UBQ while keeping them in a SEQRES header, then checks they are
rebuilt (or correctly skipped). Skips cleanly if pdbfixer/openmm aren't present.

Run: .venv/bin/python tests/test_rebuild.py
"""
import os
import sys
import tempfile
import time
import warnings
from pathlib import Path

warnings.simplefilter("ignore")

import MDAnalysis as mda
import numpy as np

from prothub.core import rebuild as R

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _make_gapped(drop_resids) -> str:
    """A PDB of 1UBQ residues 2..11 with ``drop_resids`` removed from the ATOM
    records but retained in a full SEQRES header (i.e. crystallographic gaps)."""
    u = mda.Universe(D / "1UBQ.pdb")
    ag = u.select_atoms("protein and resid 2:11")
    resids = list(dict.fromkeys(int(r) for r in ag.resids))
    resnames = [ag.select_atoms(f"resid {r}").residues[0].resname for r in resids]

    fd, full = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    ag.write(full)
    lines = Path(full).read_text().splitlines()
    os.unlink(full)

    chain = next((l[21] for l in lines if l.startswith(("ATOM", "HETATM"))), "A")
    chain = chain if chain.strip() else "A"
    seqres = f"SEQRES   1 {chain} {len(resnames):>4}  " + " ".join(resnames)
    kept = [l for l in lines if l.startswith(("ATOM", "HETATM"))
            and int(l[22:26]) not in set(drop_resids)]
    fd, gap = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(gap).write_text(seqres + "\n" + "\n".join(kept) + "\nEND\n")
    return gap


def _make_hetero_boundary_gapped() -> str:
    """1UBQ residues 2..9 (all present), SEQRES declaring 2..11 (residues 10
    and 11 genuinely missing -- a real open C-terminal gap), plus a
    same-chain-lettered ``LIG`` HETATM residue placed 50 A away right after
    a real ``TER`` -- exactly the shape of a deposited structure whose
    ligand shares its receptor's own chain letter (e.g. 6GDG's chain A
    protein + bound agonist NEC). The TER here is real, matching a genuine
    file; the regression this guards is that ``universe_to_pdb_string``
    drops it on the round trip through a live universe, not that this
    fixture is malformed."""
    u = mda.Universe(D / "1UBQ.pdb")
    ag = u.select_atoms("protein and resid 2:9")
    resids = list(dict.fromkeys(int(r) for r in ag.resids))
    resnames = [ag.select_atoms(f"resid {r}").residues[0].resname for r in resids]

    fd, full = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    ag.write(full)
    lines = [l for l in Path(full).read_text().splitlines() if l.startswith("ATOM")]
    os.unlink(full)

    chain = lines[0][21]
    # SEQRES also covers residues 10-11, never modeled here -- the real gap.
    seqres = (f"SEQRES   1 {chain} {len(resnames) + 2:>4}  "
             + " ".join(resnames + ["ALA", "ALA"]))
    lig = (f"HETATM 9001  C1  LIG {chain} 100      50.000  50.000  50.000"
          "  1.00  0.00           C")
    fd, gap = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(gap).write_text(
        seqres + "\n" + "\n".join(lines) + f"\nTER\n{lig}\nEND\n")
    return gap


def _make_fusion_gapped(renumber, drop_resids=()) -> str:
    """A PDB of 1UBQ residues 2..11, SEQRES listing the true (biological)
    sequence order unchanged, but with the ATOM records for ``renumber``
    (``{old_resid: new_resid}``) relabelled to a numbering range disjoint
    from the rest of the chain while staying in the same file position --
    mirroring an engineered fusion/chimera construct (e.g. a GPCR
    crystallized with an inserted T4-lysozyme domain numbered 1000+, with
    the receptor's own numbering resuming afterwards). ``drop_resids``
    (checked against the *renumbered* ids) additionally removes residues to
    create a real gap elsewhere in the same chain, so both effects can be
    exercised together on one fixture."""
    u = mda.Universe(D / "1UBQ.pdb")
    ag = u.select_atoms("protein and resid 2:11")
    resids = list(dict.fromkeys(int(r) for r in ag.resids))
    resnames = [ag.select_atoms(f"resid {r}").residues[0].resname for r in resids]

    fd, full = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    ag.write(full)
    lines = Path(full).read_text().splitlines()
    os.unlink(full)

    chain = next((l[21] for l in lines if l.startswith(("ATOM", "HETATM"))), "A")
    chain = chain if chain.strip() else "A"
    seqres = f"SEQRES   1 {chain} {len(resnames):>4}  " + " ".join(resnames)

    out = []
    for l in lines:
        if not l.startswith(("ATOM", "HETATM")):
            continue
        old_resid = int(l[22:26])
        new_resid = renumber.get(old_resid, old_resid)
        if new_resid in set(drop_resids):
            continue
        out.append(f"{l[:22]}{new_resid:>4}{l[26:]}")
    fd, gap = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(gap).write_text(seqres + "\n" + "\n".join(out) + "\nEND\n")
    return gap


def _make_icode_gapped() -> str:
    """A minimal synthetic PDB: chain A modeled only at resid 1 (MET) and 2
    (GLN) -- both present, so there is no ATOM-level hole for PDBFixer to
    find by simple resid arithmetic -- with SEQRES declaring 3 extra
    residues between them (LYS x3) and a REMARK 465 block explicitly
    listing those 3 as missing, at insertion-coded positions 1A/1B/1C.
    Mirrors a real gap (7YMH, chain A, Glu214-Leu262 -- 125 residues, all
    insertion-coded) that plain ``anchor_after - anchor_before - 1``
    arithmetic between the two flanking resolved residues (here: 0 slots)
    would otherwise reject outright."""
    u = mda.Universe(D / "1UBQ.pdb")
    ag = u.select_atoms("protein and resid 1:2")
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    ag.write(tmp)
    lines = [l for l in Path(tmp).read_text().splitlines()
             if l.startswith(("ATOM", "HETATM"))]
    os.unlink(tmp)
    chain = next((l[21] for l in lines if l.strip()), "A")
    chain = chain if chain.strip() else "A"

    header = [
        "REMARK 465",
        "REMARK 465 MISSING RESIDUES",
        "REMARK 465 THE FOLLOWING RESIDUES WERE NOT LOCATED IN THE",
        "REMARK 465 EXPERIMENT. (M=MODEL NUMBER; RES=RESIDUE NAME; C=CHAIN",
        "REMARK 465 IDENTIFIER; SSSEQ=SEQUENCE NUMBER; I=INSERTION CODE.)",
        "REMARK 465",
        "REMARK 465   M RES C SSSEQI",
        f"REMARK 465     LYS {chain}   1A",
        f"REMARK 465     LYS {chain}   1B",
        f"REMARK 465     LYS {chain}   1C",
        f"SEQRES   1 {chain} {5:>4}  " + " ".join(["MET", "LYS", "LYS", "LYS", "GLN"]),
    ]
    fd, gap = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(gap).write_text("\n".join(header) + "\n" + "\n".join(lines) + "\nEND\n")
    return gap


def _make_accession_gapped() -> str:
    """chain A modeled only at resid 1 (MET) and 5 (GLN, renumbered from
    1UBQ's own resid 2) -- an ordinary, non-file-adjacent, non-insertion-
    coded gap (naive capacity 5-1-1=3 exactly matches the 3 missing
    SEQRES names, so this exercises no other safeguard), with SEQRES
    declaring 3 residues between them (LYS x3). Pairs with a synthetic
    RCSB entity alignment in the accession_fusion_holes test: chain A's
    own accession covers entity positions 1 and 5, a different accession
    covers entity position 2 only, positions 3-4 are unaligned by
    either -- mirroring a real structure (7YMH) where a fusion partner's
    own splice junction leaves a short unaligned linker on each side."""
    u = mda.Universe(D / "1UBQ.pdb")
    combined = u.select_atoms("resid 1") + u.select_atoms("resid 2")
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    combined.write(tmp)
    lines = [l for l in Path(tmp).read_text().splitlines()
             if l.startswith(("ATOM", "HETATM"))]
    os.unlink(tmp)
    out = [f"{l[:22]}{5:>4}{l[26:]}" if int(l[22:26]) == 2 else l for l in lines]
    chain = next((l[21] for l in out if l.strip()), "A")
    seqres = f"SEQRES   1 {chain} {5:>4}  " + " ".join(["MET", "LYS", "LYS", "LYS", "GLN"])
    fd, gap = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(gap).write_text(seqres + "\n" + "\n".join(out) + "\nEND\n")
    return gap


def _resids(universe):
    return sorted(int(r) for r in universe.select_atoms("protein").residues.resids)


def _make_fusion_hole_with_seqres_fixture():
    """Like _make_fusion_hole_fixture, but with an actual fusion-partner
    residue present (1UBQ's own resid 8, renumbered to 1001, same
    technique as _make_fusion_gapped) and a real SEQRES line covering the
    deposited (fusion-included) sequence -- mirrors a real deposition,
    where SEQRES never gets rewritten once a construct part is later
    pruned or a native loop filled in its place. Returns (path, chain)."""
    u = mda.Universe(D / "1UBQ.pdb")
    combined = (u.select_atoms("protein and resid 2:4")
                + u.select_atoms("protein and resid 8")
                + u.select_atoms("protein and resid 9:11"))
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    combined.write(tmp)
    lines = [l for l in Path(tmp).read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    os.unlink(tmp)
    out = [f"{l[:22]}{(1001 if int(l[22:26]) == 8 else int(l[22:26])):>4}{l[26:]}" for l in lines]
    seen, resnames = set(), []
    for l in out:
        rid = int(l[22:26])
        if rid not in seen:
            seen.add(rid); resnames.append(l[17:20])
    chain = next((l[21] for l in out if l[21].strip()), "A")
    seqres = f"SEQRES   1 {chain} {len(resnames):>4}  " + " ".join(resnames)
    header = "\n".join([_dbref_line(chain, 2, 4, "P1", 2, 4),
                        _dbref_line(chain, 1001, 1001, "P2", 1, 1),
                        _dbref_line(chain, 9, 11, "P1", 8, 10)])
    fd, path = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(path).write_text(header + "\n" + seqres + "\n" + "\n".join(out) + "\nEND\n")
    return path, chain


def _make_fusion_hole_with_distant_gap_fixture():
    """Like _make_fusion_hole_with_seqres_fixture, but the fusion partner
    is 3 residues (1UBQ's own 5-7, renumbered to 1001-1003, not just one)
    and the "after" segment (1UBQ residues 9-20) is missing residue 15 from
    its ATOM records while still declared in SEQRES -- a real, ordinary
    crystallographic gap, far from the fusion boundary and unrelated to it.
    Sized so modeled-residue count stays *below* SEQRES's declared count
    even after the native loop is filled (17 vs 18) -- unlike the smaller
    fixture above, this actually exercises rebuild.py's fusion_boundaries
    mechanism rather than being masked by the separate "modeled count
    exceeds SEQRES" guard. Returns (path, chain)."""
    u = mda.Universe(D / "1UBQ.pdb")
    combined = (u.select_atoms("protein and resid 2:4")
                + u.select_atoms("protein and resid 5:7")
                + u.select_atoms("protein and resid 9:20"))
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    combined.write(tmp)
    lines = [l for l in Path(tmp).read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    os.unlink(tmp)
    fusion_resids = {5, 6, 7}
    out_all = [f"{l[:22]}{(int(l[22:26]) + 996 if int(l[22:26]) in fusion_resids else int(l[22:26])):>4}{l[26:]}"
               for l in lines]
    seen, resnames = set(), []
    for l in out_all:
        rid = int(l[22:26])
        if rid not in seen:
            seen.add(rid); resnames.append(l[17:20])
    out = [l for l in out_all if int(l[22:26]) != 15]   # drop residue 15's own ATOM records
    chain = next((l[21] for l in out if l[21].strip()), "A")
    seqres = f"SEQRES   1 {chain} {len(resnames):>4}  " + " ".join(resnames)
    header = "\n".join([_dbref_line(chain, 2, 4, "P1", 2, 4),
                        _dbref_line(chain, 1001, 1003, "P2", 1, 3),
                        _dbref_line(chain, 9, 20, "P1", 8, 19)])
    fd, path = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(path).write_text(header + "\n" + seqres + "\n" + "\n".join(out) + "\nEND\n")
    return path, chain


def _dbref_line(chain, seq_begin, seq_end, accession, db_begin, db_end,
                entry_name="TEST", database="UNP") -> str:
    """One fixed-width DBREF record -- columns verified directly against a
    real deposited file (3QAK) before writing this, not just the format
    spec: seqBegin/seqEnd (auth numbering) at cols 15-18/21-24,
    dbseqBegin/dbseqEnd (the reference database's OWN numbering -- what
    construct.fusion_holes needs and pdb_header.py only recently gained)
    at cols 56-60/63-67."""
    line = list(" " * 68)
    line[0:6] = list("DBREF ")
    line[7:11] = list("TEST")
    line[12] = chain
    line[14:18] = list(f"{seq_begin:>4}")
    line[20:24] = list(f"{seq_end:>4}")
    line[26:32] = list(database.ljust(6))
    line[33:41] = list(accession.ljust(8))
    line[42:54] = list(entry_name.ljust(12))
    line[55:60] = list(f"{db_begin:>5}")
    line[62:67] = list(f"{db_end:>5}")
    return "".join(line)


def _make_fusion_hole_fixture() -> str:
    """A tiny real structure -- 1UBQ residues 2-6 and 9-11, with real
    coordinates so a real backend has real geometry to close -- plus DBREF
    headers describing a fusion-excised hole at accession positions 7-8.
    No fusion-partner atoms at all: residues 6 and 9 are already file-
    adjacent, so this fixture starts "ready" without needing a separate
    prune step (fusion_holes()/fill_fusion_hole() don't care how readiness
    came about, only whether it currently holds)."""
    u = mda.Universe(D / "1UBQ.pdb")
    combined = u.select_atoms("protein and resid 2:6") + u.select_atoms("protein and resid 9:11")
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    combined.write(tmp)
    lines = [l for l in Path(tmp).read_text().splitlines()
             if l.startswith(("ATOM", "HETATM"))]
    os.unlink(tmp)
    chain = next((l[21] for l in lines if l[21].strip()), "A")
    header = [_dbref_line(chain, 2, 6, "P1", 2, 6), _dbref_line(chain, 9, 11, "P1", 9, 11)]
    fd, path = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(path).write_text("\n".join(header + lines) + "\nEND\n")
    return path


def main():
    # --- guardrail logic is pure (no pdbfixer needed) ---
    ok, reach = R.feasible_span(10.0, 3)
    assert ok and abs(reach - R.CA_CA_STEP * 4) < 1e-6
    assert not R.feasible_span(30.0, 3)[0], "unspannable gap must be rejected"
    assert R._quality(3, "internal") == "reliable"
    assert R._quality(6, "internal") == "use with care"
    assert R._quality(12, "internal") == "unreliable"
    assert "terminus" in R._quality(9, "C-term")
    print("guardrail logic (Cα-span + quality tiers): OK")

    if not R.HAVE_PDBFIXER:
        print("SKIP: pdbfixer/openmm not installed (integration part)")
        return

    # --- internal single-residue gap is rebuilt ---
    gap = _make_gapped([6])
    try:
        res = R.rebuild(gap, include_termini=True, apply=True)
        assert res.ok, res.error
        assert res.n_fillable == 1 and res.gaps[0].location == "internal"
        assert res.gaps[0].quality == "reliable"
        assert res.n_residues == 1 and res.n_atoms > 0
        assert 6 in _resids(res.universe), "rebuilt residue missing from result"
        # anchors (for the red gap markers) bracket the missing residue
        assert res.gaps[0].anchor_before == 5 and res.gaps[0].anchor_after == 7
        # the built-residue selection (for the ball+stick rep) is exact
        assert res.filled_selection, "no selection for built residues"
        assert res.universe.select_atoms(res.filled_selection).n_atoms == res.n_atoms
        print("internal gap rebuilt:", res.n_residues, "res /", res.n_atoms, "atoms",
              "| sel:", res.filled_selection)
    finally:
        os.unlink(gap)

    # --- a long internal gap is still reported and fillable (no length cap) ---
    gap = _make_gapped([5, 6, 7])
    try:
        built = R.rebuild(gap, apply=True)
        assert built.n_residues == 3 and {5, 6, 7} <= set(_resids(built.universe))
        print("long gap built without a length cap (+%d atoms)" % built.n_atoms)
    finally:
        os.unlink(gap)

    # --- terminus toggle: a leading missing residue is a terminus ---
    gap = _make_gapped([2])                      # first residue of the stretch
    try:
        off = R.rebuild(gap, include_termini=False, apply=True)
        assert off.gaps[0].location != "internal"
        assert off.universe is None, "terminus should be skipped when excluded"
        on = R.rebuild(gap, include_termini=True, apply=True)
        assert on.n_residues == 1, "terminus should build when included"
        print("terminus toggle: skipped when excluded, built when included")
    finally:
        os.unlink(gap)

    # --- per-gap scan + fill accumulates onto the current structure ---
    # (needs a real gap-fill backend -- promod3 is the only one registered
    # now that pdbfixer/modeller/pyrosetta are gone, so this only runs
    # where its separate conda env actually exists.)
    from prothub.core import gapfill_promod3 as GP3
    promod3_really_available, promod3_really_reason = GP3.available()
    if promod3_really_available:
        gap = _make_gapped([4, 8])                    # two separate internal gaps
        try:
            u = mda.Universe(gap)                     # current structure (both gaps)
            scan = R.scan_gaps(u, gap)
            ids = [g.identity for g in scan.gaps if g.location == "internal"]
            assert len(ids) == 2, f"expected 2 internal gaps, got {len(ids)}"
            r1 = R.fill_gaps(u, gap, [ids[0]])
            assert r1.ok and 4 in _resids(r1.universe), r1.error
            # scanning the filled structure shows only the remaining gap
            assert len(R.scan_gaps(r1.universe, gap).gaps) == 1
            r2 = R.fill_gaps(r1.universe, gap, [ids[1]])   # fill onto the first
            assert r2.ok and {4, 8} <= set(_resids(r2.universe)), "both gaps kept"
            print("per-gap fill accumulates: both gaps present")

            # regression: fill_gaps builds its result universe via a temp PDB file
            # that's deleted before returning -- generate_psf's own u.copy() (the
            # first thing it does) used to crash trying to re-open that gone file.
            r2_copy = r2.universe.copy()
            assert (r2_copy.atoms.positions == r2.universe.atoms.positions).all()
            print("fill_gaps result survives Universe.copy() (regression: generate_psf crash)")
        finally:
            os.unlink(gap)
    else:
        print(f"SKIP: per-gap fill accumulation ({promod3_really_reason})")

    # --- AMBER local minimization: streamable LoopMinimizer over loop + shell ---
    from prothub.core import loop_minimize as LM
    if LM.HAVE_OPENMM:
        gap = _make_gapped([5, 6, 7])
        try:
            res = R.rebuild(gap, apply=True)
            assert res.filled_residues, "expected filled residue identities"
            mzr = LM.build_minimizer(res.universe, res.filled_residues,
                                     pH=7.0, shell_radius=6.0,
                                     use_propka=LM.HAVE_PROPKA)
            assert mzr is not None, "expected a prepared amber minimizer"
            assert mzr.n_atoms == res.universe.atoms.n_atoms, "atom count must align"
            p0 = mzr.positions_angstrom()
            assert p0.shape == (mzr.n_atoms, 3)
            moved = 0.0
            for _ in range(80):
                d = mzr.step(iterations=2)          # runs without error
                moved = max(moved, d)
                if d < 0.01:
                    break
            assert mzr.positions_angstrom().shape == (mzr.n_atoms, 3)
            print(f"amber loop minimizer streams OK ({mzr.note}; moved up to {moved:.2f} Å)")
        finally:
            os.unlink(gap)
    else:
        print("SKIP minimizer: openmm not available")

    # --- fusion/chimera numbering: a chain whose numbering restarts mid-
    # polymer (e.g. an inserted domain numbered 1000+, receptor numbering
    # resuming after it) must not report a phantom gap at the restart, and
    # must still find a real gap placed elsewhere on the same chain --
    # regression for PDBFixer's own findMissingResidues silently returning
    # nothing at all for such a chain (see rebuild.py's module docstring).
    gap = _make_fusion_gapped({5: 1005, 6: 1006, 7: 1007})
    try:
        scan = R.rebuild(gap, apply=False)
        assert scan.ok, scan.error
        assert scan.gaps == [], f"renumbering alone must never invent a gap: {scan.gaps}"
        print("fusion-numbering restart alone: no phantom gap")
    finally:
        os.unlink(gap)

    gap = _make_fusion_gapped({5: 1005, 6: 1006, 7: 1007}, drop_resids=(9,))
    try:
        scan = R.rebuild(gap, apply=False)
        assert scan.ok, scan.error
        internal = [g for g in scan.gaps if g.location == "internal"]
        assert len(internal) == 1, f"expected exactly 1 internal gap, got {internal}"
        g = internal[0]
        assert g.n == 1 and g.anchor_before == 8 and g.anchor_after == 10, g.describe()
        built = R.rebuild(gap, apply=True)
        assert built.n_residues == 1 and 9 not in {1005, 1006, 1007}
        assert 9 in [r for _, r in built.filled_residues], built.filled_residues
        print("fusion-numbering restart + a real gap elsewhere: gap found and built correctly")
    finally:
        os.unlink(gap)

    # --- insertion-code-packed gap: a deposited entry can list far more
    # residues as missing, in a numeric range, than plain integer
    # subtraction between the flanking resolved residues allows, by
    # numbering them with insertion codes (215, 215A, 215B, ..., a real
    # convention for a large disordered loop -- found on a real structure,
    # 7YMH chain A, Glu214-Leu262, a 125-residue gap the naive
    # anchor_after - anchor_before - 1 = 47 cap silently dropped entirely).
    # The deposited entry's own explicit missing-residue list (REMARK 465)
    # is the one place insertion codes on a *missing* residue survive to
    # check the SEQRES-derived count against.
    gap = _make_icode_gapped()
    try:
        scan = R.rebuild(gap, apply=False)
        assert scan.ok, scan.error
        internal = [g for g in scan.gaps if g.location == "internal"]
        assert len(internal) == 1, f"expected exactly 1 internal gap, got {internal}"
        g = internal[0]
        assert g.n == 3 and g.filled, g.describe()
        assert g.anchor_before == 1 and g.anchor_after == 2, g.describe()
        print("insertion-code-packed gap: 3 declared-missing residues found "
              "between adjacent-numbered anchors 1/2 (naive cap: 0)")
    finally:
        os.unlink(gap)

    # --- accession_fusion_holes: a fusion partner with no numbering signal
    # of its own (found on a real structure, 7YMH: a minimal T4 lysozyme
    # spliced into ICL3 using the receptor's own insertion-coded numbering
    # throughout, not a separately-numbered DBREF stretch construct.py's
    # older, DBREF-based fusion_holes() can key off) -- detected instead
    # from RCSB's own per-accession sequence alignment, which is entity-
    # sequence-indexed and so needs no numbering cooperation from the
    # deposited file at all. ---
    from prothub.core import construct as CON
    from prothub.core import rcsb_fetch as RCSB
    gap = _make_accession_gapped()
    try:
        u = mda.Universe(gap)
        native = RCSB.EntityAlignment(database="UniProt", accession="NATIVE", regions=[
            RCSB.AlignedRegion(entity_beg_seq_id=1, ref_beg_seq_id=10, length=1),
            RCSB.AlignedRegion(entity_beg_seq_id=5, ref_beg_seq_id=20, length=1),
        ])
        foreign = RCSB.EntityAlignment(database="UniProt", accession="FOREIGN", regions=[
            RCSB.AlignedRegion(entity_beg_seq_id=2, ref_beg_seq_id=100, length=1),
        ])
        entities = [RCSB.EntityInfo(entity_id="1", auth_chains=["A"],
                                    alignments=[native, foreign])]
        ref_seq = "A" * 10 + "ACDEFGHIK" + "A"   # ref 11-19 -> ACDEFGHIK
        holes = CON.accession_fusion_holes(u, gap, entities, {"NATIVE": ref_seq})
        assert len(holes) == 1, holes
        hole = holes[0]
        assert hole.chain == "A" and hole.accession == "NATIVE", hole
        assert hole.anchor_before == 1 and hole.anchor_after == 5, hole
        # ref 11-19 (9 residues), anchored on NATIVE's own flanking
        # alignment -- not FOREIGN's 1-residue extent, and not the
        # deposited gap's own 3-residue count either.
        assert (hole.ref_start, hole.ref_end) == (11, 19), hole
        assert hole.n_residues == 9, hole.n_residues
        assert hole.resolved and hole.resnames == (
            "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS"), hole.resnames
        assert hole.ready, "nothing currently sits between anchors 1 and 5"
        print("accession_fusion_holes: fusion partner found via RCSB alignment alone "
              "(no DBREF split needed), hole sized from the native accession's own "
              "flanking positions, not the foreign region's or the deposited gap's")

        # A chain with only one accession (no fusion partner possible) or no
        # foreign overlap at all must report nothing.
        assert CON.accession_fusion_holes(u, gap, [], {}) == []
        lone = RCSB.EntityInfo(entity_id="1", auth_chains=["A"], alignments=[native])
        assert CON.accession_fusion_holes(u, gap, [lone], {"NATIVE": ref_seq}) == [], \
            "a single accession can never be a fusion hole"
        print("accession_fusion_holes: no entities / single-accession chain -> no holes")
    finally:
        os.unlink(gap)

    # --- sifts_fusion_holes: the native loop a fusion partner displaced,
    # derived from the reference-space gap between two aligned regions of the
    # *same* (native) accession -- no second accession and no modelled
    # coordinate gap needed, which is exactly what a fully-modelled,
    # single-UniProt deposition like 6S0L (A2A receptor + BRIL) presents.
    # Two residues on chain A at auth 20 and 40 (the anchors either side of a
    # now-removed fusion partner); nothing between them, so the hole is ready. ---
    u = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    u.add_TopologyAttr("names", ["CA", "CA"])
    u.add_TopologyAttr("resnames", ["ALA", "ALA"])
    u.add_TopologyAttr("resids", [20, 40])
    u.add_TopologyAttr("chainIDs", ["A", "A"])
    u.atoms.positions = [[0, 0, 0], [5, 0, 0]]

    native = RCSB.EntityAlignment(database="UniProt", accession="NATIVE", regions=[
        RCSB.AlignedRegion(entity_beg_seq_id=1, ref_beg_seq_id=1, length=20),     # entity 1-20 -> ref 1-20
        RCSB.AlignedRegion(entity_beg_seq_id=140, ref_beg_seq_id=30, length=20),  # entity 140-159 -> ref 30-49
    ])
    seq_map = {"A": [str(i) for i in range(1, 21)] + [str(i) for i in range(1000, 1119)]
               + [str(i) for i in range(40, 60)]}   # entity 1-20 -> auth 1-20; 21-139 -> fusion 1000+; 140+ -> auth 40+
    entity = RCSB.EntityInfo(entity_id="1", auth_chains=["A"], alignments=[native],
                             auth_seq_map=seq_map)
    ref_seq = "A" * 20 + "ACDEFGHIK" + "A" * 30       # ref 21-29 -> ACDEFGHIK
    holes = CON.sifts_fusion_holes(u, [entity], {"NATIVE": ref_seq})
    assert len(holes) == 1, holes
    h = holes[0]
    assert (h.chain, h.anchor_before, h.anchor_after) == ("A", 20, 40), h
    assert (h.ref_start, h.ref_end) == (21, 29), h
    assert h.resolved and h.resnames == (
        "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS"), h.resnames
    assert h.ready, "nothing sits between the anchors -- the partner is already gone"
    assert CON.sifts_hole_boundaries([entity]) == {("A", 20, 40)}

    # A single substantial region (pure insertion, or no splice) -> no hole.
    one_region = RCSB.EntityInfo(entity_id="1", auth_chains=["A"],
                                 alignments=[RCSB.EntityAlignment(
                                     "UniProt", "NATIVE", [RCSB.AlignedRegion(1, 1, 20)])],
                                 auth_seq_map=seq_map)
    assert CON.sifts_fusion_holes(u, [one_region], {"NATIVE": ref_seq}) == []
    assert CON.sifts_fusion_holes(u, [], {}) == []
    print("sifts_fusion_holes: native loop sized from the reference-space gap between "
          "two regions of the same accession; single region / no entities -> no holes")

    # --- gap-fill backends (core.build_backends, kind="gapfill") ---
    from prothub.core import build_backends as BB
    keys = {b.key for b in BB.all_backends("gapfill")}
    assert keys == {"promod3"}, keys
    # promod3 is a real, installable backend -- just check the shape, not a
    # hardcoded outcome, since most dev/CI environments won't have its own
    # heavy, separately-licensed install.
    promod3_available, promod3_reason = BB.get("gapfill", "promod3").available()
    assert promod3_available or promod3_reason, (promod3_available, promod3_reason)

    gap = _make_gapped([6])
    try:
        u = mda.Universe(gap)
        scan = R.scan_gaps(u, gap)
        target = [g.identity for g in scan.gaps if g.location == "internal"][0]
        # an unregistered backend key fails cleanly, not with a crash
        bad_key = R.fill_gaps(u, gap, [target], backend="rosettafold")
        assert not bad_key.ok and "unknown gap-fill backend" in bad_key.error, bad_key.error
        print("gap-fill backend registry: promod3 only (pdbfixer/modeller/"
              "pyrosetta removed), unknown key rejected cleanly")
    finally:
        os.unlink(gap)

    # --- fill_fusion_hole: guard rails (pure logic, no backend needed) ---
    from prothub.core import construct as CON
    unresolved_hole = CON.FusionHole(chain="A", accession="P1", entry_name="TEST",
                                     anchor_before=6, anchor_after=9, ref_start=7, ref_end=8)
    r2 = R.fill_fusion_hole(None, unresolved_hole, backend="promod3")
    assert not r2.ok and "no reference sequence" in r2.error, r2.error
    notready_hole = CON.FusionHole(chain="A", accession="P1", entry_name="TEST",
                                   anchor_before=6, anchor_after=9, ref_start=7, ref_end=8,
                                   resnames=("GLU", "ILE"), ready=False)
    r3 = R.fill_fusion_hole(None, notready_hole, backend="promod3")
    assert not r3.ok and "not yet adjacent" in r3.error, r3.error
    print("fill_fusion_hole guard rails: unresolved/not-ready refused with a "
          "clear reason, neither touches universe/source")

    # --- promod3 backend, real build (only where the separate
    # "prothub-promod3" conda env actually exists -- see
    # docs/DEVELOPMENT_NOTES.md Phase 6b for why it needs its own env) ---
    from prothub.core import gapfill_promod3 as GP3
    promod3_really_available, _ = GP3.available()
    if promod3_really_available:
        gap = _make_gapped([6])
        try:
            u = mda.Universe(gap)
            scan = R.scan_gaps(u, gap)
            target = [g.identity for g in scan.gaps if g.location == "internal"][0]
            res = R.fill_gaps(u, gap, [target], backend="promod3")
            assert res.ok, res.error
            assert 6 in _resids(res.universe)
            lys6 = res.universe.select_atoms("resid 6")
            # real heavy-atom sidechain (9 atoms for Lys), not just backbone+CB
            assert lys6.n_atoms == 9, sorted(lys6.names)
            native_ca = mda.Universe(D / "1UBQ.pdb").select_atoms(
                "resid 6 and name CA").positions[0]
            built_ca = lys6.select_atoms("name CA").positions[0]
            d = float(np.linalg.norm(built_ca - native_ca))
            assert d < 1.0, f"built Lys6 CA {d:.2f} A from native, expected sub-Angstrom"
            print(f"promod3 real build: Lys6 rebuilt with full sidechain, "
                  f"{d:.2f} A from native CA")
        finally:
            os.unlink(gap)

        # a terminal gap is explicitly out of scope, not silently mishandled
        gap = _make_gapped([2])  # first residue of the modeled stretch -> N-term
        try:
            u = mda.Universe(gap)
            scan = R.scan_gaps(u, gap, include_termini=True)
            target = [g.identity for g in scan.gaps if g.location != "internal"][0]
            res = R.fill_gaps(u, gap, [target], backend="promod3")
            assert not res.ok and "terminus" in res.error, res.error
            print("promod3 terminal-gap scope boundary: rejected cleanly")
        finally:
            os.unlink(gap)

        # Two separate gaps in ONE fill_gaps() call: no longer a supported
        # *workflow* (the UI's own "Fill all" is gone -- gaps are filled one
        # at a time, by the user's own choice, for workflow-safety reasons
        # unrelated to this), but the underlying gapfill_promod3.build()
        # still accepts a multi-spec list, and this exact fixture is also
        # the regression case for a real, now-fixed correctness bug: closing
        # a gap used to extract only the newly-built residue(s) from
        # ProMod3's output and splice them against the *original*,
        # crystallographic anchor coordinates -- but CloseGaps routinely
        # nudges the backbone of the residue(s) immediately flanking a gap
        # by up to ~1 Å to make the closure geometrically achievable at all
        # (confirmed directly, atom-by-atom, against a single fully isolated
        # gap -- not specific to a second gap being present). Discarding
        # that nudge left one seam bonded to a stale, un-nudged anchor --
        # this fixture's first-closed gap came back with a real 2.4-3.3 Å
        # "peptide bond" every time. _close_one_gap now re-extracts
        # ProMod3's own copy of a couple of residues on each side of the
        # gap too (not just the new one) so the new residue and both real
        # neighbours come from the same internally-consistent
        # reconstruction -- both gaps below now close with real ~1.3 Å
        # bonds, chained or not.
        gap = _make_gapped([4, 8])
        try:
            u = mda.Universe(gap)
            scan = R.scan_gaps(u, gap)
            targets = [g.identity for g in scan.gaps if g.location == "internal"]
            assert len(targets) == 2, targets
            specs = [R.GapSpec(chain=g.chain, anchor_before=g.anchor_before,
                               anchor_after=g.anchor_after, resnames=tuple(g.resnames))
                    for g in scan.gaps if g.location == "internal"]
            t0 = time.time()
            built_u, _, _, _ = GP3.build(u, gap, specs)
            dt = time.time() - t0
            assert dt < 30, f"two-gap promod3 fill took {dt:.1f}s -- possible cliff regression"
            resids = _resids(built_u)
            assert 4 in resids and 8 in resids
            # residue order must stay ascending by resid (file order matters
            # for downstream PDB consumers, not just chaining another fill)
            order = [int(r) for r in built_u.residues.resids]
            assert order == sorted(order), order
            print(f"promod3 two-gap build() call: file order stays ascending, "
                  f"{dt:.2f}s (no performance-cliff regression)")

            res = R.fill_gaps(u, gap, targets, backend="promod3")
            assert res.ok, res.error
            seam_err = R._check_seam_bonds(res.universe, specs)
            assert seam_err is None, seam_err
            print("promod3 two-gap fill_gaps(): both seams bonded correctly "
                  "(anchor-drift fix -- previously refused as broken)")
        finally:
            os.unlink(gap)

        # a real, reported bug: a chain whose numbering restarts mid-polymer
        # (e.g. 3QAK's T4-lysozyme insertion -- receptor 2..208, lysozyme
        # 1002..1161, receptor 222..316, all one PDB chain) must still close
        # an ordinary gap correctly. Sorting existing residues *by resid* to
        # build the alignment string (the original implementation) scrambles
        # a non-monotonic chain's true order -- the whole low-numbered
        # segment sorts before the high-numbered insertion even though the
        # insertion sits *between* two parts of it in the real chain --
        # which surfaced on a real 3QAK gap-fill as "alignment is 'R'
        # structure residue is 'N'". _make_fusion_gapped renumbers 5/6/7 to
        # 1005/1006/1007 in place (same file position, disjoint numbering)
        # and drops 9, mirroring that shape at a testable scale.
        gap = _make_fusion_gapped({5: 1005, 6: 1006, 7: 1007}, drop_resids=(9,))
        try:
            u = mda.Universe(gap)
            scan = R.scan_gaps(u, gap)
            internal = [g for g in scan.gaps if g.location == "internal"]
            assert len(internal) == 1, internal
            target = internal[0].identity
            assert target[1] == 8 and target[2] == 10, target  # anchor_before/after
            res = R.fill_gaps(u, gap, [target], backend="promod3")
            assert res.ok, res.error
            resids = _resids(res.universe)
            assert 9 in resids and 1005 in resids and 1006 in resids and 1007 in resids
            thr9 = res.universe.select_atoms("resid 9")
            assert thr9.n_atoms == 7, sorted(thr9.names)  # THR heavy atoms
            # file order, NOT resid-sorted (a second, independent bug: an
            # earlier fix reordered the spliced universe by resid value,
            # which has the exact same corruption as the alignment-string
            # bug this test already covers -- moves the 1005/1006/1007
            # segment after 9/10/11 instead of leaving it in its real,
            # already-correct file position between 4 and 8/9/10/11).
            file_order = [int(r) for r in res.universe.residues.resids]
            assert file_order == [2, 3, 4, 1005, 1006, 1007, 8, 9, 10, 11], file_order
            print("promod3 non-monotonic (fusion-numbered) chain: gap built "
                  "correctly despite the renumbered segment elsewhere on the "
                  "chain, true file order preserved")
        finally:
            os.unlink(gap)

        # fill_fusion_hole end to end: a real fusion-excised hole (DBREF
        # arithmetic -- not SEQRES, which this fixture doesn't even have),
        # a resolved reference sequence, built with real geometry via the
        # same ProMod3 pipeline fill_gaps() itself uses.
        #
        gap = _make_fusion_hole_fixture()
        try:
            from prothub.core import pdb_header as PH
            u = mda.Universe(gap)
            header = PH.read(gap)
            holes = CON.fusion_holes(u, header, {"P1": "AAAAAAEI"})  # positions 7,8 = E,I
            assert len(holes) == 1, holes
            hole = holes[0]
            assert hole.ready and hole.resolved, hole
            assert hole.anchor_before == 6 and hole.anchor_after == 9, hole
            assert hole.resnames == ("GLU", "ILE"), hole.resnames  # seq[6:8], 1-based 7-8

            spec = R.GapSpec(chain=hole.chain, anchor_before=hole.anchor_before,
                             anchor_after=hole.anchor_after, resnames=hole.resnames)
            built_u, _, _, _ = GP3.build(u, None, [spec])
            resids = _resids(built_u)
            assert 7 in resids and 8 in resids
            file_order = [int(r) for r in built_u.residues.resids]
            assert file_order == [2, 3, 4, 5, 6, 7, 8, 9, 10, 11], file_order
            glu7 = built_u.select_atoms("resid 7")
            ile8 = built_u.select_atoms("resid 8")
            assert glu7.residues[0].resname == "GLU", glu7.residues[0].resname
            assert ile8.residues[0].resname == "ILE", ile8.residues[0].resname
            print("fill_fusion_hole build(): DBREF-detected hole (no SEQRES "
                  "involved at all) built via ProMod3, correct identity and "
                  "file position")

            res = R.fill_fusion_hole(u, hole, backend="promod3")
            assert res.ok, res.error
            seam_err = R._check_seam_bonds(res.universe, [spec])
            assert seam_err is None, seam_err
            print("fill_fusion_hole real entry point: seam bonded correctly "
                  "(anchor-drift fix)")
        finally:
            os.unlink(gap)

        # Regression: a real, found-by-testing-this-feature-directly bug.
        # Once a native loop is filled, this chain has more real residues
        # than SEQRES ever declared (SEQRES only ever describes the
        # deposited, fusion-included construct) -- scan_gaps's name-based
        # alignment can then legally but wrongly match a newly-built
        # residue against an unrelated SEQRES entry it happens to share a
        # resname with (here: the removed fusion partner's own leftover
        # LEU entry vs. the newly-built LEU at resid 5), reporting a small,
        # entirely spurious, *fillable* "gap" a couple of residues over
        # from the real edit -- confirmed directly: before the fix this
        # produced a 1-residue gap at (chain, 7, 9), g.filled=True, no
        # blocking reason, that a user could have clicked and built.
        gap, chain = _make_fusion_hole_with_seqres_fixture()
        try:
            from prothub.core import pdb_header as PH
            u = mda.Universe(gap)
            header = PH.read(gap)
            keep = u.select_atoms("not resid 1001")
            u = mda.Merge(keep.atoms)
            holes = CON.fusion_holes(u, header, {"P1": "AAALYSAA"})  # positions 5,6,7 = L,Y,S
            assert len(holes) == 1 and holes[0].ready and holes[0].resolved, holes
            hole = holes[0]
            res = R.fill_fusion_hole(u, hole, backend="promod3")
            assert res.ok, res.error
            scan = R.scan_gaps(res.universe, gap, include_termini=True)
            leftover = [(g.chain, g.n, g.anchor_before, g.anchor_after, g.filled) for g in scan.gaps]
            assert scan.gaps == [], (
                "a fusion-excised fill left the chain's modeled count above what "
                f"SEQRES declares -- any further gap for it must be suppressed, "
                f"not guessed: {leftover}")
            print("regression OK: no phantom fillable gap after a fusion-hole "
                  "fill pushes modeled count past SEQRES's own declared count")
        finally:
            os.unlink(gap)

        # A second, distinct regression: a real, unrelated gap elsewhere on
        # the same chain must keep reporting its own correct identity after
        # a fusion-hole fill, not just have the phantom suppressed. Sized so
        # modeled count stays below SEQRES's own declared count throughout
        # (see the fixture's own docstring), so this exercises
        # rebuild._fusion_boundaries directly rather than being masked by
        # the "modeled count exceeds SEQRES" guard above.
        gap, chain = _make_fusion_hole_with_distant_gap_fixture()
        try:
            from prothub.core import pdb_header as PH
            u = mda.Universe(gap)
            header = PH.read(gap)
            keep = u.select_atoms("not (resid 1001 1002 1003)")
            u = mda.Merge(keep.atoms)
            holes = CON.fusion_holes(u, header, {"P1": "AAALYSAA"})  # positions 5,6,7 = L,Y,S
            assert len(holes) == 1 and holes[0].ready and holes[0].resolved, holes
            hole = holes[0]
            res = R.fill_fusion_hole(u, hole, backend="promod3")
            assert res.ok, res.error
            scan = R.scan_gaps(res.universe, gap, include_termini=True)
            found = {(g.anchor_before, g.anchor_after): g for g in scan.gaps}
            assert (14, 16) in found, [(g.anchor_before, g.anchor_after, g.n) for g in scan.gaps]
            distant = found[(14, 16)]
            assert distant.n == 1 and distant.resnames == ["LEU"], distant
            assert distant.filled, distant
            print("regression OK: a real, unrelated gap elsewhere on the same "
                  "chain still reports its correct identity after a fusion-hole "
                  "fill, not just 'nothing at all'")
        finally:
            os.unlink(gap)
    else:
        print("promod3 not installed -- skipping the real-build checks "
              f"({promod3_reason})")

    # --- regression: a same-chain-lettered ligand must never anchor a gap ---
    # (real case: 6GDG's adenosine A2A receptor chain A + its bound agonist
    # NEC, same chain letter -- a real open C-terminal gap was misread as an
    # ordinary 17-residue "internal" one anchored 32 A away at the ligand,
    # and building it would bridge a real backbone atom to a small molecule
    # with no backbone geometry at all).
    gap = _make_hetero_boundary_gapped()
    try:
        u = mda.Universe(gap)
        res = R.scan_gaps(u, gap, include_termini=True)
        assert res.ok, res.error
        assert len(res.gaps) == 1, [g.identity for g in res.gaps]
        g = res.gaps[0]
        assert g.location == "C-term", (
            "the ligand must not make this read as an internal gap", g.location)
        assert g.anchor_after is None, (
            "the ligand's own resid must never become a gap's anchor", g.anchor_after)
        assert g.anchor_before == 9
        assert g.n == 2
        print("hetero-boundary regression OK: same-chain-lettered ligand "
              "no longer anchors a fake internal gap (correctly C-term, "
              "anchor_after=None)")
    finally:
        os.unlink(gap)

    # --- graceful handling: no SEQRES / no source ---
    assert R.rebuild(D / "1UBQ.pdb", apply=False).gaps == [], "no SEQRES -> no gaps"
    assert not R.rebuild(None).ok, "missing source should error, not crash"
    print("no-SEQRES and no-source handled gracefully")

    print("\nREBUILD CORE OK")


if __name__ == "__main__":
    main()
