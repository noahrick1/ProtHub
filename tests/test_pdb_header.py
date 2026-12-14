"""Headless tests for PDB-header parsing and the findings built on it.
Qt-free, no VMD.

Run: .venv/bin/python tests/test_pdb_header.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")

from pathlib import Path

import MDAnalysis as mda

from prothub.core import pdb_header as H
from prothub.core import structure_report as SR

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"

# One row of each record this reads. The het name "12P" is deliberate: PDB
# ligand codes are not all alphabetic, and a parser that assumes they are
# silently skips exactly the incomplete-ligand rows worth finding (2RH1).
_HEADER = """\
CAVEAT     TEST    GLC B 1 HAS WRONG CHIRALITY AT ATOM C1
REMARK   2 RESOLUTION.    1.80 ANGSTROMS.
REMARK 280 CRYSTAL CONDITIONS: 0.1 M CADMIUM ACETATE, 20% PEG 4000
REMARK 350 BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350 BIOMT1   2 -1.000000  0.000000  0.000000        0.00000
REMARK 375 SPECIAL POSITION
REMARK 375 ATOM RES CSSEQI
REMARK 375      HOH A 520  LIES ON A SPECIAL POSITION.
REMARK 525 SOLVENT
REMARK 525 ATOM RES CSSEQI
REMARK 525     HOH A  600  DISTANCE =  6.1 ANGSTROMS
REMARK 465 MISSING RESIDUES
REMARK 465   M RES C SSSEQI
REMARK 465     ALA A    25
REMARK 610 MISSING HETEROATOM
REMARK 610   M RES C SSEQI
REMARK 610     12P A  416
REMARK 610     NAG B    1
DBREF  TEST A    2   208  UNP    P29274   AA2AR_HUMAN      2    208
DBREF  TEST A 1001  1106  UNP    P0ABE7   C562_ECOLX      23    128
SEQADV TEST GLY A   -1  UNP  P29274              EXPRESSION TAG
SEQADV TEST ALA A    0  UNP  P29274              CLONING ARTIFACT
SEQADV TEST TRP A 1007  UNP  P29274    MET  1007 ENGINEERED MUTATION
SEQADV TEST     A       UNP  P29274    GLY   263 DELETION
MODRES TEST PTR A  100  TYR  PHOSPHOTYROSINE
SSBOND   1 CYS A   22    CYS A  157
LINK         ND2 ASN A  15                 C1  NAG A 301
CISPEP   1 SER A  190    PRO A  191
END
"""


def _link(name1, res1, chain1, seq1, name2, res2, chain2, seq2) -> str:
    """A LINK record with each field at its documented column, rather than
    hand-counted spaces -- getting those wrong silently yields a record that
    parses to nothing."""
    line = [" "] * 80
    def put(text, start):
        for i, ch in enumerate(str(text)):
            line[start + i] = ch
    put("LINK", 0)
    put(name1.ljust(4), 12); put(res1, 17); put(chain1, 21); put(str(seq1).rjust(4), 22)
    put(name2.ljust(4), 42); put(res2, 47); put(chain2, 51); put(str(seq2).rjust(4), 52)
    return "".join(line).rstrip() + "\n"


def _dbref_line(chain, seq_begin, seq_end, accession, db_begin, db_end,
                entry_name="TEST", database="UNP") -> str:
    """A DBREF record with each field at its documented column -- same
    "don't hand-count spaces" discipline as _link above. seqBegin/seqEnd
    (cols 15-18/21-24) are auth numbering; dbseqBegin/dbseqEnd (cols
    56-60/63-67) are the reference database's OWN numbering -- verified
    directly against a real deposited file (3QAK) before writing this."""
    line = [" "] * 80
    def put(text, start):
        for i, ch in enumerate(str(text)):
            line[start + i] = ch
    put("DBREF ", 0)
    put("TEST", 7)
    put(chain, 12)
    put(str(seq_begin).rjust(4), 14); put(str(seq_end).rjust(4), 20)
    put(database.ljust(6), 26); put(accession.ljust(8), 33); put(entry_name.ljust(12), 42)
    put(str(db_begin).rjust(5), 55); put(str(db_end).rjust(5), 62)
    return "".join(line).rstrip() + "\n"


def _write(text: str) -> Path:
    fd, path = tempfile.mkstemp(suffix=".pdb")
    Path(path).write_text(text)
    import os
    os.close(fd)
    return Path(path)


def main():
    path = _write(_HEADER)
    h = H.read(path)

    assert len(h.caveats) == 1 and "WRONG CHIRALITY" in h.caveats[0], h.caveats
    assert h.resolution == 1.80, h.resolution
    assert h.assembly_operations == 2, h.assembly_operations
    print("caveat / resolution / assembly OK")

    names = sorted(r.resname for r in h.incomplete_het)
    assert names == ["12P", "NAG"], names
    assert h.incomplete_het[0].chain == "A" and h.incomplete_het[0].resid == 416
    print("REMARK 610 OK (a het code starting with a digit is still a residue)")

    assert [r.resname for r in h.missing_residues] == ["ALA"]
    assert [r.resname for r in h.special_positions] == ["HOH"]
    assert [r.resname for r in h.modified_residues] == ["PTR"]
    assert len(h.ssbonds) == 1 and h.ssbonds[0][0].resid == 22
    assert len(h.links) == 1 and h.links[0][1].resname == "NAG"
    assert len(h.cispeps) == 1
    print("465 / 375 / MODRES / SSBOND / LINK / CISPEP OK")

    # Construct residues are identified by what SEQADV says, never by the sign
    # of the number: this entry's PRO 1 equivalent is positive and artificial,
    # while a zymogen's negative numbering is real sequence.
    construct = [s for s in h.seqadv if s.is_construct]
    assert sorted(s.resid for s in construct) == [-1, 0], [s.resid for s in construct]
    mutations = [s for s in h.seqadv if not s.is_construct]
    assert [s.resid for s in mutations] == [1007], [s.resid for s in mutations]
    # a DELETION names no residue in this structure, so there is nothing to act on
    assert len(h.seqadv) == 3, [(s.resid, s.conflict) for s in h.seqadv]
    print("SEQADV OK (tags vs mutations, DELETION skipped)")

    assert h.accessions == ["P29274", "P0ABE7"], h.accessions
    print("DBREF OK (a second accession is a fusion partner)")

    # db_start/db_end are the reference database's OWN numbering (dbseqBegin/
    # dbseqEnd), not a restatement of the auth start/end already checked
    # above -- this fixture's second DBREF row already has genuinely
    # different auth (1001-1106) vs. db (23-128) numbering, so this is a
    # real divergence check, not just "did parsing not crash."
    p29274 = next(d for d in h.dbrefs if d.accession == "P29274")
    p0abe7 = next(d for d in h.dbrefs if d.accession == "P0ABE7")
    assert (p29274.db_start, p29274.db_end) == (2, 208), p29274
    assert (p0abe7.start, p0abe7.end) == (1001, 1106), p0abe7
    assert (p0abe7.db_start, p0abe7.db_end) == (23, 128), p0abe7
    print("DBREF db_start/db_end OK (auth and reference-database numbering "
          "genuinely differ for the fusion partner, both captured)")

    # --- findings, cross-checked against what is actually loaded ----------
    u = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    u.add_TopologyAttr("names", ["C1"])
    u.add_TopologyAttr("resnames", ["12P"])
    u.add_TopologyAttr("resids", [416])
    u.atoms.positions = [[0, 0, 0]]

    findings, unavailable = SR.build(u, path)
    assert unavailable is None, unavailable
    kinds = {f.category for f in findings}
    # caveat and incomplete_ligand are the two findings this minimal universe
    # exists to exercise; other categories legitimately also fire on this
    # header (assembly, missing) and are covered in their own tests below --
    # this only asserts the two specific to this fixture are among them.
    assert {"caveat", "incomplete_ligand"} <= kinds, kinds
    assert SR.worst_severity(findings) == "error"
    # NAG is named by the header but absent here, so it must not be reported
    assert not any("NAG" in f.message for f in findings), [f.message for f in findings]
    print("findings OK (only what is still present is reported)")

    # A structure with no header must say so rather than read as a clean bill
    _, reason = SR.build(u, None)
    assert reason and "no source file" in reason, reason
    bare = _write("ATOM      1  N   MET A   1      27.340  24.430   2.614\n")
    _, reason2 = SR.build(u, bare)
    assert reason2 and "no PDB header records" in reason2, reason2
    print("missing header reported as unavailable, not as 'nothing found' OK")

    # A real deposited file, for the column layouts a hand-written one can miss
    real = H.read(D / "3PTB.pdb")
    assert len(real.ssbonds) == 6, len(real.ssbonds)
    assert real.resolution == 1.7, real.resolution
    print(f"3PTB parsed OK ({len(real.ssbonds)} disulfides, {real.resolution} A)")

    # --- construct sequence: what may be trimmed, and what must not be ----
    from prothub.core import construct as CON

    # A chain whose first three residues are tagged (numbered -1, 0, 1, so the
    # sign is no guide) and whose middle carries a fused-in partner.
    n = 8
    cu = mda.Universe.empty(n, n_residues=n, atom_resindex=list(range(n)),
                            trajectory=True)
    cu.add_TopologyAttr("names", ["CA"] * n)
    cu.add_TopologyAttr("resnames", ["GLY", "ALA", "PRO", "SER", "VAL",
                                     "LEU", "ILE", "THR"])
    cu.add_TopologyAttr("resids", [-1, 0, 1, 2, 1001, 1002, 3, 4])
    cu.add_TopologyAttr("chainIDs", ["A"] * n)
    cu.atoms.positions = [[i, 0, 0] for i in range(n)]

    header = H.read(_write(
        "SEQADV TEST GLY A   -1  UNP  P1                  EXPRESSION TAG\n"
        "SEQADV TEST ALA A    0  UNP  P1                  EXPRESSION TAG\n"
        "SEQADV TEST PRO A    1  UNP  P1                  EXPRESSION TAG\n"
        "SEQADV TEST THR A    4  UNP  P1                  CLONING ARTIFACT\n"
        "DBREF  TEST A    2     4  UNP    P1       TARGET       2      4\n"
        "DBREF  TEST A 1001  1002  UNP    P2       FUSION      1      2\n"))
    parts = CON.scan(cu, header)
    kinds = {(p.kind, p.n_residues, p.terminal, p.default_drop) for p in parts}

    assert ("tag", 3, True, True) in kinds, kinds
    # positive-numbered residue 1 is part of that tag: the number is no guide
    tag = [p for p in parts if p.kind == "tag"][0]
    assert tag.resids == (-1, 0, 1), tag.resids
    # the cloning artifact sits at the far end, so it is terminal too
    assert ("artifact", 1, True, True) in kinds, kinds
    # the fusion is inside the chain and must never default to being cut
    fusion = [p for p in parts if p.kind == "fusion"][0]
    assert not fusion.terminal and not fusion.default_drop, fusion
    print("construct scan OK (tags terminal and on, fusion internal and off)")

    on = [p for p in parts if p.default_drop]
    drop = CON.indices_to_drop(cu, on)
    assert sorted(drop.tolist()) == [0, 1, 2, 7], drop.tolist()
    assert 4 not in drop and 5 not in drop, "the fusion must survive the default"
    print("construct trim OK (whole residues, ends only)")

    # An internal tag must not default on either -- cutting it leaves a break.
    inner = H.read(_write(
        "SEQADV TEST VAL A    2  UNP  P1                  EXPRESSION TAG\n"))
    inner_parts = CON.scan(cu, inner)
    assert inner_parts and not any(p.default_drop for p in inner_parts), inner_parts
    print("an internal tag defaults off OK")

    # --- fusion_holes: native sequence a fusion partner excised entirely --
    # Same chain shape as `cu` above (file order -1,0,1,2,1001,1002,3,4), but
    # with the target accession's own DBREF split into two ranges either
    # side of the fusion (mirrors 3QAK's real three-DBREF-line shape) so
    # there is a real gap in the target's own db-side coverage to detect.
    fusion_header = H.read(_write(
        _dbref_line("A", 2, 2, "P1", 2, 2)
        + _dbref_line("A", 1001, 1002, "P2", 1, 2)
        + _dbref_line("A", 3, 4, "P1", 5, 6)))

    holes = CON.fusion_holes(cu, fusion_header, {})
    assert len(holes) == 1, holes
    hole = holes[0]
    assert hole.chain == "A" and hole.accession == "P1", hole
    assert hole.anchor_before == 2 and hole.anchor_after == 3, hole
    assert (hole.ref_start, hole.ref_end) == (3, 4), hole  # db 3-4, between db-2 and db-5
    assert hole.n_residues == 2, hole.n_residues
    # the fusion partner (P2) itself never produces a hole -- only P1, which
    # has two ranges, does; P2 has one and is correctly ignored
    assert not any(h.accession == "P2" for h in holes)
    # not resolved (no reference sequence given) and not ready (the fusion
    # partner's own residues, 1001/1002, still sit between anchors 2 and 3
    # in cu's real file order)
    assert not hole.resolved and not hole.ready, hole
    assert "no reference sequence" in hole.label(), hole.label()
    print("fusion_holes detection OK (real DBREF-coverage gap found, fusion "
          "partner's own accession correctly produces no hole of its own)")

    # A reference sequence resolves resnames -- position 3='K', 4='T' below.
    resolved_holes = CON.fusion_holes(cu, fusion_header, {"P1": "AAKTAA"})
    rhole = resolved_holes[0]
    assert rhole.resolved and rhole.resnames == ("LYS", "THR"), rhole.resnames
    assert not rhole.ready, "the fusion partner is still present in cu"
    assert "remove the fusion sequence first" in rhole.label(), rhole.label()
    print("fusion_holes reference-sequence resolution OK (one-letter -> "
          "three-letter, correctly sliced at the db-side hole position)")

    # A structure whose numbering shows the fusion is already gone (same
    # chain, sans 1001/1002 -- anchors 2 and 3 now genuinely adjacent).
    cu_pruned = mda.Universe.empty(6, n_residues=6, atom_resindex=list(range(6)),
                                   trajectory=True)
    cu_pruned.add_TopologyAttr("names", ["CA"] * 6)
    cu_pruned.add_TopologyAttr("resnames", ["GLY", "ALA", "PRO", "SER", "ILE", "THR"])
    cu_pruned.add_TopologyAttr("resids", [-1, 0, 1, 2, 3, 4])
    cu_pruned.add_TopologyAttr("chainIDs", ["A"] * 6)
    cu_pruned.atoms.positions = [[i, 0, 0] for i in range(6)]
    ready_holes = CON.fusion_holes(cu_pruned, fusion_header, {"P1": "AAKTAA"})
    assert len(ready_holes) == 1 and ready_holes[0].ready, ready_holes
    assert ready_holes[0].resnames == ("LYS", "THR")
    assert ready_holes[0].label() == (
        "A 2–3 · 2 res · TEST 3-4"), ready_holes[0].label()
    print("fusion_holes readiness OK (ready only once the fusion partner's "
          "own residues are actually gone from the chain's file order)")

    # --- cross-checks: report disagreement, and only real disagreement -----
    # A zinc with one coordinating aspartate, and a header that declares both
    # that contact and a sodium one. The sodium must not be reported:
    # metals.detect_sites deliberately ignores alkali ions, so "the scan did
    # not find it" says nothing about the structure.
    m = mda.Universe.empty(4, n_residues=3, atom_resindex=[0, 0, 1, 2],
                           trajectory=True)
    m.add_TopologyAttr("names", ["OD1", "CB", "ZN", "NA"])
    m.add_TopologyAttr("elements", ["O", "C", "ZN", "NA"])
    m.add_TopologyAttr("resnames", ["ASP", "ZN", "NA"])
    m.add_TopologyAttr("resids", [50, 200, 201])
    m.add_TopologyAttr("chainIDs", ["A"] * 4)
    m.atoms.positions = [[0, 0, 0], [1.5, 0, 0], [2.1, 0, 0], [40, 0, 0]]

    mh = H.read(_write(
        _link("OD1", "ASP", "A", 50, "ZN", "ZN", "A", 200)
        + _link("OD1", "ASP", "A", 50, "NA", "NA", "A", 201)))
    found = SR._metal_link_findings(mh, m)
    assert not any("NA" in f.message for f in found), [f.message for f in found]
    print("metal cross-check OK (alkali contacts not reported as disagreement)")

    # A contact the entry declares between residues that are nowhere near each
    # other is a real disagreement and must be reported.
    far = H.read(_write(
        _link("OD1", "ASP", "A", 50, "ZN", "ZN", "A", 999)))
    assert any(f.category == "metal_mismatch" for f in SR._metal_link_findings(far, m)), (
        "a declared contact the scan cannot see should be reported")
    print("metal cross-check OK (a genuine disagreement is reported)")

    # A cis peptide must be measured in its own chain: a residue number alone
    # matches every copy in a homodimer, which reported 64 false flips across
    # the panel before this was scoped.
    omega_u = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1],
                                 trajectory=True)
    omega_u.add_TopologyAttr("names", ["CA", "C", "N", "CA"])
    omega_u.add_TopologyAttr("resnames", ["SER", "PRO"])
    omega_u.add_TopologyAttr("resids", [190, 191])
    omega_u.add_TopologyAttr("chainIDs", ["A"] * 4)
    # planar cis: all four atoms in a line through the bond, omega ~ 0
    omega_u.atoms.positions = [[0, 1, 0], [1, 0, 0], [2, 0, 0], [3, 1, 0]]
    cis_header = H.read(_write("CISPEP   1 SER A  190    PRO A  191\n"))
    assert SR._cis_peptide_findings(cis_header, omega_u) == [], (
        "a bond that is still cis must not be reported")

    omega_u.atoms.positions = [[0, 1, 0], [1, 0, 0], [2, 0, 0], [3, -1, 0]]
    flipped = SR._cis_peptide_findings(cis_header, omega_u)
    assert len(flipped) == 1 and flipped[0].category == "cis_peptide", flipped
    print("cis-peptide cross-check OK (cis kept quiet, trans reported)")

    # --- multi-model / CA-only: safety guards, not calibrated to the panel --
    # (no structure in the panel triggers either; these protect against a
    # class of input the panel simply does not contain)
    nmr = H.read(_write("NUMMDL    20\n"))
    assert len(SR._multi_model_findings(nmr)) == 1
    assert SR._multi_model_findings(H.read(_write("NUMMDL     1\n"))) == []
    ca = H.read(_write("MDLTYP    CA ATOMS ONLY\n"))
    assert len(SR._ca_only_findings(ca)) == 1
    assert SR._ca_only_findings(H.read(_write("MDLTYP    MINIMIZED AVERAGE\n"))) == []
    print("multi-model / CA-only guards OK")

    # --- modified residue / special position: cross-checked like every -----
    # other per-residue finding -- present in the structure, or silent
    mp = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    mp.add_TopologyAttr("names", ["CA"])
    mp.add_TopologyAttr("resnames", ["PTR"])
    mp.add_TopologyAttr("resids", [100])
    mp.add_TopologyAttr("chainIDs", ["A"])
    mp.atoms.positions = [[0, 0, 0]]
    assert len(SR._modified_residue_findings(h, SR._present_residues(mp))) == 1
    assert SR._modified_residue_findings(h, {}) == [], (
        "a MODRES for a residue no longer present must not be reported")

    sp = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    sp.add_TopologyAttr("names", ["O"])
    sp.add_TopologyAttr("resnames", ["HOH"])
    sp.add_TopologyAttr("resids", [520])
    sp.add_TopologyAttr("chainIDs", ["A"])
    sp.atoms.positions = [[0, 0, 0]]
    assert len(SR._special_position_findings(h, SR._present_residues(sp))) == 1
    print("modified-residue / special-position cross-checks OK")

    # --- assembly: the calibration that matters most here. A BIOMT count ----
    # greater than one does NOT by itself mean anything is missing -- most of
    # the panel already deposits every biological copy as separate chains, and
    # only a count exceeding what is loaded means real symmetry expansion is
    # needed (measured: 7 of 10 multi-operation panel structures already had
    # every chain present).
    two_chains = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    two_chains.add_TopologyAttr("resnames", ["ALA", "ALA"])
    two_chains.add_TopologyAttr("resids", [1, 1])
    two_chains.add_TopologyAttr("chainIDs", ["A", "B"])
    two_chains.atoms.positions = [[0, 0, 0], [1, 0, 0]]
    # h.assembly_operations == 2 (from the module-level _HEADER fixture)
    assert SR._assembly_findings(h, two_chains) == [], (
        "2 operations covering 2 already-loaded chains needs no expansion")

    one_chain = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    one_chain.add_TopologyAttr("resnames", ["ALA"])
    one_chain.add_TopologyAttr("resids", [1])
    one_chain.add_TopologyAttr("chainIDs", ["A"])
    one_chain.atoms.positions = [[0, 0, 0]]
    assembly = SR._assembly_findings(h, one_chain)
    assert len(assembly) == 1 and assembly[0].category == "assembly", assembly
    print("assembly OK (flags only when operations exceed loaded chains)")

    # --- missing: aggregated counts, not one finding per residue -----------
    # REMARK 465 lists ALA A 25 as unresolved; if it is absent it is still
    # missing, if a caller has since filled it in it must drop out.
    empty_u = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    empty_u.add_TopologyAttr("resnames", ["GLY"])
    empty_u.add_TopologyAttr("resids", [999])
    empty_u.add_TopologyAttr("chainIDs", ["A"])
    empty_u.atoms.positions = [[0, 0, 0]]
    missing = SR._missing_findings(h, SR._present_residues(empty_u))
    assert any("REMARK 465" in f.message and "1 residue" in f.message for f in missing), missing

    filled = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    filled.add_TopologyAttr("resnames", ["ALA"])
    filled.add_TopologyAttr("resids", [25])
    filled.add_TopologyAttr("chainIDs", ["A"])
    filled.atoms.positions = [[0, 0, 0]]
    missing2 = SR._missing_findings(h, SR._present_residues(filled))
    assert not any("REMARK 465" in f.message for f in missing2), (
        "a residue that has since been filled in must drop out of the 465 count", missing2)
    print("missing (465/470) OK (aggregated, and drops out once filled)")

    # --- distant solvent: rare enough to report per-residue -----------------
    ds = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    ds.add_TopologyAttr("names", ["O"])
    ds.add_TopologyAttr("resnames", ["HOH"])
    ds.add_TopologyAttr("resids", [600])
    ds.add_TopologyAttr("chainIDs", ["A"])
    ds.atoms.positions = [[0, 0, 0]]
    assert len(SR._distant_solvent_findings(h, SR._present_residues(ds))) == 1
    print("distant solvent OK")

    # --- crystallisation: verbatim, present only when non-empty ------------
    assert len(SR._crystallisation_findings(h)) == 1
    assert SR._crystallisation_findings(H.read(_write("HEADER    TEST\n"))) == []
    print("crystallisation OK")

    # --- formal charge: the calibration that matters here. Standard amino ---
    # acids dominate this column in real files (1834 of 1860 measured across
    # the panel) as refinement-software noise, not a meaningful declaration --
    # filtered out here the same way alkali metals were filtered from the
    # metal cross-check.
    def _charge_line(resname, chain, resid, atom, charge_field):
        line = [" "] * 80
        def put(text, start):
            for i, ch in enumerate(str(text)):
                line[start + i] = ch
        put("ATOM", 0); put(atom.ljust(4), 12); put(resname, 17)
        put(chain, 21); put(str(resid).rjust(4), 22); put(charge_field, 78)
        return "".join(line).rstrip() + "\n"

    charge_header = H.read(_write(
        _charge_line("ASP", "A", 10, "OD1", "1-")     # standard AA -- ignored
        + _charge_line("J40", "A", 500, "N1", "1+")))  # a real ligand charge
    cu2 = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    cu2.add_TopologyAttr("resnames", ["ASP", "J40"])
    cu2.add_TopologyAttr("resids", [10, 500])
    cu2.add_TopologyAttr("chainIDs", ["A", "A"])
    cu2.atoms.positions = [[0, 0, 0], [1, 0, 0]]
    charges = SR._formal_charge_findings(charge_header, cu2, SR._present_residues(cu2))
    assert len(charges) == 1 and "J40" in charges[0].message, charges
    assert not any("ASP" in f.message for f in charges), (
        "a standard amino acid's charge column must be treated as noise", charges)
    print("formal charge OK (standard amino acids filtered, real ligand charge kept)")

    # --- glycosylation: needs both the Asn and the NAG present -------------
    glyco_u = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    glyco_u.add_TopologyAttr("resnames", ["ASN", "NAG"])
    glyco_u.add_TopologyAttr("resids", [15, 301])
    glyco_u.add_TopologyAttr("chainIDs", ["A", "A"])
    glyco_u.atoms.positions = [[0, 0, 0], [1, 0, 0]]
    assert len(SR._glycosylation_findings(h, SR._present_residues(glyco_u))) == 1
    assert SR._glycosylation_findings(h, {}) == [], (
        "glycosylation must not be reported once the sugar is gone")
    print("glycosylation OK")

    # --- M48: altloc / insertion_code -- read the live structure directly,
    # not the header, so both apply even to a structure with no header at all.
    au = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1], trajectory=True)
    au.add_TopologyAttr("names", ["OG", "OG", "SD", "SD"])
    au.add_TopologyAttr("resnames", ["SER", "MET"])
    au.add_TopologyAttr("resids", [6, 9])
    au.add_TopologyAttr("chainIDs", ["A"] * 4)
    au.add_TopologyAttr("altLocs", ["A", "B", "A", "B"])
    au.add_TopologyAttr("occupancies", [0.5, 0.5, 0.3, 0.7])
    au.atoms.positions = [[i, 0, 0] for i in range(4)]
    alt = SR._altloc_findings(au)
    assert len(alt) == 1 and alt[0].category == "altloc" and len(alt[0].residues) == 2, alt
    assert SR._altloc_findings(mp) == [], "a structure with no altlocs must report none"

    iu = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    iu.add_TopologyAttr("resnames", ["ALA", "GLY"])
    iu.add_TopologyAttr("resids", [10, 11])
    iu.add_TopologyAttr("icodes", ["A", ""])
    iu.add_TopologyAttr("chainIDs", ["A", "A"])
    iu.atoms.positions = [[0, 0, 0], [1, 0, 0]]
    ic = SR._insertion_code_findings(iu)
    assert len(ic) == 1 and "1 residue" in ic[0].message, ic

    findings_no_header, reason_no_header = SR.build(iu, None)
    assert reason_no_header is not None, "still no source file, still unavailable"
    assert any(f.category == "insertion_code" for f in findings_no_header), (
        "altloc/insertion_code must still fire even with no header to read",
        findings_no_header)
    print("altloc / insertion_code OK (read from the live structure, so both "
          "apply even with no header at all)")

    # --- M48: experiment (EXPDTA + resolution), entry_status (OBSLTE/SPLIT),
    # deposition (HEADER) -- fields pdb_header.py already parsed before this,
    # newly turned into findings here.
    exp = H.read(_write(
        "EXPDTA    X-RAY DIFFRACTION\nREMARK   2 RESOLUTION.    2.10 ANGSTROMS.\n"))
    exp_findings = SR._experiment_findings(exp)
    assert len(exp_findings) == 1 and "2.10" in exp_findings[0].message, exp_findings
    assert SR._experiment_findings(H.read(_write("HEADER    TEST\n"))) == []
    print("experiment (EXPDTA + resolution) OK")

    obs = H.read(_write("OBSLTE     01-JAN-99      9OLD     1NEW\n"))
    obs_findings = SR._entry_status_findings(obs)
    assert len(obs_findings) == 1 and obs_findings[0].severity == "warning", obs_findings
    spl = H.read(_write("SPLIT      1ABC 1DEF\n"))
    spl_findings = SR._entry_status_findings(spl)
    assert len(spl_findings) == 1 and spl_findings[0].severity == "info", spl_findings
    assert SR._entry_status_findings(H.read(_write("HEADER    TEST\n"))) == []
    print("entry_status (OBSLTE/SPLIT) OK")

    def _header_record(deposit_date) -> str:
        line = [" "] * 80
        def put(text, start):
            for i, ch in enumerate(str(text)):
                line[start + i] = ch
        put("HEADER", 0)
        put(deposit_date, 50)
        return "".join(line).rstrip() + "\n"

    dep = H.read(_write(_header_record("27-SEP-82")))
    assert dep.deposit_date == "27-SEP-82", dep.deposit_date
    dep_findings = SR._deposition_findings(dep)
    assert len(dep_findings) == 1 and "27-SEP-82" in dep_findings[0].message, dep_findings
    print("deposition (HEADER) OK")

    # --- M48: ligand inventory (HETNAM/FORMUL) -- new parsing, cross-checked
    # against what is actually loaded, water excluded (Waters & ions' job).
    def _hetnam_line(het_id, text) -> str:
        line = [" "] * 80
        def put(t, start):
            for i, ch in enumerate(str(t)):
                line[start + i] = ch
        put("HETNAM", 0); put(het_id.ljust(3), 11); put(text, 15)
        return "".join(line).rstrip() + "\n"

    def _formul_line(het_id, text) -> str:
        line = [" "] * 80
        def put(t, start):
            for i, ch in enumerate(str(t)):
                line[start + i] = ch
        put("FORMUL", 0); put(het_id.ljust(3), 12); put(text, 19)
        return "".join(line).rstrip() + "\n"

    lig_header = H.read(_write(
        _hetnam_line("BEN", "BENZAMIDINE")
        + _formul_line("BEN", "C7 H8 N2")
        + _hetnam_line("HOH", "WATER")))
    assert lig_header.het_names == {"BEN": "BENZAMIDINE", "HOH": "WATER"}, lig_header.het_names
    assert lig_header.het_formulas == {"BEN": "C7 H8 N2"}, lig_header.het_formulas

    lig_u = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    lig_u.add_TopologyAttr("resnames", ["BEN", "HOH"])
    lig_u.add_TopologyAttr("resids", [301, 401])
    lig_u.add_TopologyAttr("chainIDs", ["A", "A"])
    lig_u.atoms.positions = [[0, 0, 0], [1, 0, 0]]
    lig_findings = SR._ligand_inventory_findings(lig_header, lig_u)
    assert len(lig_findings) == 1, lig_findings          # HOH excluded
    assert "BEN" in lig_findings[0].message and "BENZAMIDINE" in lig_findings[0].message
    assert "C7 H8 N2" in lig_findings[0].message, lig_findings
    assert SR._ligand_inventory_findings(lig_header, mp) == [], (
        "a het named by HETNAM/FORMUL but not actually loaded must not be reported")
    print("ligand inventory (HETNAM/FORMUL) OK (water excluded, stale entries dropped)")

    print("\nPDB HEADER OK")



if __name__ == "__main__":
    main()
