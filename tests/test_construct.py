"""Headless tests for prothub.core.construct's SIFTS coverage-gap detection
and prothub.core.fusion_partners.

Covers the case the header-driven paths (SEQADV, DBREF) miss: a fusion partner
spliced into a chain with no annotation, found only because its residues do not
align to the entity's own reference sequence (6S0L / A2A receptor + BRIL).

Qt-free, no network. Run: .venv/bin/python tests/test_construct.py
"""
import warnings
from pathlib import Path

warnings.simplefilter("ignore")

import MDAnalysis as mda

from prothub.core import construct as CON
from prothub.core import fusion_partners as FP
from prothub.core.align import ONE_TO_THREE
from prothub.core.rcsb_fetch import AlignedRegion, EntityAlignment, EntityInfo

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"

# 1UBQ: one chain A, residues 1..76, all modelled -- a clean canvas for a
# synthetic reference alignment.
IDENT_76 = [str(i) for i in range(1, 77)]      # entity position i -> author seqid i

_BRIL = ("ADLEDNWETLNDNLKVIEKADNAAQVKDALTKMRAAALDAQKATPPKLEDKSPDSPEMKDFRHGFDILVGQIDDALK"
         "LANEGKVKEAQAAAEQLKTTRNAYIQKYLE")


def _ubq():
    return mda.Universe(D / "1UBQ.pdb")


def _entity(regions_by_acc, auth_map=None, chain="A"):
    aligns = [EntityAlignment(database="UniProt", accession=acc,
                              regions=[AlignedRegion(*r) for r in regs])
              for acc, regs in regions_by_acc.items()]
    return EntityInfo(entity_id="1", auth_chains=[chain], alignments=aligns,
                      auth_seq_map={chain: auth_map} if auth_map is not None else {})


def test_terminal_tag():
    # Reference covers entity 1..70; 71..76 align to nothing and sit at the
    # chain's C-terminus -> an expression tag, removed by default.
    parts = CON.sifts_unaligned_runs(_ubq(), [_entity({"P1": [(1, 1, 70)]}, IDENT_76)])
    assert len(parts) == 1, parts
    p = parts[0]
    assert p.kind == "tag" and p.default_drop and p.terminal, p
    assert p.resids == tuple(range(71, 77)), p.resids
    assert "not aligned to P1" in p.source_note, p.source_note
    print("sifts_unaligned_runs: terminal short unaligned run -> tag (drop by default)")


def test_internal_fusion_and_displaced_loop():
    # Reference covers entity 1..20 (ref 1..20) and 51..76 (ref 31..56):
    # entity 21..50 align to nothing (a fusion partner), and ref 21..30 is
    # native sequence the partner displaced (a rebuildable loop).
    ent = _entity({"P1": [(1, 1, 20), (51, 31, 26)]}, IDENT_76)
    parts = CON.sifts_unaligned_runs(_ubq(), [ent])
    assert len(parts) == 1, parts
    p = parts[0]
    assert p.kind == "fusion" and not p.default_drop and not p.terminal, p
    assert p.resids == tuple(range(21, 51)), p.resids

    holes = CON.sifts_fusion_holes(_ubq(), [ent])
    assert len(holes) == 1, holes
    h = holes[0]
    assert (h.chain, h.anchor_before, h.anchor_after) == ("A", 20, 51), h
    assert (h.ref_start, h.ref_end) == (21, 30), h
    assert CON.sifts_hole_boundaries([ent]) == {("A", 20, 51)}
    print("sifts_unaligned_runs: internal 30-res span -> fusion; "
          "sifts_fusion_holes: the displaced native loop, sized from the reference gap")


def test_pure_insertion_has_no_hole():
    # Reference numbering stays contiguous across the splice (1..20, then
    # 21..46) -> the partner was inserted, nothing native was removed.
    ent = _entity({"P1": [(1, 1, 20), (51, 21, 26)]}, IDENT_76)
    assert CON.sifts_fusion_holes(_ubq(), [ent]) == []
    assert [p.kind for p in CON.sifts_unaligned_runs(_ubq(), [ent])] == ["fusion"]
    print("sifts_fusion_holes: a pure insertion (contiguous reference numbering) -> no loop to rebuild")


def test_fully_covered():
    ent = _entity({"P1": [(1, 1, 76)]}, IDENT_76)
    assert CON.sifts_unaligned_runs(_ubq(), [ent]) == []
    assert CON.sifts_fusion_holes(_ubq(), [ent]) == []
    print("sifts_unaligned_runs: sequence fully covered by the reference -> nothing flagged")


def test_second_accession_named():
    # entity 21..50 aligns to a *second* accession -> still a fusion partner,
    # and the note names the accession it aligns to.
    ent = _entity({"P1": [(1, 1, 20), (51, 21, 26)], "P2": [(21, 1, 30)]}, IDENT_76)
    parts = CON.sifts_unaligned_runs(_ubq(), [ent])
    assert len(parts) == 1 and parts[0].kind == "fusion", parts
    assert "aligns to P2" in parts[0].source_note, parts[0].source_note
    print("sifts_unaligned_runs: span covered by a second accession -> fusion, names that accession")


def test_missing_inputs_never_crash():
    assert CON.sifts_unaligned_runs(_ubq(), []) == []
    assert CON.sifts_unaligned_runs(None, [_entity({"P1": [(1, 1, 70)]}, IDENT_76)]) == []
    ent = _entity({"P1": [(1, 1, 70)]}, auth_map=None)          # alignment but no map
    assert CON.sifts_unaligned_runs(_ubq(), [ent]) == []
    assert CON.sifts_fusion_holes(_ubq(), [ent]) == []
    print("sifts_unaligned_runs / sifts_fusion_holes: missing universe / entities / auth_seq_map -> [] (no crash)")


def test_unaligned_part_names_partner():
    resnames = tuple(ONE_TO_THREE[c] for c in _BRIL)
    resids = tuple(range(1001, 1001 + len(_BRIL)))
    part = CON._unaligned_part("A", resids, resnames, terminal=False,
                               native_acc="P29274", foreign_acc=None)
    assert part.kind == "fusion" and not part.default_drop, part
    assert "apocytochrome b562RIL (BRIL)" in part.source_note, part.source_note
    print("_unaligned_part: a run whose residues spell a known partner is named in the note")


def test_fusion_partner_identify():
    hit = FP.identify(_BRIL + "ERART")
    assert hit is not None and hit[0] == "apocytochrome b562RIL (BRIL)" and hit[1] >= 40, hit
    t4l = FP.PARTNERS["T4 lysozyme"]
    cys_free = t4l.replace("GRNCNGV", "GRNTNGV").replace("RRCALIN", "RRAALIN")
    assert FP.identify(cys_free)[0] == "T4 lysozyme", FP.identify(cys_free)
    # a run modelled with a 12-residue unresolved loop in the middle (its
    # residues arrive concatenated) still identifies on the longer clean side.
    gappy = _BRIL[:40] + _BRIL[52:]
    assert FP.identify(gappy)[0] == "apocytochrome b562RIL (BRIL)", FP.identify(gappy)
    assert FP.identify("MGSSHHHHHHSSGLVPRGSH") is None          # a tag, not a domain
    assert FP.identify("") is None
    print("fusion_partners.identify: BRIL (incl. gapped) and cys-free T4L matched; short / empty -> None")


def main():
    test_terminal_tag()
    test_internal_fusion_and_displaced_loop()
    test_pure_insertion_has_no_hole()
    test_fully_covered()
    test_second_accession_named()
    test_missing_inputs_never_crash()
    test_unaligned_part_names_partner()
    test_fusion_partner_identify()
    print("\nCONSTRUCT OK")


if __name__ == "__main__":
    main()
