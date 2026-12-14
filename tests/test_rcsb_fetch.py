"""Headless tests for prothub.core.rcsb_fetch. Qt-free, no VMD, no network --
only the pure JSON-parsing logic and the cache round-trip are exercised here
(mirroring test_toppar.py's own split between injectable/pure logic and the
untested live requests.get calls). The live RCSB Data API shape this parses
was verified directly against the real API during design (3QAK, entity 1) --
the fixtures below are trimmed copies of that real response, not invented.

Run: .venv/bin/python tests/test_rcsb_fetch.py
"""
import json
import tempfile
import warnings
warnings.simplefilter("ignore")

from pathlib import Path

from prothub.core import rcsb_fetch as R

# Real (trimmed) prothub.core.rcsb_fetch.polymer_entity/3QAK/1 response --
# a fusion construct with TWO reference accessions on one entity: the
# adenosine A2A receptor (P29274, in two segments either side of the
# insertion) and the T4-lysozyme fusion partner spliced into it (P00720).
_ENTITY_3QAK_1 = {
    "entity_poly": {"pdbx_strand_id": "A"},
    "rcsb_polymer_entity_align": [
        {
            "provenance_source": "SIFTS",
            "reference_database_accession": "P29274",
            "reference_database_name": "UniProt",
            "aligned_regions": [
                {"entity_beg_seq_id": 17, "length": 207, "ref_beg_seq_id": 2},
                {"entity_beg_seq_id": 384, "length": 95, "ref_beg_seq_id": 222},
            ],
        },
        {
            "provenance_source": "SIFTS",
            "reference_database_accession": "P00720",
            "reference_database_name": "UniProt",
            "aligned_regions": [
                {"entity_beg_seq_id": 224, "length": 160, "ref_beg_seq_id": 2},
            ],
        },
    ],
}

# Real (trimmed) rest.uniprot.org/uniprotkb/P29274.fasta body.
_FASTA_P29274 = (
    ">sp|P29274|AA2AR_HUMAN Adenosine receptor A2a OS=Homo sapiens OX=9606 GN=ADORA2A PE=1 SV=2\n"
    "MPIMGSSVYITVELAIAVLAILGNVLVCWAVWLNSNLQNVTNYFVVSLAAADIAVGVLA\n"
    "IPFAITISTGFCAACHGCLFIACFVLVLTQSSIFSLLAIAIDRYIAIRIPLRYNGLVTG\n"
)


def test_id_validation():
    assert R.normalize_id(" 3qak ") == "3QAK"
    assert R.is_valid_id("3QAK") and R.is_valid_id("7a5v")
    assert not R.is_valid_id("3QA")       # too short
    assert not R.is_valid_id("3QAK1")     # too long
    assert not R.is_valid_id("3Q-K")      # not alnum
    print("PDB ID validation OK")


def test_parse_entity_json_real_shape():
    info, warns = R.parse_entity_json("1", _ENTITY_3QAK_1)
    assert warns == [], warns
    assert info.entity_id == "1"
    assert info.auth_chains == ["A"]
    assert len(info.alignments) == 2, info.alignments

    a1 = info.alignments[0]
    assert a1.database == "UniProt" and a1.accession == "P29274"
    assert len(a1.regions) == 2
    assert a1.regions[0] == R.AlignedRegion(entity_beg_seq_id=17, ref_beg_seq_id=2, length=207)
    assert a1.regions[1] == R.AlignedRegion(entity_beg_seq_id=384, ref_beg_seq_id=222, length=95)

    a2 = info.alignments[1]
    assert a2.accession == "P00720" and len(a2.regions) == 1
    print("parse_entity_json OK against a real captured 3QAK entity-1 response")


def test_parse_entity_json_skips_malformed_region():
    # One good region, one missing a required key -- the malformed one must
    # be dropped with a warning, not sink the whole entity's alignment.
    data = {
        "entity_poly": {"pdbx_strand_id": "A"},
        "rcsb_polymer_entity_align": [
            {"reference_database_accession": "P29274", "reference_database_name": "UniProt",
             "aligned_regions": [
                 {"entity_beg_seq_id": 17, "length": 207, "ref_beg_seq_id": 2},
                 {"entity_beg_seq_id": 384, "ref_beg_seq_id": 222},  # missing "length"
             ]},
        ],
    }
    info, warns = R.parse_entity_json("1", data)
    assert len(info.alignments[0].regions) == 1, info.alignments[0].regions
    assert len(warns) == 1 and "malformed" in warns[0], warns
    print("parse_entity_json malformed-region guard OK")


def test_parse_entity_json_no_alignment():
    # A polymer entity with no cross-references at all (e.g. a synthetic
    # peptide) -- must come back empty, not raise.
    info, warns = R.parse_entity_json("2", {"entity_poly": {"pdbx_strand_id": "B,C"}})
    assert info.auth_chains == ["B", "C"]
    assert info.alignments == [] and warns == []
    print("parse_entity_json no-alignment case OK")


def test_parse_instance_json():
    # Real (trimmed) shape of core/polymer_entity_instance/6S0L/A -- the
    # author-seqid <-> entity-position table. Element i is entity position i+1.
    data = {"rcsb_polymer_entity_instance_container_identifiers": {
        "auth_asym_id": "A", "asym_id": "A", "entity_id": "1",
        "auth_to_entity_poly_seq_mapping": ["-8", "-7", "-6", "1", "2", "3"]}}
    chain, mapping, warns = R.parse_instance_json(data)
    assert chain == "A"
    assert mapping == ["-8", "-7", "-6", "1", "2", "3"]
    assert warns == []
    # No mapping present -> empty list + a warning, never a raise.
    chain, mapping, warns = R.parse_instance_json(
        {"rcsb_polymer_entity_instance_container_identifiers": {"asym_id": "B"}})
    assert chain == "B" and mapping == [] and len(warns) == 1
    chain, mapping, warns = R.parse_instance_json({})
    assert chain == "" and mapping == [] and len(warns) == 1
    print("parse_instance_json OK (auth_to_entity_poly_seq_mapping, missing-mapping guard)")


def test_parse_fasta():
    seq, desc = R.parse_fasta(_FASTA_P29274)
    assert desc == "sp|P29274|AA2AR_HUMAN Adenosine receptor A2a OS=Homo sapiens OX=9606 GN=ADORA2A PE=1 SV=2"
    assert seq.startswith("MPIMGSSVYITVELAIAVLAILGNVLVCWAVWLNSNLQNVTNYFVVSLAAADIAVGVLA")
    assert "\n" not in seq
    assert R.parse_fasta("") == ("", "")
    print("parse_fasta OK")


def test_cache_round_trip(tmp_path):
    pdb_id = "3QAK"
    info, _ = R.parse_entity_json("1", _ENTITY_3QAK_1)
    info.auth_seq_map["A"] = ["1", "2", "3", "1002", "1003"]
    seq, desc = R.parse_fasta(_FASTA_P29274)
    result = R.FetchResult(
        ok=True, pdb_id=pdb_id,
        coord_path=tmp_path / pdb_id / f"{pdb_id}.pdb",
        metadata_path=tmp_path / pdb_id / f"{pdb_id}.rcsb.json",
        entities=[info],
        reference_sequences={"P29274": R.ReferenceSequence(database="UniProt", sequence=seq,
                                                              description=desc)},
    )
    d = tmp_path / pdb_id
    d.mkdir()
    (d / f"{pdb_id}.pdb").write_text("HEADER    fake\nEND\n")
    (d / f"{pdb_id}.rcsb.json").write_text(json.dumps(R.result_to_json(result), indent=2))

    original_cache_dir = R.CACHE_DIR
    R.CACHE_DIR = tmp_path
    try:
        loaded = R.cached_entry(pdb_id)
    finally:
        R.CACHE_DIR = original_cache_dir

    assert loaded is not None
    assert loaded.ok and loaded.from_cache
    assert loaded.pdb_id == pdb_id
    assert loaded.coord_path == d / f"{pdb_id}.pdb"
    assert len(loaded.entities) == 1
    assert loaded.entities[0].alignments[0].accession == "P29274"
    assert loaded.entities[0].alignments[0].regions[0].length == 207
    assert loaded.entities[0].auth_seq_map == {"A": ["1", "2", "3", "1002", "1003"]}
    assert loaded.reference_sequences["P29274"].sequence == seq
    assert loaded.reference_sequences["P29274"].description == desc
    print("cache round-trip OK (write -> result_to_json -> disk -> cached_entry -> identical data)")


def test_cache_miss_never_raises(tmp_path):
    original_cache_dir = R.CACHE_DIR
    R.CACHE_DIR = tmp_path
    try:
        assert R.cached_entry("9XXX") is None            # nothing written at all
        d = tmp_path / "9XXX"
        d.mkdir()
        (d / "9XXX.rcsb.json").write_text("not json {{{")
        assert R.cached_entry("9XXX") is None             # corrupt metadata
        (d / "9XXX.rcsb.json").write_text("{}")
        assert R.cached_entry("9XXX") is None              # valid JSON, but no coordinate file
    finally:
        R.CACHE_DIR = original_cache_dir
    print("cache-miss / corrupt-cache guard OK")


def test_fetch_entry_rejects_bad_id_without_network():
    # No monkeypatching of requests needed -- validation happens before any
    # network call, so a malformed ID must fail fast and offline.
    res = R.fetch_entry("nope!")
    assert not res.ok and "not a 4-character" in res.error
    print("fetch_entry offline validation guard OK")


def main():
    test_id_validation()
    test_parse_entity_json_real_shape()
    test_parse_entity_json_skips_malformed_region()
    test_parse_entity_json_no_alignment()
    test_parse_instance_json()
    test_parse_fasta()
    with tempfile.TemporaryDirectory() as tmp:
        test_cache_round_trip(Path(tmp))
    with tempfile.TemporaryDirectory() as tmp:
        test_cache_miss_never_raises(Path(tmp))
    test_fetch_entry_rejects_bad_id_without_network()
    print("\nRCSB FETCH OK")


if __name__ == "__main__":
    main()
