"""Headless tests for ligand interaction detection (prothub.core.interactions),
via ProLIF.

Needs psfgen (VMD) to produce a protonated structure -- interaction
detection genuinely depends on real hydrogen positions, unlike most of this
codebase's other geometry (see the module docstring). Skips gracefully if
VMD or ProLIF aren't available. Qt-free. Run: .venv/bin/python tests/test_interactions.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.core.assembly import Assembly
from prothub.core import interactions as INT
from prothub.builds.charmm import psfbuilder as PB

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _seg_universe(segids, chainids=None):
    n = len(segids)
    u = mda.Universe.empty(n, n_residues=n, n_segments=len(set(segids)),
                           atom_resindex=list(range(n)),
                           residue_segindex=[sorted(set(segids)).index(s) for s in segids],
                           trajectory=True)
    u.add_TopologyAttr("segid", sorted(set(segids), key=segids.index))
    if chainids is not None:
        u.add_TopologyAttr("chainIDs", chainids)
    return u


def _test_ensure_chain_ids():
    # segid more granular than the (or a missing) chainIDs -> must be
    # preferred, since that's the real bug: a bare, multi-segment psfgen
    # PDB carries a flat, uselessly-uniform chainID column ("A" for every
    # atom regardless of real segmentation) alongside a genuinely granular
    # segid -- two different segments' same-numbered residues then collide
    # under ProLIF's (resname, resid, chain) lookup key.
    u = _seg_universe(["AP1", "AP1", "AW1"], chainids=["A", "A", "A"])
    INT._ensure_chain_ids(u)
    assert list(u.atoms.chainIDs) == ["AP1", "AP1", "AW1"], (
        "should have preferred the more granular segid", list(u.atoms.chainIDs))

    u2 = _seg_universe(["AP1", "AP1", "AW1"])  # no chainIDs at all
    INT._ensure_chain_ids(u2)
    assert list(u2.atoms.chainIDs) == ["AP1", "AP1", "AW1"]

    # a genuinely multi-chain structure (real chain letters, uninformative/
    # single-valued segid) must be left alone -- segid isn't more granular
    # here, so overwriting it would destroy real information
    u3 = _seg_universe(["A", "A", "A"], chainids=["A", "A", "B"])
    INT._ensure_chain_ids(u3)
    assert list(u3.atoms.chainIDs) == ["A", "A", "B"], (
        "should have left the more granular existing chainIDs alone", list(u3.atoms.chainIDs))
    print("_ensure_chain_ids prefers whichever of segid/chainIDs is more granular: OK")


def main():
    if not INT.HAVE_PROLIF:
        print("SKIP: ProLIF not installed")
        print("INTERACTIONS OK (skipped)")
        return

    _test_ensure_chain_ids()

    # guard clauses: no hydrogens (raw crystal PDB), unknown resname -- both
    # need no VMD, so check these first regardless of VMD availability.
    asm0 = Assembly(); c0 = asm0.load(D / "3PTB.pdb")
    res_noh = INT.detect_interactions(c0.universe, "BEN")
    assert not res_noh.ok and "hydrogen" in res_noh.error.lower(), res_noh.error
    print("no-hydrogens guard clause OK")

    res_unknown = INT.detect_interactions(c0.universe, "NOTAREALRESIDUE")
    assert not res_unknown.ok and "no residue" in res_unknown.error.lower(), res_unknown.error
    print("unknown-resname guard clause OK")

    if PB.find_vmd() is None:
        print("SKIP: VMD not found -- needs a real psfgen-protonated structure")
        print("INTERACTIONS OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())
    asm = Assembly(); c = asm.load(D / "3PTB.pdb")
    psf_res = PB.generate_psf(c.universe, td / "trp.psf")
    assert psf_res.ok, psf_res.error
    u = mda.Universe(str(psf_res.psf_path), str(psf_res.pdb_path))
    # What MainWindow does after every psfgen reload: put the deposited
    # numbering back as a label, so reporting matches the file and the
    # literature while the topology keeps its unique integers.
    from prothub.core import labels as LBL
    LBL.apply_original_numbering(u, psf_res.resid_map)

    result = INT.detect_interactions(u, "BEN")
    assert result.ok, result.error
    assert result.interactions, "expected at least one interaction for BEN in 3PTB"
    print(f"detected {len(result.interactions)} interaction(s)")

    # a *bare* psfgen-written PDB, loaded without its companion PSF (e.g.
    # "Load structure" pointed straight at Generate PSF's .pdb output,
    # without a separate "Attach PSF..." -- a real, easy-to-hit case) has
    # two problems detect_interactions must work around on its own: no bond
    # topology at all, and a *present but half-blank* elements column
    # (psfgen's PDB writer leaves it empty for hydrogens specifically) that
    # used to be trusted as-is and silently made every H invisible to
    # ProLIF's RDKit converter.
    u_bare = mda.Universe(str(psf_res.pdb_path))
    assert int((u_bare.atoms.elements == "").sum()) > 0, (
        "sanity: this psfgen PDB should have a partially-blank elements column")
    result_bare = INT.detect_interactions(u_bare, "BEN")
    assert result_bare.ok, result_bare.error
    assert len(result_bare.interactions) == len(result.interactions), (
        "bare-PDB detection should find the same interactions as the PSF+PDB pair",
        len(result_bare.interactions), len(result.interactions))
    print(f"bare PDB (no attached PSF) detection OK ({len(result_bare.interactions)} interactions, "
          f"matches the PSF+PDB pair)")

    # the real, checkable landmark: benzamidine's amidinium forms a salt
    # bridge with Asp189 in standard chymotrypsin numbering. 3PTB has two
    # insertion codes before that point (184A, 188A -- confirmed via the raw
    # PDB and prothub.builds.charmm.psfbuilder._renumber_insertion_codes, each shifting
    # everything after it by +1), so psfgen's own renumbered output sees it
    # at resid 191, not 189 -- this is _renumber_insertion_codes' documented,
    # already-tested behavior, not a bug in this module.
    salt_bridge = [x for x in result.interactions
                  if x.interaction_type in ("Cationic", "Anionic")
                  and x.prot_resname == "ASP" and x.prot_resid == 191]
    assert salt_bridge, ("expected a salt bridge with the renumbered Asp189 (resid 191)",
                        [(x.interaction_type, x.prot_resname, x.prot_resid)
                         for x in result.interactions])
    # ...and it must be *reported* as 189, the number the deposition and the
    # literature use. The renumbering is what psfgen needs; carrying it into
    # what the user reads made every residue in a structure with insertion
    # codes one or two out (two of them shift 1366 residues in a COX-2 entry).
    assert all(x.prot_label == "189" for x in salt_bridge), (
        "the salt bridge should report the deposited number, not the shifted one",
        [(x.prot_resid, x.prot_label) for x in salt_bridge])
    print("ASP189 salt bridge found OK (topology resid 191, reported as 189)")

    # the highest-risk part of this module: confirm ProLIF's per-interaction
    # atom indices, mapped back through lig_ag.indices/prot_ag.indices,
    # actually point at the atoms they claim to -- resolve a few interactions'
    # global indices back through the universe and check resname/element
    # agree with what ProLIF itself reported.
    checked = 0
    for x in result.interactions:
        for idx in x.lig_atom_indices:
            atom = u.atoms[idx]
            assert atom.resname == x.lig_resname, (
                "ligand atom-index mapping is wrong", idx, atom.resname, x.lig_resname)
            checked += 1
        for idx in x.prot_atom_indices:
            atom = u.atoms[idx]
            assert atom.resname == x.prot_resname and atom.resid == x.prot_resid, (
                "protein atom-index mapping is wrong", idx,
                (atom.resname, atom.resid), (x.prot_resname, x.prot_resid))
            checked += 1
    assert checked > 0
    print(f"atom-index mapping verified against the universe OK ({checked} atoms checked)")

    # lig_atom_mol_indices: ProLIF-local positions into result.lig_mol[0], the
    # seed prothub.core.interaction_diagram maps to 2D depiction atoms. They must
    # index that RDKit mol directly and stay parallel to lig_atom_indices; where
    # MDAnalysis' ProLIF converter stamped _MDAnalysis_index, it must agree.
    lig_mol0 = result.lig_mol[0]
    n_mol = lig_mol0.GetNumAtoms()
    has_mda_prop = lig_mol0.GetAtomWithIdx(0).HasProp("_MDAnalysis_index")
    mol_refs = 0
    for x in result.interactions:
        assert x.lig_atom_mol_indices, ("empty lig_atom_mol_indices", x.interaction_type)
        assert len(x.lig_atom_mol_indices) == len(x.lig_atom_indices)
        for p in x.lig_atom_mol_indices:
            assert isinstance(p, int) and 0 <= p < n_mol, (p, n_mol)
            if has_mda_prop:
                assert lig_mol0.GetAtomWithIdx(p).GetIntProp("_MDAnalysis_index") == p
            mol_refs += 1
    assert mol_refs > 0
    print(f"lig_atom_mol_indices OK ({mol_refs} refs, _MDAnalysis_index match={has_mda_prop})")

    # protein_atom_indices(): the seed for the Analysis tab's "show the
    # residues that interact" representation -- sorted, de-duplicated union
    # of every interaction's protein side.
    pai = result.protein_atom_indices()
    assert pai == sorted(set(pai)), "must be sorted and de-duplicated"
    assert set(pai) == {i for x in result.interactions for i in x.prot_atom_indices}
    assert all(u.atoms[i].resname for i in pai)
    n_res = len(u.atoms[pai].residues)
    assert 2 <= n_res <= len(pai), (n_res, len(pai))
    # ASP191 (reported as 189) is one of them
    assert any(u.atoms[i].resid == 191 and u.atoms[i].resname == "ASP" for i in pai)
    print(f"protein_atom_indices OK ({len(pai)} atoms across {n_res} residues)")

    # pocket_residues: every protein residue near the ligand, whether or not
    # ProLIF flagged an interaction -- the 2D diagram's full-binding-site view.
    pk = result.pocket_residues
    assert len(pk) > len({(x.prot_resname, x.prot_resid) for x in result.interactions}), (
        "the pocket must be broader than just the interacting residues", len(pk))
    n_lig = result.lig_mol[0].GetNumAtoms()
    for p in pk:
        assert 0 <= p.nearest_lig_mol_index < n_lig, (p.resname, p.nearest_lig_mol_index)
        assert 0.0 < p.min_distance <= INT._POCKET_CUTOFF + 0.01, (p.resname, p.min_distance)
        assert p.label, p.resname
    # every interacting residue is also in the pocket (it is, by definition, close)
    pk_keys = {(p.resname, p.label) for p in pk}
    for x in result.interactions:
        assert (x.prot_resname, x.prot_label or str(x.prot_resid)) in pk_keys, (
            "an interacting residue is missing from the pocket set", x.prot_resname, x.prot_label)
    # BEN's S1 pocket in trypsin has Asp189 (the salt bridge) and hydrophobics
    assert any(p.resname == "ASP" and p.label == "189" for p in pk)
    assert any(p.resname in ("VAL", "TRP", "ALA", "LEU", "ILE") for p in pk), "no hydrophobic pocket residue"
    print(f"pocket_residues OK ({len(pk)} residues within {INT._POCKET_CUTOFF} A)")

    # --- residues numbered below 1 ---------------------------------------
    # Deposited structures routinely number expression-tag and cloning
    # residues below the first real one (4EIY opens with GLY -1), and ProLIF
    # keeps residue numbers in an unsigned array -- so a negative one aborted
    # the entire conversion with a message naming a dtype and not a cause
    # ("Python integer -1 out of bounds for uint32"). detect_interactions
    # shifts a working copy up instead of refusing the structure, then undoes
    # it, so the caller's universe and every reported number stay untouched.
    u_neg = mda.Universe(str(psf_res.psf_path), str(psf_res.pdb_path))
    u_neg.residues.resids = u_neg.residues.resids - int(u_neg.residues.resids.min()) - 5
    resids_before = u_neg.residues.resids.copy()
    assert int(resids_before.min()) == -5, "sanity: this universe should start negative"

    res_neg = INT.detect_interactions(u_neg, "BEN")
    assert res_neg.ok, res_neg.error
    assert res_neg.interactions, "negative numbering should not lose interactions"
    assert (u_neg.residues.resids == resids_before).all(), (
        "the shift must be applied to a copy, never to the caller's universe")
    # the same index->residue check as above is what catches a shift that was
    # applied but never undone: reported numbers must match the structure's
    for x in res_neg.interactions:
        for idx in x.prot_atom_indices:
            atom = u_neg.atoms[idx]
            assert atom.resid == x.prot_resid, (
                "reported residue numbers must be the structure's own, not shifted",
                atom.resid, x.prot_resid)
    print(f"negative residue numbers OK ({len(res_neg.interactions)} interactions, "
          f"numbering from {int(resids_before.min())})")

    # A failure deep inside RDKit/ProLIF reports a message that means nothing
    # on its own, so the innermost frame is kept alongside it.
    try:
        raise ValueError("boom")
    except ValueError as exc:
        described = INT._describe_exception(exc)
    assert described.startswith("ValueError: boom ["), described
    assert ".py:" in described and "in " in described, described
    print(f"error descriptions carry their origin OK ({described})")

    # water bridges are a real, distinct code path (a third AtomGroup, a
    # different metadata shape) -- confirm the water side maps correctly too
    # on whichever structure/case actually produces one. 3PTB has ordered
    # waters, but not necessarily one bridging BEN specifically; don't
    # require a positive case, just verify the plumbing doesn't crash and,
    # if one *is* found, that its water indices are real, water-resname atoms.
    water_bridges = [x for x in result.interactions if x.interaction_type == "WaterBridge"]
    for x in water_bridges:
        assert x.water_atom_indices, "a WaterBridge interaction with no water indices"
        for idx in x.water_atom_indices:
            atom = u.atoms[idx]
            assert atom.resname in ("HOH", "WAT", "TIP3", "TIP4", "TIP5", "SOL"), (
                "water-bridge index doesn't point at a water atom", idx, atom.resname)
    print(f"water-bridge plumbing OK ({len(water_bridges)} found)")

    # unknown resname / empty selection must stay clean errors on a real
    # (protonated) universe too, not just the no-hydrogens one above
    res_unknown2 = INT.detect_interactions(u, "NOTAREALRESIDUE")
    assert not res_unknown2.ok and "no residue" in res_unknown2.error.lower()

    # (the 2D interaction diagram itself is covered by test_interaction_diagram.py)

    # -- fingerprint export (CSV/JSON), built on ProLIF's own to_dataframe() --
    import csv
    import json

    json_path = td / "ben_interactions.json"
    json_res = INT.export_interactions_json(result, json_path)
    assert json_res.ok, json_res.error
    assert json_res.n_interactions == len(result.interactions)
    payload = json.loads(json_path.read_text())
    assert payload["resname"] == "BEN"
    assert len(payload["interactions"]) == len(result.interactions)
    assert {"ligand", "protein", "interaction"} <= payload["interactions"][0].keys()
    types_json = {rec["interaction"] for rec in payload["interactions"]}
    types_expected = {x.interaction_type for x in result.interactions}
    assert types_json == types_expected, (types_json, types_expected)

    csv_path = td / "ben_interactions.csv"
    csv_res = INT.export_interactions_csv(result, csv_path)
    assert csv_res.ok, csv_res.error
    assert csv_res.n_interactions == len(result.interactions)
    with open(csv_path, newline="") as fh:
        csv_rows = list(csv.reader(fh))
    assert csv_rows[0][0] == "ligand" and csv_rows[2][0] == "interaction", (
        "expected ProLIF's own MultiIndex header rows (ligand/protein/interaction)", csv_rows[:3])
    types_csv = set(csv_rows[2][1:])
    assert types_csv == types_expected, (types_csv, types_expected)

    # unresolved/empty result must fail cleanly, not raise
    bad_export = INT.export_interactions_json(res_unknown2, td / "bad.json")
    assert not bad_export.ok and bad_export.error
    print(f"fingerprint export OK (JSON: {json_res.n_interactions} entries, "
          f"CSV: {csv_res.n_interactions} entries, both match {types_expected})")

    print("\nINTERACTIONS OK")


if __name__ == "__main__":
    main()
