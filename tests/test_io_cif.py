"""Headless test for clean mmCIF serialisation (prothub.core.io_cif).

Qt-free (the VMD read-back skips if VMD is absent).
Run: .venv/bin/python tests/test_io_cif.py

Covers the three gemmi defaults io_cif overrides (see its module docstring):
a trailing ``#`` so VMD's ``pdbx`` plugin can count atoms; ``label_seq_id``
filled in before ``assign_label_seq_id()`` so it is a real number and not
``.``; and the ``<chain>xp`` subchain collapsed back to the auth chain id.
Also replays the gemmi calls Boltz-2's own ``parse_mmcif`` makes (populated
``full_sequence``). 3PTB and 4MDD are the gapped / non-1-numbered fixtures.
"""
import shutil
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import gemmi
import MDAnalysis as mda

from prothub.core import io_cif

EX = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def _boltz_style_entities(cif_path):
    """The head of Boltz-2's parse_mmcif: block -> structure -> cleanup, then
    the polymer entities it would align template coordinates against."""
    block = gemmi.cif.read(str(cif_path))[0]
    structure = gemmi.make_structure_from_block(block)
    structure.merge_chain_parts()
    structure.remove_waters()
    structure.remove_hydrogens()
    structure.remove_alternative_conformations()
    structure.remove_empty_chains()
    out = []
    for entity in structure.entities:
        if entity.entity_type.name == "Polymer":
            seq = [gemmi.Entity.first_mon(m) for m in entity.full_sequence]
            out.append((entity.polymer_type.name, gemmi.one_letter_code(seq)))
    return out


def _atom_site_rows(cif_text):
    """(list of column names, list of value-lists) for the _atom_site loop."""
    lines = cif_text.splitlines()
    cols, rows, i = [], [], 0
    while i < len(lines) and lines[i].strip() != "loop_" or not (
            i + 1 < len(lines) and lines[i + 1].startswith("_atom_site.")):
        i += 1
    i += 1
    while lines[i].startswith("_atom_site."):
        cols.append(lines[i].strip().split(".", 1)[1])
        i += 1
    while i < len(lines) and lines[i] and not lines[i].startswith(("#", "loop_", "_")):
        rows.append(lines[i].split())
        i += 1
    return cols, rows


def _check(name: str, selection: str = "protein or nucleic") -> None:
    u = mda.Universe(str(EX / f"{name}.pdb"))
    sel = u.select_atoms(selection)
    assert sel.n_atoms > 0, (name, selection)
    auth_chains = sorted(set(sel.chainIDs)) if hasattr(sel, "chainIDs") else None

    td = Path(tempfile.mkdtemp())
    out = td / "template.cif"
    io_cif.write_cif(mda.Merge(sel), out)
    assert out.exists() and out.stat().st_size > 0
    text = out.read_text()

    # (1) trailing '#': VMD's pdbx plugin reads atom rows until a line starting
    # with '#'; without it, "Could not get atom number".
    assert text.rstrip().endswith("#"), (name, "no trailing '#' section separator")

    cols, rows = _atom_site_rows(text)
    ci = {c: k for k, c in enumerate(cols)}
    lseq = [r[ci["label_seq_id"]] for r in rows]
    lasym = {r[ci["label_asym_id"]] for r in rows}
    aseq = [int(r[ci["auth_seq_id"]]) for r in rows]
    # (2) label_seq_id is a real number for every polymer atom, not '.'
    assert all(v.isdigit() for v in lseq), (name, "label_seq_id has '.'",
                                            sorted(set(v for v in lseq if not v.isdigit())))
    # ... and it counts into a gap-spanning _entity_poly_seq: 1-based, and it
    # steps over each unresolved internal loop (an UNK placeholder per missing
    # residue) instead of squashing the loop out. Boltz-2 takes the template
    # sequence from _entity_poly_seq and aligns it to the query with a gap-free
    # local aligner, so a loop dropped from _entity_poly_seq truncates the
    # alignment there -- for a GPCR that means TM6/TM7/H8 (the active/inactive
    # difference) get no template conditioning.
    per_chain_l, per_chain_a = {}, {}
    for r in rows:
        per_chain_l.setdefault(r[ci["label_asym_id"]], []).append(int(r[ci["label_seq_id"]]))
        per_chain_a.setdefault(r[ci["label_asym_id"]], []).append(int(r[ci["auth_seq_id"]]))
    for chain, seqs in per_chain_l.items():
        uniq = sorted(set(seqs))
        auth_span = max(per_chain_a[chain]) - min(per_chain_a[chain]) + 1
        assert uniq[0] == 1, (name, chain, "label_seq_id not 1-based", uniq[0])
        # spans at least the deposited numbering range (>= because insertion
        # codes add label_seq slots without widening the auth range)
        assert uniq[-1] >= auth_span, (name, chain, "label_seq_id squashes an "
                                       "internal gap", uniq[-1], auth_span)
    # (3) label_asym_id is the auth chain, not gemmi's "<chain>xp"
    assert not any(a.endswith("xp") for a in lasym), (name, "un-collapsed subchain", lasym)
    if auth_chains is not None:
        assert lasym == set(auth_chains), (name, "chain mismatch", lasym, auth_chains)
    # a gapped fixture must actually exercise the gap: some chain's poly_seq is
    # longer than its resolved-residue count, and carries an UNK run.
    if name in ("3PTB", "4MDD"):
        assert max(aseq) - min(aseq) + 1 > len(set(aseq)), (name, "expected an auth-numbering gap")
        assert "UNK" in text, (name, "internal gap not padded into _entity_poly_seq")
        widened = any(len(one) > sum(c != "X" for c in one)
                      for _pt, one in _boltz_style_entities(out))
        assert widened, (name, "no entity sequence spans its internal gap")

    # re-reads as valid mmCIF, exact atom count preserved
    st = gemmi.read_structure(str(out))
    st.remove_waters()
    n_cif = st[0].count_atom_sites()
    assert n_cif == sel.n_atoms, (name, "atom count", n_cif, sel.n_atoms)

    # the gotcha: polymer sequence survives for a downstream aligner
    ents = _boltz_style_entities(out)
    assert ents, (name, "no polymer entity in the mmCIF")
    for ptype, one_letter in ents:
        assert len(one_letter) >= 10, (name, "empty/degenerate entity sequence", ptype, one_letter)

    # ProtHub reads CIF via gemmi (cif_convert), but the template is also meant
    # to open in VMD/PyMOL/Chimera -- and VMD's pdbx plugin is the fussy one
    # (the '#' / label_seq_id / subchain fixes above exist for it). Load it in
    # VMD directly when VMD is present.
    if shutil.which("vmd"):
        import subprocess
        tcl = td / "load.tcl"
        tcl.write_text(f'mol new {out} type pdbx waitfor all\n'
                       f'puts "VMD_ATOMS [molinfo top get numatoms]"\nquit\n')
        p = subprocess.run(["vmd", "-dispdev", "text", "-e", str(tcl)],
                           capture_output=True, text=True, timeout=300)
        log = p.stdout + p.stderr
        assert "Could not get atom number" not in log and f"VMD_ATOMS {sel.n_atoms}" in log, (
            name, "VMD could not read the mmCIF", log[-500:])
        vmd_note = "; VMD reads it"
    else:
        vmd_note = "; VMD absent (direct read skipped)"

    print(f"{name}: {sel.n_atoms} atoms ({selection}) -> mmCIF, round-trips exactly; "
          f"label_seq 1..{max(int(v) for v in lseq)}, chains {sorted(lasym)}"
          + vmd_note)


def main():
    # 1UBQ: single clean protein chain, no heteroatoms
    _check("1UBQ")
    # 3PTB: protein + a bound ligand (BEN) + an ion (CA) + crystal waters --
    # the ligand/ion/water must not reach the template (Boltz-2 templates only
    # polymers, and a non-standard ligand would fail its CCD lookup)
    u = mda.Universe(str(EX / "3PTB.pdb"))
    prot = u.select_atoms("protein or nucleic")
    assert prot.n_atoms < u.atoms.n_atoms, "3PTB fixture should carry non-polymer atoms"
    _check("3PTB")

    # 4MDD: a protein chain numbered from 530 with a ~27-residue internal gap --
    # the case that first surfaced the bug (label_seq_id came out as '.', and
    # VMD's pdbx plugin then couldn't read the file at all)
    _check("4MDD")

    # a full-structure export still works (io_cif itself does no filtering --
    # the protein/nucleic narrowing is the caller's policy)
    td = Path(tempfile.mkdtemp())
    io_cif.write_cif(u, td / "full.cif")
    assert (td / "full.cif").exists()
    print("3PTB full-structure export (no filtering) OK")

    print("\nIO CIF OK")


if __name__ == "__main__":
    main()
