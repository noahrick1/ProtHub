"""Standalone ProMod3 gap-fill worker, run under its own dedicated conda env
(``<that env>/bin/python promod3_worker.py ...``) via subprocess from
:mod:`prothub.core.gapfill_promod3` -- see that module's docstring for why
this is a subprocess rather than an in-process import: a real, confirmed
conda dependency conflict between ``promod3``/``openstructure`` and
ProtHub's own Qt/rdkit stack (four separate solve attempts all failed, not
assumed from a single try -- see docs/DEVELOPMENT_NOTES.md Phase 6b).

Self-contained: only ``ost``/``promod3`` + the standard library, no
MDAnalysis or ``prothub`` import -- this script cannot assume `prothub` is
even installed in whatever environment runs it. The caller (in ProtHub's own
environment, with MDAnalysis available) handles everything that needs it:
building the target/template alignment strings and the model-position ->
real-resid map from the live universe, and splicing this script's output
back in via ``residue_splice.splice_residues``. This script only does the
``ost``/``promod3``-specific half: ``BuildRawModel`` -> ``CloseGaps`` ->
``BuildSidechains``, then writes the newly-built residues out as plain PDB
text with their real resids already substituted, via a direct text-column
rewrite (columns 23-26, the PDB ``resSeq`` field) rather than pulling in
MDAnalysis purely to relabel that one column.

Usage::

    python promod3_worker.py --input-pdb IN.pdb --chain A --target SEQ \\
        --template SEQ --pos-map '{"5": 6}' --output-pdb OUT.pdb

``--pos-map`` maps each new residue's model-native alignment position
(``BuildRawModel`` numbers every chain positionally from 1, not by real
resid -- see the caller's docstring) to the real resid it should end up
with. Writes one JSON line to stdout: ``{"ok": true}`` on success or
``{"ok": false, "error": "..."}`` on any failure, including an exception
inside ost/promod3 itself -- never a bare traceback, so the caller only
ever needs to parse JSON, not scrape stderr.
"""
import argparse
import json
import os
import sys
import warnings


def _fail(msg: str) -> int:
    print(json.dumps({"ok": False, "error": msg}))
    return 0  # exit 0 even on failure -- the caller reads the JSON body, not the exit code


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--input-pdb", required=True)
    p.add_argument("--chain", required=True)
    p.add_argument("--target", required=True)
    p.add_argument("--template", required=True)
    p.add_argument("--pos-map", required=True, help="JSON {model_pos: real_resid}")
    p.add_argument("--output-pdb", required=True)
    args = p.parse_args()

    try:
        pos_to_real = {int(k): int(v) for k, v in json.loads(args.pos_map).items()}
    except Exception as exc:
        return _fail(f"bad --pos-map: {exc}")

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            import ost
            import ost.io
            import ost.seq
            import promod3.loop as PL
            import promod3.modelling as PM

            ent = ost.io.LoadPDB(args.input_pdb)
            view = ent.Select(f"cname={args.chain}")
            if view.GetResidueCount() == 0:
                return _fail(f"chain {args.chain!r} not found in the input PDB")

            target_seq = ost.seq.CreateSequence("target", args.target)
            template_seq = ost.seq.CreateSequence("template", args.template)
            template_seq.AttachView(view)
            aln = ost.seq.CreateAlignment()
            aln.AddSequence(target_seq)
            aln.AddSequence(template_seq)

            fragment_db = PL.LoadFragDB()
            structure_db = PL.LoadStructureDB()
            torsion_sampler = PL.LoadTorsionSampler()

            mhandle = PM.BuildRawModel(aln, chain_names=args.chain)
            PM.CloseGaps(mhandle, fragment_db=fragment_db, structure_db=structure_db,
                         torsion_sampler=torsion_sampler)
            if len(mhandle.gaps) > 0:
                return _fail(f"ProMod3 could not close the gap on chain {args.chain!r}")
            PM.BuildSidechains(mhandle, fragment_db=fragment_db, structure_db=structure_db,
                                torsion_sampler=torsion_sampler)

            raw_pdb = args.output_pdb + ".raw"
            ost.io.SavePDB(mhandle.model, raw_pdb)
    except Exception as exc:
        return _fail(str(exc))

    # Filter to just the new residues (by their MODEL-native position
    # numbering) and rewrite each ATOM/HETATM line's resSeq column to its
    # real resid -- all from ONE frozen pos_to_real lookup, not sequential
    # in-place renumbering, so one new residue's target resid can never
    # collide with another's still-unprocessed old value (the model numbers
    # every residue in the chain 1..N positionally, so e.g. a gap's real
    # target resid can coincide with some *other*, untouched residue's
    # current model-native position -- confirmed directly during testing,
    # see the caller's own docstring for the concrete example).
    try:
        out_lines = []
        with open(raw_pdb) as f:
            for line in f:
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                old_resid = int(line[22:26])
                if old_resid not in pos_to_real:
                    continue
                new_resid = pos_to_real[old_resid]
                out_lines.append(line[:22] + f"{new_resid:>4}" + line[26:])
    finally:
        os.unlink(raw_pdb)

    if not out_lines:
        return _fail("ProMod3 did not build any of the expected residues")
    with open(args.output_pdb, "w") as f:
        f.writelines(out_lines)
        f.write("END\n")

    print(json.dumps({"ok": True}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
