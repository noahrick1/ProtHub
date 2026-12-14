"""ProMod3-backed gap-fill backend (:mod:`prothub.core.build_backends`,
``kind="gapfill"``, ``key="promod3"``).

ProMod3 (https://openstructure.org/promod3/, Apache-2.0, ``conda install -c
bioconda promod3``) is the loop-modelling engine behind SwissModel -- a real,
physics/statistics-based loop-closure alternative to PDBFixer's crude arc
placement (see :mod:`prothub.core.rebuild`'s own module docstring), with no
license-registration gate (unlike MODELLER/PyRosetta -- see
docs/DEVELOPMENT_NOTES.md Phase 6b). Spiked directly against a real install before
writing this module: closing a known 1-residue and an 8-residue internal gap
in 1UBQ landed within 0.16 A / mean 0.39 A of the true crystallographic
answer, each in roughly a second.

**ProMod3 cannot share ProtHub's own conda environment.** `promod3`/
`openstructure` genuinely conflict with ProtHub's own `qt6-webengine`/
`rdkit` dependency chain -- confirmed by four separate solve attempts, not
assumed from one: the unmodified `environment.yml` solves cleanly; adding
`bioconda` as a general channel breaks it (`qt6-main`/`rdkit` conflict);
scoping to just `bioconda::promod3` (channel not listed generally) hits the
identical conflict; bioconda alone *without* promod3 solves fine (rules out
"any bioconda package" as the cause); and even an *incremental* install of
promod3 into an already-fully-solved real ProtHub env still fails (rules out
"needs a from-scratch joint solve" as the cause). So this module runs
ProMod3 as a **subprocess against a separate, dedicated conda env**
(default name `prothub-promod3`, override via `$PROTHUB_PROMOD3_PYTHON` --
see `core/toolfind.py::find_sibling_env_python`), the same "external heavy
tool, shelled out to, never imported in-process" posture this codebase
already takes toward VMD/tleap/antechamber. The actual worker script is
`resources/promod3_worker.py` -- deliberately self-contained (only
`ost`/`promod3` + stdlib, no MDAnalysis/`prothub` import), since it cannot
assume `prothub` is even installed in that separate environment; this module
handles everything that needs MDAnalysis (building the target/template
alignment strings from the live universe, splicing the result back in) and
only hands the worker the pieces it actually needs: one chain's current PDB,
the target/template strings, and a model-position -> real-resid map.

**API shape, confirmed by spiking, not from the (JS-rendered, unfetchable)
docs site**: the obvious-looking direct entry point,
``promod3.modelling.LoopCandidates.FillFromDatabase(n_stem, c_stem, seq,
frag_db, structure_db)``, returned zero candidates on every real test case
tried, for reasons not fully root-caused. The real, working path (what
`promod3_worker.py` actually runs) is ProMod3's own homology-modelling
pipeline run "on itself": build a self-alignment (the structure's own full
sequence as both "target" and "template", with ``-`` at the gap positions in
the template) via ``modelling.BuildRawModel``, then ``modelling.CloseGaps``
+ ``modelling.BuildSidechains`` on the resulting ``ModellingHandle``. Since
target == template here, this needs no external homology search or
reference structure. ``CloseGaps`` alone only builds backbone + CB
(confirmed directly: a filled Lys came back with 5 atoms, not the real 9) --
``BuildSidechains`` is a required second step, not optional polish.

**Real performance cliff, also found only by spiking**: a *single*
``CloseGaps`` call handling two trivial 1-residue gaps across two chains
took 169.76s, versus ~1s for one gap alone (both closures were still
accurate -- a cost cliff, not a correctness problem; cause not fully
root-caused, suspected ``CloseGaps``'s own gap-merge/Monte-Carlo-fallback
logic). Sidestepped structurally rather than chased: :func:`build` invokes
the worker **once per** :class:`~prothub.core.rebuild.GapSpec`, folding each
result into the universe before starting the next -- keeping every
individual worker call in the fast, ~1s regime this was actually measured
at. The subprocess model means ProMod3's own fragment/structure/torsion
databases (~825MB on disk, ~1.2s to load) are reloaded **fresh in every
worker invocation** rather than cached across a whole `build()` batch (the
in-process design's own cache was lost moving to subprocess-per-gap) -- a
real, if minor, added cost per gap.

**A separate, correctness (not performance) issue with this same per-spec
design**: closing one gap while a *second*, unrelated gap is still open
elsewhere on the same chain measurably degrades the seam of whichever gap
is closed first -- confirmed directly (a real 2.4-3.3 Å "peptide bond",
not a real one, reproducible every time on the same fixture), even though
neither this module's own target/template alignment strings nor the input
PDB's *modeled* atoms reference the other gap at all. Not fully root-
caused (suspected: OpenStructure's own view construction reacting to the
raw PDB's numbering discontinuity from the other, still-open gap). Rather
than chase this further, ProtHub's own UI never presents a way to close
multiple gaps in one action any more (no "Fill all" -- every gap, native
or ordinary, is filled one at a time, by design: see docs/DEVELOPMENT_NOTES.md's
M22). :func:`prothub.core.rebuild._check_seam_bonds` is the real safety
net regardless -- it verifies actual bond geometry after *any* backend
reports success and refuses the result if a seam isn't a real peptide
bond, rather than trusting a backend's own "gap closed" signal (which, per
the finding above, does not mean what it sounds like it means).

**Scope boundary, stated explicitly rather than silently mishandled**:
ProMod3's ``CloseGaps`` does not close terminal gaps by design (its own
docstring: "Tries to close all gaps in a model, except termini") --
:func:`build` raises a clear error for any spec with a missing anchor rather
than silently doing nothing or mis-closing it. There is no other gap-fill
backend to fall back to for one -- PDBFixer/MODELLER/PyRosetta were removed
as backend options (see docs/DEVELOPMENT_NOTES.md), so a terminal gap simply
isn't fillable through this app.

**Never sort a chain's residues by resid value -- always use real file
order.** Found twice, in two different spots, on the very first real
structure tried (3QAK, a GPCR crystallized as a T4-lysozyme fusion: chain A
is numbered receptor 2..208, lysozyme 1002..1161, receptor 222..316, all one
PDB chain -- non-monotonic by construction, not an edge case for this
feature, its actual motivating example). :func:`_close_one_gap` builds the
ProMod3 alignment string and, after the worker returns, reorders the spliced
universe before handing it to :func:`~prothub.core.residue_splice.splice_residues`
-- both steps need the chain's true file order, and both were originally
written with `sorted(...)` on `(chainID, resid)`, which is only correct for
a monotonically-numbered chain. For 3QAK's chain, numeric sort puts the
whole low-numbered receptor range before the high-numbered lysozyme
insertion that actually sits *between* two parts of it. The first instance
crashed loudly (a real "alignment is 'R' structure residue is 'N'" mismatch
against the view's own walk order); the second -- reordering the *output*
the same wrong way -- produced no error at all, just a silently corrupted
residue order, caught only by explicitly diffing file order against an
independently-computed expected result. Both are fixed the same way: find
`anchor_before`'s real *position* in the chain's (or, for the output
reorder, the whole universe's) actual residue sequence, and splice at that
position -- never derive order from resid values. If a third spot like this
is ever added, apply the same rule.
"""
from __future__ import annotations

import json
import os
import subprocess
import tempfile
import warnings
from pathlib import Path
from typing import List, Tuple

import MDAnalysis as mda
import numpy as np

from .align import THREE_TO_ONE
from .toolfind import find_sibling_env_python

PROMOD3_ENV_NAME = "prothub-promod3"
PROMOD3_ENV_OVERRIDE_VAR = "PROTHUB_PROMOD3_PYTHON"

_WORKER_SCRIPT = Path(__file__).resolve().parent.parent / "resources" / "promod3_worker.py"


def _worker_python():
    explicit = ""
    try:
        from prothub import settings as _s
        explicit = _s.tool_path("promod3_python")
    except Exception:
        pass
    return find_sibling_env_python(PROMOD3_ENV_NAME, PROMOD3_ENV_OVERRIDE_VAR, explicit=explicit)


def available() -> Tuple[bool, str]:
    python = _worker_python()
    if python is None:
        return False, (
            f"ProMod3 needs its own separate conda environment (it conflicts "
            f"with ProtHub's own Qt/rdkit dependencies -- see this module's "
            f"docstring): conda create -n {PROMOD3_ENV_NAME} -c bioconda -c "
            f'conda-forge promod3 "openmm=8.5.*"')
    if not _WORKER_SCRIPT.exists():
        return False, f"worker script missing: {_WORKER_SCRIPT}"
    try:
        result = subprocess.run([python, "-c", "import ost, promod3"],
                                 capture_output=True, timeout=30)
    except Exception as exc:
        return False, f"could not run the {PROMOD3_ENV_NAME!r} environment's python: {exc}"
    if result.returncode != 0:
        stderr = result.stderr.decode(errors="replace").strip()
        return False, (f"found a {PROMOD3_ENV_NAME!r} environment but "
                        f"ost/promod3 don't import cleanly there: {stderr[-300:]}")
    return True, ""


def _one_letter(resname: str) -> str:
    return THREE_TO_ONE.get(resname, "A")


def _close_one_gap(universe: mda.Universe, spec) -> Tuple[mda.Universe, List[Tuple[str, int]]]:
    """Close a single GapSpec against the current `universe` by shelling out
    to promod3_worker.py under the separate ProMod3 env (see module
    docstring). Returns (universe with that gap spliced in, [(chain, resid),
    ...] for the newly-built residues)."""
    if spec.anchor_before is None or spec.anchor_after is None:
        raise RuntimeError(
            f"ProMod3 only closes internal gaps (both anchors present); "
            f"the gap on chain {spec.chain!r} is at a chain terminus, which "
            f"this app does not fill")

    python = _worker_python()
    if python is None:
        raise RuntimeError(f"the {PROMOD3_ENV_NAME!r} environment is no "
                            f"longer available")

    chain = spec.chain
    # File order, NOT sorted by resid: a real, common case (a chimeric/
    # fusion construct, e.g. 3QAK's T4-lysozyme insertion -- receptor
    # 2..208, lysozyme 1002..1161, receptor 222..316, all one PDB chain) has
    # resids that are not monotonic along the real chain. Sorting by resid
    # numerically interleaves unrelated segments in the wrong order (the
    # whole 2..316 receptor range sorts before the lysozyme's 1002..1161,
    # even though the lysozyme sits *between* them in the real chain),
    # corrupting the alignment string against what the view -- which walks
    # the structure in real file order -- actually contains (confirmed
    # directly: a real gap-fill on 3QAK failed with "alignment is 'R'
    # structure residue is 'N'" from exactly this scrambling). anchor_before/
    # anchor_after are themselves real, correctly-identified resids (from
    # rebuild.py's own identity-based detection, already robust to this
    # exact numbering pattern -- see that module's docstring) that are
    # adjacent in file order by construction (that's what "the residue
    # immediately before/after the gap" means), so splicing the new residues
    # in right after anchor_before's file *position* preserves the true
    # order without ever needing to sort by resid at all.
    chain_residues = list(universe.select_atoms(f"chainID {chain} and protein").residues)
    try:
        before_idx = next(i for i, r in enumerate(chain_residues)
                           if int(r.resid) == spec.anchor_before)
    except StopIteration:
        raise RuntimeError(f"anchor residue {spec.anchor_before} not found "
                            f"on chain {chain!r}")
    new_resnames = list(spec.resnames)
    ordered_pairs = (
        [(int(r.resid), r.resname) for r in chain_residues[:before_idx + 1]]
        + [(spec.anchor_before + 1 + i, resname) for i, resname in enumerate(new_resnames)]
        + [(int(r.resid), r.resname) for r in chain_residues[before_idx + 1:]]
    )
    new_positions = set(range(before_idx + 1, before_idx + 1 + len(new_resnames)))
    target = "".join(_one_letter(resname) for _, resname in ordered_pairs)
    template = "".join("-" if i in new_positions else _one_letter(resname)
                        for i, (_, resname) in enumerate(ordered_pairs))
    # 1-based position in `ordered_pairs` == the model's own residue
    # numbering for this chain -- BuildRawModel numbers positionally by
    # alignment column, not by real resid (confirmed directly by spiking,
    # see module docstring).
    pos_to_real = {i + 1: resid for i, (resid, _) in enumerate(ordered_pairs)
                    if i in new_positions}

    # CloseGaps routinely nudges the backbone of the residue(s) immediately
    # flanking a gap by up to ~1 A to make the closure geometrically
    # achievable at all -- confirmed directly by comparing ProMod3's raw
    # model against the crystallographic input atom-by-atom: the residue
    # right before the gap moved up to 0.98 A (its own carbonyl O), one
    # residue further out moved up to 0.44 A (O only; N/CA/C unchanged to
    # float precision), and everything two-plus residues out came back
    # bit-identical -- for a single, fully isolated gap, no second gap
    # anywhere on the chain. Extracting only the newly-built residue(s) and
    # splicing them against the *original*, un-nudged anchor coordinates
    # (the previous behaviour) is exactly what produced the real reported
    # bug: one seam of a filled gap not bonded to its neighbour while the
    # other seam, whose flanking residue ProMod3 happened to move less,
    # looked fine. STEM_WINDOW residues on each side are re-extracted from
    # ProMod3's own output instead, so the new residue and both its real
    # neighbours come from the same internally-consistent reconstruction.
    STEM_WINDOW = 2
    stem_positions = {}
    for idx in range(max(0, before_idx - STEM_WINDOW + 1), before_idx + 1):
        stem_positions[idx + 1] = ordered_pairs[idx][0]
    after_start = before_idx + 1 + len(new_resnames)
    for idx in range(after_start, min(len(ordered_pairs), after_start + STEM_WINDOW)):
        stem_positions[idx + 1] = ordered_pairs[idx][0]

    from .io_pdb import universe_to_pdb_string, clean_pdb
    from .rebuild import _universe_from_pdb_text

    fd_in, in_pdb = tempfile.mkstemp(suffix=".pdb")
    os.close(fd_in)
    fd_out, out_pdb = tempfile.mkstemp(suffix=".pdb")
    os.close(fd_out)
    os.unlink(out_pdb)  # worker must create it fresh -- a stale empty file would mask a failure
    try:
        Path(in_pdb).write_text(universe_to_pdb_string(universe))
        cmd = [python, str(_WORKER_SCRIPT), "--input-pdb", in_pdb, "--chain", chain,
               "--target", target, "--template", template,
               "--pos-map", json.dumps({**stem_positions, **pos_to_real}),
               "--output-pdb", out_pdb]
        try:
            result = subprocess.run(cmd, capture_output=True, timeout=180)
        except subprocess.TimeoutExpired:
            raise RuntimeError(
                f"ProMod3 worker timed out closing the gap on chain {chain!r}")
        stdout = result.stdout.decode(errors="replace").strip()
        try:
            payload = json.loads(stdout.splitlines()[-1]) if stdout else {}
        except Exception:
            payload = {}
        if not payload.get("ok"):
            # payload["error"], when present, is already a complete, chain-
            # scoped message from the worker (e.g. "ProMod3 could not close
            # the gap on chain 'A'") -- use it as-is rather than wrapping it
            # in another "ProMod3 could not close the gap on chain X:"
            # prefix, which just duplicated the same sentence. Only the
            # fallback (a crash with no JSON at all) needs that framing,
            # since a bare stderr excerpt has none of its own.
            reason = payload.get("error")
            if not reason:
                detail = (result.stderr.decode(errors="replace").strip()[-500:] or
                           f"worker exited {result.returncode} with no JSON result")
                reason = f"ProMod3 worker failed on chain {chain!r}: {detail}"
            raise RuntimeError(reason)
        if not Path(out_pdb).exists():
            raise RuntimeError("ProMod3 worker reported success but wrote no output")
        new_atoms_text = Path(out_pdb).read_text()
    finally:
        Path(in_pdb).unlink(missing_ok=True)
        Path(out_pdb).unlink(missing_ok=True)

    built_keys = [(chain, int(r)) for r in sorted(pos_to_real.values())]
    stem_keys = [(chain, real) for real in sorted(set(stem_positions.values()))]

    # universe_to_pdb_string() already runs through clean_pdb(), which keeps
    # END/ENDMDL/MODEL records -- concatenating two such blobs puts the
    # first one's END in the *middle* of the combined text, which
    # MDAnalysis's PDB reader mis-parses (its pre-count pass and its fill
    # loop disagree about where the file ends -> IndexError). Drop those
    # markers from both halves and add a single real END at the true end.
    # The stem residues are dropped from the *original* half -- new_atoms_text
    # now carries ProMod3's own (possibly nudged) copy of them, and keeping
    # both would leave two same-keyed residues in `combined`.
    def _atoms_only(text, exclude=frozenset()):
        out = []
        for l in text.splitlines():
            if not l.startswith(("ATOM", "HETATM")):
                continue
            if exclude and (l[21], int(l[22:26])) in exclude:
                continue
            out.append(l)
        return "\n".join(out)

    combined = _atoms_only(universe_to_pdb_string(universe), frozenset(stem_keys)) + "\n" + \
        _atoms_only(new_atoms_text) + "\nEND\n"
    rebuilt = _universe_from_pdb_text(clean_pdb(combined))

    # `rebuilt` at this point is [existing atoms, in their original file
    # order] followed by [the newly-built residue(s), appended at the end] --
    # correct *resid* value, wrong *file position*. splice_residues() uses
    # `rebuilt`'s own residue order as the master order for its output (see
    # its docstring), and ProMod3's own alignment walks a structure in file
    # order, not resid order -- so a residue built here would misalign
    # against a later gap-fill call chained onto this universe (confirmed
    # directly: a two-gap "Fill all" surfaced exactly this via a real
    # "alignment is 'L' structure residue is 'T'" mismatch on the second
    # gap). Reorder into the true file order before splicing -- by SPLICING
    # the new residues back in at anchor_before's real position (using the
    # *whole-universe* residue order, all chains, so any other chain's own
    # relative position is untouched -- not just this chain's own local
    # order), never by sorting (chainID, resid) numerically. An earlier
    # version of this fix did exactly that numeric sort, which has the
    # *identical* corruption the alignment-string construction above was
    # already fixed for: a non-monotonic chain (3QAK's T4-lysozyme fusion)
    # would have its whole low-numbered segment sorted before a
    # high-numbered insertion that actually sits *between* two parts of it
    # -- silently, since nothing here raises on it; only later use (a
    # chained fill, or any tool downstream that cares about real file
    # order) would notice (confirmed directly: filling a real 3QAK gap left
    # chain A's resids in strictly ascending order, when the real deposited
    # file never is -- the lysozyme insertion silently moved).
    all_before = list(universe.residues)  # whole-universe file order, before this gap existed
    before_idx_global = next(
        i for i, r in enumerate(all_before)
        if str(r.atoms.chainIDs[0]) == chain and int(r.resid) == spec.anchor_before)
    rebuilt_by_key = {(str(r.atoms.chainIDs[0]), int(r.resid)): r for r in rebuilt.residues}
    new_keys_ordered = [(chain, r) for r in sorted(pos_to_real.values())]

    def _key(r):
        return (str(r.atoms.chainIDs[0]), int(r.resid))

    final_residues = (
        [rebuilt_by_key[_key(r)] for r in all_before[:before_idx_global + 1]]
        + [rebuilt_by_key[k] for k in new_keys_ordered]
        + [rebuilt_by_key[_key(r)] for r in all_before[before_idx_global + 1:]]
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rebuilt = mda.Merge(*(r.atoms for r in final_residues))

    from .residue_splice import splice_residues
    rebuilt = splice_residues(universe, rebuilt, built_keys + stem_keys)
    return rebuilt, built_keys


def build(universe: mda.Universe, source, specs):
    """kind="gapfill" contract: (universe, source, specs) -> (universe,
    n_atoms_added, selection, filled_residues). `source` is unused --
    ProMod3 never needs SEQRES, every spec already carries its own resolved
    resnames from rebuild.py's detection step -- but kept for a uniform
    backend signature."""
    from .rebuild import _selection_for
    n_before = universe.atoms.n_atoms
    all_built: List[Tuple[str, int]] = []
    for spec in specs:
        universe, built_keys = _close_one_gap(universe, spec)
        all_built.extend(built_keys)
    n_after = universe.atoms.n_atoms
    return universe, n_after - n_before, _selection_for(all_built), sorted(all_built)
