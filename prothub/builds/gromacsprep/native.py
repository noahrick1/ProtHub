"""Build a GROMACS topology directly from a plain ``Universe`` via
``gmx pdb2gmx``, instead of converting an already-parameterized CHARMM/
AMBER artifact (see :mod:`prothub.builds.gromacsprep.convert`, used by
:func:`prothub.builds.gromacsprep.backend.prepare_gromacs_input`).

Deliberately scoped to plain protein-only systems. ``pdb2gmx`` has no patch
mechanism for metal/heme coordination -- confirmed against real community
practice, not just this project's own testing: CHARMM-GUI, the field's own
reference tool for CHARMM36-in-GROMACS, avoids ``pdb2gmx`` entirely for
exactly this reason, building a PSF internally (its own patch-capable
engine, architecturally the same as :mod:`prothub.builds.charmm`) and
converting that -- i.e. this project's own "route 1"
(:mod:`prothub.builds.gromacsprep.convert`). A confirmed canonical heme or
any confirmed bonded metal ligand is refused outright here rather than
silently producing a topology missing that bond; use
:func:`prothub.builds.gromacsprep.backend.prepare_gromacs_input` for those
(the PSF/AMBER build already carries the bond correctly through
conversion). Disulfides are left to ``pdb2gmx``'s own ``specbond.dat``
auto-detection -- verified correct against a real 6-disulfide structure
(3PTB) earlier in this project's development, and a true covalent S-S bond
is short/consistent enough that this project treats the risk differently
from a coordinate bond's (see :mod:`prothub.builds.gromacsprep.metal_patch`'s
module docstring for the heme case this was checked against).

The CHARMM36-for-GROMACS port (:mod:`prothub.builds.gromacsprep.ff_pool`)
must already be fetched/cached before calling
:func:`prepare_gromacs_input_native` -- this module never downloads
anything itself.
"""
from __future__ import annotations

import os
import subprocess
import warnings
from pathlib import Path
from typing import List, Optional, Tuple

from . import ff_pool as FFP
from . import validate as VAL
from .backend import GromacsPrepResult
from prothub.core.solvate import extract_gmx_error, find_gmx

_WATER_RESNAMES = ("HOH", "WAT", "SOL", "TIP3", "TIP4", "SPC")


def _guard_unsupported_metal_sites(metal_sites) -> Optional[str]:
    """``None`` if every confirmed site/ligand is safely out of the way
    (no site at all, or only free/nonbonded ions), else an error string --
    see module docstring for why this path can't take these on."""
    for site in metal_sites or []:
        if not site.include:
            continue
        if site.is_heme:
            return (f"{site.label()}: a canonical heme's axial coordination bond has no "
                    "pdb2gmx patch mechanism -- this native-GROMACS path is scoped to "
                    "plain protein-only systems. Use prepare_gromacs_input (PSF/AMBER "
                    "build + convert) instead.")
        for lig in site.ligands:
            if lig.include and lig.bond:
                return (f"{site.label()} <-> {lig.label()}: a confirmed bonded metal "
                        "contact has no pdb2gmx patch mechanism -- this native-GROMACS "
                        "path is scoped to plain protein-only systems. Use "
                        "prepare_gromacs_input (PSF/AMBER build + convert) instead.")
    return None


def _apply_protonation_resnames(universe, verdicts):
    """A copy of ``universe`` with every confirmed non-default protonation
    verdict (:class:`prothub.builds.charmm.protonation.Verdict`) applied as
    a plain resname rewrite. Unlike the psfgen/PRES-patch path
    (:mod:`prothub.builds.charmm.patches`), no patch mechanism is needed at
    all here: HSP/ASPP/GLUP/LSN are literal, identically-named ``.rtp``
    residue blocks in the GROMACS CHARMM36 port (confirmed by direct
    inspection of ``aminoacids.rtp``), so a confirmed verdict's ``.state``
    is already the resname ``pdb2gmx`` needs to see. A declined/default
    verdict needs no action -- ``pdb2gmx``'s own default residue matching
    already resolves a bare ``HIS`` to HSD, the same default CHARMM uses
    (confirmed empirically against a real structure)."""
    to_rename = {v.resindex: v.state for v in (verdicts or [])
                if v.include and v.state != "default"}
    if not to_rename:
        return universe
    u2 = universe.copy()
    for resindex, state in to_rename.items():
        u2.residues[resindex].resname = state
    return u2


def _insert_ter_records(pdb_path: Path) -> None:
    """A bare ``TER`` line at every chain-ID boundary -- confirmed
    empirically that MDAnalysis's own PDB writer does not add these, and
    ``pdb2gmx`` treats residues on either side of a chain-ID change with no
    ``TER`` between them as one broken chain otherwise."""
    lines = pdb_path.read_text().splitlines(keepends=True)
    out: List[str] = []
    last_chain: Optional[str] = None
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            chain = line[21:22]
            if last_chain is not None and chain != last_chain:
                out.append("TER\n")
            last_chain = chain
        out.append(line)
    pdb_path.write_text("".join(out))


def _write_protein_pdb(universe, out_path: Path):
    """Strip crystallographic/bulk water -- confirmed empirically that
    ``pdb2gmx`` can't match a PDB's own water records against
    ``solvent.hdb`` directly (``atom HW1 is missing in residue HOH``);
    standard practice is to add bulk solvent back later via
    ``gmx solvate`` instead, which this project's own
    :mod:`prothub.core.solvate` already does, independent of this step --
    and insert chain-boundary ``TER`` records. Returns the AtomGroup
    actually written, so a caller can validate against what ``pdb2gmx``
    was really given rather than the un-stripped input."""
    sel = universe.select_atoms("not resname " + " ".join(_WATER_RESNAMES))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sel.write(str(out_path))
    _insert_ter_records(out_path)
    return sel


def prepare_gromacs_input_native(universe, out_dir: Path, *,
                                 box_dims: Tuple[float, float, float],
                                 verdicts: Optional[list] = None,
                                 metal_sites: Optional[list] = None,
                                 ff_dir: Optional[Path] = None) -> GromacsPrepResult:
    """Run ``pdb2gmx`` directly on ``universe`` and box the result with
    ``gmx editconf`` (``box_dims`` in Å, matching every other distance in
    this codebase -- see :func:`prothub.core.hpc_workflow.box_dims_from_universe`).
    ``ff_dir`` defaults to whatever :func:`prothub.builds.gromacsprep.ff_pool.find_cached_ff`
    returns. Never raises; refuses outright (see
    :func:`_guard_unsupported_metal_sites`) rather than silently building an
    incomplete topology.
    """
    guard = _guard_unsupported_metal_sites(metal_sites)
    if guard:
        return GromacsPrepResult(False, error=guard)

    ff_dir = Path(ff_dir) if ff_dir else FFP.find_cached_ff()
    if ff_dir is None:
        return GromacsPrepResult(
            False, error="No CHARMM36-for-GROMACS force field cached yet -- fetch it "
                         "first (prothub.builds.gromacsprep.ff_pool.fetch_charmm36_gmx_ff).")
    gmx = find_gmx()
    if not gmx:
        return GromacsPrepResult(False, error="gmx (GROMACS) not found. "
                                 "conda install -c conda-forge gromacs")

    out_dir = Path(out_dir)
    work = out_dir / "_pdb2gmx_work"
    work.mkdir(parents=True, exist_ok=True)

    prep_u = _apply_protonation_resnames(universe, verdicts)
    in_pdb = work / "input.pdb"
    written_sel = _write_protein_pdb(prep_u, in_pdb)

    out_top = out_dir / "system.top"
    raw_gro = work / "pdb2gmx_out.gro"
    posre = work / "posre.itp"
    env = {**os.environ, "GMXLIB": str(ff_dir.parent)}
    try:
        proc = subprocess.run(
            [gmx, "pdb2gmx", "-f", str(in_pdb), "-o", str(raw_gro), "-p", str(out_top),
             "-i", str(posre), "-ff", ff_dir.stem, "-water", "tip3p", "-ignh"],
            cwd=str(work), env=env, capture_output=True, text=True, timeout=300)
    except subprocess.TimeoutExpired:
        return GromacsPrepResult(False, error="gmx pdb2gmx timed out")
    log = proc.stdout + "\n" + proc.stderr
    if not raw_gro.exists():
        return GromacsPrepResult(False, error=extract_gmx_error(log))

    out_gro = out_dir / "system.gro"
    box_nm = [f"{v / 10.0:.4f}" for v in box_dims]   # gmx wants nm, not Å
    try:
        ec = subprocess.run(
            [gmx, "editconf", "-f", str(raw_gro), "-o", str(out_gro), "-c", "-box", *box_nm],
            cwd=str(work), capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        return GromacsPrepResult(False, error="gmx editconf timed out")
    if not out_gro.exists():
        return GromacsPrepResult(False, error=extract_gmx_error(ec.stdout + ec.stderr))

    findings = VAL.validate_gromacs(out_top, out_gro, universe=written_sel, source_kind="native")
    result = GromacsPrepResult(True, top_path=out_top, gro_path=out_gro)
    result.warnings = [str(f) for f in findings]
    return result
