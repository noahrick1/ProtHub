"""``antechamber`` + ``parmchk2`` subprocess pipeline: GAFF2 atom typing and
AM1-BCC partial charges for a ligand -- ProtHub's in-process AMBER analogue
of CGenFF export.

Unlike CGenFF (an external website -- :func:`prothub.core.io_mol2.export_mol2`
hands off a MOL2 and stops there; the actual parameterization happens
outside the app entirely), ``antechamber``/``sqm`` run in-process with no
network dependency and typically finish in seconds to low minutes (verified
directly: ~7s + ~3s for a small aromatic ligand). That is what makes it
reasonable for :mod:`prothub.ui.controllers.system_build_controller` to run
this automatically as part of Generate topology when the AMBER target is
selected, rather than treating it as a mandatory separate step the way
CGenFF's file-format hand-off requires.

Net charge is inferred via :func:`prothub.core.io_mol2.export_mol2` -- the
same bond-order-perception pipeline CGenFF export already uses, itself
built on the shared :func:`prothub.core.io_mol2.infer_net_charge` probe --
never asked for blind. A caller may pass an explicit override (surfaced in
the UI as an editable field) instead of trusting the inferred value.

Caching is **content-hash** keyed (element list + coordinates + net charge
+ charge method), not mtime-based like :mod:`prothub.builds.charmm.openmm_ligand`'s
cache: that cache checks staleness against a persisted source *file* (a
``.str`` sitting in the CHARMM pool); a ligand's current atoms in the live
universe have no such file to check. Identical input always hits cache, any
change is a clean miss -- same correctness property, adapted to not needing
a file that doesn't exist.
"""
from __future__ import annotations

import hashlib
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

from prothub.core import io_mol2 as IM
from . import pool as POOL

LIGAND_CACHE_DIR = Path(__file__).resolve().parents[2] / "resources" / "amber_ligands"

_ATTN_MARKER = "ATTN, need revision"


@dataclass
class AmberLigandResult:
    ok: bool
    resname: str = ""
    mol2_path: Optional[Path] = None
    frcmod_path: Optional[Path] = None
    net_charge: Optional[int] = None
    n_atoms: int = 0
    needs_revision: List[str] = field(default_factory=list)
    cached: bool = False
    error: str = ""
    log: str = ""


def _content_key(universe, resname: str, net_charge: int, charge_method: str) -> str:
    """Stable content hash over the ligand's own current atoms (element
    list + rounded coordinates) plus the charge inputs -- see module
    docstring for why this replaces an mtime check."""
    sel = universe.select_atoms(f"resname {resname}")
    ag = sel.residues[0].atoms
    h = hashlib.sha256()
    h.update(resname.encode())
    h.update(str(net_charge).encode())
    h.update(charge_method.encode())
    for el, pos in zip(ag.elements, ag.positions):
        h.update(str(el).encode())
        h.update(pos.round(4).tobytes())
    return h.hexdigest()[:20]


def cached_variants(resname: str) -> List[Path]:
    """Every cache directory already on disk for this resname, regardless
    of which exact content-hash matched -- a cheap "have I parameterized
    this before" UI hint (a directory listing only, no charge inference),
    not a precise cache-hit prediction for the *current* atoms/charge.
    :func:`parameterize_ligand`'s own exact-match content-hash lookup is
    the real, correctness-bearing cache check, run at build time; this is
    just what a coverage display can afford to show without running
    antechamber or even inferring a charge.
    """
    if not LIGAND_CACHE_DIR.exists():
        return []
    return sorted(LIGAND_CACHE_DIR.glob(f"{resname}_*"))


def parameterize_ligand(universe, resname: str, net_charge: Optional[int] = None,
                        charge_method: str = "bcc") -> AmberLigandResult:
    """Get-or-build GAFF2 atom types + partial charges for the first
    ``resname`` residue in ``universe`` via ``antechamber``, then fill in
    missing bonded parameters via ``parmchk2``.

    ``net_charge``: inferred when not given explicitly (see module
    docstring); a caller that already knows/overrides it should pass it in
    directly rather than relying on inference twice.
    """
    available, reason = POOL.ambertools_available()
    if not available:
        return AmberLigandResult(False, resname=resname, error=f"AmberTools unavailable: {reason}")

    sel = universe.select_atoms(f"resname {resname}")
    if sel.n_atoms == 0:
        return AmberLigandResult(False, resname=resname, error=f"no residue named {resname!r}")

    with tempfile.TemporaryDirectory(prefix="prothub_amber_lig_") as tmp_s:
        tmp = Path(tmp_s)
        mol2_in = tmp / "lig_full.mol2"
        exp = IM.export_mol2(universe, resname, mol2_in)
        if not exp.ok:
            return AmberLigandResult(False, resname=resname, error=exp.error)

        charge = net_charge if net_charge is not None else exp.net_charge
        if charge is None:
            return AmberLigandResult(False, resname=resname, error=(
                "Could not infer a net charge for this ligand — specify one "
                "explicitly (net_charge=...)."))

        key = _content_key(universe, resname, charge, charge_method)
        cache_dir = LIGAND_CACHE_DIR / f"{resname}_{key}"
        cached_mol2 = cache_dir / "lig_gaff2.mol2"
        cached_frcmod = cache_dir / "lig.frcmod"
        if cached_mol2.exists() and cached_frcmod.exists():
            n_atoms, needs_revision = _summarize(cached_mol2, cached_frcmod)
            return AmberLigandResult(True, resname, cached_mol2, cached_frcmod, charge,
                                     n_atoms, needs_revision, cached=True)

        antechamber = POOL.find_antechamber()
        parmchk2 = POOL.find_parmchk2()
        if antechamber is None or parmchk2 is None:
            return AmberLigandResult(False, resname=resname,
                                     error="antechamber/parmchk2 not found alongside tleap.")
        env = POOL.env_with_amberhome()

        gaff2_mol2 = tmp / "lig_gaff2.mol2"
        try:
            proc = subprocess.run(
                [antechamber, "-i", mol2_in.name, "-fi", "mol2", "-o", gaff2_mol2.name,
                 "-fo", "mol2", "-c", charge_method, "-nc", str(charge), "-at", "gaff2",
                 "-rn", resname, "-pf", "y"],
                cwd=str(tmp), capture_output=True, text=True, timeout=600, env=env)
        except subprocess.TimeoutExpired:
            return AmberLigandResult(False, resname=resname, error="antechamber timed out")
        log = proc.stdout + "\n" + proc.stderr
        if not gaff2_mol2.exists() or "Fatal Error!" in log:
            return AmberLigandResult(False, resname=resname, log=log, error=(
                _tail_error(log) or "antechamber did not report success"))

        frcmod = tmp / "lig.frcmod"
        try:
            proc2 = subprocess.run(
                [parmchk2, "-i", gaff2_mol2.name, "-f", "mol2", "-o", frcmod.name, "-s", "gaff2"],
                cwd=str(tmp), capture_output=True, text=True, timeout=120, env=env)
        except subprocess.TimeoutExpired:
            return AmberLigandResult(False, resname=resname, error="parmchk2 timed out")
        log += "\n" + proc2.stdout + "\n" + proc2.stderr
        if not frcmod.exists():
            return AmberLigandResult(False, resname=resname, log=log, error=(
                _tail_error(log) or "parmchk2 did not report success"))

        cache_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(gaff2_mol2, cached_mol2)
        shutil.copy(frcmod, cached_frcmod)

    n_atoms, needs_revision = _summarize(cached_mol2, cached_frcmod)
    return AmberLigandResult(True, resname, cached_mol2, cached_frcmod, charge,
                             n_atoms, needs_revision, cached=False, log=log)


def _summarize(mol2_path: Path, frcmod_path: Path):
    n_atoms = 0
    try:
        import MDAnalysis as mda
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            n_atoms = int(mda.Universe(str(mol2_path)).atoms.n_atoms)
    except Exception:
        pass
    needs_revision = [l.strip() for l in frcmod_path.read_text().splitlines()
                      if _ATTN_MARKER in l]
    return n_atoms, needs_revision


def _tail_error(log: str) -> str:
    lines = [l.strip() for l in log.splitlines()
            if "Fatal Error" in l or "Error!" in l or "error" in l.lower()]
    return "; ".join(lines[-3:])
