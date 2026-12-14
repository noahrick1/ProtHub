"""Build an AMBER prmtop/inpcrd pair via tleap -- the "amber" build backend,
registered into :mod:`prothub.core.build_backends` the same way
:mod:`prothub.builds.charmm.backend` registers "psfgen"/"openmm" into the "psf" kind.

Mirrors :mod:`prothub.builds.charmm.psfbuilder`'s own shape: a ``.replace()``-on-
``__TOKEN__`` script template, a subprocess run in a scratch directory,
success judged by output-file existence plus a tool-specific marker in the
log (never exit code alone -- verified directly: piping ``tleap``'s output
through another command can mask its real exit status entirely, which is
exactly the kind of exit-code fragility this convention already guards
against on the psfgen side).

A ligand needs a parameterized GAFF2 mol2/frcmod pair before this backend
can build a structure containing it (see :mod:`prothub.builds.amberff.ligand`) --
a residue with no matching template at all (parameterization skipped, or a
genuinely unrecognized resname) fails the build with tleap's own "Unknown
residue" diagnostic surfaced in ``AmberResult.unmatched``, never a silent
wrong build.
"""
from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from prothub.core import build_backends as BB
from prothub.core import io_pdb
from . import chemistry as CHEM
from . import pool as POOL

_TLEAP_TCL = """source __PROTEIN_LEAPRC__
source __WATER_LEAPRC__
__GAFF_SOURCE__
__LIGAND_LINES__
x = loadpdb __PDB__
__BOND_LINES__
__COMBINE_LINE__
saveamberparm __FINAL_UNIT__ __PRMTOP__ __INPCRD__
quit
"""

_UNKNOWN_RESIDUE_RE = re.compile(r"Unknown residue:\s*(\S+)")


@dataclass
class AmberResult:
    ok: bool
    prmtop_path: Optional[Path] = None
    inpcrd_path: Optional[Path] = None
    n_atoms: int = 0
    total_charge: float = 0.0
    warnings: List[str] = field(default_factory=list)
    unmatched: List[str] = field(default_factory=list)
    renames_applied: List[str] = field(default_factory=list)
    disulfides_applied: List[str] = field(default_factory=list)
    error: str = ""
    log: str = ""
    # (chain, 1-based tleap load-order position) -> (chain, deposited resid) --
    # tleap discards the input PDB's own residue numbering in its output
    # (confirmed empirically: a real 6-disulfide structure's output prmtop
    # numbers residues by load order, not resSeq), so this is the only way
    # to report a build residue back by the number its deposition used.
    resid_map: Dict[tuple, tuple] = field(default_factory=dict)


def _write_pdb_with_ter(universe, out_path: Path) -> None:
    """Write ``universe`` as a plain ATOM/HETATM(+TER) PDB tleap can load.

    :mod:`prothub.core.io_pdb`'s writer (used everywhere else in ProtHub)
    never emits ``TER`` -- VMD's ``autopsf`` splits by segid/chain on its
    own and has no use for it. tleap needs it (see
    :mod:`prothub.builds.amberff.chemistry`'s module docstring), so this inserts
    one after every residue :func:`prothub.builds.amberff.chemistry.ter_after_resindices`
    flags, on top of the same clean ATOM/HETATM text the CHARMM path
    already relies on.

    ``CONECT`` records are dropped even though ``universe_to_pdb_string``
    can emit them: its ``conect`` parameter only controls whether *new*
    bonds are guessed, not whether bonds already attached to ``universe``
    get written -- and a component loaded through the app's normal path
    already carries geometry-perceived bonds for the viewer/clash
    detection (:mod:`prothub.core.bonds`'s generous, coordinate-only
    heuristic, never meant to assert real chemistry). Found concretely: a
    real Ca2+ ion's ordinary crystallographic coordination (nearby water
    oxygens, a Glu carboxylate) perceived as "bonds" for rendering
    purposes came through as ``CONECT`` records here, which tleap then
    tried to honor as covalent bonds -- "Could not find angle parameter
    for atom types: O - Ca2+ - OW" and a fatal duplicate-bond error, for a
    site the CHARMM path already treats as a plain nonbonded ion. tleap
    must derive all topology itself, from its own residue templates plus
    this module's explicit disulfide ``bond`` commands -- never from a
    rendering-only guess that leaked into the file it parses.
    """
    text = io_pdb.universe_to_pdb_string(universe, conect=False)
    ter_after = CHEM.ter_after_resindices(universe)
    atom_resindices = universe.atoms.resindices
    out_lines: List[str] = []
    ai = 0
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            out_lines.append(line)
            ri = int(atom_resindices[ai])
            ai += 1
            last_of_residue = ai >= len(atom_resindices) or int(atom_resindices[ai]) != ri
            if last_of_residue and ri in ter_after:
                out_lines.append("TER")
        elif not line.startswith("CONECT"):
            out_lines.append(line)
    Path(out_path).write_text("\n".join(out_lines) + "\n")


def _amber_summary(prmtop: Path) -> Tuple[int, float]:
    """Real atom count/net charge from the file tleap actually wrote --
    mirrors psfbuilder._psf_summary's own "read the output back" approach
    rather than trusting anything computed ahead of the build."""
    try:
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(prmtop))
        charge = float(u.atoms.charges.sum()) if hasattr(u.atoms, "charges") else 0.0
        return int(u.atoms.n_atoms), round(charge, 3)
    except Exception:
        return 0, 0.0


def generate_amber(universe, out_prmtop, out_inpcrd, *,
                   protonation_verdicts=None, disulfide_pairs=None,
                   metal_sites=None, ligands=None) -> AmberResult:
    """Build an AMBER prmtop/inpcrd pair for ``universe`` via tleap.

    ``protonation_verdicts``/``disulfide_pairs``/``metal_sites``: the same
    confirmed-state objects the CHARMM path gathers
    (:class:`prothub.builds.charmm.protonation.Verdict`,
    :class:`prothub.core.disulfides.DisulfidePair`,
    :class:`prothub.core.metals.MetalSite`) -- must be detected on this
    exact ``universe``, same requirement the CHARMM path's own
    staleness check already enforces. A confirmed metal site needing a
    bonded parameterization blocks the build entirely (see
    :func:`prothub.builds.amberff.chemistry.classify_metal_sites`).

    ``ligands``: a list of :class:`prothub.builds.amberff.ligand.AmberLigandResult`
    (``ok=True``, ``mol2_path``/``frcmod_path`` set) for every parameterized
    ligand residue present in ``universe`` -- ``leaprc.gaff2`` is sourced
    and each one is ``loadmol2``/``loadamberparams``-loaded before
    ``loadpdb``, so its residue name matches automatically the same way any
    other template does. A residue with no matching template at all (a
    ligand missing from this list, or a genuinely unrecognized resname)
    fails the build with tleap's own diagnostic in ``unmatched``, never a
    silent wrong topology.
    """
    available, reason = POOL.ambertools_available()
    if not available:
        return AmberResult(False, error=f"AmberTools unavailable: {reason}")
    if universe.atoms.n_atoms == 0:
        return AmberResult(False, error="structure is empty")

    _simple, complex_sites = CHEM.classify_metal_sites(metal_sites or [])
    if complex_sites:
        names = ", ".join(s.label() for s in complex_sites)
        return AmberResult(False, error=(
            "This structure has a metal site needing a bonded parameterization "
            f"AMBER support doesn't cover yet ({names}). Switch to CHARMM, or "
            "uncheck 'Bond' for this site's ligand(s) to build it as a simple "
            "nonbonded ion instead."))

    work_u = CHEM.apply_confirmed_chemistry(universe, protonation_verdicts, disulfide_pairs)

    # A bare loadmol2-loaded unit is not itself searchable by loadpdb (see
    # module docstring) -- the standard tleap pattern is protein and ligand
    # as separate units, combined afterward. So the ligand's own residue
    # must not reach loadpdb at all; strip it out of the PDB tleap actually
    # loads, and compute disulfide positions / resid_map against *that*
    # protein-only universe, not work_u -- their residue count/order can
    # differ from work_u's the moment a ligand sits anywhere but the very
    # end of it.
    ligand_resnames = {lig.resname for lig in (ligands or [])}
    if ligand_resnames:
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            protein_u = mda.Merge(work_u.select_atoms(
                "not resname " + " ".join(sorted(ligand_resnames))))
    else:
        protein_u = work_u

    bond_lines = CHEM.disulfide_bond_lines(protein_u, disulfide_pairs or [])

    renames_applied = []
    for v in (protonation_verdicts or []):
        if not v.include:
            continue
        new_name = CHEM.verdict_to_amber_resname(v)
        if new_name:
            chain = f" {v.chain}" if v.chain else ""
            renames_applied.append(f"{v.resname} {v.resid}{chain} → {new_name}")

    resid_map = {(chain, pos): (chain, resid)
                for (chain, resid), pos in CHEM.tleap_positions(protein_u).items()}

    tleap = POOL.find_tleap()
    env = POOL.env_with_amberhome()
    with tempfile.TemporaryDirectory(prefix="prothub_amber_") as tmp_s:
        tmp = Path(tmp_s)
        pdb_path = tmp / "system.pdb"
        _write_pdb_with_ter(protein_u, pdb_path)

        ligand_lines = []
        ligand_vars = []
        for i, lig in enumerate(ligands or []):
            mol2_name, frcmod_name = f"lig{i}.mol2", f"lig{i}.frcmod"
            shutil.copy(lig.mol2_path, tmp / mol2_name)
            shutil.copy(lig.frcmod_path, tmp / frcmod_name)
            var = f"LIG{i}"
            ligand_lines.append(f"{var} = loadmol2 {mol2_name}")
            ligand_lines.append(f"loadamberparams {frcmod_name}")
            ligand_vars.append(var)

        combine_line = f"combined = combine {{x {' '.join(ligand_vars)}}}" if ligand_vars else ""
        final_unit = "combined" if ligand_vars else "x"

        script_path = tmp / "build.leap"
        script_path.write_text(_TLEAP_TCL
            .replace("__PROTEIN_LEAPRC__", POOL.PROTEIN_LEAPRC)
            .replace("__WATER_LEAPRC__", POOL.WATER_LEAPRC)
            .replace("__GAFF_SOURCE__", "source leaprc.gaff2" if ligands else "")
            .replace("__LIGAND_LINES__", "\n".join(ligand_lines))
            .replace("__PDB__", pdb_path.name)
            .replace("__BOND_LINES__", "\n".join(bond_lines))
            .replace("__COMBINE_LINE__", combine_line)
            .replace("__FINAL_UNIT__", final_unit)
            .replace("__PRMTOP__", "out.prmtop")
            .replace("__INPCRD__", "out.inpcrd"))
        try:
            proc = subprocess.run([tleap, "-f", script_path.name], cwd=str(tmp),
                                  capture_output=True, text=True, timeout=900, env=env)
        except subprocess.TimeoutExpired:
            return AmberResult(False, error="tleap timed out")

        log = proc.stdout + "\n" + proc.stderr
        tmp_prmtop, tmp_inpcrd = tmp / "out.prmtop", tmp / "out.inpcrd"
        ok = (tmp_prmtop.exists() and tmp_inpcrd.exists()
              and "Exiting LEaP: Errors = 0;" in log)
        unmatched = sorted(set(_UNKNOWN_RESIDUE_RE.findall(log)))
        if not ok:
            fatal = [l.strip() for l in log.splitlines()
                    if "FATAL" in l or "Fatal Error" in l]
            error = "; ".join(fatal) if fatal else "tleap did not report success"
            return AmberResult(False, error=error, log=log, unmatched=unmatched,
                              renames_applied=renames_applied, disulfides_applied=bond_lines)

        out_prmtop, out_inpcrd = Path(out_prmtop), Path(out_inpcrd)
        out_prmtop.parent.mkdir(parents=True, exist_ok=True)
        out_inpcrd.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(tmp_prmtop, out_prmtop)
        shutil.copy(tmp_inpcrd, out_inpcrd)

    n_atoms, total_charge = _amber_summary(out_prmtop)
    warn_lines = [l.strip() for l in log.splitlines() if "Warning!" in l]
    return AmberResult(True, out_prmtop, out_inpcrd, n_atoms, total_charge,
                       warnings=warn_lines, unmatched=unmatched,
                       renames_applied=renames_applied, disulfides_applied=bond_lines,
                       log=log, resid_map=resid_map)


def load_amber_universe(prmtop, inpcrd):
    """Load a prmtop+inpcrd pair as an MDAnalysis Universe; ``None`` on
    failure (never raises) -- the AMBER analogue of
    :func:`prothub.core.io_pdb.load_psf_pdb_universe`, used to bring
    ``generate_amber``'s output back into the live model. No PDB-column
    (occupancy/tempfactor) or insertion-code-renumbering restoration is
    needed here: a prmtop carries neither, and tleap's own residue
    numbering (see :mod:`prothub.builds.amberff.chemistry`'s module docstring) is
    reported back via ``AmberResult.resid_map`` instead, the same role
    ``PSFResult.resid_map`` plays on the CHARMM side.
    """
    try:
        import warnings
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return mda.Universe(str(prmtop), str(inpcrd))
    except Exception:
        return None


def _amber_available() -> Tuple[bool, str]:
    return POOL.ambertools_available()


def _validate_amber_result(result: AmberResult, universe) -> list:
    if not (result.ok and result.prmtop_path):
        return []
    from . import validate as validation
    return validation.validate_amber(result.prmtop_path, result.inpcrd_path, universe)


BB.register(BB.BuildBackend(
    kind="amber", key="tleap", label="tleap (AmberTools)",
    tooltip=("AmberTools' tleap — builds an AMBER prmtop/inpcrd pair with the ff14SB "
             "protein force field and TIP3P water. Requires AmberTools."),
    available=_amber_available, build=generate_amber, validate=_validate_amber_result))
