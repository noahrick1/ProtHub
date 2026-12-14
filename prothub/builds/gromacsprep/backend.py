"""Dispatches a GROMACS "Prepare input" request on an already-built
``psf``/``amber`` :class:`prothub.core.artifacts.Artifact`: converts to
``.top``/``.gro`` (``convert.py``), writes one ``.mdp`` per requested stage
(``mdp.py``), validates the result (``validate.py``), and folds any
findings into ``.warnings`` -- same "findings are advisory, never flip ok"
policy :func:`prothub.builds.charmm.backend.generate_psf`/
:func:`prothub.builds.amberff.backend.generate_amber` already use.
"""
from __future__ import annotations

import warnings as _warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from . import convert as CV
from . import mdp as MDP
from . import validate as VAL


@dataclass
class GromacsPrepResult:
    ok: bool
    top_path: Optional[Path] = None
    gro_path: Optional[Path] = None
    mdp_paths: Dict[str, Path] = field(default_factory=dict)   # stage name -> .mdp path
    warnings: List[str] = field(default_factory=list)
    error: str = ""


def prepare_gromacs_input(artifact, out_dir: Path, *, stages: List[MDP.GromacsStageSpec],
                          general_overrides: Optional[Dict[str, str]] = None,
                          box_dims: Optional[Tuple[float, float, float]] = None,
                          universe=None) -> GromacsPrepResult:
    """``artifact.kind`` must be ``"psf"`` or ``"amber"`` (see
    :mod:`prothub.core.artifacts`) -- GROMACS never parameterizes a
    structure itself, only converts an already-built one. For ``"psf"``,
    ``box_dims`` is required (see
    :func:`prothub.builds.gromacsprep.convert.convert_psf_to_gromacs`);
    for ``"amber"`` it's ignored -- AMBER's own inpcrd already carries
    whatever box tleap set up. Never raises."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_top = out_dir / "system.top"
    out_gro = out_dir / "system.gro"

    if artifact.kind == "psf":
        psf_path = artifact.paths.get("psf")
        pdb_path = artifact.paths.get("pdb")
        if psf_path is None or pdb_path is None:
            return GromacsPrepResult(False, error="PSF artifact is missing its psf/pdb paths.")
        if box_dims is None:
            return GromacsPrepResult(
                False, error="box_dims is required for a PSF-sourced conversion.")
        from prothub.builds.charmm import toppar as TP
        import MDAnalysis as mda
        with _warnings.catch_warnings():
            _warnings.simplefilter("ignore")
            psf_u = mda.Universe(str(psf_path), str(pdb_path))
        resnames = sorted(set(psf_u.residues.resnames))
        parameter_files, unmatched = TP.select_parameters(resnames)
        conv = CV.convert_psf_to_gromacs(psf_path, pdb_path, parameter_files,
                                         out_top, out_gro, box_dims=box_dims)
        source_kind = "psf"
        n_atoms_before, n_cmaps_before = conv.n_atoms, conv.n_cmaps
        extra_warnings = ([f"No parameter coverage for: {', '.join(unmatched)}."]
                          if unmatched else [])
    elif artifact.kind == "amber":
        prmtop_path = artifact.paths.get("prmtop")
        inpcrd_path = artifact.paths.get("inpcrd")
        if prmtop_path is None or inpcrd_path is None:
            return GromacsPrepResult(
                False, error="AMBER artifact is missing its prmtop/inpcrd paths.")
        conv = CV.convert_amber_to_gromacs(prmtop_path, inpcrd_path, out_top, out_gro)
        source_kind = "amber"
        n_atoms_before, n_cmaps_before = conv.n_atoms, None
        extra_warnings = []
    else:
        return GromacsPrepResult(
            False, error=f"GROMACS prep does not accept a '{artifact.kind}' artifact.")

    if not conv.ok:
        return GromacsPrepResult(False, error=conv.error)

    mdp_paths: Dict[str, Path] = {}
    for stage in stages:
        mdp_text = MDP.render_mdp(stage, general_overrides)
        mdp_path = out_dir / f"{stage.name}.mdp"
        mdp_path.write_text(mdp_text)
        mdp_paths[stage.name] = mdp_path

    findings = VAL.validate_gromacs(
        out_top, out_gro, universe=universe, source_kind=source_kind,
        n_atoms_before=n_atoms_before, n_cmaps_before=n_cmaps_before)
    result = GromacsPrepResult(True, top_path=out_top, gro_path=out_gro, mdp_paths=mdp_paths)
    result.warnings = extra_warnings + [str(f) for f in findings]
    return result
