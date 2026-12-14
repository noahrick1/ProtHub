"""ParmEd-based conversion from an already-parameterized structure (a
CHARMM PSF+PDB pair or an AMBER prmtop+inpcrd pair) into GROMACS's own
``.top``/``.gro`` input format.

ParmEd is imported eagerly, locally, inside a ``try``/``except`` at call
time -- the same convention :mod:`prothub.builds.charmm.validate` and
:mod:`prothub.builds.amberff.validate` already use for this exact library
(``import parmed`` inside the function that needs it), not the lazy
``importlib.util.find_spec`` style reserved for genuinely optional/heavy
deps elsewhere in this codebase (prolif, meeko, rdkit).

CMAP cross-terms surviving the CHARMM round trip is a real, previously
flagged risk, not an assumption -- verified empirically against a real
built PSF (1UBQ, 74 CMAP terms in, 74 out, confirmed via a direct
``parmed.load_file`` read-back of the written ``.top``) before this module
was written; :mod:`tests.test_gromacs` covers it going forward.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Tuple


@dataclass
class ConvertResult:
    ok: bool
    top_path: Optional[Path] = None
    gro_path: Optional[Path] = None
    n_atoms: int = 0
    n_cmaps: int = 0
    error: str = ""


def convert_psf_to_gromacs(psf_path: Path, pdb_path: Path, parameter_files: List[Path],
                           out_top: Path, out_gro: Path,
                           box_dims: Tuple[float, float, float]) -> ConvertResult:
    """CHARMM PSF+PDB -> GROMACS ``.top``/``.gro``, via
    ``parmed.charmm.CharmmParameterSet`` + ``CharmmPsfFile``.
    ``parameter_files`` is exactly what
    :func:`prothub.builds.charmm.toppar.select_parameters` already resolves
    for this structure's residues -- the same parameter set Generate PSF
    itself validated against (see :mod:`prothub.builds.charmm.validate`'s
    CMAP-presence check); this function does not re-derive it.

    ``box_dims`` (Å, matching every other distance in this codebase -- the
    GROMACS unit conversion to nm happens inside ParmEd's own writer) is
    required: a bare CHARMM PSF/PDB pair carries no periodic box at all,
    unlike AMBER's inpcrd (see :func:`convert_amber_to_gromacs`). Typically
    sourced from :func:`prothub.core.hpc_workflow.box_dims_from_universe`.
    Never raises -- failures come back as ``ok=False``."""
    try:
        import parmed
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            struct = parmed.charmm.CharmmPsfFile(str(psf_path))
            coords = parmed.load_file(str(pdb_path))
            struct.coordinates = coords.coordinates
            params = parmed.charmm.CharmmParameterSet(*[str(p) for p in parameter_files])
            struct.load_parameters(params)
            struct.box = [float(box_dims[0]), float(box_dims[1]), float(box_dims[2]),
                         90.0, 90.0, 90.0]
            out_top = Path(out_top)
            out_top.parent.mkdir(parents=True, exist_ok=True)
            struct.save(str(out_top), format="gromacs", overwrite=True)
            struct.save(str(out_gro), overwrite=True)
    except Exception as exc:                                # noqa: BLE001
        return ConvertResult(False, error=f"{type(exc).__name__}: {exc}")
    return ConvertResult(True, top_path=Path(out_top), gro_path=Path(out_gro),
                         n_atoms=len(struct.atoms), n_cmaps=len(struct.cmaps))


def convert_amber_to_gromacs(prmtop_path: Path, inpcrd_path: Path,
                             out_top: Path, out_gro: Path) -> ConvertResult:
    """AMBER prmtop+inpcrd -> GROMACS ``.top``/``.gro``, via
    ``parmed.load_file`` -- the same read-back API already proven in
    :mod:`prothub.builds.amberff.validate`/``resync``
    (``parmed.load_file(str(prmtop_path), xyz=str(inpcrd_path))``). No
    ``box_dims`` parameter: AMBER's own inpcrd already carries whatever
    periodic box tleap set up (or none, if built without one), and ParmEd
    reads it straight through -- unlike a bare CHARMM PSF/PDB pair (see
    :func:`convert_psf_to_gromacs`). Never raises."""
    try:
        import parmed
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            struct = parmed.load_file(str(prmtop_path), xyz=str(inpcrd_path))
            out_top = Path(out_top)
            out_top.parent.mkdir(parents=True, exist_ok=True)
            struct.save(str(out_top), format="gromacs", overwrite=True)
            struct.save(str(out_gro), overwrite=True)
    except Exception as exc:                                # noqa: BLE001
        return ConvertResult(False, error=f"{type(exc).__name__}: {exc}")
    return ConvertResult(True, top_path=Path(out_top), gro_path=Path(out_gro),
                         n_atoms=len(struct.atoms))
