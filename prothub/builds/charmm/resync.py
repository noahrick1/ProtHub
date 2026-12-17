"""Keep a component's attached PSF in lockstep with atom-removing edits.

psfgen writes a PSF's atom list in exactly the order of the universe it was
built from -- the component Generate PSF creates is loaded straight back
from that same PSF+PDB pair (see prothub.ui.main_window._on_generate_psf) --
so as long as a later edit only narrows that ordered atom list, never
reorders or adds to it, the same index array applies to both the universe
and the PSF. That is exactly what prothub.core.commands.prune_command
guarantees (an ascending keep-index subset via mda.Merge), which is what
makes stripping the PSF here safe without re-running psfgen. Any edit that
adds atoms or otherwise can't be expressed as a keep-index subset has no
safe path here and should detach the PSF instead (see
prothub.core.commands.EditComponent).
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Optional, Tuple

import numpy as np

from prothub.core import artifacts as AK
from prothub.core import io_pdb


def strip_linked_psf(psf_path, keep_indices, new_universe) -> Optional[Tuple[Path, Path]]:
    """Rebuild ``psf_path`` restricted to ``keep_indices`` (ascending indices
    into the universe the PSF currently matches), with a fresh companion PDB
    written from ``new_universe``. Returns the new ``(psf_path, pdb_path)``
    pair on success, or None if it couldn't be done -- the caller should
    then detach the stale PSF rather than pair it with a mismatched export.
    """
    try:
        import parmed
        struct = parmed.load_file(str(psf_path))
    except Exception:
        return None

    n = len(struct.atoms)
    keep = np.asarray(keep_indices, dtype=int)
    if keep.size == 0 or keep.size > n or keep.max(initial=-1) >= n:
        return None
    remove = np.ones(n, dtype=bool)
    remove[keep] = False
    try:
        struct.strip(remove.tolist())
    except Exception:
        return None

    out_dir = Path(tempfile.mkdtemp(prefix="prothub_psfsync_"))
    new_psf = out_dir / "edited.psf"
    new_pdb = out_dir / "edited.pdb"
    try:
        struct.save(str(new_psf))
        io_pdb.write_pdb(new_universe, new_pdb)
    except Exception:
        return None
    return new_psf, new_pdb


# CHARMM36 ion parameters (atom type, mass in amu, charge in e), as in its
# water/ion stream file. A placed ion is the oxygen of a replaced TIP3 water,
# so only these three properties and the names change.
_ION_PARAMS = {
    "SOD": ("SOD", 22.98977, 1.0),
    "POT": ("POT", 39.0983, 1.0),
    "CLA": ("CLA", 35.45, -1.0),
    "CAL": ("CAL", 40.08, 2.0),
    "MG": ("MG", 24.305, 2.0),
    "ZN2": ("ZN", 65.38, 2.0),
}
ION_SEGID = "IONS"


def add_ions_to_psf(psf_path, keep_indices, ion_indices, ion_resname,
                    new_universe) -> Optional[Tuple[Path, Path]]:
    """Turn replaced waters into ions inside the existing PSF, without
    re-running psfgen: drop every atom not in ``keep_indices`` (the
    hydrogens of each replaced water), then make each atom at
    ``ion_indices`` (indices into the *kept* atom list, i.e. into
    ``new_universe``) an ion -- residue/atom name, CHARMM atom type, mass,
    charge, and segid :data:`ION_SEGID` (also set on ``new_universe``, which
    this therefore mutates). The topology of everything else is untouched,
    so confirmed disulfides and metal patches survive. Returns the
    new ``(psf_path, pdb_path)``, or None if it could not be done."""
    params = _ION_PARAMS.get(ion_resname)
    if params is None:
        return None
    atom_type, mass, charge = params
    try:
        import parmed
        struct = parmed.load_file(str(psf_path))
    except Exception:
        return None

    n = len(struct.atoms)
    keep = np.asarray(keep_indices, dtype=int)
    if keep.size == 0 or keep.max(initial=-1) >= n:
        return None
    remove = np.ones(n, dtype=bool)
    remove[keep] = False
    try:
        struct.strip(remove.tolist())
        for idx in np.asarray(ion_indices, dtype=int):
            atom = struct.atoms[int(idx)]
            if atom.residue.name not in ("TIP3", "TIP4", "SPC", "HOH", "WAT", "SOL") \
                    or len(atom.residue.atoms) != 1:
                return None
            atom.name = ion_resname
            atom.type = atom_type
            atom.mass = mass
            atom.charge = charge
            atom.residue.name = ion_resname
            atom.residue.segid = ION_SEGID
    except Exception:
        return None

    out_dir = Path(tempfile.mkdtemp(prefix="prothub_psfions_"))
    new_psf, new_pdb = out_dir / "ions.psf", out_dir / "ions.pdb"
    try:
        struct.save(str(new_psf))
        segment = new_universe.add_Segment(segid=ION_SEGID)
        for idx in np.asarray(ion_indices, dtype=int):
            new_universe.atoms[int(idx)].residue.segment = segment
        io_pdb.write_pdb(new_universe, new_pdb)
    except Exception:
        return None
    return new_psf, new_pdb


def _resync_psf(artifact: AK.Artifact, keep_indices, new_universe) -> Optional[AK.Artifact]:
    psf_path = artifact.paths.get("psf")
    if psf_path is None:
        return None
    synced = strip_linked_psf(psf_path, keep_indices, new_universe)
    if synced is None:
        return None
    new_psf, new_pdb = synced
    return AK.Artifact(kind="psf", paths={"psf": new_psf, "pdb": new_pdb}, backend=artifact.backend)


def _load_psf(artifact: AK.Artifact):
    psf_path, pdb_path = artifact.paths.get("psf"), artifact.paths.get("pdb")
    if psf_path is None or pdb_path is None:
        return None
    return io_pdb.load_psf_pdb_universe(psf_path, pdb_path)


AK.register(AK.ArtifactKind(key="psf", resync=_resync_psf, load=_load_psf))
