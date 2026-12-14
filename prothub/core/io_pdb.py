"""Clean PDB serialisation / export.

The one rule: what we hand to NGL and what we write to disk contains only
coordinate/essential records. MDAnalysis emits ``COMPND`` headers that make NGL
build bogus non-polymer entities (empty cartoon), so we always strip down to
the records below.
"""
from __future__ import annotations

import os
import tempfile
import warnings
from pathlib import Path

from prothub.core import bonds as _bonds

# Records kept for geometry/topology; all header/metadata records are dropped.
_KEEP_RECORDS = ("ATOM", "HETATM", "TER", "END", "ENDMDL", "MODEL", "CRYST1", "CONECT")


def clean_pdb(text: str) -> str:
    """Strip a PDB down to coordinate/essential records."""
    kept = [l for l in text.splitlines() if l.startswith(_KEEP_RECORDS)]
    return "\n".join(kept) + "\n"


def _with_guessed_bonds(universe):
    """A copy of ``universe`` carrying coordinate-perceived bonds, so the PDB
    writer can emit CONECT records. Returns the original on any failure or if the
    universe already has bonds."""
    try:
        try:
            already = len(universe.bonds) > 0     # raises if no bond topology
        except Exception:
            already = False
        if already:
            return universe
        pairs = _bonds.perceive_bonds(universe)
        if not len(pairs):
            return universe
        u = universe.copy()
        u.add_bonds(pairs)
        return u
    except Exception:
        return universe


def _writable(universe):
    """A universe safe to serialise, with restored insertion codes stripped.

    prothub.core.labels puts the deposited numbering back onto a psfgen-built
    structure as resnums plus icodes, so a residue can be *reported* by the
    number its entry uses. Those icodes must not reach a file: the resid
    column still carries psfgen's own numbering, so writing the two together
    produces a residue like "184A" whose number belongs to the topology and
    whose code belongs to the deposition -- agreeing with neither, and no
    longer matching the PSF the PDB is paired with.

    A restoration is what makes resnum and resid disagree anywhere, which is
    exactly when the icodes stop belonging beside the resids. A structure
    loaded straight from a PDB has them equal and its icodes genuine, so it
    is written untouched.
    """
    try:
        residues = universe.residues
        if not hasattr(residues, "icodes") or not len(residues):
            return universe
        if not any(str(ic).strip() for ic in residues.icodes):
            return universe
        import numpy as np
        if not hasattr(residues, "resnums"):
            return universe
        if not (np.asarray(residues.resnums) != np.asarray(residues.resids)).any():
            return universe        # nothing was relabelled -- the codes are real
        u = universe.copy() if hasattr(universe, "copy") else universe
        u.residues.icodes = [""] * len(u.residues)
        return u
    except Exception:
        return universe


def universe_to_pdb_string(universe, conect: bool = False) -> str:
    """Serialise an MDAnalysis universe to a clean PDB string.

    ``conect=True`` adds CONECT records for coordinate-perceived bonds (via the
    PDB writer's default ``bonds='conect'``, i.e. connectivity for HETATM/
    non-standard residues). The viewer path leaves it off.
    """
    u = _writable(universe)
    u = _with_guessed_bonds(u) if conect else u
    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u.atoms.write(tmp)
        return clean_pdb(Path(tmp).read_text())
    finally:
        # missing_ok: a writer that aborts (MDAnalysis refuses coordinates
        # outside the PDB column range) can remove the file on its way out, and
        # a FileNotFoundError raised here would replace the real error with one
        # naming only a temp path.
        Path(tmp).unlink(missing_ok=True)


def write_pdb(universe, path, conect: bool = True, remarks: str = "") -> None:
    """Write a clean PDB file, including CONECT records for perceived bonds.

    ``remarks``, if given, is pre-formatted REMARK-record text (see
    prothub.core.provenance) prepended to the file — REMARK records
    conventionally precede CRYST1/ATOM in PDB files.
    """
    Path(path).write_text(remarks + universe_to_pdb_string(universe, conect=conect))


def load_psf_pdb_universe(psf, pdb):
    """Load a psf+pdb pair as an MDAnalysis Universe; ``None`` on failure
    (never raises) — used to bring psfgen/solvate/ionize output back into
    the live model.
    """
    try:
        import warnings

        import numpy as np
        import MDAnalysis as mda
        from MDAnalysis.core.topologyattrs import Occupancies, Tempfactors
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(psf), str(pdb))
        # PSF (the topology parser here) has no concept of the PDB's beta/
        # occupancy columns, so MDAnalysis leaves them as raw per-frame
        # timestep data instead of the u.atoms.tempfactors/occupancies
        # attributes the rest of the app (selections.py's beta/occupancy
        # tools) reads from -- promote them so a reloaded structure exposes
        # the same values its PDB file carries.
        ts_data = getattr(u.trajectory.ts, "data", {})
        if "tempfactor" in ts_data and not hasattr(u.atoms, "tempfactors"):
            u.add_TopologyAttr(Tempfactors(np.asarray(ts_data["tempfactor"], dtype=float)))
        if "occupancy" in ts_data and not hasattr(u.atoms, "occupancies"):
            u.add_TopologyAttr(Occupancies(np.asarray(ts_data["occupancy"], dtype=float)))
        _restore_negative_resids(u, psf)
        _restore_renumbered_resids(u, pdb)
        return u
    except Exception:
        return None


def _restore_renumbered_resids(universe, pdb) -> int:
    """Re-apply an insertion-code renumbering map the PDB records in its own
    REMARK block (see :mod:`prothub.core.provenance`).

    Written there so the deposited numbering survives in the file rather than
    only in the session that produced it: a pair reopened later, or attached
    to a structure with "Attach PSF", carries no map otherwise and would
    report psfgen's numbering as though it were the entry's own.
    """
    try:
        from . import labels, provenance
        mapping = provenance.parse_renumbering_remarks(
            Path(pdb).read_text(errors="ignore"))
    except Exception:
        return 0
    if not mapping:
        return 0
    return labels.apply_original_numbering(universe, mapping)


def _restore_negative_resids(universe, psf) -> int:
    """Put back residue numbers MDAnalysis' PSF parser flattens to zero.

    Its atom lines take the residue number through ``lib.util.atoi``,
    documented as returning the leading number "or 0 if the string does not
    start with a number" -- and a minus sign does not, so *every* negative
    residue number in a PSF loads as 0. The file itself is correct; the value
    is lost on read.

    Numbering below 1 is ordinary in deposited structures, where expression-tag
    and cloning residues precede residue 1. Where such a structure also has a
    real residue 0 the two collapse into one number under two names, which is
    enough to fail a Meeko receptor build outright and to make any residue
    reported downstream the wrong one.

    Returns the number of residues corrected. The PSF text is scanned only far
    enough to find a negative field, so structures without one cost one read
    and nothing else.
    """
    import numpy as np

    try:
        text = Path(psf).read_text(errors="ignore")
    except Exception:
        return 0
    if "-" not in text:
        return 0

    lines = text.splitlines()
    start = next((i for i, l in enumerate(lines) if "!NATOM" in l), None)
    if start is None:
        return 0
    try:
        n_atoms = int(lines[start].split()[0])
    except (ValueError, IndexError):
        return 0
    if n_atoms != universe.atoms.n_atoms:
        return 0                       # not the topology this universe came from

    resids, negative = [], False
    for line in lines[start + 1:start + 1 + n_atoms]:
        fields = line.split()
        if len(fields) < 4:
            return 0                   # unexpected layout -- leave it alone
        try:
            value = int(fields[2])
        except ValueError:
            return 0
        negative = negative or value < 0
        resids.append(value)
    if not negative or len(resids) != n_atoms:
        return 0

    # The residue *grouping* is right -- squashing keys on resname and segid
    # too, so a GLY -1 flattened onto a real ALA 0 still forms two residues --
    # so only the label needs replacing, taken from each residue's first atom.
    per_residue = np.array([resids[int(res.atoms[0].index)] for res in universe.residues])
    changed = int((per_residue != np.asarray(universe.residues.resids)).sum())
    if changed:
        universe.residues.resids = per_residue
        # resnums is a second, independent per-residue number that the PSF
        # parser seeds from the same flattened value, and it is what
        # prothub.core.labels reports from -- leaving it behind would fix the
        # topology and keep showing the wrong number.
        if hasattr(universe.residues, "resnums"):
            universe.residues.resnums = per_residue
    return changed
