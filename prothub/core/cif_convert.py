"""CIF/mmCIF -> PDB conversion with gemmi.

MDAnalysis (the parser used everywhere else in this app) has no mmCIF reader,
so a CIF/mmCIF input can't reach :func:`prothub.core.assembly.Assembly.
create_component` directly. gemmi -- the RCSB's own reference parser, already
a dependency via prolif -- reads it and writes a plain PDB that MDAnalysis
then loads. No VMD, no subprocess.

This replaced a VMD ``pdbx``-plugin round trip. VMD's ``pdbx`` plugin is a
hand-rolled C parser that rejects perfectly valid mmCIF (e.g. a file with no
``#`` section separators fails with "Could not get atom number" -- see
``core/io_cif.py`` and docs/DEVELOPMENT_NOTES.md), and cost a ~1 s VMD startup per
load; gemmi has neither problem and keeps the deposited auth numbering.

Only the first model is kept: a Component is one static structure, so an NMR
or prediction ensemble's extra models -- which MDAnalysis would otherwise load
as trajectory frames -- are dropped here. A trajectory is attached separately.
"""
from __future__ import annotations

import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


@dataclass
class ConvertResult:
    ok: bool
    pdb_path: Optional[Path] = None
    n_atoms: int = 0
    error: str = ""


def convert_cif_to_pdb(cif_path, out_pdb_path=None) -> ConvertResult:
    """Convert a CIF/mmCIF file to a plain PDB with gemmi. Writes
    ``out_pdb_path`` if given, else a same-stem ``.pdb`` in a fresh temp
    directory. Never raises."""
    cif_path = Path(cif_path)
    if not cif_path.exists():
        return ConvertResult(False, error=f"Input CIF not found: {cif_path}")

    try:
        import gemmi
    except Exception:  # pragma: no cover - gemmi is a hard dependency via prolif
        return ConvertResult(False, error="gemmi is not installed (needed to read CIF/mmCIF).")

    try:
        structure = gemmi.read_structure(str(cif_path), format=gemmi.CoorFormat.Mmcif)
    except Exception as exc:
        return ConvertResult(False, error=f"Could not parse {cif_path.name} as mmCIF: {exc}")

    if len(structure) == 0 or structure[0].count_atom_sites() == 0:
        return ConvertResult(False, error=f"{cif_path.name} contains no atoms.")

    while len(structure) > 1:          # keep model 1 only
        del structure[1]

    if out_pdb_path is None:
        out_pdb_path = Path(tempfile.mkdtemp(prefix="prothub_cif_")) / f"{cif_path.stem}.pdb"
    else:
        out_pdb_path = Path(out_pdb_path)
    out_pdb_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        # minimal: CRYST1 + ATOM/HETATM + TER only -- no HEADER/SEQRES/COMPND,
        # matching the clean-PDB convention the rest of the app follows.
        structure.write_minimal_pdb(str(out_pdb_path))
    except Exception as exc:
        return ConvertResult(False, error=f"Could not write PDB from {cif_path.name}: {exc}")

    n_atoms = sum(1 for line in out_pdb_path.read_text().splitlines()
                  if line.startswith(("ATOM", "HETATM")))
    if n_atoms == 0:
        return ConvertResult(False, error=f"Conversion of {cif_path.name} produced no atoms.")
    return ConvertResult(True, out_pdb_path, n_atoms)
