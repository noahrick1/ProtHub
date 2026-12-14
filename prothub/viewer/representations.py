"""Per-structure representations (VMD-style).

Each loaded structure owns an ordered list of :class:`RepEntry` — one row in
the Representations panel. A row is ``(selection, style, color, opacity,
visible)`` where *selection* is an MDAnalysis selection string (the same
language used everywhere else in the app). The main window evaluates each
selection against the structure's universe and pushes the resulting atoms to
NGL as an ``@index`` representation, so a row survives transforms (indices are
stable) and is re-evaluated after prunes/merges.

On load we seed sensible defaults (cartoon for protein, ball+stick for other
molecules, spacefill for ions, lines for water); everything is editable
afterwards.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List


# NGL drawing methods and colour schemes offered in the UI. The colour combo is
# editable, so any CSS colour name / hex also works as a uniform colour.
REP_TYPES = [
    "cartoon", "licorice", "ball+stick", "spacefill", "surface", "line",
    "backbone", "tube", "ribbon", "rope", "hyperball", "point", "trace",
]
# Grouped for the UI's colour dropdown (category label -> option list); kept
# as a flat COLOR_OPTIONS too for anything that just wants the full list.
COLOR_GROUPS = [
    ("By chemical property",
     ["element", "resname", "chainname", "sstruc", "bfactor",
      "hydrophobicity", "residueindex"]),
    ("Solid color",
     ["uniform", "red", "green", "blue", "yellow", "orange", "magenta",
      "cyan", "white", "grey"]),
]
COLOR_OPTIONS = [opt for _label, opts in COLOR_GROUPS for opt in opts]

# The rest = everything non-protein not already drawn as ligands or ions
# (water, lipids, nucleic, ...). Uses the custom keywords from
# prothub.core.mda_selections.
REST_SEL = "not protein and not ligands and not ions"


@dataclass
class RepEntry:
    """One representation row for a structure."""
    id: str
    selection: str            # MDAnalysis selection language
    style: str                # NGL representation type
    color: str = "element"
    opacity: float = 1.0
    visible: bool = True
    params: dict = field(default_factory=dict)

    def label(self) -> str:
        vis = "" if self.visible else "  (hidden)"
        return f"{self.style} · {self.color} · {self.selection}{vis}"


def default_reps(universe, make_id: Callable[[], str]) -> List[RepEntry]:
    """Seed a structure's representation list from what it actually contains.

    Protein → cartoon, ligands → licorice, ions → vdW (spacefill), and the rest
    (water/nucleic) → lines. Note a pure ``line`` rep only draws bonds, so lone
    atoms (crystal waters without hydrogens) won't show — switch such a row to
    ball+stick if needed.
    """
    from prothub.core import tunables as _t   # Settings → 3D viewer (applies at next structure load)
    entries: List[RepEntry] = []
    opacity_default = float(_t.value("reps.opacity"))

    def add(sel: str, style: str, color: str, opacity: float | None = None,
            visible: bool = True, params: dict | None = None) -> None:
        try:
            n = len(universe.select_atoms(sel))
        except Exception:
            n = 0
        if n:
            entries.append(RepEntry(make_id(), sel, style, color,
                                    opacity_default if opacity is None else opacity,
                                    visible, dict(params or {})))

    add("protein", _t.value("reps.protein.style"), _t.value("reps.protein.color"))
    add("ligands", _t.value("reps.ligand.style"), _t.value("reps.ligand.color"))
    add("ions", _t.value("reps.ion.style"), _t.value("reps.ion.color"))
    add(REST_SEL, _t.value("reps.other.style"), _t.value("reps.other.color"))

    if not entries:                       # unusual file: show everything
        entries.append(RepEntry(make_id(), "all", "licorice", "element"))
    return entries
