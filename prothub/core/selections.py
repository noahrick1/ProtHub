"""First-class, edit-robust selections.

A :class:`NamedSelection` stores an MDAnalysis selection *expression per
component* rather than materialised atom indices. It is therefore re-evaluated
against the current universes on demand, so it survives prunes/edits (indices
would not). Set algebra combines expressions component-wise.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List

import numpy as np


@dataclass
class NamedSelection:
    name: str
    # component name -> MDAnalysis selection expression
    members: Dict[str, str] = field(default_factory=dict)

    def component_names(self) -> List[str]:
        return list(self.members)

    def evaluate(self, assembly) -> Dict[str, np.ndarray]:
        """{component_name: 0-based indices} against the current universes."""
        out: Dict[str, np.ndarray] = {}
        for cname, expr in self.members.items():
            comp = assembly.get(cname)
            if comp is None:
                continue
            try:
                out[cname] = comp.select_indices(expr)
            except Exception:
                out[cname] = np.array([], dtype=int)
        return out

    def count(self, assembly) -> int:
        return int(sum(idx.size for idx in self.evaluate(assembly).values()))

    def prune_to(self, existing_names) -> None:
        """Drop members whose component no longer exists."""
        existing = set(existing_names)
        for cname in list(self.members):
            if cname not in existing:
                del self.members[cname]


# ----------------------------------------------------------------- set algebra
def union(a: NamedSelection, b: NamedSelection, name: str) -> NamedSelection:
    members: Dict[str, str] = {}
    for c in set(a.members) | set(b.members):
        ea, eb = a.members.get(c), b.members.get(c)
        members[c] = f"({ea}) or ({eb})" if (ea and eb) else (ea or eb)
    return NamedSelection(name, members)


def intersection(a: NamedSelection, b: NamedSelection, name: str) -> NamedSelection:
    members = {
        c: f"({a.members[c]}) and ({b.members[c]})"
        for c in set(a.members) & set(b.members)
    }
    return NamedSelection(name, members)


def difference(a: NamedSelection, b: NamedSelection, name: str) -> NamedSelection:
    """a minus b (component-wise)."""
    members: Dict[str, str] = {}
    for c, ea in a.members.items():
        members[c] = f"({ea}) and not ({b.members[c]})" if c in b.members else ea
    return NamedSelection(name, members)


OPS = {"union": union, "intersection": intersection, "difference": difference}


# --------------------------------------------------------------------- store
class SelectionStore:
    def __init__(self):
        self._sels: Dict[str, NamedSelection] = {}

    def add(self, sel: NamedSelection) -> None:
        self._sels[sel.name] = sel

    def get(self, name: str):
        return self._sels.get(name)

    def remove(self, name: str) -> None:
        self._sels.pop(name, None)

    def names(self) -> List[str]:
        return list(self._sels)

    def unique_name(self, base: str) -> str:
        if base not in self._sels:
            return base
        i = 2
        while f"{base}_{i}" in self._sels:
            i += 1
        return f"{base}_{i}"

    def prune_components(self, existing_names) -> None:
        """Drop dead components from every selection; drop emptied selections."""
        for name in list(self._sels):
            sel = self._sels[name]
            sel.prune_to(existing_names)
            if not sel.members:
                del self._sels[name]


def auto_chain_selections(comp) -> List[NamedSelection]:
    """One selection per distinct chain on ``comp`` -- pre-loaded into its
    entry in the Selections panel as soon as it's loaded, so there's
    immediately something to pick without having to type an expression.

    Uses ``chainID`` if the structure carries at least one distinct,
    non-blank value there, else ``segid`` (psfgen output has no chainID at
    all -- see selection_panel.py's help text), else returns ``[]``.

    Named ``"<component>: chain <id>"`` -- globally unique in the
    SelectionStore (needed since two different structures can share a
    chain letter), and shown verbatim as the panel already groups by
    component, same as a manually chosen name would be.
    """
    u = comp.universe
    chain_values, keyword = None, None
    for aname, kw in (("chainIDs", "chainID"), ("segids", "segid")):
        if not hasattr(u.atoms, aname):
            continue
        values = sorted({str(v) for v in getattr(u.atoms, aname) if str(v).strip()})
        if values:
            chain_values, keyword = values, kw
            break
    if chain_values is None:
        return []

    out = []
    for value in chain_values:
        expr = f"{keyword} {value}"
        try:
            comp.select_indices(expr)   # validate -- an exotic id could misparse
        except Exception:
            continue
        out.append(NamedSelection(f"{comp.name}: chain {value}", {comp.name: expr}))
    return out


# --------------------------------------------- building selections from input
def make_selection(assembly, expr: str, scope: str, name: str) -> NamedSelection:
    """Create a selection from an expression.

    scope: "current:<component_name>" applies only to that component;
           "all" applies the same expression to every loaded component.
    Raises ValueError if the expression is invalid everywhere it was tried.
    """
    if scope == "all":
        targets = [c.name for c in assembly.components]
    elif scope.startswith("current:"):
        targets = [scope.split(":", 1)[1]]
    else:
        targets = [scope]

    members: Dict[str, str] = {}
    errors = []
    for cname in targets:
        comp = assembly.get(cname)
        if comp is None:
            continue
        try:
            comp.select_indices(expr)  # validate against this universe
            members[cname] = expr
        except Exception as exc:  # invalid expression for this component
            errors.append(f"{cname}: {exc}")

    if not members:
        raise ValueError("; ".join(errors) or "no target components")
    return NamedSelection(name, members)


# -------------------------------------------- prune the assembly by a selection
def build_delete(assembly, sel: NamedSelection, text: str):
    """One undoable macro: delete the selected atoms from each component.

    Non-participating components are left untouched. Returns None if nothing
    would change.
    """
    from . import commands as C

    subs = []
    for cname, drop in sel.evaluate(assembly).items():
        if drop.size == 0:
            continue
        comp = assembly.get(cname)
        keep = C.keep_indices_from_drop(comp, drop)
        subs.append(C.prune_command(assembly, comp, keep, f"{text}: {cname}"))
    return C.MacroCommand(subs, text) if subs else None


def build_keep_only(assembly, sel: NamedSelection, text: str):
    """One undoable macro: keep only the selection across the whole assembly.

    Participating components are pruned to the selection; components NOT in the
    selection are removed entirely. Returns None if nothing would change.
    """
    from . import commands as C

    evaluated = sel.evaluate(assembly)
    subs = []
    for comp in list(assembly.components):
        if comp.name in evaluated:
            keep = evaluated[comp.name]
            if keep.size == comp.n_atoms:
                continue  # no-op for this component
            subs.append(C.prune_command(assembly, comp, keep, f"{text}: {comp.name}"))
        else:
            subs.append(C.RemoveComponent(assembly, comp, f"{text}: drop {comp.name}"))
    return C.MacroCommand(subs, text) if subs else None


# Settable topology attribute -> (MDAnalysis attribute name, TopologyAttr
# class, level, empty value, cast). "atom"-level attributes are broadcast over
# the selected atoms; "residue"/"segment"-level ones (resname/resid, segid)
# can only be set through .residues/.segments in MDAnalysis and so rewrite the
# whole residue/segment even where the selection covers only part of one.
#
# beta/tempfactor and occupancy also double as the NAMD engine's per-atom flag
# columns beyond FEP (see 00_generate_setup.sh): alchemical flags (alchCol),
# harmonic constraints (conskcol), fixed atoms (fixedatomscol), pressure-
# control exclusion (excludefrompressurecol).
_SETTABLE_ATTRS = {
    "beta":      ("tempfactors", "Tempfactors", "atom",    0.0, float),
    "occupancy": ("occupancies", "Occupancies", "atom",    0.0, float),
    "name":      ("names",       "Atomnames",   "atom",    "",  str),
    "chainID":   ("chainIDs",    "ChainIDs",    "atom",    "",  str),
    "element":   ("elements",    "Elements",    "atom",    "",  str),
    "resname":   ("resnames",    "Resnames",    "residue", "",  str),
    "resid":     ("resids",      "Resids",      "residue", 1,   int),
    "segid":     ("segids",      "Segids",      "segment", "",  str),
}

# The NAMD flag-column subset — the only attrs psfbuilder._restore_scalar_columns
# bothers to carry through a psfgen pass.
_SCALAR_COLUMNS = {"beta": "tempfactors", "occupancy": "occupancies"}


def build_set_attribute(assembly, sel: NamedSelection, attr: str, value, text: str):
    """One undoable macro: set a topology attribute for every atom in the
    selection. ``attr`` is a key of :data:`_SETTABLE_ATTRS` (``"beta"``,
    ``"occupancy"``, ``"name"``, ``"chainID"``, ``"element"``, ``"resname"``,
    ``"resid"``, ``"segid"``).

    Adds the attribute (defaulting everyone else to 0 / "") on any component
    that lacks it. ``resname``/``resid`` are residue-level and ``segid`` is
    segment-level in MDAnalysis: setting those rewrites the whole residue /
    segment, even where the selection only partly covers it. Returns None if
    nothing would change.
    """
    import MDAnalysis.core.topologyattrs as mda_ta

    from . import commands as C

    try:
        aname, cls_name, level, empty, cast = _SETTABLE_ATTRS[attr]
    except KeyError:
        raise KeyError(f"not a settable attribute: {attr!r}")
    attr_cls = getattr(mda_ta, cls_name)
    cval = cast(value)

    subs = []
    for cname, idx in sel.evaluate(assembly).items():
        if idx.size == 0:
            continue
        comp = assembly.get(cname)
        u = comp.universe.copy()
        if not hasattr(u.atoms, aname):
            n = (u.atoms.n_atoms if level == "atom"
                 else len(u.residues) if level == "residue"
                 else len(u.segments))
            fill = (np.array([empty] * n, dtype=object) if isinstance(empty, str)
                    else np.full(n, empty))
            u.add_TopologyAttr(attr_cls(fill))
        ag = u.atoms[idx]
        target = (ag if level == "atom"
                  else ag.residues if level == "residue"
                  else ag.segments)
        setattr(target, aname, cval)
        subs.append(C.EditComponent(comp, u, f"{text}: {cname}", atoms_changed=False))
    return C.MacroCommand(subs, text) if subs else None


def build_set_scalar_column(assembly, sel: NamedSelection, column: str, value: float, text: str):
    """Back-compat alias: :func:`build_set_attribute` for the ``"beta"`` /
    ``"occupancy"`` NAMD flag columns."""
    return build_set_attribute(assembly, sel, column, value, text)
