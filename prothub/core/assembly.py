"""Canonical, mutable model.

Everything the user loads becomes a :class:`Component` inside a single
:class:`Assembly`. Nothing depends on load order. Each component wraps an
MDAnalysis ``Universe`` that we *swap by reference* on edits, which makes every
edit trivially and exactly reversible (see :mod:`prothub.core.commands`).
"""
from __future__ import annotations

import warnings
from pathlib import Path
from typing import Callable, Dict, List, Optional

import numpy as np
import MDAnalysis as mda

from .artifacts import Artifact
from .io_pdb import universe_to_pdb_string
from .trajectory import TrajectoryHandle


def _noop() -> None:  # default change hook
    pass


class Component:
    """One loaded structure inside the assembly."""

    def __init__(self, name: str, universe: mda.Universe, source: Optional[Path] = None):
        self.name = name
        self._universe = universe
        self.source = source
        self.visible = True
        # Build artifacts derived from this component's current atom set (a
        # generated PSF/PDB pair from psfgen/solvate/ionize today; an AMBER
        # prmtop/inpcrd or a docking PDBQT later) — see .artifacts.Artifact.
        # commands.EditComponent keeps these in sync with atom-removing
        # edits, or detaches them, via each kind's registered resync().
        self.artifacts: Dict[str, Artifact] = {}
        # Deposited numbering for residues psfgen's insertion-code renumbering
        # moved (prothub.core.labels). Carried on the component because every
        # later rebuild -- solvate, ionize -- inherits the shifted numbering
        # from the PSF and needs the same map to keep reporting real numbers.
        self.resid_map: dict = {}
        # Every "add-as-new-structure" derivation (Generate PSF, Solvate,
        # Ionize) creates a component under a brand-new name, so the undo
        # stack's own name-keyed history_for() only ever sees commands
        # applied to THIS name onward -- everything that happened to the
        # structure before the derivation (gap fills, mutation reverts,
        # cleanup) lives under the OLD name and would otherwise vanish from
        # provenance the moment a derived structure is exported. Frozen at
        # creation time (see main_window._add_derived_component), same
        # "carried forward" convention as resid_map above.
        self.history_prefix: List[str] = []
        # A trajectory attached for playback (see prothub.core.trajectory) — a
        # read-only view, never touches `universe`'s own coordinates.
        self.trajectory: Optional[TrajectoryHandle] = None
        # UI sets this to be notified when the underlying universe is swapped.
        self.on_changed: Callable[[], None] = _noop

    # -- backward-compatible view onto artifacts["psf"] -------------------
    # Kept as plain attributes-that-look-like-attributes rather than
    # migrating ~15 call sites: everything that reads/sets comp.psf_path
    # keeps working unchanged, now backed by the generic artifacts dict.
    @property
    def psf_path(self) -> Optional[Path]:
        a = self.artifacts.get("psf")
        return a.paths.get("psf") if a else None

    @psf_path.setter
    def psf_path(self, value: Optional[Path]) -> None:
        if value is None:
            self.artifacts.pop("psf", None)
        else:
            self.artifacts.setdefault("psf", Artifact(kind="psf")).paths["psf"] = value

    @property
    def psf_pdb_path(self) -> Optional[Path]:
        a = self.artifacts.get("psf")
        return a.paths.get("pdb") if a else None

    @psf_pdb_path.setter
    def psf_pdb_path(self, value: Optional[Path]) -> None:
        if value is None:
            a = self.artifacts.get("psf")
            if a is not None:
                a.paths.pop("pdb", None)
        else:
            self.artifacts.setdefault("psf", Artifact(kind="psf")).paths["pdb"] = value

    @property
    def universe(self) -> mda.Universe:
        return self._universe

    @universe.setter
    def universe(self, u: mda.Universe) -> None:
        self._universe = u
        self.on_changed()

    # -- queries ----------------------------------------------------------
    @property
    def n_atoms(self) -> int:
        return int(self._universe.atoms.n_atoms)

    @property
    def n_residues(self) -> int:
        return int(len(self._universe.residues))

    def summary(self) -> str:
        return f"{self.n_atoms} atoms · {self.n_residues} residues"

    def select_indices(self, selection: str) -> np.ndarray:
        """0-based atom indices matching an MDAnalysis selection string."""
        return self._universe.select_atoms(selection).indices

    # -- non-mutating derivations ----------------------------------------
    def subset_universe(self, keep_indices) -> Optional[mda.Universe]:
        """A standalone universe containing only ``keep_indices`` (or None)."""
        keep = np.asarray(keep_indices, dtype=int)
        if keep.size == 0:
            return None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return mda.Merge(self._universe.atoms[keep])

    def to_pdb_string(self) -> str:
        """Serialise the current state to a clean PDB string (for the viewer)."""
        return universe_to_pdb_string(self._universe)


class Assembly:
    """Ordered collection of components."""

    def __init__(self):
        self.components: List[Component] = []

    # -- naming -----------------------------------------------------------
    def _unique_name(self, base: str) -> str:
        existing = {c.name for c in self.components}
        if base not in existing:
            return base
        i = 2
        while f"{base}_{i}" in existing:
            i += 1
        return f"{base}_{i}"

    # -- creation (not yet added; caller adds, typically via a command) ---
    def create_component(self, path) -> Component:
        path = Path(path)
        if path.suffix.lower() in (".cif", ".mmcif"):
            # MDAnalysis has no mmCIF reader -- gemmi converts it to a temp PDB
            # first (see prothub.core.cif_convert). Component.source stays the
            # original .cif, not the converted temp PDB: that's where the
            # structure actually came from, and PDBFixer-based gap-filling
            # already can't use a CIF source either way.
            from .cif_convert import convert_cif_to_pdb
            result = convert_cif_to_pdb(path)
            if not result.ok:
                raise RuntimeError(result.error)
            load_path = result.pdb_path
        else:
            load_path = path
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(load_path))
        return Component(self._unique_name(path.stem), u, source=path)

    # -- membership -------------------------------------------------------
    def add(self, comp: Component) -> None:
        if comp not in self.components:
            self.components.append(comp)

    def remove(self, comp: Component) -> None:
        if comp in self.components:
            self.components.remove(comp)

    def get(self, name: str) -> Optional[Component]:
        return next((c for c in self.components if c.name == name), None)

    def names(self) -> List[str]:
        return [c.name for c in self.components]

    # -- convenience (used by tests) --------------------------------------
    def load(self, path) -> Component:
        comp = self.create_component(path)
        self.add(comp)
        return comp
