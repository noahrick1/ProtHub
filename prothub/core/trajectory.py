"""Read-only access to an MD trajectory (DCD/XTC/TRR) attached to a loaded
structure, for playback in the viewer.

This is deliberately decoupled from :class:`prothub.core.assembly.Component`'s
own ``universe`` — a trajectory frame is a *view* of a completed simulation,
not an edit. :class:`TrajectoryHandle` only ever hands back a frame's
coordinates; nothing in this module ever mutates the caller's structure.
MDAnalysis' own trajectory readers are lazy/seekable (a DCD frame is read off
disk on demand, not preloaded in bulk), so scrubbing/playing back even a long
trajectory stays cheap — the same property that makes tools like VMD able to
play a large trajectory smoothly.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np
import MDAnalysis as mda


class TrajectoryHandle:
    """A lazily-read trajectory, opened against a topology snapshot that
    matches the atom count/order of the structure it was attached to."""

    def __init__(self, path: Path, universe: mda.Universe):
        self.path = path
        self._universe = universe

    @property
    def n_frames(self) -> int:
        return int(self._universe.trajectory.n_frames)

    @property
    def n_atoms(self) -> int:
        return int(self._universe.atoms.n_atoms)

    def positions(self, frame: int) -> np.ndarray:
        """Coordinates (n_atoms x 3) at ``frame``. Seeks the reader — cheap,
        does not read any other frame."""
        self._universe.trajectory[frame]
        return np.asarray(self._universe.atoms.positions, dtype=float).copy()

    def close(self) -> None:
        self._universe.trajectory.close()


@dataclass
class TrajectoryOpenResult:
    ok: bool
    handle: Optional[TrajectoryHandle] = None
    error: str = ""


def _open(topology_path, traj_arg, display_path: Path, expected_n_atoms: int) -> TrajectoryOpenResult:
    """Shared body for open_trajectory/open_trajectory_files: build the
    Universe (traj_arg is either one path or a list MDAnalysis chains into
    one continuous trajectory), then check it actually matches the structure
    it's meant to be attached to. Never raises."""
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(topology_path), traj_arg)
    except Exception as exc:
        return TrajectoryOpenResult(False, error=f"Could not read trajectory: {exc}")

    n_atoms = int(u.atoms.n_atoms)
    if n_atoms != expected_n_atoms:
        return TrajectoryOpenResult(False, error=(
            f"Trajectory has {n_atoms} atoms, but the selected structure has "
            f"{expected_n_atoms} — attach it to the exact structure this "
            f"trajectory was simulated from (e.g. the psfgen/solvate/ionize "
            f"output, not the original bare structure)."))

    try:
        n_frames = int(u.trajectory.n_frames)
    except Exception as exc:
        return TrajectoryOpenResult(False, error=f"Could not read trajectory frames: {exc}")
    if n_frames < 1:
        return TrajectoryOpenResult(False, error="Trajectory has no frames.")

    return TrajectoryOpenResult(True, handle=TrajectoryHandle(display_path, u))


def open_trajectory(topology_path, traj_path, expected_n_atoms: int) -> TrajectoryOpenResult:
    """Open ``traj_path`` (DCD, or anything else MDAnalysis reads by
    extension — XTC/TRR work the same way) against ``topology_path`` for
    atom identity, and check it actually matches the structure it's meant to
    be attached to. Never raises."""
    traj_path = Path(traj_path)
    return _open(topology_path, str(traj_path), traj_path, expected_n_atoms)


def open_trajectory_files(topology_path, traj_paths, expected_n_atoms: int) -> TrajectoryOpenResult:
    """Like :func:`open_trajectory`, but for several trajectory files played
    back one after another as one continuous trajectory (MDAnalysis's
    ChainReader) — e.g. every stage's ``.dcd`` from a pulled multi-stage
    simulation, in chronological order (see
    :func:`prothub.core.sim_log.discover_trajectory_files`)."""
    traj_paths = [Path(p) for p in traj_paths]
    if not traj_paths:
        return TrajectoryOpenResult(False, error="No trajectory files found.")
    display = traj_paths[0].parent.parent / f"{len(traj_paths)}_stage_trajectory.dcd"
    return _open(topology_path, [str(p) for p in traj_paths], display, expected_n_atoms)
