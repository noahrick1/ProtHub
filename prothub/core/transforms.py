"""Rigid-body transform helpers (4x4 homogeneous matrices)."""
from __future__ import annotations

from typing import Iterable, Tuple

import numpy as np

AXES = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}


def translation_matrix(d) -> np.ndarray:
    m = np.eye(4)
    m[:3, 3] = np.asarray(d, dtype=float)
    return m


def rotation_matrix(axis, angle_deg: float, center=(0.0, 0.0, 0.0)) -> np.ndarray:
    """Rotation by ``angle_deg`` about ``axis`` passing through ``center``."""
    axis = np.asarray(axis, dtype=float)
    norm = np.linalg.norm(axis)
    if norm == 0:
        return np.eye(4)
    x, y, z = axis / norm
    a = np.radians(angle_deg)
    c, s = np.cos(a), np.sin(a)
    C = 1.0 - c
    R = np.array([
        [c + x * x * C,     x * y * C - z * s, x * z * C + y * s],
        [y * x * C + z * s, c + y * y * C,     y * z * C - x * s],
        [z * x * C - y * s, z * y * C + x * s, c + z * z * C],
    ])
    m = np.eye(4)
    m[:3, :3] = R
    center = np.asarray(center, dtype=float)
    to = np.eye(4); to[:3, 3] = center
    back = np.eye(4); back[:3, 3] = -center
    return to @ m @ back


def targets_centroid(targets: Iterable[Tuple["object", np.ndarray]]) -> np.ndarray:
    """Centroid of all atoms in ``targets`` = list of (component, indices)."""
    parts = [comp.universe.atoms[idx].positions for comp, idx in targets if len(idx)]
    if not parts:
        return np.zeros(3)
    return np.concatenate(parts, axis=0).mean(axis=0)


def targets_center_of_mass(targets: Iterable[Tuple["object", np.ndarray]]) -> np.ndarray:
    """Mass-weighted center of mass of all atoms in ``targets`` = list of
    (component, indices). Falls back to an unweighted centroid for any group
    whose topology has no mass information."""
    total = 0.0
    weighted = np.zeros(3)
    for comp, idx in targets:
        if not len(idx):
            continue
        ag = comp.universe.atoms[idx]
        try:
            masses = np.asarray(ag.masses, dtype=float)
            if not np.any(masses):
                raise ValueError
        except Exception:
            masses = np.ones(len(idx))
        weighted += (ag.positions * masses[:, None]).sum(axis=0)
        total += masses.sum()
    return weighted / total if total else np.zeros(3)


def principal_axes_matrix(
    targets: Iterable[Tuple["object", np.ndarray]],
    long_axis: str = "z",
    mass_weighted: bool = True,
) -> np.ndarray:
    """Rotation (about the targets' own center) that lines up the structure's
    principal axes of spread with the lab frame: the axis of greatest extent
    onto ``long_axis`` ('x'/'y'/'z'), the next-greatest onto whichever of the
    other two lab axes comes first in x/y/z order, and the smallest onto the
    one left over -- the PyMOL/VMD "orient" convention, generalised to pick
    which lab axis receives the long axis (e.g. 'z', to stand a channel's
    pore or a transmembrane bundle's helix axis vertical, matching
    membrane_embed.py's own membrane-normal-along-+Z convention).

    ``mass_weighted`` matches "Center at origin (COM)": the spread is a
    mass-weighted gyration tensor where topology has mass information,
    an unweighted one otherwise. The chosen rotation is always proper (no
    mirroring) -- eigenvectors carry no inherent handedness, so one axis's
    sign is flipped when needed to keep det = +1.

    ``targets`` need not be the whole structure: pass a selection's own
    (component, indices) pairs (e.g. just its transmembrane helices) to
    orient by that subset's spread instead of the whole molecule's --
    useful when a soluble domain or an asymmetric loop would otherwise
    dominate the fit and point it away from the membrane normal.
    """
    parts, mparts = [], []
    for comp, idx in targets:
        if not len(idx):
            continue
        ag = comp.universe.atoms[idx]
        parts.append(ag.positions)
        try:
            masses = np.asarray(ag.masses, dtype=float)
            if not np.any(masses):
                raise ValueError
        except Exception:
            masses = np.ones(len(idx))
        mparts.append(masses)
    if not parts:
        return np.eye(4)
    pos = np.concatenate(parts, axis=0)
    mass = np.concatenate(mparts, axis=0) if mass_weighted else np.ones(len(pos))
    center = (pos * mass[:, None]).sum(axis=0) / mass.sum()
    centred = pos - center
    gyration = (centred * mass[:, None]).T @ centred
    evals, vecs = np.linalg.eigh(gyration)   # ascending eigenvalue -> ascending spread
    order = np.argsort(evals)[::-1]          # rank 0 = greatest spread, 2 = smallest

    labels = ("x", "y", "z")
    rest = [a for a in labels if a != long_axis]
    V = np.empty((3, 3))
    V[:, labels.index(long_axis)] = vecs[:, order[0]]
    V[:, labels.index(rest[0])] = vecs[:, order[1]]
    V[:, labels.index(rest[1])] = vecs[:, order[2]]
    if np.linalg.det(V) < 0:
        V[:, labels.index(rest[1])] *= -1    # smallest-spread axis -- its sign is arbitrary anyway

    R = V.T
    m = np.eye(4)
    m[:3, :3] = R
    m[:3, 3] = center - R @ center
    return m
