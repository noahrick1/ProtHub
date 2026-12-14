"""Alternate-location (altloc) resolution.

A crystallographer models a residue in two or more conformations when the
density supports both, tagging each with an altloc letter and an occupancy
that sum to roughly one. Only one conformation can go into an MD system:
psfgen and OpenMM both identify an atom by its name within a residue, so
leaving several in means duplicate atom names in a single residue. Neither
tool reports that as an error -- psfgen keeps whichever record it read last
(the *last* altloc, not the highest-occupancy one), and OpenMM stops matching
the residue against its template -- so an unresolved structure yields either a
silently wrong conformer or a failure far from its cause.

Resolution is per site rather than global: occupancies differ from residue to
residue, and the majority conformer is not always the same letter throughout a
structure.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

import numpy as np

SiteKey = Tuple[str, int, str]


@dataclass(frozen=True)
class AltlocSite:
    """One residue modelled in more than one conformation."""

    chain: str
    resid: int
    resname: str
    labels: Tuple[str, ...]
    occupancies: Dict[str, float]
    n_atoms: Dict[str, int]

    @property
    def key(self) -> SiteKey:
        return (self.chain, self.resid, self.resname)

    @property
    def default(self) -> str:
        """The conformer to keep unless the user says otherwise: highest
        occupancy, ties broken by letter. A tie is common and meaningful --
        two conformers at 0.5 each means the crystal genuinely shows both, so
        there is no better answer than the deposition's own first choice."""
        return max(self.labels,
                   key=lambda label: (self.occupancies.get(label, 0.0), -ord(label[0])))

    def describe(self) -> str:
        parts = ", ".join(
            f"{label} ({self.occupancies.get(label, 0.0):.2f})" for label in self.labels)
        return f"{self.resname} {self.resid} (chain {self.chain or '?'}): {parts}"


def scan(universe) -> List[AltlocSite]:
    """Every residue carrying altloc-labelled atoms, in structure order."""
    atoms = universe.atoms
    if not hasattr(atoms, "altLocs") or not len(atoms):
        return []
    alt = np.asarray(atoms.altLocs)
    labelled = np.array([bool(str(a).strip()) for a in alt])
    if not labelled.any():
        return []

    occ = (np.asarray(atoms.occupancies)
           if hasattr(atoms, "occupancies") else np.ones(len(atoms)))
    chains = (np.asarray(atoms.chainIDs) if hasattr(atoms, "chainIDs")
              else np.asarray(atoms.segids))
    resids, resnames = np.asarray(atoms.resids), np.asarray(atoms.resnames)

    grouped: Dict[SiteKey, Dict[str, List[int]]] = defaultdict(lambda: defaultdict(list))
    order: List[SiteKey] = []
    for i in np.nonzero(labelled)[0]:
        key = (str(chains[i]), int(resids[i]), str(resnames[i]))
        if key not in grouped:
            order.append(key)
        grouped[key][str(alt[i]).strip()].append(int(i))

    sites = []
    for key in order:
        by_label = grouped[key]
        labels = tuple(sorted(by_label))
        if len(labels) < 2:
            continue                     # a lone labelled conformer: nothing to choose
        sites.append(AltlocSite(
            chain=key[0], resid=key[1], resname=key[2], labels=labels,
            occupancies={l: float(np.max(occ[by_label[l]])) for l in labels},
            n_atoms={l: len(by_label[l]) for l in labels}))
    return sites


def default_choices(sites: Sequence[AltlocSite]) -> Dict[SiteKey, str]:
    return {site.key: site.default for site in sites}


def indices_to_drop(universe, choices: Dict[SiteKey, str]) -> np.ndarray:
    """Atom indices of every altloc conformer *not* chosen.

    Atoms at a site with no entry in ``choices`` are left untouched, so a
    partial selection resolves only what it names.
    """
    atoms = universe.atoms
    if not hasattr(atoms, "altLocs") or not len(atoms) or not choices:
        return np.array([], dtype=int)
    alt = np.asarray(atoms.altLocs)
    chains = (np.asarray(atoms.chainIDs) if hasattr(atoms, "chainIDs")
              else np.asarray(atoms.segids))
    resids, resnames = np.asarray(atoms.resids), np.asarray(atoms.resnames)

    drop = []
    for i in range(len(atoms)):
        label = str(alt[i]).strip()
        if not label:
            continue
        keep = choices.get((str(chains[i]), int(resids[i]), str(resnames[i])))
        if keep is not None and label != keep:
            drop.append(i)
    return np.array(sorted(drop), dtype=int)
