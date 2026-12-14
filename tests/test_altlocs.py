"""Headless tests for alternate-location scanning/resolution and the
psfgen-side auto-resolution built on it. Qt-free, no VMD needed.

Run: .venv/bin/python tests/test_altlocs.py
"""
import warnings
warnings.simplefilter("ignore")

import MDAnalysis as mda
import numpy as np

from prothub.core import altlocs as ALT
from prothub.builds.charmm import psfbuilder as PB


def _universe():
    """Two altloc sites (SER 6 tied 0.5/0.5, MET 9 weighted 0.7 to B) plus a
    plain residue and a lone labelled atom that offers no alternative."""
    n = 7
    u = mda.Universe.empty(n, n_residues=3, atom_resindex=[0, 0, 1, 1, 1, 2, 2],
                           trajectory=True)
    u.add_TopologyAttr("names", ["OG", "OG", "SD", "SD", "CE", "CA", "CB"])
    u.add_TopologyAttr("resnames", ["SER", "MET", "ALA"])
    u.add_TopologyAttr("resids", [6, 9, 12])
    u.add_TopologyAttr("chainIDs", ["A"] * n)
    u.add_TopologyAttr("altLocs", ["A", "B", "A", "B", "", "", "A"])
    u.add_TopologyAttr("occupancies", [0.5, 0.5, 0.3, 0.7, 1.0, 1.0, 1.0])
    u.atoms.positions = [[i, 0, 0] for i in range(n)]
    return u


def main():
    u = _universe()

    sites = ALT.scan(u)
    # ALA 12's lone labelled atom offers no alternative, so it is not a choice
    assert [s.resid for s in sites] == [6, 9], [s.resid for s in sites]
    ser, met = sites
    assert ser.labels == ("A", "B") and met.labels == ("A", "B")

    # tie -> the deposition's first conformer; a real difference -> the highest
    assert ser.default == "A", ser.default
    assert met.default == "B", met.default
    assert "SER 6" in ser.describe() and "0.50" in ser.describe()

    defaults = ALT.default_choices(sites)
    drop = ALT.indices_to_drop(u, defaults)
    # drops SER 6's B (index 1) and MET 9's A (index 2)
    assert list(drop) == [1, 2], list(drop)
    print("scan/defaults: tie -> A, weighted -> highest occupancy, OK")

    # an explicit choice overrides the default
    drop_b = ALT.indices_to_drop(u, {ser.key: "B", met.key: "A"})
    assert list(drop_b) == [0, 3], list(drop_b)

    # a site missing from the mapping is left completely alone
    partial = ALT.indices_to_drop(u, {ser.key: "A"})
    assert list(partial) == [1], list(partial)
    print("per-site choice honoured, unnamed sites untouched, OK")

    # nothing labelled -> nothing to do
    plain = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    plain.add_TopologyAttr("names", ["CA"])
    plain.add_TopologyAttr("resnames", ["ALA"])
    plain.add_TopologyAttr("resids", [1])
    plain.atoms.positions = [[0, 0, 0]]
    assert ALT.scan(plain) == []
    assert ALT.indices_to_drop(plain, {}).size == 0
    print("structure without altlocs: no sites, no drops, OK")

    # -- psfbuilder auto-resolution ----------------------------------------
    # Unresolved, psfgen keeps whichever record it reads last rather than the
    # highest-occupancy one, so generate_psf resolves before writing its input.
    resolved, warns = PB._resolve_altlocs(u)
    assert resolved.n_atoms == 5, resolved.n_atoms
    assert list(resolved.altLocs) == ["A", "B", "", "", "A"], list(resolved.altLocs)
    assert len(warns) == 1 and "2 alternate-location site(s)" in warns[0], warns
    assert "Resolve altlocs" in warns[0], "the warning should point at the chooser"
    assert u.atoms.n_atoms == 7, "the caller's structure must not be modified"
    print("psfbuilder._resolve_altlocs: keeps one conformer per site, warns, OK")

    out, none_warns = PB._resolve_altlocs(plain)
    assert out is plain and none_warns == [], "no altlocs -> returned unchanged"
    print("psfbuilder._resolve_altlocs: no altlocs -> unchanged, OK")

    print("\nALL ALTLOC TESTS PASSED")


if __name__ == "__main__":
    main()
