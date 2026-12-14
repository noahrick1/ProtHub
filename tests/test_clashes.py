"""Headless tests for clash detection.

Qt-free. Run: .venv/bin/python tests/test_clashes.py
"""
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import numpy as np

from prothub.core.assembly import Assembly
from prothub.core import clashes as CL

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def main():
    asm = Assembly()
    c = asm.load(D / "3PTB.pdb")

    # Full crystal structure (waters + Ca2+ ion) must be ~clash-free: metal
    # coordination (ionic radii) and H-bonds (allowance) are NOT clashes, and
    # 1-2/1-3/1-4 + disulfides are excluded. A large count = a real regression.
    _, _, n_full = CL.find_clashes(asm.components, tolerance=0.6)
    print("full 3PTB clean (waters + Ca2+):", n_full)
    assert n_full < 3, f"clean structure should be ~clash-free, got {n_full}"

    # prune to protein + benzamidine for the overlay test
    keep = c.select_indices("protein or resname BEN")
    c.universe = c.subset_universe(keep)
    _, _, n_base = CL.find_clashes(asm.components, tolerance=0.6)
    print("baseline clashes (protein+BEN, no move):", n_base)
    assert n_base < 3

    # overlay the ligand's atoms directly onto protein atoms -> guaranteed clashes
    u = c.universe
    ben = u.select_atoms("resname BEN")
    prot = u.select_atoms("protein")
    ben.positions = prot.positions[:ben.n_atoms].copy()
    cl, hl, n_after = CL.find_clashes(asm.components, tolerance=0.6)
    print("after overlaying BEN on protein:", n_after, "clashes | worst:", cl[0] if cl else None)
    assert n_after > n_base + 5, "expected many new clashes after overlaying the ligand"
    assert "3PTB" in hl and hl["3PTB"].size > 0, "clashing atoms not highlighted"
    # the buried ligand atoms must be among the clashers
    ben_idx = set(u.select_atoms("resname BEN").indices.tolist())
    assert ben_idx & set(hl["3PTB"].tolist()), "ligand atoms should be flagged"

    # every reported pair is a real overlap beyond tolerance
    assert all(x["overlap"] > 0.6 for x in cl)
    assert all(x["dist"] >= 0 for x in cl)
    # the moved-in ligand vs protein must be caught (fixed bond topology)
    assert any(("BEN" in x["a"]) != ("BEN" in x["b"]) for x in cl), \
        "ligand-vs-protein clash not detected"

    # stricter tolerance -> fewer (monotonic)
    _, _, n_strict = CL.find_clashes(asm.components, tolerance=2.0)
    print("strict tolerance (2.0 Å) clashes:", n_strict)
    assert n_strict <= n_after

    # --- regression: an unknown element (FE) must NOT wipe out bond perception.
    # MDAnalysis.guess_bonds raises on FE, which used to leave zero bonds and
    # flag every covalent bond as a clash. Our perception falls back gracefully.
    import MDAnalysis as mda
    from prothub.core import bonds as B
    m = mda.Universe.empty(5, n_residues=1, atom_resindex=[0] * 5, trajectory=True)
    m.add_TopologyAttr("names", ["C1", "O1", "N1", "C2", "FE"])
    m.add_TopologyAttr("elements", ["C", "O", "N", "C", "FE"])
    m.atoms.positions = np.array(
        [[0, 0, 0], [1.23, 0, 0], [2.4, 0.6, 0], [3.7, 0.2, 0], [10, 10, 10]],
        dtype=float)
    pairs = B.perceive_bonds(m)
    assert len(pairs) == 3, f"organic bonds lost near a metal atom: {len(pairs)}"
    assert 4 not in set(pairs.ravel().tolist()), "isolated FE should not bond"
    print("bond perception robust to unknown elements (FE):", len(pairs), "bonds")

    # --- a perceived hydrogen never ends up with two bonds ---------------
    # Excluding H-H pairs doesn't cover the commoner case: a donor H close to
    # an acceptor, which the distance rule reads as covalent alongside the
    # real ~1.0 A X-H bond. RDKit refuses such an atom outright ("Explicit
    # valence for atom H, 2"), so a single one failed interaction analysis for
    # the whole structure. Here H1 sits 0.98 A from O1 and 1.35 A from O2 --
    # both inside the 1.44 A H/O cutoff, so both would be bonds.
    hb = mda.Universe.empty(3, n_residues=2, atom_resindex=[0, 0, 1], trajectory=True)
    hb.add_TopologyAttr("names", ["O1", "H1", "O2"])
    hb.add_TopologyAttr("elements", ["O", "H", "O"])
    hb.atoms.positions = np.array(
        [[0, 0, 0], [0.98, 0, 0], [2.33, 0, 0]], dtype=float)
    hp = B.perceive_bonds(hb)
    h_bonds = [tuple(p) for p in hp if 1 in p]
    assert len(h_bonds) == 1, ("a hydrogen must keep exactly one bond", hp.tolist())
    assert h_bonds[0] == (0, 1), ("the shorter bond is the real one", h_bonds)
    print("hydrogen valence cap OK (shortest bond kept, H-bond contact dropped)")

    # --- adopt_topology: a real topology replaces perceived/CONECT bonds --
    # Every bonded term is carried, not just bonds, so a structure paired with
    # a PSF stops depending on that file staying readable.
    donor = mda.Universe.empty(3, n_residues=1, atom_resindex=[0] * 3, trajectory=True)
    donor.add_TopologyAttr("names", ["O1", "H1", "O2"])
    donor.add_bonds([(0, 1), (1, 2)])          # deliberately unlike the perceived set
    donor.add_angles([(0, 1, 2)])
    donor.add_dihedrals([])                    # a term the source genuinely lacks
    assert B.adopt_topology(hb, donor) == {"bonds": 2, "angles": 1}, (
        "only the terms the source actually carries should be reported")
    assert sorted(tuple(b) for b in hb.bonds.indices) == [(0, 1), (1, 2)], (
        "adopted bonds should replace, not merge with, what was there")
    assert sorted(tuple(a) for a in hb.angles.indices) == [(0, 1, 2)]
    assert B.adopt_topology(hb, mda.Universe.empty(3, trajectory=True)) == {}, (
        "a source with no topology must leave the existing one alone")
    assert len(hb.bonds) == 2 and len(hb.angles) == 1
    print("adopt_topology OK (all bonded terms, replaces existing, no-ops when empty)")

    # --- CONECT records are written on export (ligand connectivity) ---
    import os
    import tempfile
    from prothub.core import io_pdb
    fresh = Assembly().load(D / "3PTB.pdb")
    p = tempfile.mkstemp(suffix=".pdb")[1]
    io_pdb.write_pdb(fresh.universe, p)
    lines = open(p).read().splitlines()
    os.unlink(p)
    conect = sum(l.startswith("CONECT") for l in lines)
    assert conect > 0, "export should include CONECT records for perceived bonds"
    print("CONECT records written on export:", conect)

    print("\nM5 CLASH CORE OK")


if __name__ == "__main__":
    main()
