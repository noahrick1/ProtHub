"""Headless tests for the VMD-free OpenMM PSF backend and the PSF validator.

Used to also carry a differential test building the same structure with both
the OpenMM and psfgen backends and requiring byte-for-byte-identical PSFs
(matched by (resid, resname, atom name) chemical identity). Removed: the
OpenMM backend is slated for removal, and psfbuilder.py's
_renumber_fragmented_hetero (added so a clash-trimmed/gap-numbered lipid or
water group doesn't fragment into dozens of segments under autopsf's own
segmentation) only runs on the psfgen side, so the two backends now
legitimately disagree on hetero-residue numbering for any structure with
gaps in its water/ion/lipid numbering -- which is most real depositions,
not something specific to one test case.

Skips gracefully when VMD or OpenMM is missing. Qt-free.
Run: .venv/bin/python tests/test_openmm_psf.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
from pathlib import Path

import MDAnalysis as mda

from prothub.builds.charmm import backend as BK
from prothub.builds.charmm import openmm_psf as OP
from prothub.builds.charmm import openmm_struct as OS
from prothub.builds.charmm import validate as VAL
from _charmm36 import have_topologies, TOPOLOGY_SKIP

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


# ---------------------------------------------------------------------------
# unit tests (no VMD, no OpenMM)
# ---------------------------------------------------------------------------
class _FakeAtom:
    def __init__(self, index, name):
        self.index, self.name = index, name


class _FakeBond(tuple):
    def __new__(cls, a1, a2):
        return super().__new__(cls, (a1, a2))


class _FakeTopology:
    """Minimal stand-in exposing just the atoms()/bonds() interface the
    graph enumeration uses — keeps the enumeration testable without
    building a real force field."""

    def __init__(self, n_atoms, bonds):
        self._atoms = [_FakeAtom(i, f"A{i}") for i in range(n_atoms)]
        self._bonds = [_FakeBond(self._atoms[i], self._atoms[j]) for i, j in bonds]

    def atoms(self):
        return iter(self._atoms)

    def bonds(self):
        return iter(self._bonds)


def test_graph_enumeration():
    """Angles/dihedrals from connectivity, the way psfgen's ``regenerate``
    does it. Propane-like chain 0-1-2-3 plus a branch 1-4."""
    top = _FakeTopology(5, [(0, 1), (1, 2), (2, 3), (1, 4)])
    angles = set(OS.enumerate_angles(top))
    assert angles == {(0, 1, 2), (0, 1, 4), (2, 1, 4), (1, 2, 3)}, sorted(angles)

    dihedrals = {tuple(sorted((d[0], d[3]))) + (d[1], d[2]) for d in OS.enumerate_dihedrals(top)}
    # 0-1-2-3 and 4-1-2-3 are the only 4-atom paths
    assert len(OS.enumerate_dihedrals(top)) == 2, OS.enumerate_dihedrals(top)

    # a ring must not produce duplicate terms from traversing both directions
    ring = _FakeTopology(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    d = OS.enumerate_dihedrals(ring)
    assert len(d) == len(set(d)) == 4, d
    print(f"  graph enumeration OK (chain: 4 angles/2 dihedrals; ring: {len(d)} unique dihedrals)")


def test_terminal_patch_lookup():
    """CTER carries the C-terminal carboxylate improper that no residue's
    own RESI block has; without it a protein is short exactly one improper
    per chain."""
    cards = OS.patch_improper_cards("CTER")
    if not cards:
        print("  SKIP: CTER not in the pool (CHARMM36 toppar not downloaded)")
        return
    names = [tuple(n for _off, n in card) for card in cards]
    assert ("C", "CA", "OT2", "OT1") in names, names
    print(f"  terminal-patch impropers OK (CTER -> {names})")


def test_validator_catches_corruption():
    """The validator has to fail files that look fine. Each corruption
    below produced a real, loadable, plausible-looking PSF during
    development."""
    import parmed
    if not BK.available_backends():
        print("  SKIP: no PSF backend available")
        return
    if not have_topologies():
        print("  " + TOPOLOGY_SKIP)
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        u = mda.Universe(str(D / "1UBQ.pdb"))
        res = BK.generate_psf(u, td / "good.psf", run_validation=False)
        assert res.ok, f"reference build failed: {res.error}"

        clean = VAL.validate_psf(td / "good.psf", u)
        errors = [f for f in clean if f.severity == "error"]
        assert not errors, f"a good PSF must validate cleanly, got: {[str(e) for e in errors]}"

        # 1. Urey-Bradley terms leaking into the bond section: the exact
        #    shape of the defect that inflated 1353 bonds to 2492.
        s = parmed.load_file(str(td / "good.psf"))
        extra = [(a.atom1, a.atom3) for a in s.angles]
        for a1, a3 in extra:
            s.bonds.append(parmed.topologyobjects.Bond(a1, a3))
        s.save(str(td / "ub_bonds.psf"), format="psf", overwrite=True)
        found = VAL.validate_psf(td / "ub_bonds.psf")
        assert any("bonds for" in f.message for f in found if f.severity == "error"), \
            f"inflated bond count not caught: {[str(f) for f in found]}"

        # 2. A residue carrying a charge CHARMM never assigns it — the
        #    disulfide-cysteine defect (-1 where it should be 0), which
        #    kept both the atom count and an integer net charge.
        s2 = parmed.load_file(str(td / "good.psf"))
        target = next(r for r in s2.residues if r.name == "ALA")
        list(target.atoms)[0].charge -= 1.0
        s2.save(str(td / "bad_charge.psf"), format="psf", overwrite=True)
        found2 = VAL.validate_psf(td / "bad_charge.psf")
        assert any("does not assign" in f.message for f in found2 if f.severity == "error"), \
            f"per-residue charge error not caught: {[str(f) for f in found2]}"
        # ...and note what does NOT fire: shifting a residue by exactly 1
        # leaves the net charge a whole number, so the net-charge check stays
        # silent. That is the disulfide defect's exact signature, and the
        # reason the per-residue check has to exist separately.
        assert not any("net charge" in f.message for f in found2), \
            "an integer-preserving corruption must not be caught by the net-charge check"

        # 2b. A fractional corruption is what the net-charge check is for.
        s2b = parmed.load_file(str(td / "good.psf"))
        list(s2b.residues[0].atoms)[0].charge += 0.37
        s2b.save(str(td / "frac_charge.psf"), format="psf", overwrite=True)
        found2b = VAL.validate_psf(td / "frac_charge.psf")
        assert any("net charge" in f.message for f in found2b if f.severity == "error"), \
            f"non-integer net charge not caught: {[str(f) for f in found2b]}"

        # 2c. A bond no chemistry could make. This is what a peptide bond
        #     spanning an unmodelled gap looks like — invisible in the PSF
        #     itself (which has no geometry), and only felt as an explosion
        #     once something tries to simulate it.
        pdb_lines = (td / "good.pdb").read_text().splitlines()
        moved, out = 0, []
        for line in pdb_lines:
            if line.startswith(("ATOM", "HETATM")) and moved == 0:
                line = f"{line[:30]}{999.0:8.3f}{999.0:8.3f}{999.0:8.3f}{line[54:]}"
                moved = 1
            out.append(line)
        (td / "stretched.pdb").write_text("\n".join(out) + "\n")
        (td / "stretched.psf").write_bytes((td / "good.psf").read_bytes())
        found2c = VAL.validate_psf(td / "stretched.psf", pdb_path=td / "stretched.pdb")
        assert any("longer than any chemical bond" in f.message
                   for f in found2c if f.severity == "error"), \
            f"impossible bond length not caught: {[str(f) for f in found2c]}"

        # 3. A protein with no CMAP cross-terms is not a CHARMM36 system.
        s3 = parmed.load_file(str(td / "good.psf"))
        s3.cmaps = parmed.topologyobjects.TrackedList()
        s3.save(str(td / "no_cmap.psf"), format="psf", overwrite=True)
        found3 = VAL.validate_psf(td / "no_cmap.psf")
        assert any("CMAP" in f.message for f in found3 if f.severity == "error"), \
            f"missing CMAP not caught: {[str(f) for f in found3]}"
    print("  validator OK (clean file passes; UB-as-bonds, bad residue charge, "
          "impossible bond length and missing CMAP all caught)")


def test_backend_dispatch():
    names = BK.available_backends()
    assert BK.default_backend() in (BK.PSFGEN, BK.OPENMM)
    if names:
        assert BK.default_backend() in names, (BK.default_backend(), names)
    bad = BK.generate_psf(mda.Universe(str(D / "1UBQ.pdb")), "/tmp/never.psf",
                          backend="not-a-backend")
    assert not bad.ok and "unavailable" in bad.error, bad.error
    print(f"  backend dispatch OK (available: {names or 'none'}, "
          f"default: {BK.default_backend()})")


def main():
    test_graph_enumeration()
    test_terminal_patch_lookup()
    test_backend_dispatch()

    if not OP.HAVE_OPENMM:
        print("SKIP: OpenMM/ParmEd not installed — OpenMM PSF backend unavailable")
        print("\nOPENMM PSF OK (skipped)")
        return

    test_validator_catches_corruption()
    print("\nOPENMM PSF OK")


if __name__ == "__main__":
    main()
