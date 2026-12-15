"""splice_residues must preserve the segment structure of the structure it
splices into. mda.Merge makes one segment per AtomGroup, so merging residue
by residue once turned a 1-segment protein into one segment per residue --
every later chain listing and merge then showed dozens of chains."""
from pathlib import Path
import warnings

import MDAnalysis as mda

from prothub.core.assembly import Assembly
from prothub.core.residue_splice import splice_residues

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"


def test_splice_keeps_segments():
    u = Assembly().load(D / "1UBQ.pdb").universe
    assert len(u.segments) == 1
    # an unchanged splice, and one that swaps in a copy of a single residue
    rebuilt = u.copy()
    for changed in ([], [("A", int(u.residues[10].resid))]):
        out = splice_residues(u, rebuilt, changed)
        assert len(out.segments) == 1, f"{len(out.segments)} segments after splice"
        assert set(out.atoms.chainIDs) == {"A"}
        assert out.atoms.n_atoms == u.atoms.n_atoms
        assert (out.atoms.names == u.atoms.names).all()
        assert abs(out.atoms.positions - u.atoms.positions).max() < 1e-4
    print("splice_residues keeps 1 segment / 1 chain / coordinates OK")


def test_splice_keeps_distinct_segments():
    u = Assembly().load(D / "1UBQ.pdb").universe
    half = u.residues.n_residues // 2
    u.residues[half:].segments = u.add_Segment(segid="B")
    assert len({s.segid for s in u.residues.segments}) == 2
    out = splice_residues(u, u.copy(), [])
    assert [r.atoms.segids[0] for r in out.residues[:1]] == ["A"]
    assert set(out.atoms.segids) == {"A", "B"} and len(out.segments) == 2, len(out.segments)
    print("splice_residues keeps two distinct segments OK")


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    test_splice_keeps_segments()
    test_splice_keeps_distinct_segments()
    print("RESIDUE SPLICE OK")
