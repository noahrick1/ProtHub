"""Headless tests for the 2D protein-ligand interaction diagram
(prothub.core.interaction_diagram).

Needs psfgen (VMD) + ProLIF + RDKit to build a real protonated 3PTB/BEN
structure and detect its interactions -- the same requirements as
test_interactions.py; skips gracefully when they're missing. Qt-free.
Run: .venv/bin/python tests/test_interaction_diagram.py
"""
import tempfile
import warnings
warnings.simplefilter("ignore")
import xml.etree.ElementTree as ET
from pathlib import Path

import MDAnalysis as mda

from prothub.core.assembly import Assembly
from prothub.core import interactions as INT
from prothub.core.interaction_diagram import (build_interaction_diagram_svg, HAVE_RDKIT,
                                              interaction_color, residue_class)
from prothub.builds.charmm import psfbuilder as PB

D = Path(__file__).resolve().parents[1] / "prothub" / "examples"
SVG_NS = "http://www.w3.org/2000/svg"


def main():
    if not INT.HAVE_PROLIF or not HAVE_RDKIT:
        print("SKIP: ProLIF/RDKit not installed")
        print("INTERACTION DIAGRAM OK (skipped)")
        return
    if PB.find_vmd() is None:
        print("SKIP: VMD not found -- needs a real psfgen-protonated structure")
        print("INTERACTION DIAGRAM OK (skipped)")
        return

    td = Path(tempfile.mkdtemp())
    asm = Assembly()
    c = asm.load(D / "3PTB.pdb")
    psf_res = PB.generate_psf(c.universe, td / "trp.psf")
    assert psf_res.ok, psf_res.error
    u = mda.Universe(str(psf_res.psf_path), str(psf_res.pdb_path))
    from prothub.core import labels as LBL
    LBL.apply_original_numbering(u, psf_res.resid_map)

    result = INT.detect_interactions(u, "BEN")
    assert result.ok, result.error
    assert result.interactions, "expected interactions for BEN in 3PTB"

    # BEN's contacts: salt bridge + H-bond to Asp189, a hydrophobic contact, a
    # water bridge -- covers a coloured connector, a no-line hydrophobic residue
    # and the environment wash in one fixture.
    types_present = {x.interaction_type for x in result.interactions}
    assert types_present & {"Anionic", "Cationic"}, ("no salt bridge", types_present)
    assert "Hydrophobic" in types_present, ("no hydrophobic contact", types_present)

    int_labels = {f"{x.prot_resname}{x.prot_label or x.prot_resid}" for x in result.interactions}
    # Asp189 is reported as label "189" even though psfgen renumbers it to 191
    assert "ASP189" in int_labels, int_labels
    # the diagram shows the whole pocket, not just the interacting residues
    assert result.pocket_residues and len(result.pocket_residues) > len(int_labels)
    pocket_only = {f"{p.resname}{p.label or p.resid}" for p in result.pocket_residues} - int_labels

    assert residue_class("ASP") == "acidic" and residue_class("LEU") == "hydrophobic"

    for dark in (False, True):
        svg = build_interaction_diagram_svg(result, dark=dark)
        assert isinstance(svg, str) and svg, ("empty SVG", dark)
        assert svg.isascii(), "SVG must be ASCII-only (entities for non-ASCII glyphs)"

        root = ET.fromstring(svg.encode("utf-8"))
        assert root.tag == f"{{{SVG_NS}}}svg" and "viewBox" in root.attrib

        bg = "#1e1e1e" if dark else "#ffffff"
        assert f'fill="{bg}"' in svg, ("background", dark)
        assert svg.count("<path") > 3, "expected the 2D ligand structure drawn"

        # the hydrophobic environment wash
        assert "radialGradient" in svg and 'fill="url(#env-hydro)"' in svg, "no env wash"

        # nodes for interacting residues AND for at least some pocket-only ones
        for lab in int_labels:
            assert f">{lab}<" in svg, (lab, dark, "interacting residue node missing")
        assert any(f">{lab}<" in svg for lab in pocket_only), "no pocket-only residue drawn"
        # pocket-only nodes carry a dashed border + a legend row for it
        assert 'stroke-dasharray="2,2"' in svg and ">Nearby, no direct interaction<" in svg

        # directional interactions get a coloured connector; the H-bond distance
        # label uses the Angstrom entity (never a raw non-ASCII byte)
        assert (interaction_color("Anionic", dark=dark) in svg
                or interaction_color("Cationic", dark=dark) in svg), "no salt-bridge connector"
        assert "&#197;" in svg, "expected an Angstrom entity on a distance label"

        # legend
        assert ">Binding site<" in svg
        assert ">Salt bridge<" in svg and ">Hydrophobic environment<" in svg
        assert "binding-site residue" in svg   # the title

        assert build_interaction_diagram_svg(result, dark=dark) == svg, ("not deterministic", dark)

    # nothing to draw -> None, never a raise
    assert build_interaction_diagram_svg(None) is None
    assert build_interaction_diagram_svg(INT.InteractionResult(False, resname="BEN")) is None
    empty = INT.InteractionResult(True, resname="BEN", interactions=[], lig_mol=result.lig_mol)
    assert build_interaction_diagram_svg(empty) is None

    print(f"INTERACTION DIAGRAM OK ({len(result.interactions)} interactions, "
          f"{len(result.pocket_residues)} pocket residues, both themes, ascii, deterministic)")


if __name__ == "__main__":
    main()
