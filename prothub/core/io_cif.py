"""Clean mmCIF serialisation.

MDAnalysis has no mmCIF *writer* (and no reader -- CIF *input* is handled by
gemmi in :mod:`prothub.core.cif_convert`), so a universe is first serialised to
the same clean PDB string everything else in the app writes
(:func:`prothub.core.io_pdb.universe_to_pdb_string`, the single source of
truth) and converted to mmCIF with gemmi -- the reference implementation the
RCSB itself uses, already in the environment as a hard dependency of prolif.

Only coordinate/essential records survive ``io_pdb.clean_pdb()``, so the mmCIF
carries just the ``_atom_site`` loop plus the entity/sequence blocks gemmi
derives -- there is no deposited header metadata to reproduce, it was already
dropped on input.

Three gemmi defaults have to be overridden or the file is unreadable by the
tools it is written for (Boltz-2's template input, VMD's ``pdbx`` molfile
plugin, and therefore ProtHub's own :mod:`prothub.core.cif_convert`):

* gemmi's default write style emits no ``#`` section separators. VMD's ``pdbx``
  plugin counts atoms by reading rows after the ``_atom_site`` header *until a
  line beginning with #*; with no trailing ``#`` it reads to EOF, gets -1, and
  fails with "Could not get atom number". ``Style.Pdbx`` restores the ``#``s.
* ``assign_label_seq_id()`` needs each polymer entity's ``full_sequence``
  populated first, otherwise it leaves every ``_atom_site.label_seq_id`` as
  ``.`` -- invalid for a polymer, and a second thing VMD trips on. So the
  sequence is filled in *before* the call, not after. It is filled with the
  *gap-spanning* sequence: an unresolved internal loop (a GPCR's ICL3, a
  disordered surface loop) shows up as a jump in ``auth_seq_id``, and each
  missing position becomes an ``UNK`` in ``full_sequence`` / ``_entity_poly_seq``
  so ``label_seq_id`` counts across it the way deposited mmCIF does. This
  matters for Boltz-2: it takes the template's sequence from ``_entity_poly_seq``
  and aligns it to the query with a gap-free local aligner, so a template whose
  ``_entity_poly_seq`` silently omits ICL3 aligns only up to the loop and the
  whole intracellular half (TM6/TM7/H8 -- exactly what distinguishes an active
  from an inactive GPCR) gets no template conditioning at all.
* ``setup_entities()`` names each polymer subchain ``<chain>xp`` (e.g. ``Axp``).
  VMD maps ``label_asym_id`` straight onto the display chain, so the structure
  comes back on a mangled chain. Each subchain is collapsed back to its own
  auth chain id.
"""
from __future__ import annotations

from pathlib import Path

from prothub.core import io_pdb

# Cap the UNK run inserted for one unresolved stretch. A real disordered loop is
# tens of residues; a jump larger than this is a domain boundary, a fused
# construct, or a numbering artefact rather than missing density, and is left as
# a plain break (the alignment simply restarts after it) instead of padding
# hundreds of placeholder residues into _entity_poly_seq.
_MAX_GAP_PAD = 400


def write_cif(universe, path) -> None:
    """Write ``universe`` to an mmCIF file at ``path`` that Boltz-2, gemmi and
    VMD all read back correctly -- see the module docstring for the gemmi
    defaults this works around."""
    import gemmi

    pdb_text = io_pdb.universe_to_pdb_string(universe, conect=False)
    structure = gemmi.read_pdb_string(pdb_text)
    structure.name = Path(path).stem or "structure"   # else gemmi writes `data_string`
    structure.setup_entities()
    model = structure[0]

    # Collapse gemmi's "<chain>xp" subchains onto the auth chain id.
    subchain_remap = {}
    for chain in model:
        for residue in chain:
            subchain_remap[residue.subchain] = chain.name
            residue.subchain = chain.name
    for entity in structure.entities:
        entity.subchains = sorted({subchain_remap.get(s, s) for s in entity.subchains})

    # Fill in each polymer entity's sequence from its residues *before*
    # assign_label_seq_id(), so label_seq_id gets real numbers, not ".".
    # Span unresolved internal loops: a jump in auth_seq_id means missing
    # residues, and each one becomes an UNK so _entity_poly_seq (and the
    # label_seq_id numbering into it) matches the deposited polymer -- see the
    # module docstring for why Boltz-2 needs this. A leading offset (the chain
    # starts at residue 25, not 1) is left alone: the count of missing
    # N-terminal residues is not knowable here and a local aligner tolerates
    # the offset anyway; only *internal* gaps break it.
    for entity in structure.entities:
        if entity.entity_type == gemmi.EntityType.Polymer and entity.subchains:
            span = model.get_subchain(entity.subchains[0])
            seq: list[str] = []
            prev_num = None
            for residue in span:
                num = residue.seqid.num
                gap = num - prev_num - 1 if prev_num is not None else 0
                if 0 < gap <= _MAX_GAP_PAD:
                    seq.extend(["UNK"] * gap)
                seq.append(residue.name)
                prev_num = num
            entity.full_sequence = seq
    structure.assign_label_seq_id()

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    structure.make_mmcif_document().write_file(str(path), gemmi.cif.Style.Pdbx)
