"""Make a CHARMM-format topology/parameter stream file -- a previously-unknown
ligand's CGenFF ``.str``, or ProtHub's own base water/ions stream -- usable by
the OpenMM-``ForceField``-based PSF route in :mod:`openmm_typer`. For a
ligand, this mirrors what ``psfgen`` already does automatically when a user
drops a CGenFF ``.str`` (from the CGenFF web server) into
``resources/toppar/user/``; :func:`convert_ion_parameters_to_openmm_xml`
does the same for the base ion set every metal site needs at minimum (see
its own docstring).

Two things a fresh ``.str`` file does not carry, that ``ForceField`` needs:

1. An OpenMM-XML residue/parameter definition. ParmEd converts this
   directly: ``parmed.charmm.CharmmParameterSet`` reads the ``.str`` (plus
   the base CGenFF ``.rtf``/``.prm`` files it extends) in genuine CHARMM
   format, and ``parmed.openmm.OpenMMParameterSet`` exports that as XML.
   This is a real, general ParmEd capability -- tested here against a
   ligand with no prior special-casing, not something built by hand per
   ligand.
2. A hydrogen-placement table for ``Modeller.addHydrogens()`` (see
   ``openmm_typer``'s docstring for why that's a separate registration
   step). ParmEd's XML export doesn't produce this, so it's built directly
   from the ``.str`` file's own ``ATOM``/``BOND`` lines here: any bonded
   pair where one side is an element-H atom becomes an
   ``<H name=... parent=.../>`` entry. This only needs the same "which atom
   is a hydrogen and what is it bonded to" information already in the
   stream file -- no extra data source required.

Statement parsing itself (handling CHARMM's multi-group-per-line packing,
the plural-vs-singular topology/parameter-header ambiguity, and the two
``ATOM`` line formats seen in this project's own pool) lives in
:mod:`charmm_stream`, shared with the patch applier built on top of it.
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Optional, Tuple

import parmed

from . import charmm_stream, toppar

# Converted-XML cache. Alongside toppar's own extracted-.prm cache and for the
# same reason (never write next to the source: a base stream file can live in
# VMD's read-only install tree), but in its own subdirectory since these are a
# different artifact kind derived from the same pool.
OPENMM_XML_DIR = toppar.EXTRACTED_PARAMS_DIR / "openmm"


def convert_charmm_stream_to_openmm_xml(stream_path: Path, out_xml_path: Path,
                                         base_rtf: Optional[Path] = None,
                                         base_prm: Optional[Path] = None,
                                         extra_prm_files: Tuple[Path, ...] = (),
                                         override_level: int = 1) -> None:
    """Convert a CHARMM/CGenFF ``.str`` stream file to an OpenMM ForceField
    XML, layered on the base topology/parameter files it extends.

    ``base_rtf``/``base_prm`` are optional: a self-contained stream file
    (one that declares its own ``MASS`` records, e.g. the water/ions
    stream -- single-atom residues with no shared atom types to inherit)
    converts standalone.

    Includes the *entire* base residue library in the output when a base is
    given (there is no ParmEd option to export just the new residue), so
    that case is a relatively heavy, one-time conversion per base force
    field version -- not something to redo per structure. Cache the result.

    This has a real consequence: OpenMM's own bundled ``charmm36.xml``
    already carries some CGenFF small-molecule coverage of its own (e.g.
    ``ACET``), which collides -- a hard load-time error, not a silent
    shadowing -- with the *same* residue re-declared here as part of
    pulling in the whole base library, at the *same* default override
    level (0) ``charmm36.xml`` itself uses. ``override_level`` (written
    into every ``<Residue>``/``<Patch>`` tag's ``override`` attribute,
    OpenMM's own documented mechanism for exactly this: the higher level
    wins instead of colliding) defaults to 1 so this file's definitions --
    the ones actually relevant to whatever was just imported -- take
    precedence over ``charmm36.xml``'s own generic ones, without needing
    to know in advance which residue names might overlap.
    """
    sources = [str(p) for p in (base_rtf, base_prm) if p is not None]
    sources += [str(p) for p in extra_prm_files]
    sources.append(str(stream_path))
    params = parmed.charmm.CharmmParameterSet(*sources)
    omm_params = parmed.openmm.OpenMMParameterSet.from_parameterset(params)
    omm_params.write(str(out_xml_path))
    if override_level:
        tree = ET.parse(out_xml_path)
        root = tree.getroot()
        for section in ("Residues", "Patches"):
            container = root.find(section)
            if container is None:
                continue
            tag = "Residue" if section == "Residues" else "Patch"
            for el in container.findall(tag):
                el.set("override", str(override_level))
        tree.write(out_xml_path)


def convert_ion_parameters_to_openmm_xml(out_xml_path: Path) -> Path:
    """Convert ProtHub's own base water/ions stream file (resolved the same
    way :mod:`toppar` resolves it for the VMD/psfgen path -- downloaded
    MacKerell pool preferred, VMD's bundled copy as fallback) to an OpenMM
    ForceField XML. Self-contained (declares its own MASS records), so no
    base topology is needed.

    Solves the common case: a bare metal ion (or a water/hydroxide residue)
    with no coordination bond -- CHARMM36's own nonbonded (charge + LJ)
    treatment, which is ProtHub's own default for every metal site except a
    canonical heme's axial His (see prothub.core.metals' module docstring).
    """
    stream_path = toppar._base_file("toppar_water_ions_namd.str")
    if stream_path is None:
        raise FileNotFoundError(
            "toppar_water_ions_namd.str not found in the downloaded pool or VMD's "
            "bundled topology dir -- same resolution prothub.builds.charmm.toppar uses for the "
            "VMD/psfgen path, so if that path works this shouldn't be reachable.")
    convert_charmm_stream_to_openmm_xml(stream_path, out_xml_path)
    return stream_path


def _is_stale(derived: Path, *sources: Optional[Path]) -> bool:
    """True if ``derived`` is missing or older than any of its ``sources``."""
    if not derived.exists():
        return True
    try:
        derived_mtime = derived.stat().st_mtime
        return any(s is not None and s.exists() and s.stat().st_mtime > derived_mtime
                   for s in sources)
    except OSError:
        return True


def cached_ion_xml() -> Path:
    """Get-or-build the converted ion/water parameter XML (see
    :func:`convert_ion_parameters_to_openmm_xml`), cached in
    :data:`OPENMM_XML_DIR` and rebuilt if the source stream file changes."""
    out = OPENMM_XML_DIR / "water_ions.xml"
    source = toppar._base_file("toppar_water_ions_namd.str")
    if _is_stale(out, source):
        OPENMM_XML_DIR.mkdir(parents=True, exist_ok=True)
        convert_ion_parameters_to_openmm_xml(out)
    return out


class LigandXml:
    """A converted ligand's two artifacts: the ForceField XML (residue
    template + parameters) and the hydrogen-placement definitions
    ``Modeller.addHydrogens()`` needs, plus the ``.str`` they came from."""

    def __init__(self, resname: str, stream_path: Path, ff_xml: Path, hydrogens_xml: Path):
        self.resname = resname
        self.stream_path = stream_path
        self.ff_xml = ff_xml
        self.hydrogens_xml = hydrogens_xml


def _cgenff_base() -> Tuple[Optional[Path], Optional[Path], Tuple[Path, ...]]:
    """The CGenFF base topology/parameter files a user ligand ``.str``
    extends -- the same pair :mod:`toppar` already pulls in for the psfgen
    path (see its ``select_parameters``), since a CGenFF export's own
    parameter block is routinely empty and its terms live in the base set."""
    rtf = toppar._base_file("top_all36_cgenff.rtf")
    prm = toppar._base_file("par_all36_cgenff.prm")
    increments = toppar._base_file(toppar._CGENFF_INCREMENTS)
    return rtf, prm, ((increments,) if increments else ())


def cached_ligand_xml(resname: str, stream_path: Optional[Path] = None
                      ) -> Optional[LigandXml]:
    """Get-or-build the converted OpenMM XML for one non-standard residue.

    ``stream_path`` defaults to the highest-priority pool file defining
    ``resname`` -- the same resolution :func:`toppar.files_for_residue` gives
    the psfgen path, so both PSF backends build the same molecule from the
    same import rather than each picking their own file.

    Returns ``None`` when the pool has no topology for ``resname`` at all,
    or when the CGenFF base parameter set needed to resolve its "by analogy"
    terms hasn't been downloaded -- both are caller-reportable conditions,
    not errors to raise, since the caller can name every affected residue at
    once instead of failing on the first.
    """
    if stream_path is None:
        candidates = toppar.files_for_residue(resname)
        if not candidates:
            return None
        stream_path = candidates[-1]
    stream_path = Path(stream_path)
    base_rtf, base_prm, extra_prm = _cgenff_base()
    if base_rtf is None or base_prm is None:
        return None

    stem = f"{resname.upper()}_{stream_path.stem}"
    ff_xml = OPENMM_XML_DIR / f"{stem}.xml"
    h_xml = OPENMM_XML_DIR / f"{stem}_hydrogens.xml"
    if _is_stale(ff_xml, stream_path, base_rtf, base_prm) or _is_stale(h_xml, stream_path):
        OPENMM_XML_DIR.mkdir(parents=True, exist_ok=True)
        convert_charmm_stream_to_openmm_xml(
            stream_path, ff_xml, base_rtf=base_rtf, base_prm=base_prm,
            extra_prm_files=extra_prm)
        h_xml.write_text(build_hydrogen_definitions_xml(stream_path, resname))
    return LigandXml(resname.upper(), stream_path, ff_xml, h_xml)


def cached_hydrogen_definitions(resname: str) -> Optional[Path]:
    """Get-or-build only the hydrogen-placement table for one residue.

    Separate from :func:`cached_ligand_xml` because the two answer different
    questions. ``ForceField`` knowing a residue (so it can type and charge
    it) does not mean ``Modeller`` knows how to *build* its hydrogens:
    hydrogen placement is a separate, exact-name-keyed database covering
    only standard biopolymers and water. A cofactor the base force field
    fully covers -- heme is the standard example -- therefore still needs
    this registered, or ``addHydrogens`` leaves it bare and template
    matching then fails on the residue the force field does know ("similar
    to HEME, but missing 30 hydrogen atoms").

    Returns ``None`` when the pool has no topology for ``resname``, or when
    its block declares no hydrogens to place.
    """
    candidates = toppar.files_for_residue(resname)
    if not candidates:
        return None
    stream_path = candidates[-1]
    out = OPENMM_XML_DIR / f"{resname.upper()}_{stream_path.stem}_hydrogens.xml"
    if _is_stale(out, stream_path):
        try:
            text = build_hydrogen_definitions_xml(stream_path, resname)
        except ValueError:
            return None
        OPENMM_XML_DIR.mkdir(parents=True, exist_ok=True)
        out.write_text(text)
    return out


def build_hydrogen_definitions_xml(stream_path: Path, resname: str) -> str:
    """Build a Modeller-loadable hydrogen-definitions XML for ``resname``
    from a CHARMM/CGenFF ``.str`` file's own ATOM/BOND records -- register
    it via ``openmm.app.Modeller.loadHydrogenDefinitions()`` before calling
    ``addHydrogens()`` for a structure missing this residue's hydrogens.
    """
    text = charmm_stream.extract_block(Path(stream_path).read_text(), "RESI", resname)
    is_h_by_name = charmm_stream.atom_hydrogen_flags(text)
    bonds = charmm_stream.statements(text, "BOND", 2)
    lines = ["<Residues>", f' <Residue name="{resname}">']
    for a1, a2 in bonds:
        if is_h_by_name.get(a1):
            lines.append(f'  <H name="{a1}" parent="{a2}"/>')
        elif is_h_by_name.get(a2):
            lines.append(f'  <H name="{a2}" parent="{a1}"/>')
    lines += [" </Residue>", "</Residues>"]
    return "\n".join(lines) + "\n"
