"""What the deposited file says that the coordinates cannot tell you.

:mod:`prothub.core.pdb_header` reads the header; this turns it into findings.
Every check is cross-checked against the structure actually loaded, so a
finding only appears while it is still true -- a ligand the entry reports as
incomplete matters only if that ligand is still present, and says nothing
once it has been stripped.

The findings worth surfacing share a property: being wrong about them
produces a structure that looks entirely reasonable. An incomplete ligand
loads, builds and docks exactly like a complete one; a sugar with inverted
chirality is a valid molecule. Nothing downstream detects either, which is
why the file's own account of itself is worth reading.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Tuple

from . import pdb_header
from .pdb_header import Header, ResidueRef

# Ordered worst first, which is also the order a report should read in.
SEVERITIES = ("error", "warning", "info")

# Metals the cross-check compares, which must be exactly the set the detector
# looks for. prothub.core.metals deliberately excludes the alkali ions -- sodium
# and potassium are usually bulk and carry no patchable coordination chemistry
# -- so including them here would report every declared sodium contact as a
# disagreement. That was 33 of 44 findings across the panel: noise that teaches
# the reader to ignore the check rather than telling them anything.
def _detected_metals() -> frozenset:
    try:
        from .metals import COORDINATING_METALS
        return frozenset(COORDINATING_METALS)
    except Exception:
        return frozenset()


# Standard amino acids, for filtering the formal-charge column: it is
# dominated by refinement software auto-filling the ordinary ionisable
# sidechain charge on these residues, not a meaningful per-structure
# declaration (see _formal_charge_findings).
_STANDARD_RESNAMES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
})


@dataclass(frozen=True)
class Finding:
    severity: str
    category: str
    message: str
    residues: Tuple[ResidueRef, ...] = ()

    def describe(self) -> str:
        return self.message


def _present_residues(universe) -> dict:
    """``{(chain, resid, icode): resname}`` for what is actually loaded.

    Keyed on the deposited numbering where a structure carries it (see
    :mod:`prothub.core.labels`), because that is what the header's numbers mean
    -- a psfgen-renumbered structure would otherwise fail to match its own
    header.
    """
    out = {}
    for res in universe.residues:
        try:
            number = int(res.resnum)
        except Exception:
            number = int(res.resid)
        try:
            icode = str(res.icode).strip()
        except Exception:
            icode = ""
        chains = getattr(res.atoms, "chainIDs", None)
        chain = str(chains[0]).strip() if chains is not None and len(chains) else ""
        out[(chain, number, icode)] = str(res.resname).strip().upper()
        out[("", number, icode)] = str(res.resname).strip().upper()
    return out


def _still_present(ref: ResidueRef, present: dict) -> bool:
    """Whether the header's residue is in the loaded structure.

    Matched without the chain as a fallback: psfgen's output does not preserve
    the chain column, so requiring it would silently drop every finding for a
    structure that has been through a PSF build.
    """
    for key in ((ref.chain, ref.resid, ref.icode), ("", ref.resid, ref.icode)):
        name = present.get(key)
        if name is not None and (not ref.resname or name == ref.resname):
            return True
    return False


def _caveat_findings(header: Header) -> List[Finding]:
    """CAVEAT -- the depositors' own statement that something in the entry is
    wrong, most often inverted chirality on a sugar. Nothing derived from the
    coordinates can find this, and the molecule is chemically valid either
    way, so it is reported verbatim rather than interpreted."""
    return [Finding("error", "caveat", f"The entry declares an error: {text}")
            for text in header.caveats]


def _incomplete_ligand_findings(header: Header, present: dict) -> List[Finding]:
    """REMARK 610 -- non-polymer residues modelled with atoms missing.

    The commonest silent defect in a prepared receptor: a truncated ligand or
    cofactor builds and docks like a whole one, and no geometric check flags
    it, because what is there is perfectly reasonable -- there is simply less
    of it than the chemistry says.
    """
    out = []
    for ref in header.incomplete_het:
        if not _still_present(ref, present):
            continue
        out.append(Finding(
            "error", "incomplete_ligand",
            f"{ref.describe()} is modelled with atoms missing (REMARK 610). "
            "It will build and dock as though complete.",
            (ref,)))
    return out


def _deposited_resid(universe, atom_index: int, fallback: int) -> int:
    """The residue's deposited number for atom ``atom_index``, if restored.

    psfgen renumbers any residue after an insertion code, so the geometric
    detectors (which read straight off the live topology) report psfgen's
    renumbered scheme, not the deposited one the PDB header's SSBOND/LINK
    records use -- comparing the two directly would flag every disulfide
    downstream of an insertion code as a mismatch. main_window._on_generate_psf
    already writes the deposited number back onto the live universe as
    `resnum` (prothub.core.labels.apply_original_numbering); this just reads it
    back. Falls back to the detector's own reported number when nothing was
    restored (pre-PSF, or a structure with no insertion codes) -- resnum then
    equals resid by MDAnalysis's own default, so this is always safe to call.
    """
    try:
        return int(universe.atoms[atom_index].residue.resnum)
    except Exception:
        return fallback


def _pair_matches(a: ResidueRef, b: ResidueRef, chain_x: str, resid_x: int,
                   chain_y: str, resid_y: int) -> bool:
    """Does declared pair (a, b) match a geometrically-found pair (x, y)?

    Exact (chain, resid) match when the found side's chain is usable. A PSF's
    own coordinate file carries no chainID at all -- real segmentation moves
    to segid, and the chain column comes back empty (see
    prothub.core.labels.build_resid_map, which documents and accepts the same
    thing) -- so once every geometric detector's chain reads as "", requiring
    it to equal the declared chain letter turns every real match into two
    separate mismatches: "declared but not found" and "found but not
    declared" for what is actually the same bond. Falling back to resid-only
    matching specifically when the found side's chain is empty fixes that,
    at the same rare-collision risk build_resid_map already accepts (a
    same-numbered residue pair on a genuinely different chain). Structures
    that still carry real chainIDs (pre-PSF) are unaffected -- this fallback
    only ever triggers when the chain data plainly isn't there to compare.
    """
    if {a.resid, b.resid} != {resid_x, resid_y}:
        return False
    if not chain_x or not chain_y:
        return True
    return {a.chain, b.chain} == {chain_x, chain_y}


def _disulfide_findings(header: Header, universe, present: dict) -> List[Finding]:
    """SSBOND against the geometric scan.

    ProtHub re-derives disulfides from coordinates, which is more robust than
    trusting a header -- but it means the depositors' own assignment, free and
    authoritative, goes unread. Neither replaces the other; the value is in
    saying where they disagree, since that is where geometry alone is
    ambiguous: two cysteines close but unbonded, or a bond the scan's cutoff
    just misses.
    """
    if not header.ssbonds:
        return []
    try:
        from . import disulfides
        pairs = disulfides.detect_pairs(universe)
    except Exception:
        return []
    # Same rule as every other check: a claim about residues that are no
    # longer here is not a finding about this structure. Without it, a
    # stripped or ligand-only selection reports every disulfide in the entry
    # as missing.
    declared = [(a, b) for a, b in header.ssbonds
                if _still_present(a, present) and _still_present(b, present)]
    # Translate each geometrically-found pair's resid to the deposited
    # number once, up front -- everything below compares/displays in
    # deposited numbering, matching what the header (and the user) uses.
    found = [(_deposited_resid(universe, d.index_a, d.resid_a), d.chain_a,
              _deposited_resid(universe, d.index_b, d.resid_b), d.chain_b)
             for d in pairs]
    out = []
    for a, b in declared:
        if not any(_pair_matches(a, b, chain_x, resid_x, chain_y, resid_y)
                    for resid_x, chain_x, resid_y, chain_y in found):
            out.append(Finding(
                "warning", "disulfide_mismatch",
                f"The entry declares a disulfide {a.describe()} – {b.describe()} "
                "that the geometric scan does not find.", (a, b)))
    for resid_x, chain_x, resid_y, chain_y in found:
        if chain_x == chain_y and resid_x == resid_y:
            continue          # a bond to itself: nothing meaningful to report
        if not any(_pair_matches(a, b, chain_x, resid_x, chain_y, resid_y)
                    for a, b in declared):
            out.append(Finding(
                "warning", "disulfide_mismatch",
                f"A disulfide was found between {resid_x} (chain {chain_x or '?'}) and "
                f"{resid_y} (chain {chain_y or '?'}) that the entry does not declare."))
    return out


def _metal_link_findings(header: Header, universe) -> List[Finding]:
    """Metal contacts declared by LINK against the geometric metal scan.

    Same argument as the disulfides: the entry states which donor coordinates
    which metal, and ProtHub works it out from distances instead. A contact the
    entry declares and the scan misses is a coordination site that will be
    built as though it were not one.
    """
    covered = _detected_metals()
    metal_links = [(a, b) for a, b, _n1, _n2 in header.links
                   if a.resname in covered or b.resname in covered]
    if not metal_links:
        return []
    try:
        from . import metals
        sites = metals.detect_sites(universe)
    except Exception:
        return []
    # See _pair_matches/_deposited_resid: the live universe's chain comes
    # back empty and its resid comes back psfgen-renumbered once a real PSF
    # is loaded, so both need translating/relaxing before comparing against
    # the header's declared (chain, deposited-resid) pair.
    coordinated = []
    for site in sites:
        for ligand in getattr(site, "ligands", []):
            coordinated.append((
                str(site.chain).strip(), _deposited_resid(universe, site.index, int(site.resid)),
                str(ligand.chain).strip(), _deposited_resid(universe, ligand.index, int(ligand.resid))))
    out = []
    for a, b in metal_links:
        if not any(_pair_matches(a, b, chain_x, resid_x, chain_y, resid_y)
                    for chain_x, resid_x, chain_y, resid_y in coordinated):
            out.append(Finding(
                "warning", "metal_mismatch",
                f"The entry declares a metal contact {a.describe()} – "
                f"{b.describe()} that the coordination scan does not report.",
                (a, b)))
    return out


def _cis_peptide_findings(header: Header, universe) -> List[Finding]:
    """CISPEP against the current geometry.

    A cis peptide bond is rare, deliberate and structurally consequential, and
    it is exactly what a rebuild silently loses: PDBFixer and psfgen both
    rebuild from ideal geometry, which is trans. Reporting the ones that have
    flipped catches a change nothing else would surface.
    """
    if not header.cispeps:
        return []
    import numpy as np

    out = []
    for a, b in header.cispeps:
        omega = _omega(universe, a, b)
        if omega is None or abs(omega) < 90.0:
            continue                       # still cis, or not measurable
        out.append(Finding(
            "warning", "cis_peptide",
            f"The entry declares a cis peptide bond {a.describe()} – "
            f"{b.describe()}, but it is trans here ({omega:.0f} degrees). A "
            "rebuild restores ideal, trans geometry.", (a, b)))
    return out


def _omega(universe, a: ResidueRef, b: ResidueRef) -> Optional[float]:
    """The omega dihedral CA-C-N-CA across a peptide bond, in degrees."""
    import numpy as np

    def atom(ref: ResidueRef, name: str):
        # Scoped to the chain: a residue number alone matches every copy in a
        # homodimer, so measuring without it reads one chain's geometry while
        # reporting another's, and calls cis bonds trans at random.
        query = f"resid {ref.resid} and name {name}"
        for scoped in ((f"{query} and chainID {ref.chain}") if ref.chain else None,
                       (f"{query} and segid {ref.chain}") if ref.chain else None,
                       query):
            if scoped is None:
                continue
            try:
                sel = universe.select_atoms(scoped)
            except Exception:
                continue
            if len(sel) == 1:
                return sel[0].position
            if len(sel) > 1 and scoped is query:
                return None      # ambiguous and unscopable -- do not guess
        return None

    points = [atom(a, "CA"), atom(a, "C"), atom(b, "N"), atom(b, "CA")]
    if any(p is None for p in points):
        return None
    p0, p1, p2, p3 = (np.asarray(p, dtype=float) for p in points)
    b0, b1, b2 = p1 - p0, p2 - p1, p3 - p2
    n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
    if not np.linalg.norm(n1) or not np.linalg.norm(n2):
        return None
    m = np.cross(n1, b1 / np.linalg.norm(b1))
    return float(np.degrees(np.arctan2(np.dot(m, n2), np.dot(n1, n2))))



def _multi_model_findings(header: Header) -> List[Finding]:
    """NUMMDL -- an NMR-style ensemble of models rather than one structure.

    Nothing in this codebase's loading path is model-aware: taking "the"
    structure from a file that actually holds several silently means taking
    whichever one MDAnalysis happens to read first, or -- worse -- merging
    every model's atoms into one universe with each atom duplicated once per
    model. Neither is a defect in the file; both are a defect in treating an
    ensemble as a single structure without noticing it is one.
    """
    if header.n_models <= 1:
        return []
    return [Finding(
        "error", "multi_model",
        f"This entry contains {header.n_models} models (NUMMDL), typically an "
        "NMR ensemble rather than one structure. Confirm which model is "
        "loaded before treating this as a single conformation.")]


def _ca_only_findings(header: Header) -> List[Finding]:
    """MDLTYP CA ATOMS ONLY -- a backbone trace with no sidechains at all.

    A structure like this cannot be protonated or built into a PSF the normal
    way; every downstream step that assumes real sidechain atoms would fail
    confusingly rather than being told the actual cause up front.
    """
    if "CA ATOMS ONLY" not in header.model_type.upper():
        return []
    return [Finding(
        "error", "ca_only",
        "This entry models alpha-carbons only (MDLTYP: CA ATOMS ONLY), with "
        "no sidechain atoms anywhere. Structure preparation needs a full "
        "all-atom model.")]


def _modified_residue_findings(header: Header, present: dict) -> List[Finding]:
    """MODRES -- a residue that is chemically not the standard one its name
    might suggest (phosphotyrosine filed as TYR, for instance). Preparation
    steps that key off the residue name alone would treat it as the unmodified
    parent, missing the modification's real parameters entirely.
    """
    out = []
    for ref in header.modified_residues:
        if not _still_present(ref, present):
            continue
        out.append(Finding(
            "warning", "modified_residue",
            f"{ref.describe()} is a modified residue (MODRES). It needs "
            "parameters for the modification, not the unmodified parent.",
            (ref,)))
    return out


def _special_position_findings(header: Header, present: dict) -> List[Finding]:
    """REMARK 375 -- an atom sitting on a crystallographic symmetry axis.

    Its modelled occupancy is a fraction of a whole atom by construction, and
    treating it as an ordinary full atom overstates how well-determined its
    position is.
    """
    out = []
    for ref in header.special_positions:
        if not _still_present(ref, present):
            continue
        out.append(Finding(
            "warning", "special_position",
            f"{ref.describe()} lies on a crystallographic special position "
            "(REMARK 375); its occupancy reflects site symmetry, not an "
            "ordinary partial occupancy.", (ref,)))
    return out


def _assembly_findings(header: Header, universe) -> List[Finding]:
    """REMARK 350 -- how many copies the biological unit needs, against how
    many chains are actually loaded.

    A BIOMT count greater than one does not by itself mean anything is
    missing: many entries already deposit every biological copy as separate
    chains in the asymmetric unit, and the extra BIOMT operations just
    document the crystallographic redundancy. Measured across the panel, 7 of
    10 structures with more than one operation already had every chain present
    -- only a count that exceeds what is actually loaded means the file
    represents less than the biological assembly.
    """
    if header.assembly_operations <= 1:
        return []
    try:
        chains = universe.atoms.chainIDs if hasattr(universe.atoms, "chainIDs") else []
        n_chains = len({str(c).strip() for c in chains if str(c).strip()}) or 1
    except Exception:
        return []
    if header.assembly_operations <= n_chains:
        return []
    return [Finding(
        "info", "assembly",
        f"The biological assembly needs {header.assembly_operations} copies "
        f"(REMARK 350) but only {n_chains} chain(s) are loaded. The docked or "
        "simulated structure represents less than the biological unit unless "
        "symmetry mates are generated separately.")]


def _missing_findings(header: Header, present: dict) -> List[Finding]:
    """REMARK 465/470 -- residues the experiment never resolved, and atoms
    missing from residues it did. Reported as one count each rather than
    per-residue: a single large complex can carry thousands of entries (a
    2912-residue disordered region is real, not a parsing artefact), and
    unlike an incomplete ligand this is the routine, expected gap that
    ProtHub's own gap-filling and sidechain rebuilding already exist to close --
    context for how much rebuilding a structure needs, not individually
    actionable defects.
    """
    out = []
    still_missing = [r for r in header.missing_residues if not _still_present(r, present)]
    if still_missing:
        out.append(Finding(
            "info", "missing",
            f"{len(still_missing)} residue(s) were not resolved by the "
            "experiment and remain absent (REMARK 465) — candidates for "
            "gap filling."))
    present_incomplete = [r for r in header.missing_atoms if _still_present(r, present)]
    if present_incomplete:
        out.append(Finding(
            "info", "missing",
            f"{len(present_incomplete)} residue(s) are modelled with one or "
            "more sidechain/backbone atoms missing (REMARK 470)."))
    return out


def _distant_solvent_findings(header: Header, present: dict) -> List[Finding]:
    """REMARK 525 -- water more than 5 A from any polymer chain. Rare enough
    in practice (3 entries across the whole panel surveyed) to report
    individually rather than as a count."""
    out = []
    for ref in header.distant_solvent:
        if not _still_present(ref, present):
            continue
        out.append(Finding(
            "info", "distant_solvent",
            f"{ref.describe()} sits more than 5 Å from any polymer chain "
            "(REMARK 525) — likely bulk solvent rather than a structural "
            "water.", (ref,)))
    return out


def _crystallisation_findings(header: Header) -> List[Finding]:
    """REMARK 280 -- the crystallisation conditions, verbatim.

    Informs a judgement call this module deliberately does not make on its
    own: telling a catalytic ion from a crystallisation additive. A buffer
    that names cadmium acetate makes a modelled Cd(2+) an additive with real
    confidence, in a way distance-from-ligand alone cannot.
    """
    if not header.crystallisation:
        return []
    text = header.crystallisation
    if len(text) > 300:
        text = text[:297] + "..."
    return [Finding(
        "info", "crystallisation",
        f"Crystallisation conditions (REMARK 280): {text}")]


def _formal_charge_findings(header: Header, universe, present: dict) -> List[Finding]:
    """The PDB's formal-charge column (79-80), filtered to non-polymer,
    non-water residues.

    Standard amino acids dominate this column in practice -- 1834 of 1860
    charge entries measured across the panel were ASP/ARG/GLU/LYS, which is
    refinement software auto-filling the standard ionisable sidechain charge
    rather than a meaningful declaration, and reporting those would be exactly
    the kind of noise that taught nothing (see the metal cross-check's alkali
    mistake). What is left after filtering -- a charged lipid headgroup, a
    ligand, a bare ion -- is the genuinely informative remainder.
    """
    seen = set()
    out = []
    for ref, atom_name, charge in header.formal_charges:
        if ref.resname in _STANDARD_RESNAMES:
            continue
        if not _still_present(ref, present):
            continue
        key = ref.key
        if key in seen:
            continue
        seen.add(key)
        sign = "+" if charge > 0 else ""
        out.append(Finding(
            "info", "formal_charge",
            f"{ref.describe()} carries a declared formal charge "
            f"({sign}{charge} on {atom_name})."))
    return out


def _glycosylation_findings(header: Header, present: dict) -> List[Finding]:
    """LINK records bonding an asparagine to N-acetylglucosamine -- N-linked
    glycosylation. Reported as one count: real and common in membrane
    receptors, and context for what the structure is rather than a defect."""
    sites = set()
    for a, b, _n1, _n2 in header.links:
        asn, nag = (a, b) if a.resname == "ASN" else (b, a) if b.resname == "ASN" else (None, None)
        if asn is None or nag.resname != "NAG":
            continue
        if _still_present(asn, present) and _still_present(nag, present):
            sites.add(asn.key)
    if not sites:
        return []
    return [Finding(
        "info", "glycosylation",
        f"{len(sites)} N-linked glycosylation site(s) (Asn-NAG, via LINK).")]


def _altloc_findings(universe) -> List[Finding]:
    """Alternate-location conformers (:mod:`prothub.core.altlocs`) -- computed
    directly from the loaded structure, not the header, so this runs even for
    a file with no PDB header at all. Left unresolved, psfgen keeps whichever
    record it reads last (not necessarily the higher-occupancy one) and OpenMM
    stops matching the residue against its template -- worth flagging before a
    build even starts, not after it fails partway through one.
    """
    try:
        from . import altlocs
        sites = altlocs.scan(universe)
    except Exception:
        return []
    if not sites:
        return []
    residues = tuple(ResidueRef(chain=s.chain, resid=s.resid, resname=s.resname)
                     for s in sites)
    return [Finding(
        "warning", "altloc",
        f"{len(sites)} residue(s) have alternate locations (altlocs) modelled. "
        "Resolve before Generate PSF (Cleanup → Resolve altlocs…).",
        residues)]


def _insertion_code_findings(universe) -> List[Finding]:
    """Residues carrying a PDB insertion code -- computed directly from the
    loaded structure, same as altlocs above. Generate PSF already renumbers
    past these automatically (see :mod:`prothub.core.rebuild`), but nothing
    today reports their presence as a fact worth knowing going in: downstream
    numbering will not match the deposited numbering exactly.
    """
    residues = []
    for res in universe.residues:
        try:
            icode = str(res.icode).strip()
        except Exception:
            icode = ""
        if not icode:
            continue
        try:
            resid = int(res.resid)
        except Exception:
            continue
        chains = getattr(res.atoms, "chainIDs", None)
        chain = str(chains[0]).strip() if chains is not None and len(chains) else ""
        residues.append(ResidueRef(chain=chain, resid=resid, icode=icode,
                                   resname=str(res.resname).strip().upper()))
    if not residues:
        return []
    return [Finding(
        "info", "insertion_code",
        f"{len(residues)} residue(s) use PDB insertion codes. Generate PSF "
        "renumbers past these automatically; downstream numbering will not "
        "match the deposited numbering exactly.",
        tuple(residues))]


def _experiment_findings(header: Header) -> List[Finding]:
    """EXPDTA + REMARK 2 RESOLUTION -- both already parsed onto ``Header``,
    just never turned into a finding until now."""
    if not header.experiment and header.resolution is None:
        return []
    parts = []
    if header.experiment:
        parts.append(header.experiment.title())
    if header.resolution is not None:
        parts.append(f"{header.resolution:.2f} Å")
    return [Finding("info", "experiment", ", ".join(parts) + ".")]


def _entry_status_findings(header: Header) -> List[Finding]:
    """OBSLTE/SPLIT -- both already parsed onto ``Header``, just never turned
    into a finding until now. An obsolete entry has been superseded, which is
    worth knowing before basing anything on it; a split entry means this file
    alone is not the complete structure."""
    out = []
    if header.obsolete:
        out.append(Finding(
            "warning", "entry_status",
            f"This entry is obsolete, superseded by: {header.obsolete}"))
    if header.is_split:
        out.append(Finding(
            "info", "entry_status",
            "This entry's coordinates are split across multiple PDB files "
            "(SPLIT) — this file alone may not be the complete structure."))
    return out


def _deposition_findings(header: Header) -> List[Finding]:
    """HEADER's deposition date."""
    if not header.deposit_date:
        return []
    return [Finding("info", "deposition", f"Deposited {header.deposit_date}.")]


def _ligand_inventory_findings(header: Header, universe) -> List[Finding]:
    """A full inventory of non-water hetero groups (HETNAM/FORMUL), cross-
    checked against what's actually still loaded -- the fuller picture behind
    the narrower incomplete-ligand/formal-charge checks above, which only ever
    surface a flagged subset. Water is excluded: already covered by the
    separate Waters & ions review, and would otherwise dominate with noise.
    """
    het_ids = (set(header.het_names) | set(header.het_formulas)) - {"HOH"}
    if not het_ids:
        return []
    try:
        resnames = [str(r).strip().upper() for r in universe.residues.resnames]
    except Exception:
        return []
    from collections import Counter
    counts = Counter(resnames)
    out = []
    for het_id in sorted(het_ids):
        n = counts.get(het_id, 0)
        if not n:
            continue
        name = header.het_names.get(het_id, "").strip()
        formula = header.het_formulas.get(het_id, "").strip()
        desc = name if name else "no HETNAM record"
        suffix = f" — {formula}" if formula else ""
        out.append(Finding("info", "ligand", f"{het_id} ({n}×): {desc}{suffix}"))
    return out


def _sorted(findings: List[Finding]) -> List[Finding]:
    order = {s: i for i, s in enumerate(SEVERITIES)}
    findings.sort(key=lambda f: (order.get(f.severity, 99), f.category))
    return findings


def build(universe, source) -> Tuple[List[Finding], Optional[str]]:
    """Findings for ``universe``, read from ``source``'s header.

    Returns ``(findings, unavailable_reason)``. The reason is non-None when
    the header could not be read at all, and callers must show it: a report
    that renders as "no problems found" when it simply had nothing to read is
    worse than no report, because it answers a question it never asked. Note
    that ``findings`` can still be non-empty alongside a reason: altloc/
    insertion-code findings are read straight off the loaded structure, not
    the header, so they apply even when there is no header to read at all.
    """
    findings: List[Finding] = _altloc_findings(universe)
    findings += _insertion_code_findings(universe)

    if source is None:
        return _sorted(findings), ("this structure has no source file, so its "
                    "PDB header (the depositors' own notes) is unavailable")
    header = pdb_header.read(source)
    if header is None:
        return _sorted(findings), f"could not read the PDB header from {source}"
    if not any((header.caveats, header.incomplete_het, header.seqadv,
                header.dbrefs, header.ssbonds)):
        return _sorted(findings), ("this file carries no PDB header records — "
                    "mmCIF converted to PDB, or output from a preparation tool, "
                    "keeps none")

    present = _present_residues(universe)
    findings += _caveat_findings(header)
    findings += _incomplete_ligand_findings(header, present)
    findings += _multi_model_findings(header)
    findings += _ca_only_findings(header)
    findings += _disulfide_findings(header, universe, present)
    findings += _metal_link_findings(header, universe)
    findings += _cis_peptide_findings(header, universe)
    findings += _modified_residue_findings(header, present)
    findings += _special_position_findings(header, present)
    findings += _assembly_findings(header, universe)
    findings += _missing_findings(header, present)
    findings += _distant_solvent_findings(header, present)
    findings += _crystallisation_findings(header)
    findings += _formal_charge_findings(header, universe, present)
    findings += _glycosylation_findings(header, present)
    findings += _experiment_findings(header)
    findings += _entry_status_findings(header)
    findings += _deposition_findings(header)
    findings += _ligand_inventory_findings(header, universe)
    return _sorted(findings), None


def worst_severity(findings: List[Finding]) -> Optional[str]:
    for severity in SEVERITIES:
        if any(f.severity == severity for f in findings):
            return severity
    return None
