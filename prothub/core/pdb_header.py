"""What a deposited PDB says about itself, beyond the coordinates.

A PDB entry carries the depositors' own account of the structure: which
residues are artificial, which ligands are incomplete, which errors they know
about, what the biological unit is, what the crystallisation buffer held. Most
of it states things the coordinates cannot recover -- an incomplete ligand
loads, builds and docks exactly like a complete one -- so discarding it means
being wrong in a way nothing downstream can detect.

This parses the header once into one object; :mod:`prothub.core.structure_report`
turns that into findings, cross-checked against the structure actually loaded.

The header only exists on the *original* file: :func:`prothub.core.io_pdb.clean_pdb`
strips it and MDAnalysis retains none of it, so this reads from
``Component.source``, the same convention :mod:`prothub.core.mutations` and
:mod:`prothub.core.rebuild` already follow.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple


@dataclass(frozen=True)
class ResidueRef:
    """One residue as the header names it. ``resname`` may be blank where the
    record does not carry it."""

    chain: str
    resid: int
    icode: str = ""
    resname: str = ""

    @property
    def key(self) -> Tuple[str, int, str]:
        return (self.chain, self.resid, self.icode)

    def describe(self) -> str:
        name = f"{self.resname} " if self.resname else ""
        return f"{name}{self.resid}{self.icode} (chain {self.chain or '?'})".strip()


@dataclass(frozen=True)
class SeqAdv:
    """A SEQADV row: how this entry's sequence differs from its database
    reference, and why. ``conflict`` is the depositors' own words --
    "EXPRESSION TAG", "CLONING ARTIFACT", "ENGINEERED MUTATION", "CONFLICT"."""

    chain: str
    resid: int
    resname: str
    db_resname: str
    database: str
    db_accession: str
    conflict: str

    @property
    def is_construct(self) -> bool:
        """Artificial sequence rather than a substitution: added to express or
        crystallise the protein, not part of it."""
        text = self.conflict.upper()
        return "EXPRESSION TAG" in text or "CLONING ARTIFACT" in text


@dataclass(frozen=True)
class DbRef:
    """A DBREF row -- which stretch of chain maps to which database entry. More
    than one accession in a structure means a fusion partner or a complex.

    ``start``/``end`` are the row's *deposited* (auth) chain numbering --
    where this stretch sits in the actual PDB file. ``db_start``/``db_end``
    are that same stretch's numbering *within its own reference database
    entry* (DBREF's ``dbseqBegin``/``dbseqEnd`` columns) -- a different
    number in general, not just an offset restatement of ``start``/``end``.
    Confirmed directly on a real fusion construct (3QAK): the inserted
    T4-lysozyme stretch is numbered 1002-1161 in the file but 2-161 in its
    own UniProt entry (P00720), while the receptor's own two stretches
    either side of it happen to share auth and db numbering exactly --
    the two coincide often enough to be missed if not checked for real.
    ``None`` when the database's own numbering wasn't given (some
    databases/older depositions leave it blank)."""

    chain: str
    start: int
    end: int
    database: str
    accession: str
    entry_name: str
    db_start: Optional[int] = None
    db_end: Optional[int] = None


@dataclass(frozen=True)
class Header:
    caveats: List[str] = field(default_factory=list)
    incomplete_het: List[ResidueRef] = field(default_factory=list)   # REMARK 610
    missing_residues: List[ResidueRef] = field(default_factory=list)  # REMARK 465
    missing_atoms: List[ResidueRef] = field(default_factory=list)     # REMARK 470
    special_positions: List[ResidueRef] = field(default_factory=list)  # REMARK 375
    distant_solvent: List[ResidueRef] = field(default_factory=list)   # REMARK 525
    modified_residues: List[ResidueRef] = field(default_factory=list)  # MODRES
    seqadv: List[SeqAdv] = field(default_factory=list)
    dbrefs: List[DbRef] = field(default_factory=list)
    ssbonds: List[Tuple[ResidueRef, ResidueRef]] = field(default_factory=list)
    links: List[Tuple[ResidueRef, ResidueRef, str, str]] = field(default_factory=list)
    cispeps: List[Tuple[ResidueRef, ResidueRef]] = field(default_factory=list)
    metal_coordination: List[str] = field(default_factory=list)       # REMARK 620
    assembly_operations: int = 0                                      # REMARK 350
    crystallisation: str = ""                                         # REMARK 280
    resolution: Optional[float] = None
    experiment: str = ""
    n_models: int = 1                                                 # NUMMDL
    model_type: str = ""                                              # MDLTYP
    is_split: bool = False
    obsolete: str = ""
    deposit_date: str = ""                                            # HEADER
    het_names: Dict[str, str] = field(default_factory=dict)            # HETNAM
    het_formulas: Dict[str, str] = field(default_factory=dict)         # FORMUL
    # (residue, atom name, charge) for every ATOM/HETATM line carrying a
    # non-zero value in the formal-charge column (79-80). Read here rather
    # than left to a coordinate parser because column 79-80 is metadata, not
    # geometry -- MDAnalysis' PDB reader does not expose it at all.
    formal_charges: List[Tuple[ResidueRef, str, int]] = field(default_factory=list)

    @property
    def accessions(self) -> List[str]:
        seen = []
        for ref in self.dbrefs:
            if ref.accession and ref.accession not in seen:
                seen.append(ref.accession)
        return seen


def _int(text: str) -> Optional[int]:
    try:
        return int(text.strip())
    except (ValueError, AttributeError):
        return None


def _seq_and_icode(token: str) -> Tuple[Optional[int], str]:
    """``"221A"`` -> ``(221, "A")``. Insertion codes ride on the number in
    every residue-listing REMARK, with no column between them."""
    token = token.strip()
    if not token:
        return None, ""
    icode = ""
    if token[-1].isalpha():
        token, icode = token[:-1], token[-1]
    return _int(token), icode


def parse_seqadv_line(line: str) -> Optional[dict]:
    """One SEQADV row, by column. Shared with :mod:`prothub.core.mutations`,
    which reads the same record for engineered mutations.

    ``None`` for a row naming no residue in *this* structure -- a DELETION,
    where the construct lacks a residue its reference has, leaves the residue
    name and number blank. Nothing here can act on those: there is no residue
    to report, trim, or revert.
    """
    try:
        resname = line[12:15].strip().upper()
        chain = line[16].strip()
        seqnum = line[18:22].strip()
        if not resname or not seqnum:
            return None
        resid = int(seqnum)
        database = line[24:28].strip()
        dbacc = line[29:38].strip()
        dbres = line[39:42].strip().upper()
        conflict = line[49:].strip()
    except (ValueError, IndexError):
        return None
    return dict(chain=chain, resid=resid, resname=resname, database=database,
                dbacc=dbacc, dbres=dbres, conflict=conflict)


def _formal_charge(field_text: str) -> Optional[int]:
    """``"2+"``/``"1-"`` (the PDB's digit-then-sign order) -> a signed int.

    Wrapped in a helper because that order is easy to get backwards, and a
    silent ``ValueError`` swallowed by the caller would just mean the charge
    goes unreported rather than crashing the whole parse.
    """
    field_text = field_text.strip()
    if len(field_text) != 2 or field_text[1] not in "+-" or not field_text[0].isdigit():
        return None
    magnitude = int(field_text[0])
    return magnitude if field_text[1] == "+" else -magnitude


def _is_resname(token: str) -> bool:
    """Plausible as a residue name in a REMARK row.

    Het codes are not all alphabetic -- ``12P``, ``1PE``, ``2CV`` are ordinary
    ligand names -- so requiring letters only silently skips exactly the
    incomplete-ligand rows this exists to find. One letter somewhere is what
    separates a name from the optional leading model number.
    """
    return 1 <= len(token) <= 3 and token.isalnum() and any(c.isalpha() for c in token)


def _residue_rows(lines: List[str]) -> List[ResidueRef]:
    """Data rows of a REMARK that lists residues (465, 470, 610, 375, 525).

    They share a layout: some explanatory prose, a column-header row naming
    RES and SSEQ, then one residue per line -- optionally preceded by a model
    number, and in 470's case followed by the missing atom names. Split rather
    than sliced by column, because the leading model field is present in some
    entries and absent in others.
    """
    out: List[ResidueRef] = []
    started = False
    for line in lines:
        payload = line[10:].rstrip()
        if not payload.strip():
            continue
        upper = payload.upper()
        if "SSEQ" in upper and "RES" in upper:
            started = True                   # the column header; rows follow
            continue
        if not started:
            continue
        fields = payload.split()
        # an optional leading model number, only when something follows it
        if len(fields) > 3 and fields[0].isdigit() and len(fields[0]) <= 2:
            fields = fields[1:]
        if len(fields) < 2 or not _is_resname(fields[0]):
            continue
        resname = fields[0].upper()
        if len(fields) >= 3 and len(fields[1]) == 1 and not fields[1].isdigit():
            chain, seq_token = fields[1], fields[2]
        else:
            chain, seq_token = "", fields[1]
        resid, icode = _seq_and_icode(seq_token)
        if resid is None:
            continue
        out.append(ResidueRef(chain=chain, resid=resid, icode=icode, resname=resname))
    return out


def _ref(resname: str, chain: str, seq: str, icode: str) -> Optional[ResidueRef]:
    resid = _int(seq)
    if resid is None:
        return None
    return ResidueRef(chain=chain.strip(), resid=resid, icode=icode.strip(),
                      resname=resname.strip().upper())


def read(source) -> Optional[Header]:
    """Parse ``source``'s header. ``None`` when there is no readable file --
    which callers must report rather than treat as "nothing to say"."""
    if source is None:
        return None
    path = Path(source)
    try:
        text = path.read_text(errors="ignore")
    except Exception:
        return None

    lines = text.splitlines()
    by_remark: Dict[str, List[str]] = {}
    caveats: List[str] = []
    modres: List[ResidueRef] = []
    seqadv: List[SeqAdv] = []
    dbrefs: List[DbRef] = []
    ssbonds: List[Tuple[ResidueRef, ResidueRef]] = []
    links: List[Tuple[ResidueRef, ResidueRef, str, str]] = []
    cispeps: List[Tuple[ResidueRef, ResidueRef]] = []
    biomt1 = 0
    resolution = None
    experiment = ""
    n_models = 1
    model_type = ""
    is_split = False
    obsolete = ""
    deposit_date = ""
    het_names: Dict[str, str] = {}
    het_formulas: Dict[str, str] = {}
    formal_charges: List[Tuple[ResidueRef, str, int]] = []

    for raw in lines:
        # Padded before slicing: the format is column-addressed to 80, but
        # trailing blanks are routinely stripped by editors and by tools that
        # rewrite PDBs, and a short line would otherwise index out of range on
        # a record whose last field happens to be empty.
        line = raw.ljust(80)
        record = line[:6].strip()
        if line.startswith("REMARK"):
            number = line[7:10].strip()
            by_remark.setdefault(number, []).append(line)
            if number == "350" and "BIOMT1" in line:
                biomt1 += 1
            elif number == "2" and "RESOLUTION." in line:
                # After the keyword, never from the whole line: the first
                # float-looking token on it is the remark number itself, which
                # would report every structure as 2.0 A.
                for token in line.split("RESOLUTION.", 1)[1].split():
                    try:
                        resolution = float(token)
                    except ValueError:
                        continue
                    break
        elif record == "CAVEAT":
            body = line[11:].rstrip()
            if body.strip():
                caveats.append(body.strip())
        elif record == "MODRES":
            ref = _ref(line[12:15], line[16], line[18:22], line[22])
            if ref is not None:
                modres.append(ref)
        elif record == "SEQADV":
            parsed = parse_seqadv_line(line)
            if parsed is not None:
                seqadv.append(SeqAdv(
                    chain=parsed["chain"], resid=parsed["resid"],
                    resname=parsed["resname"], db_resname=parsed["dbres"],
                    database=parsed["database"], db_accession=parsed["dbacc"],
                    conflict=parsed["conflict"]))
        elif record == "DBREF":
            start, end = _int(line[14:18]), _int(line[20:24])
            if start is not None and end is not None:
                dbrefs.append(DbRef(chain=line[12].strip(), start=start, end=end,
                                    database=line[26:32].strip(),
                                    accession=line[33:41].strip(),
                                    entry_name=line[42:54].strip(),
                                    db_start=_int(line[55:60]),
                                    db_end=_int(line[62:67])))
        elif record == "SSBOND":
            a = _ref(line[11:14], line[15], line[17:21], line[21])
            b = _ref(line[25:28], line[29], line[31:35], line[35])
            if a is not None and b is not None:
                ssbonds.append((a, b))
        elif record == "LINK":
            a = _ref(line[17:20], line[21], line[22:26], line[26])
            b = _ref(line[47:50], line[51], line[52:56], line[56])
            if a is not None and b is not None:
                links.append((a, b, line[12:16].strip(), line[42:46].strip()))
        elif record == "CISPEP":
            a = _ref(line[11:14], line[15], line[17:21], line[21])
            b = _ref(line[25:28], line[29], line[31:35], line[35])
            if a is not None and b is not None:
                cispeps.append((a, b))
        elif record == "EXPDTA" and not experiment:
            experiment = line[6:].strip()
        elif record == "NUMMDL":
            n_models = _int(line[10:14]) or 1
        elif record == "MDLTYP" and not model_type:
            model_type = line[10:].strip()
        elif record == "SPLIT":
            is_split = True
        elif record == "OBSLTE" and not obsolete:
            obsolete = line[11:].strip()
        elif record == "HEADER" and not deposit_date:
            deposit_date = line[50:59].strip()
        elif record == "HETNAM":
            het_id = line[11:14].strip()
            if het_id:
                het_names[het_id] = het_names.get(het_id, "") + line[15:70].rstrip()
        elif record == "FORMUL":
            het_id = line[12:15].strip()
            if het_id:
                het_formulas[het_id] = het_formulas.get(het_id, "") + line[19:70].strip()
        elif record in ("ATOM", "HETATM"):
            charge_field = line[78:80].strip()
            if charge_field and charge_field not in ("0", "0+", "0-"):
                charge = _formal_charge(charge_field)
                if charge is not None:
                    ref = _ref(line[17:20], line[21], line[22:26], line[26])
                    if ref is not None:
                        formal_charges.append((ref, line[12:16].strip(), charge))

    return Header(
        caveats=caveats,
        incomplete_het=_residue_rows(by_remark.get("610", [])),
        missing_residues=_residue_rows(by_remark.get("465", [])),
        missing_atoms=_residue_rows(by_remark.get("470", [])),
        special_positions=_residue_rows(by_remark.get("375", [])),
        distant_solvent=_residue_rows(by_remark.get("525", [])),
        modified_residues=modres,
        seqadv=seqadv, dbrefs=dbrefs, ssbonds=ssbonds, links=links,
        cispeps=cispeps,
        metal_coordination=[l[10:].rstrip() for l in by_remark.get("620", [])],
        assembly_operations=biomt1,
        crystallisation=" ".join(l[10:].strip() for l in by_remark.get("280", [])).strip(),
        resolution=resolution, experiment=experiment, n_models=n_models,
        model_type=model_type, is_split=is_split, obsolete=obsolete,
        deposit_date=deposit_date, het_names=het_names, het_formulas=het_formulas,
        formal_charges=formal_charges)
