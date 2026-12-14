"""Export a ligand as MOL2 for CGenFF parameterisation.

Novel ligands (anything without CHARMM topology) are parameterised on the CGenFF
web server, which wants a MOL2 with correct connectivity, bond orders and
hydrogens. We hand one molecule (one residue) to OpenBabel, which perceives bond
orders and adds hydrogens at a chosen pH — exactly what CGenFF expects. If
OpenBabel isn't available we fall back to RDKit (bond-order perception from 3D +
AddHs) and a minimal Tripos writer, so the feature still works on RDKit-only
installs.

Qt-free and headless-testable.
"""
from __future__ import annotations

import re
import subprocess
import tempfile
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

import MDAnalysis as mda
from MDAnalysis.core.topologyattrs import Elements

from .bonds import guess_elements

# CGenFF candidates: not polymer, not solvent, not a simple ion. Uses the custom
# ``ligands`` keyword (registered on ``import prothub``); falls back to an explicit
# expression if selection parsing ever fails.
_LIGAND_SEL = "ligands"
_LIGAND_FALLBACK = ("not protein and not nucleic and not resname "
                    "HOH WAT TIP3 TIP4 SOL SOD CLA POT CAL MG ZN2 CES")

try:  # optional, only for the fallback writer
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    HAVE_RDKIT = True
except Exception:  # pragma: no cover
    HAVE_RDKIT = False


@dataclass
class LigandGroup:
    resname: str
    n_atoms: int          # atoms per molecule (first instance)
    n_copies: int
    has_hydrogens: bool


@dataclass
class Mol2Result:
    ok: bool
    path: Optional[Path] = None
    resname: str = ""
    n_atoms: int = 0
    net_charge: Optional[int] = None
    tool: str = ""
    note: str = ""
    error: str = ""


def find_obabel() -> Optional[str]:
    from .toolfind import find_binary
    return find_binary("obabel")


def have_backend() -> bool:
    return find_obabel() is not None or HAVE_RDKIT


def ligand_groups(universe) -> List[LigandGroup]:
    """Distinct non-polymer/solvent/ion residues in the structure (CGenFF targets)."""
    try:
        sel = universe.select_atoms(_LIGAND_SEL)
    except Exception:
        sel = universe.select_atoms(_LIGAND_FALLBACK)
    out: List[LigandGroup] = []
    for rn in sorted(set(str(r) for r in sel.resnames)):
        residues = sel.select_atoms(f"resname {rn}").residues
        if not len(residues):
            continue
        first = residues[0].atoms
        els = guess_elements(mda.Merge(first))
        out.append(LigandGroup(rn, first.n_atoms, len(residues),
                               any(e == "H" for e in els)))
    return out


def export_mol2(universe, resname: str, path, pH: float = 7.0,
                add_h: Optional[bool] = None) -> Mol2Result:
    """Write a single ``resname`` molecule (its first instance) to MOL2.

    ``add_h`` defaults to adding hydrogens only when the ligand has none.
    """
    path = Path(path)
    sel = universe.select_atoms(f"resname {resname}")
    if sel.n_atoms == 0:
        return Mol2Result(False, resname=resname, error=f"no residue named {resname}")
    ag = sel.residues[0].atoms                       # one molecule
    sub = mda.Merge(ag)
    els = guess_elements(sub)
    sub.add_TopologyAttr(Elements(els))
    has_h = any(e == "H" for e in els)
    do_h = (not has_h) if add_h is None else bool(add_h)

    with tempfile.TemporaryDirectory() as tmp:
        pdb = Path(tmp) / "lig.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sub.atoms.write(str(pdb))

        obabel = find_obabel()
        if obabel:
            res = _via_obabel(obabel, pdb, path, resname, pH, do_h)
            if res.ok or not HAVE_RDKIT:
                return res
        if HAVE_RDKIT:
            return _via_rdkit(sub, els, resname, path, pH, do_h)
        return Mol2Result(False, resname=resname,
                          error="Need OpenBabel (obabel) or RDKit to write MOL2.")


# ---------------------------------------------------------------------------
# backends
# ---------------------------------------------------------------------------
def _via_obabel(obabel, pdb: Path, path: Path, resname, pH, do_h) -> Mol2Result:
    path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [obabel, str(pdb), "-O", str(path), "--title", resname]
    if do_h:
        cmd += ["-p", f"{pH:g}"]        # add hydrogens for this pH
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    except Exception as exc:
        return Mol2Result(False, resname=resname, error=f"obabel failed: {exc}")
    log = proc.stdout + proc.stderr
    if not path.exists() or "0 molecules converted" in log:
        return Mol2Result(False, resname=resname, error="obabel produced no MOL2:\n" + log[:300])
    _dedupe_atom_names(path)
    n, charge = _mol2_summary(path)
    note = f"added H at pH {pH:g}" if do_h else "kept existing hydrogens"
    return Mol2Result(True, path, resname, n, charge, "openbabel", note)


def infer_net_charge(mol: "Chem.Mol"):
    """Try candidate net charges ``(0, 1, -1, 2, -2)`` in that order,
    returning ``(charge, mol_with_bonds)`` for the first one that lets
    RDKit's ``rdDetermineBonds`` perceive valid bond orders from ``mol``'s
    bare 3D coordinates (no bonds/charges assumed yet) -- or ``None`` if
    none of them work (the geometry itself may be wrong, or the real
    charge lies outside this range). Shared by every RDKit-based bond-order
    fallback in ProtHub (:func:`_via_rdkit` here,
    :func:`prothub.core.docking._ligand_mol_via_rdkit`,
    :mod:`prothub.builds.amberff.ligand`) so the same probe exists in exactly one
    place.
    """
    for charge in (0, 1, -1, 2, -2):
        m = Chem.Mol(mol)
        try:
            rdDetermineBonds.DetermineBonds(m, charge=charge)
            Chem.SanitizeMol(m)
            return charge, m
        except Exception:
            continue
    return None


def _via_rdkit(sub, els, resname, path: Path, pH, do_h) -> Mol2Result:
    """Fallback when OpenBabel is absent. Full bond-order perception needs a
    complete molecule; crystal ligands often lack the hydrogens that pin down a
    terminal heteroatom's valence, so we degrade gracefully: try full perception,
    else keep connectivity with best-effort orders and flag it."""
    pos = sub.atoms.positions
    xyz = [f"{len(els)}", resname]
    for e, (x, y, z) in zip(els, pos):
        xyz.append(f"{e} {x:.4f} {y:.4f} {z:.4f}")
    mol = Chem.MolFromXYZBlock("\n".join(xyz) + "\n")
    if mol is None:
        return Mol2Result(False, resname=resname, error="RDKit could not read coordinates.")

    charge, note, full = None, "", False
    inferred = infer_net_charge(mol)
    if inferred is not None:
        charge, mol = inferred
        full = True
    if full and do_h:
        mol = Chem.AddHs(mol, addCoords=True)
        note = f"added H (perceived net charge {charge:+d})"
    elif full:
        note = f"kept existing hydrogens (net charge {charge:+d})"
    else:                                 # degrade: connectivity only
        try:
            rdDetermineBonds.DetermineConnectivity(mol)
            Chem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
        except Exception as exc:
            return Mol2Result(False, resname=resname,
                              error=f"RDKit could not perceive connectivity: {exc}")
        note = ("bond orders/H NOT perceived — single bonds only; complete the "
                "molecule (add H, fix bond orders) before CGenFF")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(_rdkit_to_mol2(mol, resname))
    return Mol2Result(True, path, resname, mol.GetNumAtoms(), charge, "rdkit", note)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
_ATOM_NAME_RE = re.compile(r"^([A-Za-z]+)(\d*)$")


def _dedupe_atom_names(path: Path) -> None:
    """Renumber duplicate atom names in a Tripos MOL2's @<TRIPOS>ATOM block.

    OpenBabel's hydrogen-addition (``-p``) writes every newly added H atom
    with the bare element symbol "H" as its name, not numbered — so any
    ligand without explicit hydrogens in the input (crystal structures
    almost never have them, which is exactly when this pH-driven addition
    kicks in) ends up with many atoms all literally named "H". Tripos MOL2
    atom names are expected to be unique per molecule; CGenFF's own
    uploader keys atoms by name and breaks on the collision.
    """
    lines = path.read_text().splitlines()
    start = end = None
    for i, line in enumerate(lines):
        if line.strip() == "@<TRIPOS>ATOM":
            start = i + 1
        elif start is not None and line.startswith("@<TRIPOS>"):
            end = i
            break
    if start is None:
        return
    if end is None:
        end = len(lines)

    idxs = [i for i in range(start, end) if lines[i].strip()]
    rows = [lines[i].split() for i in idxs]
    names = [r[1] for r in rows]
    counts: dict = {}
    for name in names:
        counts[name] = counts.get(name, 0) + 1
    dupes = {name for name, n in counts.items() if n > 1}
    if not dupes:
        return  # already unique

    # numbering continues past whatever's already used by the *unique*
    # names, so renamed atoms can't collide with those
    max_suffix: dict = {}
    for name in names:
        if name in dupes:
            continue
        m = _ATOM_NAME_RE.match(name)
        if m and m.group(2):
            max_suffix[m.group(1)] = max(max_suffix.get(m.group(1), 0), int(m.group(2)))

    for row in rows:
        if row[1] in dupes:
            el = row[5].split(".")[0]
            max_suffix[el] = max_suffix.get(el, 0) + 1
            row[1] = f"{el}{max_suffix[el]}"

    for i, row in zip(idxs, rows):
        lines[i] = (f"{row[0]:>7} {row[1]:<8} {float(row[2]):>9.4f} {float(row[3]):>9.4f} "
                    f"{float(row[4]):>9.4f} {row[5]:<6} {row[6]} {row[7]:<8} {row[8]:>10}")
    path.write_text("\n".join(lines) + "\n")


def _mol2_summary(path: Path):
    """(#atoms, net formal charge) from a Tripos MOL2."""
    n, qsum = 0, 0.0
    section = ""
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("@<TRIPOS>"):
            section = line.strip()
            continue
        if section == "@<TRIPOS>ATOM" and line.strip():
            n += 1
            parts = line.split()
            if len(parts) >= 9:
                try:
                    qsum += float(parts[8])
                except ValueError:
                    pass
    return n, int(round(qsum))


_SYBYL_HYB = {}


def _sybyl(atom) -> str:
    el = atom.GetSymbol()
    if el not in ("C", "N", "O", "S", "P"):
        return el
    if atom.GetIsAromatic():
        return f"{el}.ar"
    from rdkit.Chem import HybridizationType as H
    hyb = atom.GetHybridization()
    if hyb == H.SP:
        return f"{el}.1"
    if hyb == H.SP2:
        return f"{el}.2"
    return f"{el}.3"


_BORDER = {Chem.BondType.SINGLE: "1", Chem.BondType.DOUBLE: "2",
           Chem.BondType.TRIPLE: "3", Chem.BondType.AROMATIC: "ar"} if HAVE_RDKIT else {}


def _rdkit_to_mol2(mol, resname: str) -> str:
    conf = mol.GetConformer()
    atoms = mol.GetAtoms()
    bonds = mol.GetBonds()
    lines = ["@<TRIPOS>MOLECULE", resname,
             f" {mol.GetNumAtoms()} {mol.GetNumBonds()} 0 0 0", "SMALL",
             "USER_CHARGES", "", "@<TRIPOS>ATOM"]
    counts: dict = {}
    for a in atoms:
        i = a.GetIdx()
        p = conf.GetAtomPosition(i)
        el = a.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        name = f"{el}{counts[el]}"
        lines.append(f"{i+1:>7} {name:<8} {p.x:9.4f} {p.y:9.4f} {p.z:9.4f} "
                     f"{_sybyl(a):<6} 1 {resname:<8} {a.GetFormalCharge():.4f}")
    lines.append("@<TRIPOS>BOND")
    for j, b in enumerate(bonds, start=1):
        lines.append(f"{j:>6} {b.GetBeginAtomIdx()+1:>5} {b.GetEndAtomIdx()+1:>5} "
                     f"{_BORDER.get(b.GetBondType(), '1'):>4}")
    return "\n".join(lines) + "\n"
