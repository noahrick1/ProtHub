"""Post-process a ``pdb2gmx``-generated ``.top`` to add the confirmed metal/
heme coordination bonds ``pdb2gmx`` itself cannot build.

``pdb2gmx`` only ever builds bonds from its force field's fixed ``.rtp``
templates, or from the small, fixed-cutoff ``specbond.dat`` list (disulfides
and a handful of heme-coordination entries) -- there is no patch mechanism
analogous to psfgen's (:mod:`prothub.builds.charmm.patches`). Verified
empirically against a real myoglobin structure: the His93-NE2 to heme-Fe
distance (2.066 Å) sits just outside ``specbond.dat``'s declared 0.2 nm
cutoff for exactly that contact, so ``pdb2gmx`` silently leaves the bond out
with no warning. :mod:`prothub.core.metals` already has its own, more
careful, user-confirmed detection of these contacts (built for the CHARMM/
psfgen path); this module re-applies that same confirmed knowledge directly
to a GROMACS topology instead of trusting ``pdb2gmx``'s own geometry check.

A cofactor like a heme group is never in any ``.rtp`` residue chain, so
``pdb2gmx`` always places it in its own, separate ``moleculetype`` block (see
the real myoglobin test case: ``Protein_chain_A`` + ``Other_chain_A2``). A
bond between atoms in two different ``moleculetype`` blocks cannot live in
either block's own ``[ bonds ]`` section -- the one place GROMACS allows it
is the top-level ``[ intermolecular_interactions ]`` directive, which
addresses atoms by their *global* index across the fully assembled system
(each molecule instance's own local atom numbers, offset by the atom counts
of every molecule listed before it in ``[ molecules ]``). That directive
only gives unambiguous results when each involved moleculetype appears
exactly once in the system -- true before solvation (this is meant to run
right after ``pdb2gmx``, before ``gmx solvate``/``genion`` append water/ion
entries at the *end* of ``[ molecules ]``, which leaves earlier offsets
untouched).

Bonded parameters: CHARMM36 has no generic metal-donor bond parameters (see
``core.metals``'s module docstring) -- the one real, published exception is
a canonical heme's axial His (CHARMM's library ``PHEM`` patch), whose
Fe-NE2/ND1 bond parameter (``NR2 FE 65.000 2.2000`` -- kcal/mol/Å², Å) is
sourced directly from the vendored
``resources/toppar/charmm36/stream/prot/toppar_all36_prot_heme.str`` and
converted to GROMACS units: ``kb_gmx = kb_charmm * 4.184 * 2`` (kcal->kJ,
and CHARMM's bond energy ``Kb(b-b0)^2`` has no ``1/2`` prefactor unlike
GROMACS's ``0.5*kb*(b-b0)^2``) ``* 100`` (Å⁻²->nm⁻²); ``b0_gmx = b0_charmm *
0.1`` (Å->nm). Every other confirmed, bond-requested ligand has no known
GROMACS-side parameters either, so it is reported as a warning and left
nonbonded -- the same outcome CHARMM36 itself would give without user-
supplied parameters (``core.metals.Ligand.bond`` already defaults off for
exactly this reason).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from prothub.core.metals import CANON_HEME_RESNAMES, MetalSite

_INCLUDE_RE = re.compile(r'^\s*#include\s+"([^"]+)"', re.MULTILINE)

# (kb kJ/mol/nm^2, b0 nm) -- CHARMM36's NR2-FE bond, the only metal-donor
# contact with real published parameters (see module docstring).
_HIS_FE_BOND: Tuple[float, float] = (65.000 * 4.184 * 2 * 100, 2.2000 * 0.1)

_HIS_RESNAMES = frozenset({"HIS", "HSD", "HSE", "HSP"})
_AXIAL_HIS_ATOMS = frozenset({"NE2", "ND1"})


@dataclass
class MetalPatchResult:
    text: str                                  # the (possibly patched) .top text
    applied: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class _MolType:
    n_atoms: int
    # (local 1-based atom nr, resid, resname, atomname)
    atoms: List[Tuple[int, int, str, str]]


def _iter_sections(text: str):
    """Yield (section_name, [content_lines]) for each ``[ section ]`` block,
    in file order, with comments/#-directives/blank lines already stripped."""
    name: Optional[str] = None
    buf: List[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("["):
            if name is not None:
                yield name, buf
            name = line.strip("[] \t")
            buf = []
            continue
        if name is None or line.startswith("#"):
            continue
        content = line.split(";", 1)[0].strip()
        if content:
            buf.append(content)
    if name is not None:
        yield name, buf


def _parse_moleculetypes(text: str) -> Dict[str, _MolType]:
    """Every ``[ moleculetype ]``+``[ atoms ]`` pair defined directly in
    ``text`` (a ``[ moleculetype ]`` section is always immediately followed
    by its own ``[ atoms ]`` section in GROMACS .itp output)."""
    out: Dict[str, _MolType] = {}
    pending_name: Optional[str] = None
    for section, lines in _iter_sections(text):
        if section == "moleculetype":
            pending_name = lines[0].split()[0] if lines else None
        elif section == "atoms" and pending_name is not None:
            atoms = []
            for ln in lines:
                parts = ln.split()
                if len(parts) < 5:
                    continue
                atoms.append((int(parts[0]), int(parts[2]), parts[3], parts[4]))
            out[pending_name] = _MolType(len(atoms), atoms)
            pending_name = None
    return out


def _resolve_includes(top_path: Path, _seen: Optional[set] = None) -> Dict[str, _MolType]:
    """All moleculetypes reachable from ``top_path`` via (recursive)
    ``#include``, resolving each include relative to *its own* file's
    directory (not ``top_path``'s) -- needed since a force field's
    ``forcefield.itp`` lives in its own subdirectory and includes further
    files relative to that."""
    if _seen is None:
        _seen = set()
    resolved = top_path.resolve()
    if resolved in _seen or not resolved.exists():
        return {}
    _seen.add(resolved)
    text = resolved.read_text()
    moltypes = dict(_parse_moleculetypes(text))
    for inc in _INCLUDE_RE.findall(text):
        moltypes.update(_resolve_includes(resolved.parent / inc, _seen))
    return moltypes


def _parse_molecules_list(text: str) -> List[Tuple[str, int]]:
    for section, lines in _iter_sections(text):
        if section == "molecules":
            out = []
            for ln in lines:
                parts = ln.split()
                if len(parts) >= 2:
                    out.append((parts[0], int(parts[1])))
            return out
    return []


def _global_atom_index(top_path: Path) -> Dict[Tuple[str, int, str], List[int]]:
    """``(resname, resid, atomname) -> [global 1-based index, ...]`` across
    the whole system as ``[ molecules ]`` assembles it. A key maps to more
    than one index when it's ambiguous (e.g. two copies of the same
    moleculetype sharing a residue number) -- callers must treat that the
    same as "not found" rather than guessing."""
    moltypes = _resolve_includes(top_path)
    mol_list = _parse_molecules_list(top_path.read_text())
    index: Dict[Tuple[str, int, str], List[int]] = {}
    offset = 0
    for name, count in mol_list:
        mt = moltypes.get(name)
        if mt is None:
            # Can't account for this block's atoms -- every offset after it
            # would be wrong, so stop rather than return a map that silently
            # mis-numbers anything listed later.
            return index if offset == 0 else {}
        for _copy in range(count):
            for local_nr, resid, resname, atomname in mt.atoms:
                key = (resname.upper(), resid, atomname.upper())
                index.setdefault(key, []).append(offset + local_nr)
            offset += mt.n_atoms
    return index


def _bond_params(site: MetalSite, ligand) -> Optional[Tuple[float, float]]:
    """(kb kJ/mol/nm^2, b0 nm) for a confirmed site/ligand contact, or
    ``None`` if no real GROMACS-side parameters are known for it."""
    if (site.is_heme and site.resname.upper() in CANON_HEME_RESNAMES
            and site.element.upper() == "FE"
            and ligand.resname.upper() in _HIS_RESNAMES
            and ligand.name.upper() in _AXIAL_HIS_ATOMS):
        return _HIS_FE_BOND
    return None


def patch_metal_bonds(top_path: Path, sites: List[MetalSite]) -> MetalPatchResult:
    """Add an ``[ intermolecular_interactions ]`` bond for every confirmed,
    bond-requested metal/heme contact (``site.include``/``ligand.include``/
    ``ligand.bond`` -- the same confirmed-state fields
    :func:`prothub.builds.charmm.patches.build_patches` reads) that has a
    known GROMACS bonded parameter and can be found unambiguously in
    ``top_path``'s own atom numbering. Never raises; anything it can't
    resolve is reported in ``.warnings`` and left nonbonded. Pure function --
    does not write ``top_path``; the caller decides whether/how to persist
    the returned ``.text``.
    """
    text = top_path.read_text()
    index = _global_atom_index(top_path)
    applied: List[str] = []
    warn: List[str] = []

    if not index:
        return MetalPatchResult(text=text, warnings=[
            "could not resolve the generated .top's own molecule/atom "
            "numbering -- no metal-coordination bonds were added."])

    def _lookup(resname: str, resid: int, atomname: str) -> Optional[int]:
        idxs = index.get((resname.upper(), resid, atomname.upper()))
        return idxs[0] if idxs and len(idxs) == 1 else None

    bond_lines: List[str] = []
    for site in sites:
        if not site.include:
            continue
        bonded_ligs = [L for L in site.ligands if L.include and L.bond]
        if not bonded_ligs:
            continue
        metal_idx = _lookup(site.resname, site.resid, site.name)
        if metal_idx is None:
            warn.append(f"{site.label()}: couldn't find this metal atom "
                        "unambiguously in the generated .top -- no bond added.")
            continue
        for lig in bonded_ligs:
            params = _bond_params(site, lig)
            if params is None:
                warn.append(
                    f"{site.label()} <-> {lig.label()}: no known GROMACS bonded "
                    "parameters for this contact (only a canonical heme's axial "
                    "His has published CHARMM36 parameters) -- left nonbonded, "
                    "same as CHARMM36's own generic metal path without user-"
                    "supplied parameters.")
                continue
            donor_idx = _lookup(lig.resname, lig.resid, lig.name)
            if donor_idx is None:
                warn.append(f"{lig.label()}: couldn't find this donor atom "
                            f"unambiguously in the generated .top -- no bond "
                            f"added for {site.label()}.")
                continue
            kb, b0 = params
            bond_lines.append(f"{metal_idx:>6d} {donor_idx:>6d}   1   "
                              f"{b0:.4f}   {kb:.1f}   "
                              f"; {site.label()} <-> {lig.label()}")
            applied.append(f"{site.label()} <-> {lig.label()}: added coordination "
                           f"bond (b0={b0:.3f} nm, kb={kb:.0f} kJ/mol/nm^2, "
                           "CHARMM36 NR2-FE).")

    if not bond_lines:
        return MetalPatchResult(text=text, applied=applied, warnings=warn)

    block = ("\n[ intermolecular_interactions ]\n[ bonds ]\n"
             "; ai     aj   funct      b0        kb\n"
             + "\n".join(bond_lines) + "\n\n")
    marker = "[ system ]"
    if marker in text:
        patched = text.replace(marker, block + marker, 1)
    else:
        patched = text.rstrip() + "\n" + block
    return MetalPatchResult(text=patched, applied=applied, warnings=warn)
