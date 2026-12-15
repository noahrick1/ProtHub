"""Turn confirmed metal sites into psfgen patches.

Two mechanisms:

* **Generic metals** (Zn, Ca, non-standard Fe, …) get an auto-generated ``PRES``
  that simply adds the metal↔donor ``BOND`` (and ``DELETE``s the donor's proton
  when the user asked to deprotonate). psfgen's ``regenerate angles dihedrals``
  then builds the coordination angles/dihedrals around the new bonds. Builds a
  valid PSF either way, but CHARMM36 has no generic *parameters* for that bond
  (psfgen doesn't check; NAMD does, and fails at simulation time) — so
  ``prothub.core.metals.detect_sites`` defaults every ligand on this path
  unchecked, only applying a bond here for whichever ligands the user
  explicitly confirmed have matching parameters.

* **Canonical heme + His** uses CHARMM's library ``PHEM`` patch (His = residue 1,
  HEME = residue 2), which carries its own angles/dihedrals — so the builder must
  not re-autogenerate over it (``no_regenerate``). Only used when the heme residue
  is a real CHARMM ``HEME`` and the axial ligand is histidine; non-standard heme
  names (HDD/HEB/…) fall back to the generic path.

* **Protonation** (:func:`build_protonation_patches`) turns a confirmed PropKa
  verdict (:mod:`prothub.builds.charmm.protonation`) for Asp/Glu/Lys into the matching
  CHARMM library patch (ASPP/GLUP/LSN) — also a named library patch, but unlike
  PHEM it *does* need ``regenerate`` (it adds/removes an atom). Histidine's
  protonation state is a residue identity, not a patch, so it never reaches
  here — see :func:`prothub.builds.charmm.protonation.apply_his_states`.

* **Disulfides** (:func:`build_disulfide_patches`) turns a confirmed
  :class:`prothub.core.disulfides.DisulfidePair` into CHARMM's library ``DISU``
  patch (also named, also needs ``regenerate``) — the same mechanism VMD's
  ``autopsf`` already applies automatically for every Cys pair within 3.0 Å;
  see :mod:`prothub.core.disulfides` and :func:`prothub.builds.charmm.psfbuilder.generate_psf`'s
  ``manage_disulfides`` for how that automatic behavior is suppressed so the
  user's confirmed selection here is actually what takes effect.

Patches are built *before* psfgen runs, so they reference atoms only by an index
into the original universe. autopsf then aliases residue/atom names (CA→CAL,
water O→OH2, adds hydrogens) and assigns its own segids — so the concrete ``PRES``
atom names and ``patch`` segids are only known afterwards. :func:`render`
therefore takes a ``resolve(atom_index) -> (segid, resid, name)`` callback that
the builder wires to the post-autopsf structure.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional, Tuple

from ...core.disulfides import DisulfidePair
from ...core.metals import CANON_HEME_RESNAMES, MetalSite

_HIS = {"HIS", "HSD", "HSE", "HSP"}


@dataclass
class Bond:
    donor_index: int          # donor atom in the original universe
    donor_slot: int           # patch-residue slot of the donor (2..k)
    delete_h: Optional[str] = None    # CHARMM H name to delete on the donor residue


@dataclass
class PatchCall:
    """One patch. ``slots`` lists a representative atom index per patch-residue
    slot, in the order the ``patch`` statement expects them."""
    name: str
    slots: List[int]                     # slot 1..k representative atom indices
    bonds: List[Bond] = field(default_factory=list)   # empty => library patch
    named: bool = False
    no_regenerate: bool = False
    comment: str = ""


@dataclass
class PatchSet:
    calls: List[PatchCall] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)


@dataclass
class Rendered:
    pres_text: str = ""
    patch_lines: List[str] = field(default_factory=list)
    applied: List[str] = field(default_factory=list)
    unresolved: List[str] = field(default_factory=list)
    regenerate: bool = False


def build_patches(sites: List[MetalSite]) -> PatchSet:
    """Generate abstract patch specs for the user-confirmed metal sites.

    ``site.include``/``ligand.include`` gate whether a ligand is a real
    coordinating contact at all; ``ligand.bond`` (a separate question — see
    prothub.core.metals' module docstring) gates whether a patch actually gets
    built for it here. A confirmed-but-unbonded ligand contributes nothing to
    ``ps`` — it stays nonbonded in the PSF, which is the default for
    everything except a canonical heme's axial His.
    """
    ps = PatchSet()
    counter = 0
    for site in sites:
        if not site.include:
            continue
        ligs = [L for L in site.ligands if L.include]
        if not ligs:
            ps.notes.append(f"{site.label()}: no ligands selected — skipped.")
            continue

        his_ligs = [L for L in ligs if L.bond and L.resname.upper() in _HIS
                    and L.name.upper() in ("NE2", "ND1")]
        if site.is_heme and site.resname.upper() in CANON_HEME_RESNAMES and his_ligs:
            for L in his_ligs:
                ps.calls.append(PatchCall(
                    name="PHEM", slots=[L.index, site.index],   # 1=HIS, 2=HEME
                    named=True, no_regenerate=True,
                    comment=f"heme–His link ({L.resname} {L.resid})"))
            other = [L for L in ligs if L not in his_ligs and L.bond]
            if other:
                counter += 1
                ps.calls.append(_generic(f"MX{counter:02d}", site, other))
            ps.notes.append(f"{site.label()}: CHARMM PHEM heme patch "
                            f"(His must be HSD/HSE, NE2 axial).")
            continue

        bonded_ligs = [L for L in ligs if L.bond]
        if not bonded_ligs:
            ps.notes.append(f"{site.label()}: no ligands selected for bonding — skipped.")
            continue
        counter += 1
        name = f"M{site.element[:1]}{counter:02d}"[:8].upper()
        ps.calls.append(_generic(name, site, bonded_ligs))
        depro = [f"{L.resname}{L.resid}:{L.delete_atom}"
                 for L in bonded_ligs if L.deprotonate and L.delete_atom]
        note = f"{site.label()}: bond patch {name}"
        if depro:
            note += " (deprotonate " + ", ".join(depro) + ")"
        ps.notes.append(note)
    return ps


_PROTONATION_STATE_TO_PATCH = {"ASPP": "ASPP", "GLUP": "GLUP", "LSN": "LSN"}


def build_protonation_patches(verdicts) -> PatchSet:
    """Turn confirmed Asp/Glu/Lys PropKa verdicts into psfgen patches.

    ``verdicts`` are :class:`prothub.builds.charmm.protonation.Verdict` (only entries with
    ``include`` set and a non-"default" ``state`` produce a patch); HIS
    verdicts are skipped here entirely — histidine's state is applied as a
    resname rewrite before autopsf runs, not a patch (see
    :func:`prothub.builds.charmm.protonation.apply_his_states`).
    """
    ps = PatchSet()
    for v in verdicts:
        if not v.include or v.state == "default" or v.group == "HIS":
            continue
        pka_txt = f", pKa {v.pka:.1f}" if v.pka is not None else ""
        ps.calls.append(PatchCall(
            name=v.state, slots=[v.index], named=True,
            comment=f"PropKa protonation ({v.resname} {v.resid}{pka_txt})"))
        ps.notes.append(f"{v.resname} {v.resid}: patch {v.state} (PropKa)")
    return ps


def build_disulfide_patches(pairs: List[DisulfidePair]) -> PatchSet:
    """Turn confirmed disulfide pairs into psfgen ``DISU`` patches.

    ``DISU`` is a standard library ``PRES`` already in the base topology
    (``top_all36_prot.rtf``: "patch for disulfides. Patch must be 1-CYS and
    2-CYS.") — always available, same as ASPP/GLUP/LSN, so this is a named,
    2-slot patch with no auto-generated ``PRES`` text.
    """
    ps = PatchSet()
    for p in pairs:
        if not p.include:
            continue
        ps.calls.append(PatchCall(
            name="DISU", slots=[p.index_a, p.index_b], named=True,
            comment=f"disulfide (CYS {p.resid_a}-CYS {p.resid_b})"))
        ps.notes.append(f"{p.label()}: patch DISU")
    return ps


def build_glycolipid_patches(universe, sugar_resnames, real_resname=None,
                             link_cutoff: float = 1.8) -> PatchSet:
    """Link each glycosylated ceramide's sugar to its ceramide with CHARMM's
    ``CERA``/``CERB`` patch (1 = sugar, 2 = ceramide).

    A glycolipid is two CHARMM residues -- a sugar and a ``CER*`` ceramide --
    joined by a glycosidic bond that only exists through that patch. A
    structure carries the link as geometry: the sugar keeps its own ``O1`` and
    sits at bond distance from the ceramide's ``C1S``, while the ceramide has
    no ``O1`` of its own (the patch deletes it). Built without the patch, the
    two residues are independent: psfgen invents an ``O1`` and ``HO1`` on the
    ceramide and no bond joins the sugar to it.

    The anomeric configuration comes from the CHARMM sugar name (``BGAL`` is
    beta, ``AGLC`` alpha): beta sugars take ``CERB``, alpha sugars ``CERA``.
    ``real_resname(residue)`` maps a residue to its true name when the
    structure carries a stand-in; ``sugar_resnames`` is the set of CHARMM
    carbohydrate residue names."""
    import numpy as np
    from scipy.spatial import cKDTree

    ps = PatchSet()
    name_of = real_resname or (lambda r: str(r.resname).strip().upper())
    sugars = []        # (O1 atom index, residue)
    for res in universe.residues:
        nm = name_of(res)
        if nm in sugar_resnames and nm[:1] in ("A", "B"):
            o1 = [a.index for a in res.atoms if a.name == "O1"]
            if o1:
                sugars.append((o1[0], res))
    if not sugars:
        return ps
    pos = universe.atoms.positions
    tree = cKDTree(pos[[i for i, _ in sugars]])
    for res in universe.residues:
        if not name_of(res).startswith("CER"):
            continue
        names = {a.name: a.index for a in res.atoms}
        if "C1S" not in names or "O1" in names:
            continue
        d, k = tree.query(pos[names["C1S"]], k=1)
        if d > link_cutoff:
            continue
        o1_index, sugar = sugars[int(k)]
        patch = "CERB" if name_of(sugar).startswith("B") else "CERA"
        ps.calls.append(PatchCall(
            name=patch, slots=[o1_index, names["C1S"]], named=True,
            comment=f"glycolipid link {name_of(sugar)} {sugar.resid} - {name_of(res)} {res.resid}"))
        ps.notes.append(f"{name_of(sugar)} {sugar.resid} - {name_of(res)} {res.resid}: patch {patch}")
    return ps


def _generic(name: str, site: MetalSite, ligs) -> PatchCall:
    """Metal in slot 1; each distinct ligand residue gets the next slot."""
    slots = [site.index]                          # slot 1 = metal
    slot_of: dict = {}
    bonds: List[Bond] = []
    for L in ligs:
        key = (L.chain, int(L.resid))
        if key not in slot_of:
            slot_of[key] = len(slots) + 1
            slots.append(L.index)
        bonds.append(Bond(donor_index=L.index, donor_slot=slot_of[key],
                          delete_h=L.delete_atom if L.deprotonate else None))
    return PatchCall(name=name, slots=slots, bonds=bonds,
                     comment=f"{site.element} coordination")


# ---------------------------------------------------------------------------
# rendering (concrete names/segids resolved against the post-autopsf structure)
# ---------------------------------------------------------------------------
Resolver = Callable[[int], Optional[Tuple[str, int, str]]]


def render(ps: PatchSet, resolve: Resolver) -> Rendered:
    """Concretise patches against the built structure.

    ``resolve(atom_index)`` returns ``(segid, resid, atom_name)`` for the atom's
    landing spot in the autopsf output, or ``None`` if it couldn't be matched.
    """
    out = Rendered()
    pres_blocks: List[str] = []
    regen_needed = False
    for call in ps.calls:
        seg_res = [resolve(i) for i in call.slots]
        if any(r is None for r in seg_res):
            out.unresolved.append(call.name)
            continue
        targets = " ".join(f"{s}:{r}" for (s, r, _n) in seg_res)
        out.patch_lines.append(f"patch {call.name} {targets}")
        out.applied.append(f"{call.name} ({call.comment})" if call.comment else call.name)
        if not call.no_regenerate:
            regen_needed = True

        if not call.named:                         # generic → emit its PRES
            metal_name = seg_res[0][2]             # slot 1 = metal
            lines = [f"PRES {call.name}         0.00 ! auto metal coordination"]
            for b in call.bonds:
                dn = resolve(b.donor_index)
                if dn is None:
                    continue
                lines.append(f"BOND 1{metal_name:<4} {b.donor_slot}{dn[2]}")
            for b in call.bonds:
                if b.delete_h:
                    lines.append(f"DELETE ATOM {b.donor_slot}{b.delete_h}")
            pres_blocks.append("\n".join(lines) + "\n")

    out.pres_text = pres_stream("".join(pres_blocks))
    out.regenerate = bool(out.patch_lines) and regen_needed
    return out


def pres_stream(pres_block: str) -> str:
    """Wrap generated PRES definitions as a minimal psfgen-readable topology file.

    Only a version line is needed — the patches reference existing atoms by name
    (no new atom types), so no MASS records are required.
    """
    if not pres_block.strip():
        return ""
    return ("* Auto-generated metal-coordination patches (ProtHub)\n*\n"
            "36  1\n\n" + pres_block + "\nEND\n")
