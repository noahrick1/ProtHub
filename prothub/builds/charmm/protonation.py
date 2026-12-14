"""PropKa-predicted protonation states, expressed as CHARMM patches/resnames.

CHARMM encodes protonation state structurally, not by which hydrogens happen
to be present in the input coordinates: histidine's tautomer/protonation is a
*residue identity* (HSD/HSE/HSP are three separate ``RESI`` entries — autopsf's
own aliasing already turns plain ``HIS`` into the default HSD), while Asp/Glu/
Lys protonation are ``PRES`` *patches* applied in a psfgen ``patch`` statement
(ASPP, GLUP, LSN) on top of the default (charged) residue. So PropKa's
per-residue pKa verdict has to be turned into one of these and applied at
PSF-build time — adding literal hydrogens ahead of time (as an amber/OpenMM
``addHydrogens`` pass would) has no effect on the CHARMM topology psfgen
builds, since psfgen matches atoms into whatever topology the residue *name*
selects, not the other way around.

PropKa itself only estimates whether a titratable side chain is charged or
neutral at a given pH from its overall burial/H-bond/charge environment — it
has nothing to say about *which* histidine tautomer (delta/HSD vs epsilon/
HSE) is preferred, which is a local H-bond-geometry question. So this module
only ever proposes the doubly-protonated ``HSP`` state for a clear
PropKa-charged histidine; an unflagged histidine is left as plain ``HIS``,
which autopsf's own aliasing already maps to the same CHARMM default (HSD)
used throughout the rest of the app.

A histidine that also coordinates a metal (see :mod:`prothub.core.metals`) is a
special case PropKa knows nothing about — its coordinating nitrogen must stay
deprotonated regardless of pKa, so re-check for conflicts if the same residue
is flagged both here and in Metal coordination.
"""
from __future__ import annotations

import contextlib
import io
import logging
import os
import tempfile
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

try:
    from propka.run import single as _propka_single
    HAVE_PROPKA = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_PROPKA = False

DEFAULT_PH = 7.0

# residue name -> the titratable group it belongs to
_GROUP_OF = {
    "ASP": "ASP", "ASH": "ASP", "ASPP": "ASP",
    "GLU": "GLU", "GLH": "GLU", "GLUP": "GLU",
    "LYS": "LYS", "LYN": "LYS", "LSN": "LYS",
    "HIS": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
}

# group -> the PropKa group-type string(s) its pKa is reported under. Asp and
# Glu are indistinguishable in PropKa's own `type` field (both "COO" — the
# carboxylate is titrated the same way regardless of side-chain length), so
# there's no ambiguity risk in trying it for both: which CHARMM patch results
# (ASPP vs GLUP) is decided from our own residue name, not PropKa's label.
# "ASP"/"GLU" are tried too for PropKa versions that do label them separately.
_PKA_TYPES = {
    "ASP": ("COO", "ASP"), "GLU": ("COO", "GLU"),
    "LYS": ("LYS",), "HIS": ("HIS",),
}


@dataclass
class Verdict:
    """One titratable residue's PropKa result and the CHARMM state it implies."""
    resindex: int          # universe residue index — stable within this universe
    index: int              # a representative atom index (CA), for patch targeting
    segid: str
    chain: str
    resid: int
    resname: str             # resname as loaded (ASP/GLU/LYS/HIS)
    group: str               # "ASP" | "GLU" | "LYS" | "HIS"
    pka: Optional[float]
    state: str                # "default", or the CHARMM state to apply:
                               # "ASPP" | "GLUP" | "LSN" | "HSP"
    include: bool = False      # UI-confirmable; defaults on only when state != "default"
    conflict: str = ""         # set by flag_metal_conflicts(); non-empty = also a metal ligand

    def label(self) -> str:
        p = f"pKa {self.pka:.1f}" if self.pka is not None else "pKa n/a"
        chain = f" {self.chain}" if self.chain else ""
        tag = "default (no change)" if self.state == "default" else f"→ {self.state}"
        warn = "  ⚠ metal ligand — verify" if self.conflict else ""
        return f"{self.resname} {self.resid}{chain} · {p} · {tag}{warn}"


@dataclass
class ProtonationScan:
    ok: bool
    verdicts: List[Verdict] = field(default_factory=list)
    pH: float = DEFAULT_PH
    error: str = ""

    def changed(self) -> List[Verdict]:
        return [v for v in self.verdicts if v.state != "default"]


def _state_for(group: str, pH: float, pka: Optional[float]) -> str:
    if pka is None:
        return "default"
    if group == "ASP":
        return "ASPP" if pH < pka else "default"
    if group == "GLU":
        return "GLUP" if pH < pka else "default"
    if group == "LYS":
        return "LSN" if pH > pka else "default"
    if group == "HIS":
        return "HSP" if pH < pka else "default"
    return "default"


def predict(universe, pH: float = DEFAULT_PH) -> ProtonationScan:
    """Run PropKa on the protein/nucleic part of ``universe`` at ``pH`` and
    return a verdict for every Asp/Glu/Lys/His residue. Never raises."""
    if not HAVE_PROPKA:
        return ProtonationScan(False, error="PropKa is not installed.")

    base = universe.select_atoms("protein or nucleic")
    if base.n_atoms == 0:
        return ProtonationScan(False, error="No protein/nucleic atoms to analyze.")

    fd, tmp = tempfile.mkstemp(suffix=".pdb")
    os.close(fd)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            base.write(tmp)
        logging.getLogger("propka").setLevel(logging.CRITICAL)
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
                mol = _propka_single(tmp, optargs=["--pH", str(pH)], write_pka=False)
        except Exception as exc:
            return ProtonationScan(False, error=f"PropKa failed: {exc}")
    finally:
        os.unlink(tmp)

    pka: Dict[Tuple[str, int, str], float] = {}
    for g in mol.conformations["AVR"].groups:
        val = getattr(g, "pka_value", None)
        if val is None:
            continue
        try:
            pka[(g.atom.chain_id, int(g.atom.res_num), g.type)] = float(val)
        except Exception:
            pass

    verdicts: List[Verdict] = []
    for res in base.residues:
        group = _GROUP_OF.get(str(res.resname).upper())
        if group is None:
            continue
        chain = str(res.atoms.chainIDs[0]).strip() if hasattr(res.atoms, "chainIDs") else ""
        p = next((pka[(chain, int(res.resid), t)] for t in _PKA_TYPES[group]
                  if (chain, int(res.resid), t) in pka), None)
        state = _state_for(group, pH, p)
        ca = res.atoms.select_atoms("name CA")
        rep_idx = int(ca.indices[0]) if len(ca) else int(res.atoms.indices[0])
        verdicts.append(Verdict(
            resindex=int(res.resindex), index=rep_idx,
            segid=str(getattr(res, "segid", "")).strip(), chain=chain,
            resid=int(res.resid), resname=str(res.resname).upper(), group=group,
            pka=p, state=state, include=(state != "default")))
    return ProtonationScan(True, verdicts, pH=pH)


def apply_his_states(universe, verdicts: List[Verdict]):
    """A copy of ``universe`` with every confirmed HIS→HSP verdict applied as a
    resname rewrite. Declined/default verdicts need no action: autopsf's own
    aliasing already turns any residue still named plain HIS into the default
    HSD. Returns ``universe`` unchanged (no copy) if nothing needs rewriting."""
    to_rename = {v.resindex for v in verdicts
                 if v.group == "HIS" and v.state == "HSP" and v.include}
    if not to_rename:
        return universe
    u2 = universe.copy()
    for ri in to_rename:
        u2.residues[ri].resname = "HSP"
    return u2


def flag_metal_conflicts(verdicts: List[Verdict], metal_sites) -> List[Verdict]:
    """Cross-check verdicts against confirmed metal-coordinating residues.

    A metal-coordinating Asp/Glu/His donates a specific electronic state to
    the metal — a deprotonated carboxylate lone pair (Asp/Glu), or a
    deprotonated imidazole nitrogen (His, already handled by
    :mod:`prothub.core.metals`'s own ligand-deprotonation suggestion) — that
    PropKa has no way to know about, since it only sees the isolated protein
    and nothing about the bound ion. So any non-default verdict on a residue
    that's also a confirmed metal ligand (``site.include`` and
    ``ligand.include``, i.e. what would actually become a metal patch) is
    flagged here and, the first time the conflict appears, un-confirmed by
    default — the user can still re-check it if they have reason to believe
    it's correct. ``metal_sites``: :class:`prothub.core.metals.MetalSite` list.
    Mutates ``verdicts`` in place; returns the subset newly flagged (state
    transitioning from no-conflict to conflict) this call, for messaging.
    """
    ligand_residues = {
        (str(L.chain), int(L.resid))
        for site in metal_sites if site.include
        for L in site.ligands if L.include}
    newly: List[Verdict] = []
    for v in verdicts:
        was_conflict = bool(v.conflict)
        if v.state != "default" and (v.chain, v.resid) in ligand_residues:
            v.conflict = (f"{v.resname} {v.resid} also coordinates a metal site — "
                          "PropKa doesn't know about that bond; verify before confirming.")
            if not was_conflict:
                v.include = False    # safe default, only on first detection
                newly.append(v)
        else:
            v.conflict = ""
    return newly
