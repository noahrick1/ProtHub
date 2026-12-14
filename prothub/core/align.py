"""Rigid-body superposition (Kabsch / SVD).

Fits a *mobile* selection onto a *reference* selection and returns the optimal
4x4 transform, which is applied via a normal :class:`TransformCommand` (so it is
undoable and updates the viewer by coordinates only). Two ways to establish
atom correspondence are supported:

- :func:`build_align_command` — by order: the two selections must have the
  same number of atoms, paired in ascending index order (e.g. ``name CA`` on
  two copies of the *same* structure).
- :func:`build_align_command_by_sequence` — by residue sequence: works when
  mobile and reference have different atom/residue counts (a mutant, a
  truncated construct, an insertion/deletion), the way PyMOL's ``align`` or
  Chimera's MatchMaker superpose structures that don't line up atom-for-atom.
"""
from __future__ import annotations

from typing import List, Tuple

import numpy as np


# CHARMM/AMBER protonation-state variants of the same 20 residues -- these
# must map to the same one-letter code, or a protonated His/Asp/Glu/Cys would
# be treated as a different residue and break sequence correspondence between
# e.g. a psfgen-protonated structure and a plain PDB. Public (no leading
# underscore): also the shared resname->one-letter table for anything else in
# core/ that needs it (e.g. gapfill_promod3.py's target-sequence strings),
# rather than a second copy of the same 20+ entries.
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "ASPP": "D", "ASH": "D",
    "GLUP": "E", "GLH": "E",
    "LSN": "K", "LYN": "K",
    "CYX": "C", "CYM": "C",
}

# The reverse direction, standard residues only -- not a blind invert of
# THREE_TO_ONE above, which maps several protonation-variant spellings onto
# the same letter (HSD/HSE/HSP/HID/HIE/HIP all -> "H"); inverting it
# naively would pick whichever variant happened to be inserted last. A
# reference sequence (UniProt, SEQRES) is always the plain, unprotonated
# amino acid, so this only ever needs to produce the 20 canonical names --
# used by construct.py's fusion_holes() to turn a fetched reference
# sequence's one-letter string back into resnames a gap-fill backend
# expects.
ONE_TO_THREE = {one: three for three, one in THREE_TO_ONE.items()
                if three in ("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU",
                             "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
                             "PRO", "SER", "THR", "TRP", "TYR", "VAL")}


def kabsch(mobile: np.ndarray, ref: np.ndarray) -> Tuple[np.ndarray, float]:
    """Optimal rotation+translation mapping ``mobile`` onto ``ref`` (paired rows).

    Returns (4x4 matrix, post-fit RMSD). The matrix follows the same convention
    as TransformCommand: ``new = pos @ M[:3,:3].T + M[:3,3]``.
    """
    mc = mobile.mean(axis=0)
    rc = ref.mean(axis=0)
    P = mobile - mc
    Q = ref - rc
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T  # proper rotation (no reflection)

    M = np.eye(4)
    M[:3, :3] = R
    M[:3, 3] = rc - R @ mc

    aligned = P @ R.T + rc
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - ref) ** 2, axis=1))))
    return M, rmsd


def _ordered(assembly, sel) -> Tuple[List[Tuple], np.ndarray]:
    """[(component, indices)] in assembly order + stacked coordinates."""
    targets, parts = [], []
    evaluated = sel.evaluate(assembly)
    for c in assembly.components:  # deterministic order
        idx = evaluated.get(c.name)
        if idx is not None and idx.size:
            targets.append((c, idx))
            parts.append(c.universe.atoms[idx].positions)
    coords = np.concatenate(parts, axis=0) if parts else np.empty((0, 3))
    return targets, coords


def _sequence(assembly, sel) -> Tuple[List[Tuple], str]:
    """[(component, CA atom index)] in assembly order + one-letter sequence.

    Only residues that have exactly one CA atom are included — non-protein
    residues (ligands, ions, waters) can't be given a meaningful residue-type
    letter and aren't part of what STAMP-style sequence correspondence means;
    the user selects e.g. "protein" to exclude them.
    """
    targets, letters = [], []
    evaluated = sel.evaluate(assembly)
    for c in assembly.components:  # deterministic order
        idx = evaluated.get(c.name)
        if idx is None or not idx.size:
            continue
        for res in c.universe.atoms[idx].residues:
            ca = res.atoms.select_atoms("name CA")
            if ca.n_atoms != 1:
                continue
            targets.append((c, int(ca.ix[0])))
            letters.append(THREE_TO_ONE.get(res.resname, "X"))
    return targets, "".join(letters)


def _needleman_wunsch(
    seq1: str, seq2: str, match: int = 2, mismatch: int = -1,
    gap_open: int = -10, gap_extend: int = -1,
) -> List[Tuple[int, int]]:
    """Global alignment (Gotoh's affine-gap Needleman-Wunsch) of two
    residue-letter sequences. Returns aligned (non-gap on either side) index
    pairs (i into seq1, j into seq2), in order — this is what turns
    "different atom/residue counts" into a per-residue correspondence,
    tolerating insertions, deletions and point mutations between mobile and
    reference.

    Affine gaps (steep gap-open, shallow gap-extend) matter here, not just
    for realism: a flat per-position gap penalty can score a single
    contiguous indel exactly the same as several small gaps scattered across
    a repeated stretch of sequence, and picking the wrong one of those tied
    paths produces a structurally nonsensical residue correspondence even
    though the *sequence* score is identical.
    """
    n, m = len(seq1), len(seq2)
    NEG = -(10 ** 9)
    # M: best score ending in a match/mismatch; X: ending in a gap that has
    # consumed a seq1 residue (deletion from seq2's perspective); Y: ending in
    # a gap that has consumed a seq2 residue.
    M = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    X = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    Y = np.full((n + 1, m + 1), NEG, dtype=np.int64)
    M[0, 0] = 0
    for i in range(1, n + 1):
        X[i, 0] = gap_open + (i - 1) * gap_extend
    for j in range(1, m + 1):
        Y[0, j] = gap_open + (j - 1) * gap_extend

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            M[i, j] = max(M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1]) + s
            X[i, j] = max(M[i - 1, j] + gap_open, X[i - 1, j] + gap_extend)
            Y[i, j] = max(M[i, j - 1] + gap_open, Y[i, j - 1] + gap_extend)

    mats = {"M": M, "X": X, "Y": Y}
    state = max(mats, key=lambda k: mats[k][n, m])
    i, j = n, m
    pairs = []
    while i > 0 or j > 0:
        if state == "M":
            pairs.append((i - 1, j - 1))
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            prev = {"M": M[i - 1, j - 1], "X": X[i - 1, j - 1], "Y": Y[i - 1, j - 1]}
            state = max(prev, key=prev.get)
            i, j = i - 1, j - 1
        elif state == "X":
            state = "M" if X[i, j] == M[i - 1, j] + gap_open else "X"
            i -= 1
        else:  # "Y"
            state = "M" if Y[i, j] == M[i, j - 1] + gap_open else "Y"
            j -= 1
    pairs.reverse()
    return pairs


def build_align_command_by_sequence(
    assembly,
    mobile,
    reference,
    scope: str = "structure",
    refine: bool = True,
    outlier_cutoff: float = 2.0,
    max_cycles: int = 5,
):
    """Like :func:`build_align_command`, but mobile and reference may have
    different atom/residue counts.

    Correspondence is established by sequence alignment on CA atoms (one-letter
    residue codes), then refined by iteratively dropping the worst-fitting
    residue pairs and refitting — the same outlier-rejection idea PyMOL's
    ``align`` uses — so a flexible loop or a truncated/extended terminus
    doesn't drag down the fit for the rest of the structure.

    Returns (TransformCommand, rmsd_before, rmsd_after, n_residues_used).
    Raises ValueError if fewer than 3 residues end up corresponding.
    """
    from .commands import TransformCommand

    mob_res, mob_seq = _sequence(assembly, mobile)
    ref_res, ref_seq = _sequence(assembly, reference)
    if len(mob_seq) < 3 or len(ref_seq) < 3:
        raise ValueError(
            "need at least 3 protein residues (with a CA atom) on each side")

    pairs = _needleman_wunsch(mob_seq, ref_seq)
    if len(pairs) < 3:
        raise ValueError(
            "sequence alignment found fewer than 3 corresponding residues")

    def gather(res_list, idxs):
        pts = np.empty((len(idxs), 3))
        for k, ridx in enumerate(idxs):
            c, aidx = res_list[ridx]
            pts[k] = c.universe.atoms[aidx].position
        return pts

    mob_idx = [i for i, _ in pairs]
    ref_idx = [j for _, j in pairs]
    mob_coords = gather(mob_res, mob_idx)
    ref_coords = gather(ref_res, ref_idx)

    rmsd_before = float(np.sqrt(np.mean(np.sum((mob_coords - ref_coords) ** 2, axis=1))))
    matrix, rmsd_after = kabsch(mob_coords, ref_coords)

    if refine:
        for _ in range(max_cycles):
            fitted = mob_coords @ matrix[:3, :3].T + matrix[:3, 3]
            dist = np.sqrt(np.sum((fitted - ref_coords) ** 2, axis=1))
            keep = dist <= outlier_cutoff
            if keep.all() or keep.sum() < 3:
                break
            mob_coords, ref_coords = mob_coords[keep], ref_coords[keep]
            matrix, rmsd_after = kabsch(mob_coords, ref_coords)
        n_used = int(mob_coords.shape[0])
    else:
        n_used = len(mob_idx)

    if scope == "selection":
        targets, _ = _ordered(assembly, mobile)
    else:  # whole structures containing the mobile selection
        seen, comps = set(), []
        for c, _ in mob_res:
            if c.name not in seen:
                seen.add(c.name)
                comps.append(c)
        targets = [(c, np.arange(c.n_atoms)) for c in comps]

    cmd = TransformCommand(
        targets, matrix,
        f"Align '{mobile.name}' → '{reference.name}' (sequence, {n_used} residues)")
    return cmd, rmsd_before, rmsd_after, n_used


def build_align_command(assembly, mobile, reference, scope: str = "structure"):
    """Return (TransformCommand, rmsd_before, rmsd_after).

    scope: "structure" moves the whole component(s) the mobile selection lives in
           (superpose entire structure); "selection" moves only the mobile atoms.
    Raises ValueError if the selections can't be paired.
    """
    from .commands import TransformCommand

    mob_targets, mob_coords = _ordered(assembly, mobile)
    _, ref_coords = _ordered(assembly, reference)
    n = mob_coords.shape[0]
    if n != ref_coords.shape[0]:
        raise ValueError(
            f"mobile has {n} atoms, reference has {ref_coords.shape[0]} — "
            "they must match (pick equivalent atoms, e.g. 'name CA')")
    if n < 3:
        raise ValueError("need at least 3 atoms to superpose")

    matrix, rmsd_after = kabsch(mob_coords, ref_coords)
    rmsd_before = float(np.sqrt(np.mean(np.sum((mob_coords - ref_coords) ** 2, axis=1))))

    if scope == "selection":
        targets = mob_targets
    else:  # whole structures containing the mobile selection
        seen, comps = set(), []
        for c, _ in mob_targets:
            if c.name not in seen:
                seen.add(c.name)
                comps.append(c)
        targets = [(c, np.arange(c.n_atoms)) for c in comps]

    cmd = TransformCommand(targets, matrix, f"Align '{mobile.name}' → '{reference.name}'")
    return cmd, rmsd_before, rmsd_after
