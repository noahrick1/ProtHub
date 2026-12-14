"""Anisotropic Network Model (ANM) normal-mode analysis of a single structure.

Cheap collective-dynamics information with no force field, PSF, MD or membrane:
the protein is treated as a network of identical springs between nearby atoms,
and the low-frequency eigenvectors of that network's Hessian are the large-
amplitude collective motions (hinge bending, a receptor's extracellular
vestibule breathing, loop opening). Seconds per structure.

What this is used for (see :mod:`prothub.ui.controllers.normal_modes_controller`):

* **Conformer ensembles** -- perturb the structure along the lowest modes to get
  a handful of docking poses. Captures collective backbone motion only; sidechain
  rotamers and non-harmonic changes are left to flexible-sidechain docking. The
  conformers are geometry-perturbed, not energy-relaxed.
* **Structure analysis** -- a per-residue predicted mobility profile (comparable
  to crystallographic B-factors) and a residue-residue dynamic cross-correlation
  map.
* **Conformational-transition analysis** (:func:`transition_analysis`) -- given a
  second structure of the same protein in another functional state, the modes
  that overlap the inter-state Ca difference define a physical transition
  coordinate; :func:`transition_ensemble` interpolates along it.

Method: Atilgan et al., Biophys J 2001 (ANM); Tama & Sanejouand, Protein Eng
2001 (mode / conformational-change overlap coefficients). ``docs/NORMAL_MODES.md`` at
the repo root explains how the whole approach works -- the network model, the
derived quantities, the transition analysis, the design choices and the
limitations.

``numpy`` + ``scipy`` only -- Qt-free, headless-testable. The two-structure
correspondence reuses :mod:`prothub.core.align`'s Needleman-Wunsch + Kabsch.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree

from .align import THREE_TO_ONE, kabsch, _needleman_wunsch

# Contact cutoffs. The classic ANM value is 13 A (Atilgan 2001, for Ca
# networks); an all-heavy-atom network is denser so the same 13 A already
# gives a well-connected graph, and going to ProDy's 15 A roughly doubles the
# Hessian's non-zeros (and the solve time) for no qualitative change in the
# low modes. The panel exposes the cutoff for anyone who wants 15.
from prothub.core import tunables as _t  # Settings → Analysis & refinement (live: re-read per run)
_CUTOFF = {"heavy": _t.value("nma.cutoff"), "ca": _t.value("nma.cutoff")}
_MIN_NODES = 20
_N_TRIVIAL = 6                     # rigid-body modes (3 translation + 3 rotation)
_DENSE_MAX_DOF = 3000              # 3N below this -> dense eigh (robust); above -> sparse eigsh
_TRIVIAL_EIG_TOL = 1e-6


@dataclass
class NormalModeResult:
    ok: bool
    nodes: str = "heavy"                       # "heavy" | "ca"
    node_indices: np.ndarray = field(default_factory=lambda: np.array([], int))
    node_resix: np.ndarray = field(default_factory=lambda: np.array([], int))   # (n_nodes,) MDAnalysis residue.ix
    ca_node_of_atom: np.ndarray = field(default_factory=lambda: np.array([], int))  # (n_atoms,) node idx of the atom's residue Ca, or -1
    owner_node: np.ndarray = field(default_factory=lambda: np.array([], int))       # (n_atoms,) node whose displacement a non-node atom rides
    ca_node_by_resix: dict = field(default_factory=dict)                            # {residue.ix: node index of that residue's Ca}
    eigenvalues: np.ndarray = field(default_factory=lambda: np.array([]))           # (n_modes,) ascending, non-trivial
    eigenvectors: np.ndarray = field(default_factory=lambda: np.zeros((0, 0, 3)))   # (n_modes, n_nodes, 3), sign-canonicalised
    collectivity: np.ndarray = field(default_factory=lambda: np.array([]))          # (n_modes,)
    msf: np.ndarray = field(default_factory=lambda: np.array([]))                   # (n_protein_residues,) predicted fluctuation
    msf_resix: np.ndarray = field(default_factory=lambda: np.array([], int))        # residue.ix for each msf entry
    region_msf: np.ndarray = field(default_factory=lambda: np.array([]))            # (n_modes,) motion localised to the region of interest
    region_description: str = ""
    error: str = ""

    @property
    def n_modes(self) -> int:
        return len(self.eigenvalues)

    @property
    def frequencies(self) -> np.ndarray:
        """sqrt(eigenvalue) -- arbitrary units (uniform spring constant), only
        meaningful relative to one another within one calculation."""
        return np.sqrt(np.clip(self.eigenvalues, 0.0, None))


@dataclass
class TransitionResult:
    ok: bool
    n_matched: int = 0
    delta_rmsd: float = 0.0                                              # matched-Ca RMSD between the two states after fit
    overlap: np.ndarray = field(default_factory=lambda: np.array([]))    # (n_modes,) |cos(mode, transition)|
    cumulative_overlap: np.ndarray = field(default_factory=lambda: np.array([]))
    activation_modes: List[int] = field(default_factory=list)            # best-overlap first, enough for ~0.7 cumulative
    error: str = ""


# ---------------------------------------------------------------------------
# node selection
# ---------------------------------------------------------------------------

def _protein_heavy(universe):
    prot = universe.select_atoms("protein")
    if not prot.n_atoms:
        return prot
    masses = np.asarray(getattr(prot, "masses", np.zeros(prot.n_atoms)))
    if np.any(masses > 1.5):
        return prot[masses > 1.5]
    names = prot.names.astype(str)
    return prot[~np.char.startswith(np.char.upper(names), "H")]


def _select_nodes(universe, nodes: str):
    """Return an AtomGroup of the network nodes."""
    if nodes == "ca":
        return universe.select_atoms("protein and name CA")
    return _protein_heavy(universe)


def _ca_sequence(universe) -> Tuple[List[int], str]:
    """([Ca atom index, ...], one-letter sequence) over protein residues with
    exactly one Ca -- the raw material for a two-structure correspondence."""
    idx, letters = [], []
    prot = universe.select_atoms("protein")
    for res in prot.residues:
        ca = res.atoms.select_atoms("name CA")
        if ca.n_atoms == 1:
            idx.append(int(ca.ix[0]))
            letters.append(THREE_TO_ONE.get(res.resname, "X"))
    return idx, "".join(letters)


# ---------------------------------------------------------------------------
# ANM Hessian + eigendecomposition
# ---------------------------------------------------------------------------

def _anm_hessian(coords: np.ndarray, cutoff: float):
    """Sparse (3N, 3N) ANM Hessian for nodes at ``coords`` (N, 3), uniform
    spring constant 1. ``None`` if the network has no contacts."""
    n = len(coords)
    tree = cKDTree(coords)
    pairs = tree.query_pairs(cutoff, output_type="ndarray")
    if pairs.size == 0:
        return None
    a, b = pairs[:, 0], pairs[:, 1]
    d = coords[b] - coords[a]                       # (M, 3)
    r2 = np.einsum("ij,ij->i", d, d)
    r2[r2 < 1e-12] = 1e-12
    k = (d[:, :, None] * d[:, None, :]) / r2[:, None, None]   # (M, 3, 3) super-element

    span = np.arange(3)
    ra = (3 * a[:, None, None] + span[None, :, None])         # (M, 3, 1) -> broadcast
    ca_ = (3 * a[:, None, None] + span[None, None, :])
    rb = (3 * b[:, None, None] + span[None, :, None])
    cb = (3 * b[:, None, None] + span[None, None, :])
    m = len(pairs)
    ra3 = np.broadcast_to(ra, (m, 3, 3)).ravel()
    ca3 = np.broadcast_to(ca_, (m, 3, 3)).ravel()
    rb3 = np.broadcast_to(rb, (m, 3, 3)).ravel()
    cb3 = np.broadcast_to(cb, (m, 3, 3)).ravel()
    kf = k.ravel()

    rows = np.concatenate([ra3, rb3, ra3, rb3])   # (a,b) off, (b,a) off, (a,a) diag, (b,b) diag
    cols = np.concatenate([cb3, ca3, ca3, cb3])
    data = np.concatenate([-kf, -kf, kf, kf])
    return coo_matrix((data, (rows, cols)), shape=(3 * n, 3 * n)).tocsr()


def _lowest_modes(hessian, n_modes: int):
    """(eigenvalues, eigenvectors) for the lowest ``n_modes`` non-trivial modes.
    Eigenvectors are columns, shape (3N, n_modes)."""
    n_want = n_modes + _N_TRIVIAL
    dof = hessian.shape[0]
    if dof <= _DENSE_MAX_DOF:
        w, v = eigh(hessian.toarray(), subset_by_index=[0, min(n_want, dof) - 1])
    else:
        # 'SA' (Lanczos, no shift-invert factorisation) is ~2x faster than
        # sigma-shift-invert here and returns the identical lowest modes.
        w, v = eigsh(hessian, k=min(n_want, dof - 1), which="SA", tol=1e-7)
        order = np.argsort(w)
        w, v = w[order], v[:, order]
    # Drop the (up to 6) near-zero rigid-body modes.
    keep = np.where(w > _TRIVIAL_EIG_TOL)[0]
    keep = keep[:n_modes]
    return w[keep], v[:, keep]


def _collectivity(eigvec_n3: np.ndarray) -> float:
    """Kappa in (0, 1]: fraction of the (residue) sites meaningfully involved in
    the mode. Computed over one displacement per residue (the Ca-node subset)
    so it is on the same scale for a Ca network and an all-atom one."""
    p = np.sum(eigvec_n3 ** 2, axis=1)
    p = p[p > 1e-12]
    if p.size == 0:
        return 0.0
    p = p / p.sum()
    return float(np.exp(-np.sum(p * np.log(p))) / len(eigvec_n3))


# ---------------------------------------------------------------------------
# public: mode computation
# ---------------------------------------------------------------------------

def compute_modes(universe, *, nodes: str = "heavy", region_selection: Optional[str] = None,
                  cutoff: Optional[float] = None, n_modes: int = 12) -> NormalModeResult:
    """ANM modes for ``universe``. ``nodes`` is ``"heavy"`` (every protein heavy
    atom, ~15 A) or ``"ca"`` (one node per residue, ~13 A). With
    ``region_selection`` (an MDAnalysis selection string, e.g. the binding
    pocket), ``region_msf`` scores how much each mode moves that region.
    ``ok=False`` with ``error`` set on any failure -- caller shows the message,
    touches nothing."""
    if universe is None or not len(universe.atoms):
        return NormalModeResult(ok=False, error="no structure loaded")
    if nodes not in ("heavy", "ca"):
        return NormalModeResult(ok=False, error=f"unknown node set {nodes!r}")
    node_ag = _select_nodes(universe, nodes)
    if node_ag.n_atoms < _MIN_NODES:
        return NormalModeResult(
            ok=False, error=f"only {node_ag.n_atoms} network node(s) -- need at least {_MIN_NODES}")

    node_indices = node_ag.indices.astype(int)
    coords = node_ag.positions.astype(float)
    cut = float(cutoff) if cutoff else _CUTOFF[nodes]

    hessian = _anm_hessian(coords, cut)
    if hessian is None:
        return NormalModeResult(ok=False, error=f"no node is within {cut:g} A of another")
    try:
        w, v = _lowest_modes(hessian, n_modes)
    except Exception as exc:  # pragma: no cover - numerical edge cases
        return NormalModeResult(ok=False, error=f"eigensolver failed: {exc}")
    if len(w) == 0:
        return NormalModeResult(ok=False, error="no non-trivial modes found")

    n_nodes = len(coords)
    eigenvectors = np.empty((len(w), n_nodes, 3))
    for m in range(len(w)):
        vm = v[:, m].reshape(n_nodes, 3)
        flat = vm.ravel()
        if flat[np.argmax(np.abs(flat))] < 0:      # sign-canonicalise -> deterministic
            vm = -vm
        eigenvectors[m] = vm
    node_resix = node_ag.resindices.astype(int)
    ca_ag = universe.select_atoms("protein and name CA")
    ca_resix = ca_ag.resindices.astype(int)
    # {residue.ix: node index of that residue's Ca}. For nodes="ca" every node
    # is a Ca; for "heavy" find the Ca among the residue's nodes.
    node_of_atomix = {int(ai): k for k, ai in enumerate(node_indices)}
    ca_node_by_resix = {}
    for ca_atom in ca_ag:
        k = node_of_atomix.get(int(ca_atom.ix))
        if k is not None:
            ca_node_by_resix[int(ca_atom.residue.ix)] = k

    ca_ids = np.array(sorted(ca_node_by_resix.values()), int)
    ca_ids = ca_ids if ca_ids.size else np.arange(len(coords))
    collectivity = np.array([_collectivity(eigenvectors[m][ca_ids]) for m in range(len(w))])

    # per-residue msf from each residue's Ca-node displacement, weighted 1/lambda
    inv_l = 1.0 / np.clip(w, 1e-9, None)
    msf_resix = ca_resix.copy()
    msf = np.zeros(len(msf_resix))
    for i, rix in enumerate(msf_resix):
        k = ca_node_by_resix.get(int(rix))
        if k is not None:
            msf[i] = float(np.sum(inv_l * np.sum(eigenvectors[:, k, :] ** 2, axis=1)))

    # region motion per mode
    region_msf = np.zeros(len(w))
    region_description = ""
    if region_selection:
        try:
            region_ag = universe.select_atoms(region_selection)
        except Exception:
            region_ag = universe.atoms[[]]
        region_res = set(int(x) for x in region_ag.resindices)
        region_node_ids = [k for k, rix in enumerate(node_resix) if int(rix) in region_res]
        if region_node_ids:
            sub = eigenvectors[:, region_node_ids, :]
            region_msf = np.mean(np.sum(sub ** 2, axis=2), axis=1)
            region_description = f"{len(region_node_ids)} node(s) in {region_selection!r}"

    # owner map: which node's displacement each atom follows in perturb()
    owner_node = _build_owner_map(universe, nodes, node_indices, coords, node_of_atomix, ca_node_by_resix)
    ca_node_of_atom = _build_ca_of_atom(universe, ca_node_by_resix)

    return NormalModeResult(
        ok=True, nodes=nodes, node_indices=node_indices, node_resix=node_resix,
        ca_node_of_atom=ca_node_of_atom, owner_node=owner_node, ca_node_by_resix=ca_node_by_resix,
        eigenvalues=w, eigenvectors=eigenvectors, collectivity=collectivity,
        msf=msf, msf_resix=msf_resix, region_msf=region_msf, region_description=region_description)


def _build_owner_map(universe, nodes, node_indices, coords, node_of_atomix, ca_node_by_resix) -> np.ndarray:
    """(n_atoms,) node index whose displacement each atom rides in perturb().
    A node rides itself; for nodes="heavy" a non-node atom (H) rides its nearest
    node; for nodes="ca" every non-Ca atom rides its residue's Ca."""
    n_atoms = len(universe.atoms)
    owner = np.full(n_atoms, -1, int)
    for ai, k in node_of_atomix.items():
        owner[ai] = k
    missing = np.where(owner < 0)[0]
    if missing.size:
        if nodes == "ca":
            resix = universe.atoms[missing].resindices
            for a, rix in zip(missing, resix):
                owner[a] = ca_node_by_resix.get(int(rix), 0)
        else:
            tree = cKDTree(coords)
            _, nearest = tree.query(universe.atoms[missing].positions)
            owner[missing] = nearest
    owner[owner < 0] = 0
    return owner


def _build_ca_of_atom(universe, ca_node_by_resix) -> np.ndarray:
    """(n_atoms,) node index of the atom's residue's Ca, or -1 (non-protein, or
    a residue with no Ca node). Used by the transition interpolation, where
    every atom rides its residue's Ca regardless of the node set."""
    resix = universe.atoms.resindices
    return np.array([ca_node_by_resix.get(int(r), -1) for r in resix], int)


# ---------------------------------------------------------------------------
# public: analysis
# ---------------------------------------------------------------------------

def bfactor_correlation(universe, result: NormalModeResult) -> Optional[float]:
    """Pearson r between the predicted per-residue mobility (``result.msf``) and
    the structure's crystallographic Ca B-factors, or ``None`` when the
    structure carries no usable B-factors."""
    if not result.ok or result.msf.size == 0:
        return None
    tf = getattr(universe.atoms, "tempfactors", None)
    if tf is None:
        return None
    ca = universe.select_atoms("protein and name CA")
    by_resix = {int(a.residue.ix): float(a.tempfactor) for a in ca}
    b = np.array([by_resix.get(int(r), np.nan) for r in result.msf_resix])
    ok = np.isfinite(b) & (b > 0)
    if ok.sum() < 5 or np.allclose(b[ok], b[ok][0]):
        return None
    m = result.msf[ok]
    if np.allclose(m, m[0]):
        return None
    return float(np.corrcoef(m, b[ok])[0, 1])


def cross_correlation(result: NormalModeResult, *, mode_indices: Optional[List[int]] = None) -> np.ndarray:
    """Residue x residue normalised dynamic cross-correlation from the Ca modes
    (default: all computed modes). ``C_ij`` in [-1, 1], ``C_ii = 1``."""
    if not result.ok:
        return np.zeros((0, 0))
    modes = list(range(result.n_modes)) if mode_indices is None else list(mode_indices)
    resix = result.msf_resix
    ca_nodes = np.array([result.ca_node_by_resix.get(int(r), -1) for r in resix])
    valid = ca_nodes >= 0
    idx = ca_nodes[valid]
    w = np.sqrt(np.clip(result.eigenvalues[modes], 1e-9, None))
    vca = result.eigenvectors[np.ix_(modes, idx)] / w[:, None, None]   # (n_modes, n_valid, 3)
    cov = np.einsum("mid,mjd->ij", vca, vca)
    d = np.sqrt(np.clip(np.diag(cov), 1e-12, None))
    ccm_valid = cov / np.outer(d, d)
    full = np.eye(len(resix))
    vi = np.where(valid)[0]
    full[np.ix_(vi, vi)] = np.clip(ccm_valid, -1.0, 1.0)
    return full


# ---------------------------------------------------------------------------
# public: perturbation / ensembles
# ---------------------------------------------------------------------------

def _ca_node_ids(result: NormalModeResult) -> np.ndarray:
    return np.array([k for k in result.ca_node_by_resix.values()], int)


def scale_for_rmsd(result: NormalModeResult, mode_index: int, rmsd: float) -> float:
    """Amplitude alpha so that displacing along mode ``mode_index`` by
    ``alpha * v`` moves the Ca atoms by ``rmsd`` A RMS."""
    ca_ids = _ca_node_ids(result)
    if ca_ids.size == 0:
        ca_ids = np.arange(result.eigenvectors.shape[1])
    v_ca = result.eigenvectors[mode_index][ca_ids]
    unit_rmsd = float(np.sqrt(np.mean(np.sum(v_ca ** 2, axis=1))))
    return 0.0 if unit_rmsd < 1e-12 else rmsd / unit_rmsd


def perturb(universe, result: NormalModeResult, mode_index: int, *,
            rmsd: float = 1.5, direction: int = 1) -> np.ndarray:
    """Full ``(n_atoms, 3)`` coordinates of ``universe`` displaced along
    ``mode_index`` by ``direction`` * (amplitude giving ``rmsd`` A Ca-RMSD).
    Non-node atoms ride their owner node."""
    base = universe.atoms.positions.astype(float)
    alpha = scale_for_rmsd(result, mode_index, rmsd) * float(direction)
    node_disp = alpha * result.eigenvectors[mode_index]        # (n_nodes, 3)
    return base + node_disp[result.owner_node]


def generate_ensemble(universe, result: NormalModeResult, *, mode_indices: List[int],
                      rmsd: float = 1.5, include_reference: bool = True) -> List[np.ndarray]:
    """``[reference, mode0-, mode0+, mode1-, mode1+, ...]`` -- deterministic."""
    frames: List[np.ndarray] = []
    if include_reference:
        frames.append(universe.atoms.positions.astype(float).copy())
    for m in mode_indices:
        frames.append(perturb(universe, result, m, rmsd=rmsd, direction=-1))
        frames.append(perturb(universe, result, m, rmsd=rmsd, direction=+1))
    return frames


def mode_trajectory(universe, result: NormalModeResult, mode_index: int, *,
                    n_frames: int = 24, rmsd: float = 1.5) -> List[np.ndarray]:
    """One mode oscillated ref -> +rmsd -> ref -> -rmsd -> ref, for a live
    viewer animation."""
    base = universe.atoms.positions.astype(float)
    alpha = scale_for_rmsd(result, mode_index, rmsd)
    v = result.eigenvectors[mode_index][result.owner_node]     # (n_atoms, 3)
    phases = np.sin(np.linspace(0.0, 2.0 * np.pi, max(4, n_frames), endpoint=False))
    return [base + (alpha * p) * v for p in phases]


# ---------------------------------------------------------------------------
# public: two-structure conformational transition
# ---------------------------------------------------------------------------

def matched_ca(mobile_universe, ref_universe, *, refine: bool = True,
               outlier_cutoff: float = 2.0, max_cycles: int = 5
               ) -> Optional[Tuple[List[int], List[int], np.ndarray, float]]:
    """Sequence-align the two structures on Ca and Kabsch-fit ``ref`` onto
    ``mobile``. Returns ``(mobile_ca_atom_indices, ref_ca_atom_indices,
    transform, rmsd)`` for the kept pairs (transform maps a ref coordinate into
    the mobile frame), or ``None`` if fewer than 3 residues correspond.

    ``refine=True`` iteratively drops outlier pairs and refits (a flexible loop
    or a ragged terminus then does not drag the superposition). Transition
    analysis passes ``refine=False``: it *wants* every matched residue kept and
    the moving parts measured, not fitted away."""
    mob_idx, mob_seq = _ca_sequence(mobile_universe)
    ref_idx, ref_seq = _ca_sequence(ref_universe)
    if len(mob_seq) < 3 or len(ref_seq) < 3:
        return None
    pairs = _needleman_wunsch(mob_seq, ref_seq)
    if len(pairs) < 3:
        return None
    mi = [mob_idx[i] for i, _ in pairs]
    ri = [ref_idx[j] for _, j in pairs]
    mob_xyz = mobile_universe.atoms.positions[mi].astype(float)
    ref_xyz = ref_universe.atoms.positions[ri].astype(float)

    matrix, rmsd = kabsch(ref_xyz, mob_xyz)
    if refine:
        for _ in range(max_cycles):
            fitted = ref_xyz @ matrix[:3, :3].T + matrix[:3, 3]
            dist = np.sqrt(np.sum((fitted - mob_xyz) ** 2, axis=1))
            keep = dist <= outlier_cutoff
            if keep.all() or keep.sum() < 3:
                break
            mi = [a for a, k in zip(mi, keep) if k]
            ri = [a for a, k in zip(ri, keep) if k]
            mob_xyz, ref_xyz = mob_xyz[keep], ref_xyz[keep]
            matrix, rmsd = kabsch(ref_xyz, mob_xyz)
    return mi, ri, matrix, float(rmsd)


def _transition_delta(universe, ref_universe, result: NormalModeResult):
    """(delta, node_ids) -- per matched residue, the Ca move from the loaded
    state toward the reference state (in the loaded frame), plus the ANM node
    index of each matched residue's Ca. ``None`` if the structures don't
    correspond or don't overlap the mode's residues."""
    m = matched_ca(universe, ref_universe, refine=False)
    if m is None:
        return None
    mi, ri, matrix, rmsd = m
    mob_ca = universe.atoms.positions[mi].astype(float)
    ref_ca = ref_universe.atoms.positions[ri].astype(float)
    ref_fitted = ref_ca @ matrix[:3, :3].T + matrix[:3, 3]
    delta_all = ref_fitted - mob_ca

    node_ids, rows = [], []
    for k, atom_ix in enumerate(mi):
        rix = int(universe.atoms[atom_ix].residue.ix)
        node = result.ca_node_by_resix.get(rix)
        if node is not None:
            node_ids.append(node)
            rows.append(k)
    if len(node_ids) < 3:
        return None
    return delta_all[rows], np.array(node_ids, int), float(rmsd)


def transition_analysis(universe, ref_universe, result: NormalModeResult) -> TransitionResult:
    """How well each mode captures the conformational change from ``universe``'s
    state to ``ref_universe``'s state (Tama & Sanejouand overlap coefficients)."""
    if not result.ok:
        return TransitionResult(ok=False, error="compute modes first")
    td = _transition_delta(universe, ref_universe, result)
    if td is None:
        return TransitionResult(
            ok=False, error="the two structures do not share enough sequence to compare")
    delta, node_ids, delta_rmsd = td
    dvec = delta.ravel()
    dnorm = np.linalg.norm(dvec)
    if dnorm < 1e-9:
        return TransitionResult(ok=False, error="the two structures are identical")
    dhat = dvec / dnorm

    overlap = np.zeros(result.n_modes)
    for m in range(result.n_modes):
        vm = result.eigenvectors[m][node_ids].ravel()
        vn = np.linalg.norm(vm)
        if vn > 1e-12:
            overlap[m] = abs(float(np.dot(vm / vn, dhat)))
    cumulative = np.sqrt(np.clip(np.cumsum(np.sort(overlap)[::-1] ** 2), 0.0, 1.0))
    ranked = [int(i) for i in np.argsort(overlap)[::-1]]
    need = int(np.searchsorted(cumulative, 0.7) + 1)
    activation = ranked[:max(1, min(need, result.n_modes))]
    return TransitionResult(
        ok=True, n_matched=len(node_ids), delta_rmsd=delta_rmsd,
        overlap=overlap, cumulative_overlap=cumulative, activation_modes=activation)


def transition_ensemble(universe, ref_universe, result: NormalModeResult, *,
                        mode_indices: List[int], n_steps: int = 5) -> List[np.ndarray]:
    """Interpolate from the loaded state toward the reference state along the
    given activation modes: project the inter-state Ca difference onto that
    mode subspace, then step ``t`` from 0 to 1. Frame 0 == the loaded structure.
    Non-Ca atoms ride their residue's Ca step. Empty list if the structures
    don't correspond."""
    if not result.ok:
        return []
    td = _transition_delta(universe, ref_universe, result)
    if td is None:
        return []
    delta, node_ids, _ = td
    dvec = delta.ravel()

    # project delta onto the chosen modes' Ca-restricted directions
    proj = np.zeros_like(dvec)
    for m in mode_indices:
        b = result.eigenvectors[m][node_ids].ravel()
        bn = np.linalg.norm(b)
        if bn > 1e-12:
            b = b / bn
            proj += float(np.dot(dvec, b)) * b
    proj_by_node = proj.reshape(len(node_ids), 3)

    base = universe.atoms.positions.astype(float)
    n_nodes = result.eigenvectors.shape[1]
    frames = []
    for t in np.linspace(0.0, 1.0, max(2, n_steps)):
        node_disp = np.zeros((n_nodes, 3))
        node_disp[node_ids] = t * proj_by_node
        atom_disp = np.zeros_like(base)
        has_ca = result.ca_node_of_atom >= 0
        atom_disp[has_ca] = node_disp[result.ca_node_of_atom[has_ca]]
        frames.append(base + atom_disp)
    return frames


# ---------------------------------------------------------------------------
# SVG builders (Qt-free; same shape as core/interaction_diagram.py)
# ---------------------------------------------------------------------------

_PLOT_THEME = {
    False: {"bg": "#ffffff", "axis": "#444", "grid": "#e6e6e6", "text": "#222",
            "line": "#1a73e8", "line2": "#d93025"},
    True: {"bg": "#1e1e1e", "axis": "#bbb", "grid": "#3a3a3a", "text": "#ddd",
           "line": "#8ab4f8", "line2": "#f28b82"},
}
_CCM_MAX_CELLS = 180


def _svg_wrap(w: float, h: float, body: str, bg: str) -> str:
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.0f}" height="{h:.0f}" '
            f'viewBox="0 0 {w:.0f} {h:.0f}">\n'
            f'<rect x="0" y="0" width="{w:.0f}" height="{h:.0f}" fill="{bg}"/>\n{body}\n</svg>')


def _robust_norm(v: np.ndarray) -> np.ndarray:
    """Normalise to [0, ~1.1], clipped, on a 5th-95th percentile span -- so a
    single very-floppy residue (a protein's own C-terminal tail carries a huge
    1/lambda-weighted fluctuation) doesn't flatten the rest of the curve."""
    v = np.asarray(v, float)
    finite = v[np.isfinite(v)]
    if finite.size == 0:
        return np.zeros_like(v)
    lo, hi = np.percentile(finite, [5, 95])
    span = (hi - lo) or (float(np.ptp(finite)) or 1.0)
    return np.clip((np.nan_to_num(v, nan=lo) - lo) / span, 0.0, 1.1)


def msf_profile_svg(result: NormalModeResult, universe, *, dark: bool = False) -> Optional[str]:
    """Per-residue predicted mobility as a line; crystallographic B-factors
    overlaid when the structure has them. Both are robust-normalised to their
    5th-95th percentile span."""
    if not result.ok or result.msf.size < 2:
        return None
    pal = _PLOT_THEME[bool(dark)]
    W, H = 720.0, 260.0
    ml, mr, mt, mb = 44.0, 12.0, 14.0, 28.0
    pw, ph = W - ml - mr, H - mt - mb
    n = len(result.msf)
    y = _robust_norm(result.msf.astype(float))

    def path(vals):
        pts = [f"{ml + i / (n - 1) * pw:.1f},{mt + (1.0 - v) * ph:.1f}" for i, v in enumerate(vals)]
        return "M " + " L ".join(pts)

    body = [
        f'<line x1="{ml:.1f}" y1="{mt + ph:.1f}" x2="{ml + pw:.1f}" y2="{mt + ph:.1f}" '
        f'stroke="{pal["axis"]}" stroke-width="1"/>',
        f'<line x1="{ml:.1f}" y1="{mt:.1f}" x2="{ml:.1f}" y2="{mt + ph:.1f}" '
        f'stroke="{pal["axis"]}" stroke-width="1"/>',
        f'<text x="{ml + pw / 2:.1f}" y="{H - 6:.1f}" font-size="11" text-anchor="middle" '
        f'fill="{pal["text"]}">residue</text>',
        f'<text x="12" y="{mt + ph / 2:.1f}" font-size="11" fill="{pal["text"]}" '
        f'transform="rotate(-90 12 {mt + ph / 2:.1f})" text-anchor="middle">mobility</text>',
        f'<path d="{path(y)}" fill="none" stroke="{pal["line"]}" stroke-width="1.6"/>',
    ]
    r = bfactor_correlation(universe, result)
    tf = getattr(universe.atoms, "tempfactors", None)
    if tf is not None:
        ca = universe.select_atoms("protein and name CA")
        by_resix = {int(a.residue.ix): float(a.tempfactor) for a in ca}
        b = np.array([by_resix.get(int(rr), np.nan) for rr in result.msf_resix])
        if np.isfinite(b).sum() >= 5 and np.nanmax(b) > np.nanmin(b):
            b = _robust_norm(b)
            body.append(f'<path d="{path(b)}" fill="none" stroke="{pal["line2"]}" '
                        f'stroke-width="1.2" stroke-dasharray="4 3" opacity="0.9"/>')
            body.append(f'<text x="{ml + pw:.1f}" y="{mt + 10:.1f}" font-size="10" '
                        f'text-anchor="end" fill="{pal["line2"]}">B-factor'
                        + (f" (r={r:.2f})" if r is not None else "") + "</text>")
    return _svg_wrap(W, H, "\n".join(body), pal["bg"])


def cross_correlation_svg(matrix: np.ndarray, *, dark: bool = False) -> Optional[str]:
    """Residue x residue cross-correlation heatmap (blue -1, white 0, red +1).
    Block-averaged to at most 300x300 cells for large proteins."""
    if matrix.ndim != 2 or matrix.shape[0] < 2:
        return None
    pal = _PLOT_THEME[bool(dark)]
    n = matrix.shape[0]
    if n > _CCM_MAX_CELLS:
        f = int(np.ceil(n / _CCM_MAX_CELLS))
        pad = (-n) % f
        m = np.pad(matrix, ((0, pad), (0, pad)), constant_values=np.nan)
        m = np.nanmean(m.reshape(m.shape[0] // f, f, m.shape[1] // f, f), axis=(1, 3))
    else:
        m = matrix
    g = m.shape[0]
    cell = max(1.0, min(4.0, 480.0 / g))
    pad = 30.0
    side = g * cell
    rects = []
    for i in range(g):
        for j in range(g):
            c = float(np.nan_to_num(m[i, j]))
            if c >= 0:
                col = f"rgb(255,{int(255 * (1 - c))},{int(255 * (1 - c))})"
            else:
                col = f"rgb({int(255 * (1 + c))},{int(255 * (1 + c))},255)"
            rects.append(f'<rect x="{pad + j * cell:.2f}" y="{pad + i * cell:.2f}" '
                         f'width="{cell:.2f}" height="{cell:.2f}" fill="{col}"/>')
    W = H = side + 2 * pad
    body = "\n".join(rects) + (
        f'\n<rect x="{pad:.1f}" y="{pad:.1f}" width="{side:.1f}" height="{side:.1f}" '
        f'fill="none" stroke="{pal["axis"]}"/>'
        f'\n<text x="{pad + side / 2:.1f}" y="{H - 10:.1f}" font-size="11" text-anchor="middle" '
        f'fill="{pal["text"]}">residue index</text>')
    return _svg_wrap(W, H, body, pal["bg"])
