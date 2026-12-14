# Normal-mode analysis (Analysis → Flexibility)

The Flexibility sub-tab computes the collective flexibility of a loaded protein
structure using an **Anisotropic Network Model (ANM)** — an elastic-network
normal-mode calculation — and uses it for three things:

1. **Structure analysis** — a per-residue predicted mobility profile (comparable
   to crystallographic B-factors) and a residue–residue dynamic
   cross-correlation map.
2. **A conformer ensemble** — the structure perturbed along its low-frequency
   modes, for ensemble / flexible-receptor docking.
3. **Conformational-transition analysis** — given a second structure of the same
   protein in another functional state, which modes carry the change between
   the two, and an interpolation ensemble along them.

It needs only coordinates: no force field, no PSF, no protonation, no explicit
solvent or membrane. A calculation takes seconds. `prothub/core/normal_modes.py`
is the implementation (numpy + scipy only, Qt-free); the UI is
`prothub/ui/panels/analysis_panel.py` (Flexibility tab) and
`prothub/ui/controllers/normal_modes_controller.py`.

---

## What an elastic network model is

A protein near its folded conformation behaves, to first order, like a network
of masses connected by identical springs. In the **Anisotropic Network Model**
(Atilgan et al., *Biophys. J.* 2001) the masses are atoms — or one pseudo-atom
per residue at the Cα — and a spring of uniform stiffness connects every pair of
nodes closer than a cutoff distance (13 Å here). There is no chemistry: no bond
types, no partial charges, no torsions. The only inputs are the node positions
and the contact list.

The potential energy of a small displacement `Δx` of all nodes from their input
positions is `½ Δxᵀ H Δx`, where `H` is the **Hessian** — the 3N×3N matrix of
second derivatives. For a connected node pair `(i, j)` with separation vector
`d = x_j − x_i` and distance `r = |d|`, the 3×3 off-diagonal block of `H` is

```
H_ij  =  −(1 / r²) · d dᵀ
```

and each diagonal block is minus the sum of that node's off-diagonal blocks
(`H_ii = −Σ_{j≠i} H_ij`). Physically, a spring resists only the component of a
displacement *along* its axis `d`, which is what the outer product `d dᵀ`
projects onto.

Diagonalising `H` gives `3N` eigenvalue/eigenvector pairs `(λ_m, v_m)`:

- The **six lowest eigenvalues are zero** — rigid-body translation and rotation
  of the whole network, which change no spring length. They are discarded.
- The **next-lowest eigenvalues** correspond to large-amplitude, delocalised,
  low-energy motions: a domain hinging against another, a binding cleft opening
  and closing, a loop or an extracellular vestibule breathing. These are the
  modes of interest.
- **High eigenvalues** are stiff, local, uninteresting rattling.

`√λ_m` is reported as the mode's "stiffness" — it is in arbitrary units (the
spring constant is 1), meaningful only relative to the other modes in the same
calculation.

### How `normal_modes.py` computes this

- `scipy.spatial.cKDTree.query_pairs(cutoff)` builds the contact list.
- The 3×3 super-elements are assembled (vectorised) into a `scipy.sparse` matrix.
- Below 3000 degrees of freedom the Hessian is diagonalised densely
  (`scipy.linalg.eigh` with `subset_by_index`); above that, the lowest modes are
  found with `scipy.sparse.linalg.eigsh(which="SA")` (Lanczos, no shift-invert
  factorisation — about twice as fast here as a `sigma`-shift-invert and
  returning the identical lowest modes). An all-atom network of a ~250-residue
  protein solves in ~4 s; a Cα network is effectively instant.
- Each eigenvector's sign is canonicalised (its largest-magnitude component is
  made positive), so a re-run is byte-identical and the animations and
  ensembles are reproducible.

### Derived quantities

**Predicted mobility (mean-square fluctuation).** The thermal fluctuation of
residue `i` under the model is

```
MSF_i  ∝  Σ_m  (1 / λ_m) · |v_{m,i}|²
```

summed over the computed non-trivial modes, using each residue's Cα-node
displacement. This is proportional to the crystallographic B-factor; the
Flexibility tab overlays the two and reports their Pearson correlation
(typically 0.5–0.7 for a well-ordered structure). Because the `1/λ` weighting
makes the softest mode dominate — for a protein with a floppy terminus that can
be a single residue — the *plotted* profile is normalised on a 5th–95th
percentile scale so the rest of it stays legible; the raw values go to the CSV
export.

**Collectivity.** How many residues a mode actually moves, in `(0, 1]`:

```
κ_m  =  (1 / N) · exp( −Σ_i p_i ln p_i ),     p_i = |v_{m,i}|² / Σ_i |v_{m,i}|²
```

`κ_m → 1` for a motion spread evenly over the whole protein; `κ_m → 1/N` for one
localised on a single residue. A compact domain's lowest modes are usually
collective (`κ` ≈ 0.3–0.6); a protein dominated by a whipping terminus has a
low-`κ` mode 1.

**Dynamic cross-correlation.** From the mode-weighted covariance
`C = Σ_m (1/λ_m) v_m v_mᵀ`, restricted to Cα nodes, the normalised
residue–residue correlation is

```
DCC_ij  =  ⟨Δr_i · Δr_j⟩ / √( ⟨Δr_i²⟩ ⟨Δr_j²⟩ )
```

in `[−1, 1]`, shown as a red/white/blue heatmap. Positive blocks are residues
that move together (dynamic domains); negative regions move in opposition.

---

## Perturbation ensemble

A conformer is the input structure displaced along one mode:

```
x'  =  x₀  ±  α · v_m
```

`α` is scaled so that the Cα-RMSD of the displacement equals a requested value
(default 1.5 Å) — a controllable knob rather than a raw eigenvector coefficient.
For an all-heavy-atom network the displacement applies to every atom directly;
for a Cα network, each non-Cα atom moves rigidly with its residue's Cα.

"Generate ensemble" takes the top *k* modes (by pocket motion when a pocket is
selected, otherwise the lowest *k*) and emits `2k + 1` frames — the reference
plus a `−` and a `+` displacement per mode — as a scrubbable trajectory, also
savable as a multi-model PDB. Selecting a mode row instead animates that single
mode as a smooth oscillation in the 3D view.

The conformers are **geometry-perturbed, not energy-relaxed**: bond lengths and
angles drift slightly because the perturbation is Cartesian. This is acceptable
for docking; anything that assumes a physical energy (MD, MM/GBSA) needs a
re-minimisation first.

---

## Conformational-transition analysis

This connects the modes to a *specific* conformational change, using a second
structure of the same protein in a different functional state.

**1. Correspondence and superposition.** The two structures are aligned on their
Cα atoms by sequence (`prothub.core.align`'s Needleman–Wunsch), and the
reference structure is Kabsch-fitted onto the loaded one. Unlike the
general-purpose aligner, this fit rejects **no** outliers: the moving parts are
what is being measured, not error to be fitted away.

**2. The change vector.** For each matched residue, `Δ_i = T(ref_Cα_i) −
loaded_Cα_i` (with `T` the fitted transform) — the per-residue Cα displacement
from the loaded state toward the reference state.

**3. Overlap.** For each mode, the **overlap coefficient** (Tama & Sanejouand,
*Protein Eng.* 2001) is the cosine between the mode and the change, over the
matched Cα subset:

```
O_m  =  | v̂_m · Δ̂ |
```

`O_m` near 1 means that single mode already points along the transition.
The **cumulative overlap** of the best *M* modes,
`CO_M = √( Σ O_m² )`, is how much of the change a subspace of *M* modes spans.

**4. Activation modes.** The modes are ranked by `O_m`; the few needed to reach
~0.7 cumulative overlap are reported as the transition's activation modes, with
the inter-state Cα-RMSD and the percentage captured.

**5. Interpolation ensemble.** `Δ` is projected onto the activation-mode
subspace, and the loaded structure is stepped along that projection:

```
x(t)  =  x₀  +  t · Δ_proj,     t = 0 … 1
```

Frame 0 is the loaded state; the last frame is as close to the reference state
as the mode subspace allows. This is a physically-constrained path between the
two conformations — it moves only along the protein's own soft collective
coordinates, not along every residue's raw displacement.

### Application: agonist vs antagonist

The motivating use is triaging G-protein-coupled-receptor ligands by efficacy.
GPCR activation is a large **collective** change — the outward swing of the
cytoplasmic end of TM6, shifts in TM5/TM7, repacking of the conserved
microswitches — and collective low-frequency motions are exactly what an elastic
network reproduces. So an inactive-state receptor's activation modes, found from
an inactive/active structure pair, define a physical activation coordinate.

Docking a candidate ligand into successive frames of the interpolation ensemble
and asking whether its best score *improves* toward one end gives a
conformational-selection reading of efficacy: agonist-like if it prefers the
active end, antagonist-like if the inactive end, neutral if flat. The accuracy
is modest and target-dependent — it separates strong agonists from strong
antagonists far better than it grades partial agonism, and works best where the
activation motion is large and collective. It is a triage aid, cheap enough to
run across a large panel; the dock-and-score loop itself is left to the user's
docking workflow rather than automated here.

If only one functional state of a receptor is available, a generic class-A
activation vector (from a well-characterised inactive/active pair, mapped onto
the target by superposition of the transmembrane core) could substitute for the
second structure. That is not currently implemented.

---

## Implementation notes

**Node set — all heavy atoms (default) or Cα only.** The "Cα only (faster)"
checkbox switches to one node per residue. The two networks' lowest modes agree
to `|cos| > 0.99` on test proteins; the Cα network is faster and its conformers
have cruder sidechain placement (every atom rides its residue's Cα), while the
heavy-atom network moves sidechain atoms individually.

**Cutoff 13 Å.** The classic ANM value. A heavy-atom network is already
well-connected at 13 Å; ProDy's all-atom default of 15 Å roughly doubles the
Hessian's non-zeros and the solve time for no qualitative change in the low
modes. The cutoff is adjustable in the panel.

**All-atom NMA is not used.** A normal-mode calculation with a real force field
requires the structure to be energy-minimised to a true local minimum first,
which itself moves it away from the experimental coordinates, and produces a
much larger, more delicate calculation. The ANM avoids the minimisation
entirely — the input structure *is* the reference minimum by construction — and
its low-frequency modes reproduce those of all-atom NMA to about 90% at a small
fraction of the cost. The modes used here are the softest few, precisely the
regime where the two agree.

**The ANM is implemented directly rather than via ProDy.** `numpy` and `scipy`
are already dependencies; ProDy would be a new one. The core is about a hundred
lines of standard linear algebra (contact list → sparse Hessian → sparse
eigensolve), and the two-structure correspondence reuses ProtHub's own
Needleman–Wunsch and Kabsch routines. ProDy's broader tooling — GNM,
essential-dynamics PCA over a real trajectory, NMWiz-style mode arrows — is not
needed for this feature; if it becomes useful, adding ProDy then is preferable
to reimplementing it.

---

## Scope and limitations

- **Collective backbone motion only.** The ANM says nothing about sidechain
  rotamers or any non-harmonic rearrangement. Pair it with flexible-sidechain
  docking for the rest.
- **One basin per mode.** A mode perturbation samples around the input
  conformation. Genuinely distinct functional states must come from separate
  structures, not from perturbing one.
- **Conformers carry no energy** — re-minimise before any energy-based method.
- **No automated efficacy score** — the conformational-selection docking loop is
  a workflow, not a GUI feature.
- **Fusion constructs numbered entirely in insertion codes** on a single residue
  (e.g. 7YMH's minimal T4 lysozyme) collapse under MDAnalysis, so a mode on that
  chain is computed over whatever survives parsing. This is an input limit, not
  a method limit.

---

## References

- **Atilgan, A. R. et al.** "Anisotropy of fluctuation dynamics of proteins with
  an elastic network model." *Biophysical Journal* 80:505–515 (2001).
  doi:10.1016/S0006-3495(01)76033-X — the Anisotropic Network Model.
- **Tama, F. & Sanejouand, Y.-H.** "Conformational change of proteins arising
  from normal mode calculations." *Protein Engineering* 14:1–6 (2001).
  doi:10.1093/protein/14.1.1 — the overlap and cumulative-overlap coefficients
  for matching a mode to an observed conformational change.

See `literature/notes.md` for what is used from each.
