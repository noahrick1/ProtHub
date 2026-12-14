# Implicit solvent and implicit membrane (Geometry refinement → Solvent environment)

"Minimize whole structure" and the "Conformational ensemble" burst relax a
structure against its real CHARMM force field with OpenMM. The **Solvent
environment** selector chooses the electrostatic environment for that
relaxation:

| option | what it does |
| --- | --- |
| **Vacuum** | no solvent term — fastest, but a large charged/polar surface collapses inward |
| **Implicit solvent (GB)** | an OBC2 Generalized-Born term approximating bulk water (dielectric ≈ 78) |
| **Implicit solvent + membrane** | GB, plus a low-dielectric slab over a transmembrane region |

It applies only to the two whole-structure relaxation flows. The targeted
"Minimize clashing atoms" and "Optimize hydrogen positions" stay in vacuum —
they move a handful of atoms locally, where a solvent term changes nothing
meaningful and only costs time.

`prothub/core/implicit_membrane.py` is the implementation (numpy; OpenMM only
inside the force builder). The GB term itself comes from OpenMM
(`CharmmPsfFile.createSystem(implicitSolvent=OBC2)`, wired through
`loop_minimize._load_charmm_system`).

---

## Why a membrane matters

Generalized Born treats every atom as sitting in, or near, a uniform
high-dielectric solvent. For a globular protein that is roughly true. For a
7-transmembrane bundle it is not: the lipid-facing exterior of the helices is
buried in an alkane-like environment with a dielectric near 2, not 78. Plain GB
therefore **over-solvates** the transmembrane region — it rewards exposing
buried polar groups to (fictitious) water, weakens the low-dielectric interior
hydrogen bonds and salt bridges that actually hold the bundle together, and
mis-scores buried charged side chains. Minimizing or sampling a GPCR under plain
GB can splay the bundle or distort the vestibule that docking depends on.

An implicit membrane restores the right local dielectric without building a
single lipid.

## The dielectric-slab model

The membrane is a slab: a midplane (a point `c` and a unit normal `n`), a core
half-thickness `h` (≈ 15 Å, a 30 Å hydrophobic core), and a transition width
`w` (≈ 3.5 Å, standing in for the headgroup region).

For an atom at position `x`, its signed distance to the midplane is
`d = (x − c) · n`, and a **membrane fraction**

```
W(d) = 1 / (1 + exp( −(|d| − h) / w ))
```

runs smoothly from ≈ 0 in the core to 1 in bulk water. The effective solvent
dielectric seen by that atom is then

```
ε_solv(d) = ε_core + (ε_water − ε_core) · W(d)
```

with `ε_core ≈ 2`, `ε_water = 78.5`.

The OBC2 GB energy has two terms carrying the solvent dielectric — the
per-atom self-energy and the screened-Coulomb pair term:

```
E_self  =  −½ · 138.935 · (1/ε_solute − 1/ε_solv) · qᵢ² / Bᵢ
E_pair  =  −138.935 · (1/ε_solute − 1/ε_solv) · qᵢqⱼ / f_ij
```

(`Bᵢ` = the OBC effective Born radius, `f_ij` = the Still screening function.)
`apply_membrane_dielectric` replaces the constant `1/ε_solv` in each: the
self-energy uses `ε_solv(dᵢ)` directly; the pair term uses the mean membrane
fraction `½(Wᵢ + Wⱼ)`. Everything else in the GB model — the Born-radius
integral, the surface term, the non-electrostatic contributions — is unchanged.

Concretely: the standard OpenMM OBC2 `CustomGBForce` is built first, then its
two dielectric energy terms are rewritten (`setEnergyTermParameters`) to
reference a per-particle computed value `W` (a function of `x, y, z`) and a set
of global parameters (`n`, `c`, `h`, `w`, `ε_core`, `ε_water`). No coordinate
rotation: the arbitrary normal lives in the expression. The globals are
adjustable at runtime, so the plane can be re-tuned without rebuilding the
system.

This is the dielectric-slab-on-GB idea of **GBSW** (Im, Feig & Brooks 2003). It
is a coarse approximation of **HDGB** (Tanizaki & Feig 2005), which represents
the full heterogeneous dielectric and non-polar profile of a real bilayer; the
slab keeps only the first-order effect (interior vs. exterior dielectric).

## Placing the membrane — offline inference

`infer_membrane` guesses the plane from the structure alone, with no database
lookup or pre-oriented input:

1. The three principal axes of the Cα coordinates are candidate normals (a
   transmembrane bundle is roughly cylindrical along the membrane normal, so one
   principal axis lines up with it).
2. For each candidate axis, a 30 Å slab is slid along it. Each position is
   scored by a **hydrophobic-vs-charged contrast**: the fraction of hydrophobic
   residues (`A V L I F M W P C`) inside the slab, minus a weighted fraction of
   charged residues (`R K D E H`) inside it, plus the fraction of charged
   residues outside it. A bilayer-spanning bundle scores high on exactly one
   axis; a globular protein scores near-flat everywhere.
3. The best (axis, offset) is returned, with a `confidence` from how far that
   score stands above the spread of all scores. Low confidence is surfaced in
   the UI, not hidden.

The **Membrane…** dialog shows the inferred plane as a wireframe slab in the
viewer and lets the user snap the normal to X/Y/Z, shift the centre, or change
the thickness and core dielectric; "Re-infer" re-runs the heuristic.

## Application: relaxing a GPCR panel for docking

For a set of GPCR structures being prepared for ensemble docking under a tight
compute budget:

- Generate the PSF, clean clashes / hydrogens in vacuum as usual.
- **Keep the buried and pocket-lining crystal waters.** The slab treats the
  orthosteric and sodium pockets as lipid (see *Scope and limitations*), so the
  explicit waters that are there give the polar anchor residues real partners to
  relax against. Strip only bulk / surface waters. Do not add a solvation shell
  or fill the pocket — that is incompatible with the GB continuum.
- Set **Implicit solvent + membrane**, confirm the slab spans the helical
  bundle (and that its dielectric transition, not its core, sits over the
  pocket mouth), and run "Minimize whole structure". The bundle stays packed and
  the extracellular loops keep sensible geometry, in seconds — no lipids, no
  equilibration.
- Keep the minimization's role modest: it is a clash / hydrogen cleanup plus a
  bundle-settling pass, not a deep relaxation. The whole-structure minimizer is
  unrestrained, so an over-long run drifts the experimental pocket. On an
  already-clean high-resolution structure, "Optimize hydrogen positions"
  (heavy atoms frozen, water oxygens restrained) may be enough.
- Decide pocket-water content for the *docking input* as one panel-wide rule
  applied after minimizing — uneven crystal-water resolution across the panel
  is a cross-target artefact if carried into the score comparison.
- Optionally run the conformational-ensemble burst in the same environment to
  check the pocket is stable.

## Scope and limitations

- **The orientation is the weak link.** The Cα-PCA + hydrophobic-band heuristic
  is reliable for a canonical single-pass or 7-TM bundle. It is not reliable for
  multidomain membrane proteins, peripheral membrane proteins, or a structure
  with large soluble domains — there the plane must be set by hand.
- **The slab is an approximation.** It captures the interior/exterior dielectric
  contrast, not the full dielectric and non-polar depth profile of a bilayer
  (HDGB), lipid packing, acyl-chain order, or specific lipid interactions. The
  pair-term dielectric is a heuristic average of the two atoms' local values.
- **The slab does not carve out internal water-filled cavities.** A flat slab
  assigns low dielectric by depth alone, so a membrane protein's functional
  cavities that lie within the bilayer span — the GPCR orthosteric and sodium
  pockets, a channel pore, a transporter's central site — are told they are
  lipid (ε ≈ 2) when they are in fact polar and water-filled. During a
  minimization this under-stabilises the polar and charged residues lining
  those cavities and can pull their side chains toward a dehydrated geometry.
  Two partial mitigations: keep the buried / cavity-lining crystal waters in
  the structure (a few explicit waters shielded by the protein are compatible
  with GB, unlike a solvation shell), and place the slab so its dielectric
  transition covers a cavity mouth rather than burying it in the core. A proper
  fix (a cavity-aware or heterogeneous-dielectric model) is out of scope here.
- **Explicit solvent does not belong in this model.** GB represents solvent as
  the implicit continuum; adding a solvation shell or a filled pocket of
  explicit water double-counts those waters' electrostatics and defeats the
  point. The regime choice is effectively binary — implicit membrane with at
  most a few buried crystal waters, or explicit water (which then also needs an
  explicit bilayer or restraints).
- **Bounded relaxation only.** This is validated for a short energy
  minimization or a brief dynamics burst from a good starting structure — a
  physically saner local relaxation than vacuum or plain GB. It is not a
  membrane free-energy method and should not be used for long unrestrained
  dynamics.
- **Slower than vacuum.** Turning on GB widens the nonbonded cutoff (a GB pair
  sum and Born-radius integral need ~2 nm to converge, versus the 0.9 nm a
  vacuum pass uses) and adds the GB force itself — together roughly 2–4× a
  vacuum minimization. Still seconds for the sizes handled here.
- **In-app only.** The HPC/NAMD job path has its own implicit-solvent option
  (GBIS); it has no implicit membrane.

## References

- **Onufriev, Bashford & Case (2004)**, *Proteins* 55:383–394 — the OBC
  Generalized-Born model (`igb=5` / OBC2), the base solvent term.
- **Im, Feig & Brooks (2003)**, *Biophys. J.* 85:2900–2918 — GBSW: a
  Generalized-Born model with a switching-function dielectric boundary, and its
  membrane variant (the low-dielectric slab used here).
- **Tanizaki & Feig (2005)**, *J. Chem. Phys.* 122:124706 — HDGB: the
  heterogeneous-dielectric generalized-Born model for membranes that the slab
  approximates.
