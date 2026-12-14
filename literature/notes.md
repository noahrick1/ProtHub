# Literature notes — ProtHub

For each entry in `references.bib`: what was used from it, specifically,
and where in the project. One subsection per citation key.

## SchottVerdugo2019

- **Used for:** The lipid-bilayer packing tool itself (`packmol-memgen`,
  part of AmberTools) — chosen for its `--charmm` CHARMM-naming output,
  automatic protein/membrane-normal orientation (bundled MEMEMBED/PPM3),
  and native per-leaflet lipid ratio syntax (`-l`/`-r` with `//` separating
  lower/upper leaflet), which is what makes real leaflet-asymmetric
  composition a single subprocess call instead of a multi-step manual build.
- **Where:** `packmol-memgen` itself is still not used — a real spike run
  showed the packing step alone taking 8+ minutes even for a minimal test
  case, which doesn't fit ProtHub's blocking-subprocess UI pattern. That
  finding is exactly why the explicit-membrane feature that did eventually
  ship (`core/membrane_embed.py`) works differently: it embeds a protein
  into a small, already-built, already-equilibrated lipid patch (sourced
  from Limonada, see Crowet2021, or a trimmed CHARMM-GUI box) instead of
  packing lipids live at request time. (The plan file this note used to
  point to for the full packmol-memgen design has since been overwritten
  by later, unrelated planning sessions — plan files in this environment
  aren't kept per-topic — so that design detail is only preserved here.)

## HsiehKlauda2022

- **Used for:** The inner/outer-leaflet PE:PG ratio for a bacterial
  ("E. coli inner membrane") composition preset — the paper's all-atom
  CHARMM36 models set this ratio to 6.8 (inner/cytoplasmic leaflet) and 2.8
  (outer/periplasmic leaflet), reflecting the "positive inside" rule. Used
  directly as the PE:PG split for the two leaflets, with cardiolipin then
  added per Sawasato2026 (see below).
- **Where:** Still not implemented as its own preset, even though the
  explicit-membrane feature this was meant to feed into now exists (see
  SchottVerdugo2019's note above) — the three presets it currently ships
  (YuKlauda2018's *P. aeruginosa* inner membrane, Wang2018a's stratum
  corneum, plus a plain symmetric POPE bilayer) don't include this
  leaflet-asymmetric *E. coli* composition yet. The 6.8/2.8 PE:PG ratio is
  preserved here and in the paper; the plan file that once also preserved
  the "full design" has since been overwritten by later, unrelated
  planning sessions (see SchottVerdugo2019's note).

## Sawasato2026

- **Used for:** Justifying that cardiolipin would be placed predominantly in
  the bacterial preset's inner (cytoplasmic) leaflet rather than split
  evenly — this paper's in vivo mapping found cardiolipin "predominantly in
  the cytoplasmic leaflet" of the E. coli inner membrane. Qualitative
  support only (no single mol% figure taken from it); the cardiolipin
  fraction used is a documented estimate, not a value reported directly by
  this paper.
- **Where:** Still not implemented as its own preset — see
  HsiehKlauda2022's note above (the same "not this specific composition
  yet" applies).

## Studer2021

- **Used for:** ProMod3, adopted as ProtHub's sole gap-fill backend for
  rebuilding missing crystallographic loops. Selected after a head-to-head
  accuracy/speed benchmark against PyRosetta's KIC loop modelling — both
  backends rebuilding the same synthetic gaps (1, 3 and 5 residues, excised
  from 1UBQ so the true crystallographic coordinates were known ground
  truth), 3 trials per backend per gap length:

  | Gap length | ProMod3 backbone RMSD | ProMod3 time | PyRosetta backbone RMSD | PyRosetta time |
  |---|---|---|---|---|
  | 1 residue  | 0.212 Å (×3, identical) | ~2s | 1.03 Å avg (1.02–1.06) | 300–393s |
  | 3 residues | 0.416 Å (×3, identical) | ~3s | 1.90 / 0.94 / 4.25 Å | 214–364s |
  | 5 residues | 0.353 Å (×3, identical) | ~3s | 2.79 / 2.80 Å | 669–1315s |

  ProMod3 was more accurate at every gap length, orders of magnitude faster,
  and fully deterministic across repeated trials. PyRosetta's accuracy got
  *worse* rather than better as gaps lengthened, and its KIC sampling
  varied widely run to run on an identical input (the 3-residue case ranged
  3.3 Å peak to trough across 3 trials). On this evidence PyRosetta was
  dropped from the intended gap-filling workflow; its registration, sibling
  gap-fill module, and the UI's backend picker were later fully removed from
  the codebase too (`docs/DEVELOPMENT_NOTES.md` M23). ProMod3 is now the only
  gap-fill backend.
- **Where:** `core/gapfill_promod3.py`; `ui/panels/modeling_panel.py`'s
  "Fill missing residues" section; `ui/controllers/structure_repair_controller.py`.

## Dana2019

- **Used for:** SIFTS' residue-level PDB-to-UniProt correspondence, in two
  ways. (1) Cross-checked against DBREF's own `dbseqBegin`/`dbseqEnd`
  numbering as the basis for `construct.py`'s `fusion_holes()` — detecting a
  hole an engineered fusion/chimera construct leaves (e.g. a GPCR
  crystallized with a T4-lysozyme insertion, numbered protein-1..208/
  lysozyme-1002..1161/protein-222..291 all in one PDB chain) by finding
  where two DBREF stretches for the same accession leave a gap in
  accession-numbered coordinates. (2) SIFTS' `rcsb_polymer_entity_align`
  region list, plus the per-instance `auth_to_entity_poly_seq_mapping`, as
  the basis for `construct.py`'s `sifts_unaligned_runs()` /
  `sifts_fusion_holes()` — any stretch of a deposited chain that aligns to
  *no* reference region is construct (a tag or a fusion partner), and a jump
  in the native accession's own reference numbering between two aligned
  regions is native sequence a fusion partner displaced. This catches the
  common case the DBREF path misses: a fully-modelled fusion partner with no
  SEQADV, one self-referencing DBREF, and one UniProt accession (6S0L, the
  A2A receptor with an apocytochrome b562RIL insertion).
- **Where:** `core/rcsb_fetch.py` (acquisition + local caching, including the
  new `auth_to_entity_poly_seq_mapping` fetch),
  `core/construct.py` (`fusion_holes()`, `sifts_unaligned_runs()`,
  `sifts_fusion_holes()`, `*_hole_boundaries()` arithmetic),
  `core/rebuild.py` (`_fusion_boundaries`, waiving an internal
  gap-detection safeguard at a fusion hole's own anchors),
  `ui/controllers/structure_repair_controller.py` (Structure Report trim +
  fusion-hole merge).

## Chun2012

- **Used for:** The set of protein domains ProtHub recognises as
  crystallization fusion partners. This paper is the reference catalogue of
  GPCR fusion partners — T4 lysozyme, thermostabilized apocytochrome
  b562RIL (BRIL, which the paper introduces and shows to outperform the
  others), rubredoxin, flavodoxin, and *Pyrococcus abysii* glycogen
  synthase (PGS) — inserted into the third intracellular loop or a terminus
  to aid expression, stability and crystal packing. The bundled sequence
  library uses exactly this set; a run flagged as unaligned by SIFTS
  (see [[Dana2019]]) is named by matching it against these.
- **Where:** `core/fusion_partners.py` (`PARTNERS` dict + `identify()`),
  consumed by `core/construct.py`'s `sifts_unaligned_runs()`.

## Atilgan2001

- **Used for:** The Anisotropic Network Model itself — the analysis backing
  ProtHub's Analysis → Flexibility sub-tab. The 3x3 Hessian super-elements
  `-(r_ij ⊗ r_ij) / |r_ij|²` between nodes within a distance cutoff, uniform
  spring constant, and the low-frequency eigenvectors as the collective
  motions (mode shapes, per-residue mean-square fluctuation, dynamic
  cross-correlation). Both node sets ProtHub offers — all protein heavy
  atoms (~15 Å cutoff) and one node per residue at Cα (~13 Å) — follow this
  paper and its common practice.
- **Where:** `core/normal_modes.py` (`_anm_hessian`, `compute_modes`,
  `_collectivity`, `cross_correlation`, `perturb`), driven from
  `ui/controllers/normal_modes_controller.py`.

## TamaSanejouand2001

- **Used for:** The overlap coefficient `|v̂_m · δ̂|` between a normal mode and
  the observed conformational-change vector, and the cumulative overlap of a
  mode subspace — used to decide which modes carry a GPCR's inactive↔active
  transition ("activation modes") and to project the inter-state Cα
  difference onto them for an interpolation ensemble. This paper establishes
  that when a protein's motion is highly collective a single low-frequency
  mode reproduces the conformational change well, and quantifies it with
  exactly these coefficients.
- **Where:** `core/normal_modes.py` (`transition_analysis`,
  `transition_ensemble`), surfaced in the Flexibility sub-tab's
  "Conformational transition" section.

## VachaBerkowitzJungwirth2009

- **Used for:** The base composition for a mammalian plasma membrane
  preset — outer (exoplasmic) leaflet POPC:POPE:Sph:GM3:Chol = 40:10:15:10:25,
  inner (cytoplasmic) leaflet POPC:POPE:POPS:PIP2:Chol = 10:40:15:10:25.
  Simplified by dropping GM3 (ganglioside) and PIP2 (phosphoinositide),
  neither of which the current CHARMM36 topology pipeline / packmol-memgen
  lipid set support, with the remaining components rescaled proportionally
  to still sum to 100% per leaflet.
- **Where:** Not implemented — see SchottVerdugo2019's note above.

## Onufriev2004

- **Used for:** OBC2 (`igb=5`) as the Generalized-Born implicit-solvent term
  for the in-app whole-structure CHARMM minimization and the
  conformational-ensemble burst, via OpenMM's
  `CharmmPsfFile.createSystem(implicitSolvent=OBC2)`. Replaces a vacuum
  potential whose missing dielectric screening collapses an exposed
  charged/polar protein surface. Also the base GB model the implicit-membrane
  dielectric slab is layered onto — the OBC effective Born radius is left
  intact, only the solvent dielectric in the self-energy and screened-Coulomb
  terms is made position-dependent.
- **Where:** `core/loop_minimize.py` (`_load_charmm_system`,
  `build_clash_minimizer`), `core/conformers.py`; the "Solvent environment"
  selector in Geometry refinement. See `docs/IMPLICIT_MEMBRANE.md`.

## ImFeigBrooks2003

- **Used for:** The implicit-membrane dielectric-slab model. An atom's
  effective solvent dielectric switches from ~78.5 in bulk water to ~2 inside
  a defined membrane core (default 30 Å) over a logistic transition, as a
  function of its signed distance to the membrane midplane. Applied as an
  in-app relaxation environment for a transmembrane fold (a GPCR), whose
  lipid-buried exterior plain OBC2 GB over-solvates. Implemented by rewriting
  the two dielectric-bearing energy terms of OpenMM's OBC2 `CustomGBForce` to
  read a per-atom position-dependent dielectric (`wMem` computed value + `mem*`
  globals).
- **Where:** `core/implicit_membrane.py` (`apply_membrane_dielectric`,
  `MembraneModel`), threaded through `core/loop_minimize.py` /
  `core/conformers.py`; UI in `ui/panels/refinement_panel.py`,
  `ui/membrane_dialog.py`, and the viewer slab preview. See
  `docs/IMPLICIT_MEMBRANE.md`.

## TanizakiFeig2005

- **Used for:** Design justification and honest-limitations framing for the
  implicit membrane. HDGB (heterogeneous-dielectric GB) represents the full
  dielectric depth profile and non-polar cost of a bilayer; the ProtHub slab
  keeps only the first-order interior-vs-exterior dielectric contrast and is
  cited as approximating this — valid for a bounded minimization or short
  burst, not a membrane free-energy calculation.
- **Where:** `docs/IMPLICIT_MEMBRANE.md` (Scope and limitations); the module
  docstring of `core/implicit_membrane.py`.

## ZhangHermans1996

- **Used for:** The rationale and criterion behind "Hydrate buried sites…" —
  a buried protein cavity is worth a water when a group lining it has an
  unsatisfied hydrogen-bond donor/acceptor. Dowser's own test is a trial
  water's interaction energy against a threshold; `core/hydrate.py` uses
  hydrogen-bond geometry and steric clash directly instead (no force field),
  which encodes the same "this polar group has an empty coordination slot"
  idea. Also the internal-vs-surface distinction: a surface unsatisfied polar
  faces bulk solvent and needs no explicit water.
- **Where:** `core/hydrate.py` (`find_buried_hydration_sites`), the "Hydrate
  buried sites…" action in Modeling → Hydration. See `docs/BURIED_HYDRATION.md`.

## MorozenkoStuchebrukhov2016

- **Used for:** DowserX / Dowser++ — the modern re-implementation. Cited for
  the refined internal-vs-surface cavity classification and for iterative
  placement (add a water, re-scan, since a placed water can satisfy a group
  that then no longer triggers a second one). ProtHub does a single pass and
  notes the iterative version as an extension.
- **Where:** `docs/BURIED_HYDRATION.md` (scope/limitations); design reference for
  `core/hydrate.py`.

## Passaro2025

- **Used for:** Boltz-2 is the model behind the "Boltz-2" job kind (predict a
  single protein chain, optionally conditioned on a template structure, run
  locally or staged to a GPU cluster). The template-conditioning feature —
  Boltz-2's own `templates:` YAML key, used to bias a prediction toward a
  specific conformational state (e.g. an active-state GPCR) — is the reason
  the mmCIF template writer has to emit a SEQRES-complete `_entity_poly_seq`:
  Boltz-2 maps a template chain to the query by a **gap-free** local sequence
  alignment (`Bio.Align.PairwiseAligner`, gap scores −1000), which returns a
  single ungapped block, so a template whose `_entity_poly_seq` silently omits
  an unresolved internal loop (a GPCR's ICL3) aligns only up to that loop and
  the rest of the chain — including TM6/TM7/H8, the active/inactive difference —
  gets no conditioning. `force: true` + `threshold` (a distance restraint
  potential, Å) is the escalation when the default soft template is not enough
  to hold a state; ProtHub currently emits the soft form.
- **Where:** `core/boltz2_jobkind.py` (`_input_yaml`, the `templates:` block),
  `core/io_cif.py` (`write_cif` — the gap-spanning `full_sequence`),
  `ui/controllers/hpc_controller.py` (`_on_boltz2_use_current_structure`).
  Diagnosed against a real run's `boltz_results_*/processed/manifest.json`
  (`templates: [{query_st, query_en, ...}]`).

## Crowet2021

- **Used for:** Limonada (limonada.univ-reims.fr), the source for new
  explicit-membrane presets — preferred over generating fresh patches via
  CHARMM-GUI because its entries are already MD-equilibrated (not freshly
  packed) and its reuse terms are explicit ("cite the primary source");
  CHARMM-GUI's own terms of use could not be located on its site. ProtHub
  never bundles a copy of Limonada's files (no confirmed license covering
  redistribution of the deposited data itself, only the citation norm) —
  each preset with a `download_url` is fetched on demand straight from
  Limonada's own server, the same "fetch, don't redistribute" pattern
  already used for the CHARMM36 force field
  (`builds/charmm/toppar_download.py`).
- **Where:** `core/membrane_download.py` (module docstring has the full
  redistribution reasoning), `MembranePreset.download_url` in
  `core/membrane_embed.py`.

## YuKlauda2018

- **Used for:** The `pseudomonas_aeruginosa` explicit-membrane preset —
  composition (POPE 35.6% / PCPG 24.4% / POPG 17.8% / PCPE 13.3% / DPPE
  8.9%, symmetric) and the real, 400 ns-equilibrated structure itself,
  fetched via Limonada (see Crowet2021). *P. aeruginosa* is an ESKAPE
  pathogen, making this a directly medically-relevant target (antibiotic
  permeability). Water/ions are stripped on import to match every other
  preset's bare-lipid convention (solvated separately via the Waterbox
  panel); lipid coordinates/topology are otherwise used unmodified.
- **Where:** `core/membrane_embed.py` (`MEMBRANE_PRESETS["pseudomonas_aeruginosa"]`),
  `core/membrane_download.py`.

## Wang2018a

- **Used for:** The `stratum_corneum` explicit-membrane preset — the
  simplified three-component skin-barrier lipid matrix (ceramide/
  cholesterol/lignoceric acid, ~34/33/33%, symmetric) and the real, 350
  ns-equilibrated structure itself, fetched via Limonada (see Crowet2021).
  Directly relevant to transdermal drug delivery and dermatological work.
  Same strip/import convention as every other preset.
- **Where:** `core/membrane_embed.py` (`MEMBRANE_PRESETS["stratum_corneum"]`),
  `core/membrane_download.py`.

## Jo2008

- **Used for:** Cited alongside Pogozheva2022 because CHARMM-GUI's own
  biomembrane archive page (charmm-gui.org/?doc=archive&lib=biomembrane)
  states both as its citation requirement — this paper for the platform
  itself, Pogozheva2022 for the specific realistic membrane systems fetched
  from it.
- **Where:** `core/membrane_embed.py` (`MEMBRANE_PRESETS[...].citation_key`).

## Wacha2023

- **Used for:** The tool behind the CHARMM36-for-GROMACS force field port
  (the `.ff` directory `gmx pdb2gmx -ff <name>` needs) — the pre-built
  port itself is fetched from the MacKerell lab, not rebuilt from this
  tool; `charmm2gmx` is cited as the source of what makes that port exist
  at all. Used to enable a "native GROMACS" build path (`gmx pdb2gmx`
  directly on a plain structure) as an alternative to building a CHARMM
  PSF and converting it. Scoped deliberately to plain protein-only
  systems after confirming (both empirically and against CHARMM-GUI's own
  documented practice) that `pdb2gmx`'s own bond-detection has no
  reliable way to form a heme/metal coordination bond.
- **Where:** `prothub/builds/gromacsprep/ff_pool.py` (fetch + cache,
  including a narrow patch to ProtHub's own cached copy only — removing
  two blocks in `ethers.n.tdb`/`ethers.c.tdb` that collide by name with
  `pdb2gmx`'s own terminus auto-selection for any Met-starting/ending
  protein chain, a confirmed upstream bug, not a force-field change),
  `prothub/builds/gromacsprep/native.py` (`prepare_gromacs_input_native`,
  which refuses any confirmed heme/metal input outright rather than risk
  a silently incomplete topology — see `_guard_unsupported_metal_sites`).
  A separate, tested but not yet wired-up module,
  `prothub/builds/gromacsprep/metal_patch.py`, can post-process a
  generated `.top` to add the one coordination bond CHARMM36 has real
  parameters for (a canonical heme's axial histidine) when confirmed but
  missing — built for a possible future extension of the native route,
  not currently called by any production path.

## Pogozheva2022

- **Used for:** All 18 of this paper's realistic membrane systems, each its
  own explicit-membrane preset (`core/membrane_embed.py`'s
  `_charmmgui_archive_presets`) — the real equilibrated/production
  coordinate snapshot (`last.pdb`) and its matching topology
  (`step5_assembly.psf`, unchanged through equilibration/production),
  fetched from CHARMM-GUI's own permanent archive. Subsetting an
  already-built PSF (VMD's `writepsf` on a selection) rather than
  rebuilding topology from scratch is what makes the outer membrane's
  LPS/lipid-A chemistry usable without ProtHub's own CHARMM36 topology
  pool needing to cover it. Fetched on demand, never bundled into
  ProtHub's own distribution — same reasoning as Crowet2021's Limonada
  entries (the archive page states a citation requirement, not a
  confirmed redistribution license).
- **Where:** `core/membrane_embed.py` (`MEMBRANE_PRESETS`,
  `_charmmgui_archive_presets`), `core/membrane_download.py`
  (`download_charmmgui_archive_patch`, `charmmgui_archive_urls`).
