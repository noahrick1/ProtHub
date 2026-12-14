# Buried hydration (Modeling → Hydration)

A deposited structure resolves ordered water unevenly — a 1.6 Å crystal has a
full pocket, a 3.5 Å cryo-EM map has almost none — and a step that needs those
waters inherits that unevenness:

- The implicit-membrane minimization (`IMPLICIT_MEMBRANE.md`) puts a flat
  low-dielectric slab over the whole bilayer span, so a GPCR's orthosteric and
  sodium pockets are told they are lipid. The polar/charged residues lining
  them relax against ε≈2 instead of against water and drift toward a dehydrated
  geometry — unless the buried crystal waters that H-bond them are present.
- A docking receptor prepared across a panel of targets carries a different
  number of pocket waters per target purely from crystallographic method and
  resolution, which is a cross-target artefact in any score comparison.

**Hydrate buried sites** places the *structurally-justified* waters
prospectively — where a buried protein hydrogen-bond group has **no partner**,
i.e. where a water is doing real work rather than filling bulk. It is a
geometry-only take on the idea behind Dowser (Zhang & Hermans 1996) and its
successors (DowserX, Morozenko & Stuchebrukhov 2016): those score a trial
water's interaction energy against a threshold; this uses hydrogen-bond
geometry and steric clash directly, which needs no force field and encodes the
same rationale ("this polar group has an empty coordination slot").

`prothub/core/hydrate.py` is the implementation (numpy + scipy, Qt-free);
`prothub/ui/hydration_dialog.py` is the review dialog. Run it **before Generate
PSF** — it adds oxygen-only `HOH` residues, and psfgen builds their hydrogens
and segments them exactly like crystallographic water.

---

## The pipeline

1. **Elements and bonds** are perceived from coordinates (`core/bonds.py`),
   ignoring CONECT records.

2. **Protein polar atoms are classified** as hydrogen-bond donors, acceptors, or
   both, from a residue+atom-name table: backbone `N` (donor) and `O`/`OXT`
   (acceptor); side-chain `SER`/`THR` `OG`/`OG1` and `TYR` `OH` (both), `ASN`/
   `GLN` amide O (acceptor) and N (donor), `ASP`/`GLU` carboxylate O (acceptor),
   `LYS` `NZ`, `ARG` `NE`/`NH1`/`NH2`, `TRP` `NE1` (donors), `HIS` `ND1`/`NE2`
   (both), `CYS` `SG` (weak acceptor). CHARMM and protonation-state variant
   names (`HSD`, `GLUP`, `LYN`, …) normalise onto the base residue.

3. **Unsatisfied groups** are found: a polar atom with no partner within 2.5–3.5 Å
   that is (a) a complementary role — a donor needs an acceptor — or an existing
   water oxygen, and (b) not its own 1-2 / 1-3 bonded neighbour. Crystal
   structures have no hydrogens, so the test is distance and role, not
   directionality. A backbone carbonyl is allowed two partners before it counts
   as satisfied; everything else, one.

4. **Buried groups are kept**: at least 12 protein heavy atoms within 4.5 Å (the
   same enclosure proxy `core/solvent.py` uses to tell a buried crystal water
   from a surface one). A surface unsatisfied polar just faces bulk solvent and
   needs no explicit water. An optional region selection restricts the scan to
   e.g. a pocket around a ligand.

5. **Nearby unsatisfied groups cluster** (within 5 Å of each other), so one water
   can be proposed to bridge a set of them rather than one per atom.

6. **A water is placed per cluster.** Trial positions are the least-squares
   distance-2.8 Å optimum for the cluster plus a Fibonacci ring of 48 directions
   at 2.8 Å around each member. Each trial is kept only if it makes no steric
   clash (closer than 2.3 Å to a polar heavy atom, 2.7 Å to any other), does not
   duplicate an existing water (within 2.2 Å), and lands 2.4–3.4 Å from at least
   `min_hbonds` of the cluster's own unsatisfied members (default 2 — a genuine
   bridge; a single contact is accepted only for a very deeply buried group).
   The trial that satisfies the most members with the best geometry wins.

7. Sites are ranked by number of hydrogen bonds and burial; near-duplicate
   placements are dropped. The dialog shows them, ticks the bridging ones by
   default, and marks the positions in the viewer.

8. **Chosen sites are added** as oxygen-only `HOH` residues (`mda.Merge`), each
   taking the chain of its nearest protein atom, with fresh resids past the
   existing maximum. This is one reversible `EditComponent`; because it changes
   the atom set it detaches any attached PSF, same as gap filling.

## Scope and limitations

- **Not a full Dowser.** No general grid cavity scan — a water in an enclosed
  hydrophobic cavity with no nearby unsatisfied polar group is not found. No
  interaction-energy criterion, no iterative re-placement (a water added in one
  pass could satisfy a group that then no longer triggers a second water), no
  orientation optimisation. It targets the high-precision case: a buried polar
  group with an empty coordination slot, which is the one a binding pocket
  depends on.
- **Distance-only hydrogen-bond test.** Without hydrogens, donor/acceptor
  directionality is not checked, so a placed water can occasionally sit at a
  geometrically plausible but chemically poor angle. The downstream hydrogen /
  whole-structure minimization settles the exact position (waters are rigid
  during that minimization, but free to reorient and shift).
- **These are model waters, not density.** They are recorded in the processing
  history (`Add N buried water(s)`), so a PDB written later carries a REMARK
  naming them.
- **One water per cluster.** A large, extended unsatisfied network gets a single
  bridging water at its best-satisfying point, not a full chain of them.

## References

- **Zhang & Hermans (1996)**, *Proteins* 24:433–438 — Dowser: hydrating internal
  protein cavities, keeping a trial water where its interaction energy clears a
  threshold.
- **Morozenko & Stuchebrukhov (2016)**, *Proteins* 84:1347–1357 — DowserX /
  Dowser++: the modern re-implementation, the internal-vs-surface distinction,
  and iterative placement.
