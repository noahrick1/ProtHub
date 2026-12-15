# ProtHub — Development Notes

A living design record for future sessions. Read this first. It captures the
*why* behind the architecture, the invariants that must not be broken, the
testing workflow, hard-won gotchas, the project conventions (§6), and a
chronological log of every milestone (§7). Everything here is done; open items
that haven't been started live in `BACKLOG.md`.

---

## 1. Purpose & context

ProtHub is a desktop GUI for preparing molecular systems for MD simulation with
the **CHARMM force field** and **NAMD**. It exists to fix concrete pain points
the user hit in the VMD + TopoTools + psfgen workflow:

1. Merging structures needs external tools (TopoTools).
2. PSF integrity depends on the *order* files are loaded.
3. No undo when you move/edit atoms.
4. Bundled topologies are sparse.
5. No built-in clash detection.

Each pain maps to a design principle (see §3).

## 2. Locked decisions

- **Desktop app**: PySide6 shell with an **embedded NGL viewer** (QtWebEngine +
  QWebChannel bridge). Chosen over Mol\* for simpler live-coordinate/picking
  integration; over a web app for a local file-prep tool.
- **Logic in Python**: MDAnalysis + ParmEd (+ RDKit available) do structure I/O,
  selections, analysis. NGL only renders and reports picks.
- **Topology pool**: full **CHARMM36 `toppar`** (downloaded from the MacKerell lab,
  M8) matched by residue name, plus a user drop-in folder. No *auto*-parameterization
  of novel ligands, but ProtHub exports a ligand MOL2 to feed the CGenFF server, then
  you import the returned `.str` (M8).

## 3. Architecture & invariants

Everything the user loads goes **into one canonical model** (`Assembly`). Nothing
depends on load order. Every edit is a **reversible command**.

```
prothub/
  core/
    assembly.py    Assembly + Component (wrap MDAnalysis Universe); clean_pdb()
    history.py     UndoStack + Command protocol
    commands.py    EditComponent / AddComponent / RemoveComponent / (MacroCommand)
    presets.py     water/ion/hydrogen/altloc/duplicate drop-index helpers
    selections.py  [M2] NamedSelection + SelectionStore + set algebra
    align.py       [M6] superposition
    clashes.py     [M5] KD-tree clash detection (bonds via bonds.perceive_bonds)
    bonds.py       distance-based bond perception (robust to unknown elements)
    mda_selections.py  custom keywords: ligands / ions / lipids
    rebuild.py     fill short missing residues from crystal SEQRES (PDBFixer)
    loop_minimize.py  AMBER ff14SB local refinement of built residues + shell
                      (region-extracted, PropKa protonation, streamable)
    metals.py      [M8] geometry detection of metal coordination (donors, heme)
    io_mol2.py     [M8] ligand -> CGenFF-ready MOL2 (OpenBabel CLI / RDKit)
    io_pdb.py      [M3] clean PDB export (write_pdb adds CONECT for perceived bonds)
  builds/            # Phase 3: pluggable build targets, one subpackage per
                     # force field/tool -- moved out from under prothub/
                     # directly so a UI import doesn't need two differently-
                     # aliased same-named "backend" modules (psf.backend vs
                     # amberff.backend). Internal filenames unchanged by the move.
    charmm/          # was prothub/psf/ -- CHARMM36/psfgen, still what "psf"
                     # means everywhere else in this file (PSFResult,
                     # generate_psf(), Component.psf_path, ...); only the
                     # package's own location moved, not those names.
      toppar.py      [M8] 3-layer pool (base + downloaded MacKerell + user drop-ins);
                     resname/PRES index + select_topologies() minimal-cover resolver
      toppar_download.py  [M8] fetch/extract newest MacKerell CHARMM36 toppar tarball
      patches.py     [M8] metal-coordination patches (generic PRES / library PHEM)
      psfbuilder.py  PSF gen (psfgen backend): autopsf + optional 2nd psfgen
                     metal-patch pass -> PSFResult
      backend.py     picks the PSF backend (psfgen / openmm) and validates the result
      validate.py    backend-agnostic PSF checks (net + per-residue charge, CMAP
                     presence, bonds-per-atom, bond geometry, atom typing)
      charmm_stream.py  low-level CHARMM RTF/stream statement parser (multi-group
                     lines, PRES/RESI blocks, PatchSpec)
      openmm_psf.py  PSF gen (openmm backend): VMD-free; assembles the pipeline
      openmm_typer.py    recovers CHARMM atom types out of ForceField.createSystem
      openmm_ligand.py   CHARMM .str -> OpenMM XML (+ H-placement tables), cached
      openmm_patches.py  applies CHARMM PRES patches to an OpenMM Topology/System
      openmm_struct.py   builds the PSF's bonded sections (bonds from the topology,
                     angles/dihedrals enumerated, impropers/CMAP from RTF cards)
    amberff/         # Phase 3: AMBER build target (tleap) -- see §5's Gotchas
                     # entries for the two real, hard-won findings in here
                     # (tleap's own residue-addressing scheme; a PDB CONECT-
                     # record leak from viewer-only perceived bonds)
      pool.py        AmberTools presence, $AMBERHOME resolution, fixed leaprc lines
      chemistry.py   protonation/disulfide resname rewrites, TER placement,
                     tleap_positions(), metal-site simple/complex classification
      ligand.py      antechamber/parmchk2 GAFF2 + AM1-BCC pipeline, content-
                     hash-keyed cache (no source file to check mtime against)
      backend.py     the tleap subprocess builder -> AmberResult
      resync.py      keeps Component.artifacts["amber"] in sync with edits
      validate.py    backend-agnostic prmtop/inpcrd checks, mirrors charmm/validate.py
  viewer/
    ngl_host.html  NGL + QWebChannel; NGLApp.* JS API
    bridge.py      ViewerBridge (QObject; JS -> Python slots -> Qt signals)
    viewer_widget.py  ViewerWidget (Python -> JS via runJavaScript; ready-queue)
    representations.py  RepEntry + default_reps() (VMD-style per-structure reps)
  ui/
    main_window.py     orchestrates model + undo + viewer + panels
    theme.py           anthracite+red QSS (apply_theme in app.py); dock panels
                       are wrapped in QScrollArea by MainWindow._dock (no clipping)
    panels/model_panels.py       StructurePanel, EditPanel
    panels/selection_panel.py    SelectionPanel (M2 named selections + pick)
    panels/representation_panel.py  RepresentationPanel (VMD-style rep list)
    panels/transform_panel.py    TransformPanel (M4)
    panels/align_panel.py        AlignPanel (M6)
    panels/clash_panel.py        ClashPanel (M5)
    panels/modeling_panel.py      ModelingPanel — the "Modelling" tab (fill + refine + solvate/ionize)
    panels/system_build_panel.py [M8, renamed Phase 3] SystemBuildPanel — the "System
                                 building" tab (build-target picker, pool / MOL2 /
                                 metals / protonation); was psf_panel.py/PsfPanel
  # Layout: LEFT column — Structures (top); a Selections/Representations tab pair
  # (tabifyDockWidget, tabs on TOP via setTabPosition(Left, North), docked with
  # _dock(..., scroll=False) so the panels are fixed and only their inner list
  # scrolls); Picked atom (bottom, split). A QTabBar on the 2nd toolbar
  # row selects a tool (Edit / Transform / Align / Modelling / Clashes / PSF)
  # shown in a right-side
  # QStackedWidget (self.tool_dock, title synced to the tab). Add future tools as
  # a tab in _make_panels.
  #
  # Representations: each structure owns an ordered list of RepEntry
  # (selection, style, color, opacity, visible) in MainWindow._reps[name],
  # seeded by default_reps() on load. RepresentationPanel edits the CURRENT
  # structure's list (select a row → editors; live edits emit updateRequested;
  # Add/Delete/visibility checkbox). MainWindow._viewer_reps() evaluates each
  # row's MDAnalysis selection to atom indices and pushes an NGL `@index` rep, so
  # rows survive transforms (indices stable) and re-resolve after prunes/merges.
  # `set_representations`/applyReps clears all reps on the component, so
  # _apply_structure_reps re-applies the highlight overlay after it.
  resources/  ngl.js (vendored 2.3.1); toppar/charmm36/ (downloaded MacKerell
              CHARMM36 pool, runtime-populated) + toppar/user/ (drop-ins)
  examples/   1UBQ.pdb, 3PTB.pdb
  app.py      entry point
```

### Invariants (do not break)

- **Universe is swapped by reference, never mutated in place.** Component edits
  build a *new* subset `Universe` (via `mda.Merge`) and swap it in; the old
  object is retained by the command for O(1), exact undo. See
  `EditComponent` in `commands.py`.
- **Generate PSF builds fresh from the canonical model, order-independent** (M7)
  — the PSF is never built incrementally from a prior PSF. Two interchangeable
  backends produce it (`psf/backend.py`): psfgen via VMD, the default wherever
  VMD is installed and the reference the other is checked against, and OpenMM
  for machines that can't install VMD. Both honour the same
  `generate_psf(...) -> PSFResult` contract, and every build is checked by
  `psf/validate.py` regardless of which produced it.
- **Once built, a PSF *is* carried as state** (`Component.psf_path`/
  `psf_pdb_path`, set by Generate PSF/Solvate/Ionize/Attach PSF…) — deliberately
  so downstream tools (minimization, PDBQT export, HPC handoff) can reuse it
  without re-running psfgen on every click. The risk that creates — an edit
  after generation silently drifting the PSF out of sync with the component's
  atom set — is handled at the one place both `prune_command` and
  `EditComponent` funnel through (`commands.py`): an atom-removing edit
  re-syncs the attached PSF via `psf/resync.py` (parmed-strips it to the same
  kept-index subset, safe because psfgen writes a PSF in exactly its input
  universe's order, see that module's docstring); any other atom-set-changing
  edit (gap fill, mutation revert — new atoms need real CHARMM typing, which
  only psfgen can do) detaches it instead of carrying it forward stale. A pure
  attribute/coordinate edit (occupancy/beta, positions) passes
  `atoms_changed=False` and never touches the PSF pointer at all.
- **The viewer always renders what `to_pdb_string()` produces**, i.e. the model
  is the single source of truth. Loading routes file -> `Assembly.create_component`
  -> `to_pdb_string()` -> NGL. Never push raw file bytes to NGL.
- **Core (`prothub/core/*`) imports no Qt** and is headless-testable.

### Undo/redo model

`UndoStack.push(cmd)` runs `cmd.do()` and records it; `undo()`/`redo()` walk the
stack. Commands expose `affected()` (component names) and `structural` (whether
the component set changed). The UI calls `_sync_all(force_reload=affected)` after
every stack movement to reconcile the viewer minimally.

## 4. Environment, running, testing

- **Real environment spec** at the repo root: `environment.yml` (primary —
  conda/mamba, covers the whole stack including VMD from conda-forge in one
  command) and `pyproject.toml` (pip-only fallback + the `prothub` console-
  script entry point + packaging scope, deliberately excluding `tests/`
  from what actually gets installed). See `README.md`'s Installation
  section and `VMD.md` for the licensing reasoning behind why VMD is
  handled separately from everything else. `./install.sh` is the one-step
  installer: creates/updates the `environment.yml` env, wires up a
  `~/.local/bin/prothub` wrapper so plain `prothub` works without activating
  the environment, and adds a desktop menu entry + icon
  (`prothub/resources/icon.svg`, `prothub.desktop`).
- **Launch-method policy: every way to start ProtHub runs the same code *and*
  the same runtime.** All launch paths run the same editable install — the
  only thing that ever differed was which Python/Qt they picked up, and that
  bit hard once (icon on a newer bundled Chromium → blank viewer; `run.sh` on
  base's older one → fine; see §5). So: the conda `prothub` env is the
  **reference runtime**. `install.sh` records its interpreter in
  `./.prothub_python` (gitignored); `run.sh` and `tests/run_tests.sh` both
  resolve, in order, `$PROTHUB_PYTHON` → `.prothub_python` → a `prothub` env in
  a standard conda location → `.venv` (the pip-only fallback). Launcher scripts
  now do nothing but pick the interpreter — every environment tweak lives in
  `prothub/app.py` / `prothub/viewer_boot.py` (`configure_qt_paths`,
  `configure_dbus`, `apply_chromium_flags`, `settings.apply_process_defaults`),
  so no launcher can forget one. `prothub --doctor` prints the resolved runtime
  (interpreter, PySide6 provenance + Chromium version, tool paths, settings);
  a condensed `[prothub] …` line prints on every launch (complements the
  viewer's own `[NGL] WebGL renderer: …` line). `environment.yml` pins
  `python=3.12.*` so the solver can't drift between machines.
- The dev checkout also carries a `.venv` (a `--system-site-packages` venv over
  Anaconda base) — only the pip-only fallback now, kept working by
  `find_vmd()` / `find_obabel()`'s `sys.executable`-based fallback (see §5).
- **Headless testing pattern** (used throughout). The core is tested directly.
  The Qt/NGL layer is tested offscreen:
  ```
  QT_QPA_PLATFORM=offscreen
  QTWEBENGINE_CHROMIUM_FLAGS="--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu"
  PYTHONPATH=<repo> <PY> <script>
  ```
  where `<PY>` is the conda `prothub` env's python (the runtime users get);
  `.venv/bin/python` also works. `tests/run_tests.sh` resolves `<PY>` the same
  way `run.sh` does; each `test_ui_*.py` header calls
  `viewer_boot.configure_qt_paths()` before importing PySide6 (needed for the
  conda env's PyPI wheel, a no-op for a conda-forge PySide6).
  **WebGL does not work offscreen**, so *rendering* can't be verified headlessly —
  but NGL's **parser does** (`NGL.autoLoad(blob)` needs no WebGL), which lets us
  verify residue classification, selections, etc. Anything visual (cartoon looks
  right, drag works) must be confirmed by the user on their display (`:1`).
- **Test suite**: `tests/` (`test_core.py`, `test_selections.py`, the
  `test_ui_*.py` family); run all with `./tests/run_tests.sh` — it fans the
  files out across all CPUs by default; `PROTHUB_TEST_JOBS=3 ./tests/run_tests.sh`
  caps that (each UI file spawns an offscreen Chromium, so the full fan-out can
  starve a desktop / crash the editor). The UI-wiring
  tests each drive the real `MainWindow` offscreen under one `QApplication`,
  split by controller (`test_ui_session.py` for Session/Transform,
  `test_ui_structure_repair.py`, `test_ui_system_build.py`,
  `test_ui_refinement.py` for the System-build guest sections,
  `test_ui_analysis.py`, `test_ui_hpc.py`, and `test_ui_layout.py` for the
  cross-cutting panel-overflow check) — a single monolithic `test_ui.py` grew
  to 35 phases / ~157s serial before the split; run just the file for the
  controller you're touching, not the whole family, for a targeted check.
  Add a phase/assertion to whichever file owns that controller for every new
  milestone. (Do NOT leave tests in the session scratchpad — it is wiped.)
  Historical references to `test_ui.py::phase_X` in this document (the §5
  gotchas and the §7 milestone log, describing work done before the
  2026-08-24 split) name a phase that still exists, just now in one of the
  files above rather than the original monolith — left as originally written
  since they're a record of what happened at the time, not a live pointer.

## 5. Gotchas / lessons learned

- **VMD's `pdbx` plugin rejects valid mmCIF; CIF I/O is gemmi-only now.**
  Found when a real Boltz job's `template.cif` loaded in nothing. Two halves:

  **(a) The reader.** `core/cif_convert.convert_cif_to_pdb` used to shell out
  to `vmd -e ... ; mol new file type pdbx ; writepdb`. VMD's `pdbx` molfile
  plugin is a hand-rolled C parser that fails on standards-compliant files
  (see (b)), cost a ~1 s VMD startup per load, and renumbered residues to
  1..N. **Replaced with gemmi** (`read_structure` → keep model 1 →
  `write_minimal_pdb`): no subprocess, keeps the deposited auth numbering, and
  reads even the files VMD chokes on. `assembly.create_component` is
  unchanged (same `ConvertResult` contract); `.cif` loading no longer needs
  VMD at all.

  **(b) The writer.** `core/io_cif.write_cif` builds the Boltz-2 template CIF
  via gemmi. Three gemmi defaults each break a downstream reader (Boltz's
  parser, or VMD/PyMOL/Chimera if the file is opened there) and had to be
  overridden:
  1. gemmi's default write **style emits no `#` section separators**. VMD's
     `pdbx` molfile plugin (`parseNumberAtoms`) counts atoms by reading rows
     after the `_atom_site` header *until a line starting with `#`*; with none
     it reads to EOF, returns −1, and fails with `pdbxplugin) Could not get
     atom number`. **Fix:** `doc.write_file(path, gemmi.cif.Style.Pdbx)`.
  2. `assign_label_seq_id()` leaves every `_atom_site.label_seq_id` as `.`
     unless each polymer entity's `full_sequence` is populated **first** — `.`
     is invalid for a polymer. The old code set `full_sequence` *after* the
     call. **Fix:** fill it in before — with the **gap-spanning** sequence
     (see below).
  3. `setup_entities()` names each polymer subchain `<chain>xp` (e.g. `Axp`);
     a tool mapping `label_asym_id` onto the display chain then shows the
     structure on a mangled chain. **Fix:** collapse every subchain back to
     its auth chain id (remap `entity.subchains` too).

  **`full_sequence` / `_entity_poly_seq` must span unresolved internal loops,
  or a GPCR template silently loses TM6–H8.** Boltz-2 reads the template chain
  sequence from `_entity_poly_seq` (via `entity.full_sequence`), then aligns it
  to the query with a **gap-free** local aligner (`Bio.Align.PairwiseAligner`,
  `open_gap_score = extend_gap_score = -1000` — it only ever returns one
  ungapped block). A GPCR crystal/cryo-EM template almost always lacks ICL3
  (a ~50-residue disordered loop between TM5 and TM6). If `_entity_poly_seq`
  just concatenates the resolved residues, TM5 is fused straight to TM6 in the
  template sequence; the query still has ICL3, so the aligner cannot get past
  it and truncates the whole match at the loop. Result: only TM1–TM5 (the
  extracellular half, which barely differs between states) is template-mapped,
  and **TM6/TM7/H8 — the entire active/inactive difference — get no
  conditioning**, so the model relaxes to the MSA-prior (inactive) state.
  Confirmed against a real run: `boltz_results_*/processed/manifest.json`
  showed `templates: [{query_st: 24, query_en: 214, ...}]` for a 370-residue
  query. **Fix:** `write_cif` walks each subchain and, on every jump in
  `auth_seq_id`, inserts one `UNK` per missing position into `full_sequence`.
  `label_seq_id` then counts across the loop the way deposited mmCIF does (so
  it is contiguous only for a fully-resolved chain), and the template aligns
  across the full receptor. `auth_seq_id` still carries the real numbering.
  Existing templates must be **regenerated** — this is a write-time fix, the
  old files have the squashed `_entity_poly_seq` baked in.

  `tests/test_io_cif.py` asserts all of this (3PTB/4MDD are the gapped/offset
  fixtures — `label_seq_id` spans ≥ the auth range, `_entity_poly_seq` carries
  the `UNK` run) and loads the file in VMD directly when present;
  `tests/test_cif_convert.py` covers the gemmi read path with no VMD.

- **NGL cartoon disappears with MDAnalysis-written PDBs.** MDAnalysis emits
  `COMPND` records; NGL parses them into "entities" and, lacking `SEQRES`, marks
  them non-polymer. Because NGL trusts entity classification over per-residue
  type, `polymer` matches 0 residues (empty cartoon) and `ligand` matches the
  whole protein (ball+stick). **Fix**: `clean_pdb()` strips everything except
  coordinate/essential records before handing PDB to NGL. Keep it that way; any
  future CIF/PDB export path must not reintroduce `COMPND`/entity records into
  what NGL receives. (Verified via `NGL.autoLoad` classification probes.)
  `core/io_cif.py` (M30, mmCIF export for Boltz-2 templates) is fine on this
  count: it consumes the already-cleaned PDB string and its output is a
  terminal file export that never reaches NGL. If a CIF ever *does* become a
  viewer input, note that gemmi's mmCIF carries `_entity`/`_struct_ref`
  blocks that are the mmCIF equivalent of exactly the entity records this
  gotcha is about.
- Representation selections in NGL use **NGL's** language (`polymer`, `ligand`,
  `ion`, `water`, `@1,2,3` for atom indices), *not* MDAnalysis's. So the whole
  app speaks **one** language (MDAnalysis) by evaluating every rep/selection to
  atom indices in Python and pushing `@i,j,k` (language-agnostic) to NGL. This is
  how the Representations panel, highlights and clashes all work. Trade-off: a
  whole-protein cartoon becomes a long `@…` string; fine for prep-scale systems.
- **Live coordinate frames go to NGL as base64 float32, not a JSON list.** Every
  animation path (trajectory playback, normal-mode animation, conformer burst,
  transform nudges) calls `ViewerWidget.update_coordinates` on a QTimer. Two
  earlier costs on that per-frame path: a Python `[round(float(v),3) for v in
  arr.ravel()]` loop (150k+ boxed-scalar iterations for a solvated box) and
  `json.dumps` of that list into a multi-MB **JS array literal** that V8
  re-tokenizes every frame. Now: `base64(arr.astype('<f4').tobytes())` → the
  page gets a string literal and `atob`s it into a `Float32Array`
  (`NGLApp.updateCoordinates`). float32 is the quantisation (≈7 sig. digits, so
  the explicit rounding is gone). The JS side guards on
  `coords.length === structure.atomCount * 3` and drops a mismatched frame.
- **NGL `hoverTimeout` is raised from 0 to 200 ms** (`Stage({ hoverTimeout: 200 })`).
  The hover tooltip (residue/atom label) stays on — it is a wanted feature — but
  NGL's hover pick does a synchronous `gl.readPixels`, and at the default
  `hoverTimeout: 0` that fires on every transient cursor pause (including the
  moment a rotate/pan sweep ends), stalling the GPU. At 200 ms the pick only
  runs once the cursor has genuinely settled. Fully disabling hover
  (`tooltip: false, hoverTimeout: -1`) was tried and reverted — it removed the
  preview.
- **Playback ticks skip the full trajectory-panel refresh.** `_traj_tick` calls
  `TrajectoryPanel.set_frame` (slider value + frame label only), not
  `_refresh_trajectory_panel` (attach state, filename, button text — all
  invariant during playback). The full refresh still runs on play/pause/
  attach/detach.
- **`MDAnalysis.guess_bonds` raises on unknown atom types** (e.g. `FE`, common
  in real PDBs) — it needs a vdW radius per *type* and throws on the first
  missing one. That used to leave the structure with **zero** bonds, so the
  clash detector (which excludes 1-2/1-3/1-4 pairs) flagged *every* covalent
  bond. Fixed by `core/bonds.py::perceive_bonds`: guess elements from names,
  then bond by `lower < d < 0.55*(vdw_i+vdw_j)` with a default radius for unknown
  elements (+ explicit S–S ≤2.4 Å). Coordinate-only, never throws — the same
  perception NGL uses to draw bonds. `clashes.py` and `io_pdb.py` both use it;
  never reintroduce `MDAnalysis.guess_bonds`. VMD/PDB files without CONECT are
  handled transparently, and `write_pdb` emits CONECT from perceived bonds.
- **Clash detection must exclude hidden components.** `find_clashes` treats
  every component it's given as unbonded relative to every other — correct
  for genuinely assembled structures, but `MainWindow._on_detect_clashes` used
  to pass `self.asm.components` unfiltered. Once Merge/Solvate/Ionize/Generate
  PSF all started *hiding* their source component while adding a derived one
  at nearly the same coordinates (the established add-as-new-structure
  pattern), that hidden source sat almost exactly on top of its own visible
  successor — and since cross-component atoms are never "bonded", clash
  detection flagged that near-total self-overlap as real clashes against
  everything else on screen. Measured on a plain Generate PSF (1UBQ): 67 real
  clashes (guessed-hydrogen placements — see below) ballooned to 5085 once the
  auto-hidden source got counted too. **Fix**: filter to `c.visible` before
  calling `find_clashes`, matching what `_merge` already did
  (`[c for c in self.asm.components if c.visible]`) — `find_clashes` itself
  stays generic; visibility filtering is the caller's job. Regression test:
  `tests/test_ui.py::phase_clash_visibility` (two exact-duplicate 3PTB loads,
  clashing everywhere; hiding one drops it back to baseline).
- **Freshly-built PSF hydrogens are frequently clashy — this is normal, not a
  bug.** `psfgen`'s `guesscoord` places any atom missing from the input
  (nearly all new hydrogens, including every crystallographic water's, which
  X-ray essentially never resolves) from idealized internal coordinates with
  **no steric check** against the actual local environment. Measured on
  1UBQ: crystal structure alone has 2 clashes; after Generate PSF (+745
  atoms) that's 67, and 65 of those 67 involve a newly-added hydrogen. This
  was previously invisible (the generated PSF was never loaded back into the
  live model), and only became visible once Generate PSF started
  auto-loading its result (see M9). `psfbuilder.py` already surfaces this via
  `PSFResult.warnings` ("N atoms had guessed coordinates … run a short
  minimization before dynamics") — there is currently no in-app action that
  performs that minimization for a plain Generate PSF output specifically
  (`loop_minimize.build_minimizer` only targets newly-*rebuilt* loop
  residues); NAMD's own minimization stage downstream is the real remedy
  today.
- **PDB insertion codes silently corrupt residues in Generate PSF.** User
  report: "there are missing residues in the generated structure." Root
  cause found via 3PTB (chymotrypsin-family numbering — common in serine
  proteases and antibody numbering schemes): a residue like `184A`, inserted
  to keep homolog-comparable numbering fixed even though this specific
  protein has an extra residue there, is a real, physically-bonded, distinct
  residue from plain `184` (confirmed: the ~1.33 Å peptide-bond distance
  between them is completely normal) — not a duplicate/altLoc. But `psfgen`
  keys residues by `(segid, resid)` alone with no concept of the insertion
  *letter*, so `184` and `184A` collide from its point of view: confirmed via
  the raw log (`psfgen) Warning: failed to set coordinate for atom CB
  TYR:184 …`), which silently drops the colliding residues' sidechains rather
  than erroring cleanly (3PTB: 225 → 222 non-water residues, no error
  reported). Confirmed this is *not* a regression from anything in this
  session — none of the files in the PSF-generation path had been touched;
  MDAnalysis loads/writes the insertion code correctly, and even VMD's own
  `atomselect` resolves the two residues correctly — the ambiguity is
  strictly inside psfgen's own residue-matching. **Fixed** in
  `psfbuilder.py::_renumber_insertion_codes`: detect any insertion code,
  and — only for chains that actually have one — renumber every residue from
  the first insertion code onward by a running +1 (walking residues in file
  order, which reflects the real backbone connectivity, not the numeric
  label order — 3PTB's file order is `184A` *then* `184`, insertion-before-
  base). No atom is added, removed, moved, or reordered; only the resid
  label shifts. Surfaced as a `PSFResult.warnings` entry per renumbered
  residue (which residue, what it became), shown in the Generate PSF dialog.
  First version of the fix had an off-by-one (bumped the offset *before*
  placing the insertion-code residue itself, so it collided with the very
  residue it was meant to free up) — caught by asserting exact residue
  counts and full sidechain atom counts against the real structure, not just
  `ok=True`. Chains without any insertion code (e.g. 1UBQ) are left
  completely untouched. Tests: `tests/test_psf.py`'s
  `_renumber_icodes_unit_test` (Qt/VMD-free, a synthetic 183/`184A`/184/185
  case) plus a VMD-gated check against real 3PTB (residue count preserved,
  TYR185/LYS190/GLN224 have their full sidechain atom counts).
- **Rebuilding missing residues** (`core/rebuild.py`, Rebuild tool tab) uses
  PDBFixer, which needs `SEQRES` — stripped by `clean_pdb` and not kept by
  MDAnalysis — so it runs from `Component.source` (the original file), NOT the
  in-memory universe. It therefore rebuilds from the original coordinates and
  discards prior edits to that component (do it as an early step). It scans
  `fixer.missingResidues` at any length (optionally excluding termini via
  `insertAt==0` / `==chain_len`; a gap that cannot physically close between its
  anchors is still reported, just not offered as fillable), clears
  `missingAtoms`/`missingTerminals` so only whole missing residues are built
  (existing atoms untouched, no H), then emits an undoable `EditComponent`.
  **Per-gap workflow**: `scan_gaps(universe,
  source, …)` and `fill_gaps(universe, source, targets)` work from the *current*
  universe with `source`'s SEQRES **re-injected** (`_fixer_from_universe`), so
  filling one gap **accumulates** onto already-filled/minimised ones (the
  in-memory universe has no SEQRES on its own). Gaps are identified across runs
  by `Gap.identity = (chain, anchor_before, anchor_after)` (stable crystal resid
  numbers), matched to PDBFixer's `missingResidues` keys via `_gap_identity_map`.
  The panel lists gaps (selectable); "Fill selected" fills one, "Fill all" fills
  every gap within the limit; the list re-scans after each fill so filled gaps
  drop off; each fill adds its own yellow rep and arms Minimize for just those
  residues. Guardrails: an internal gap is skipped if
  its anchor Cα–Cα distance exceeds `3.81*(n+1)` Å (physically unclosable —
  `feasible_span`), and every kept gap is tagged by reliability (`_quality`:
  ≤4 reliable / 5–8 use with care / >8 or long terminus = unreliable), since
  PDBFixer is not a real loop modeller. Optional deps: `openmm`+`pdbfixer`
  (`HAVE_PDBFIXER` guard; `test_rebuild.py` skips the integration part without
  them but still tests the pure span/tier logic). UX: **Scan** draws a red
  marker sphere per gap at the midpoint of its flanking anchor Cα atoms
  (`Gap.anchor_before/after`, looked up in the *current* universe; NGL `Shape`
  via `viewer.set_markers`/`clear_markers`, cleared on any model change).
  **Fill** appends a yellow `ball+stick` RepEntry selecting the built residues
  (`RebuildResult.filled_selection` = `chainID … and resid …`, computed by
  diffing the topology residues across `addMissingAtoms`).
- **Live loop refinement** (`core/loop_minimize.py`): after filling, a *local*
  AMBER ff14SB minimization refines the new residues + a `shell_radius`-Å shell
  (fixes clashes → "weird bonds", and sharp junction geometry). Why not soft.xml
  (the old approach): it's a placement potential with soft-core nonbonded, so
  minimizing it can *worsen* real vdW clashes — a real FF is required. Why AMBER
  not CHARMM: the failures on raw crystals (chain breaks at unfilled gaps, partial
  sidechains) are FF-agnostic and need the same prep either way; amber accepts
  standard PDB names (CHARMM needs HSD/HSE/HSP etc.), and since NAMD re-minimizes
  in CHARMM downstream this local refine is throwaway. Prep chain (all guarded,
  fall back to skip): extract a **local region** (loop + shell + buffer, via
  MDAnalysis `around`) so it's fast/scale-free → PDBFixer `removeHeterogens`
  (amber can't template ligands/lipids/metals) → complete partial sidechains →
  **PropKa** protonation at the panel pH (`Modeller.addHydrogens(variants=…)`,
  falls back to pH default) → `createSystem(ignoreExternalBonds=True)` (tolerate
  gap breaks), vacuum, 0.9 nm cutoff → freeze all but loop+shell, restrain shell
  to crystal → map minimized heavy atoms back to the (H-free) universe by
  chain/resid/name. **Break-end residues stay frozen**: a crystal residue at a
  chain break (unfilled gap / region edge, detected by an absent resid neighbor)
  has a dangling backbone under `ignoreExternalBonds`, so if it were mobile amber
  would drag its free C=O toward the new loop — filled residues are always mobile,
  existing break-end residues are forced frozen. **Separate step**: Fill arms `_pending_min = (comp,
  filled_residues)` + enables the **Minimize** button; clicking builds the amber
  `LoopMinimizer` (blocking prep, wait cursor) and streams. `step()` runs **10**
  L-BFGS iterations per frame — 1/frame restarts L-BFGS each frame (loses history
  → steepest-descent, won't converge); `MainWindow._min_tick` (~35 ms QTimer)
  streams `update_coordinates`. Cancelled/`_pending_min` cleared on any model
  change. Deps: `openmm`, `pdbfixer`, `propka` (`HAVE_OPENMM`/`HAVE_PROPKA`).
- Qt `QListWidget` rebuilds emit `itemChanged`/`currentItemChanged`; block
  signals during rebuild (see `StructurePanel.set_components`).
- **Custom selection keywords** `ligands`/`ions`/`lipids` (+ singular aliases)
  are real MDAnalysis keyword selections registered in
  `core/mda_selections.py` (subclass `Selection`, set `token`; the parser's
  `_Selectionmeta` metaclass registers them). Registration is a side effect of
  `import prothub` (see `prothub/__init__.py`), so they work in every
  `select_atoms` call — Representations, Selections, Edit/Prune, presets. Prefer
  this over string macro-expansion: the parser still reads `resname CA` as a
  value (not the ion keyword). `ligands` = complement of protein/nucleic/water/
  ion/lipid resnames; `ions`/`lipids` are resname sets in that module.
- **Never merge stderr into stdout (`2>&1`) on an `exec_command` whose
  output gets parsed as data**, only on ones whose output is just logged.
  `hpc.py::job_status`'s `squeue` call did this; once a job aged out of
  squeue's live-queue view, squeue's *error* text
  (`"slurm_load_jobs error: Invalid job id specified"`) landed in the
  parsed "state" field instead of the empty-stdout case the `sacct`
  fallback existed to handle. Redirect stderr away (`2>/dev/null`) on any
  future best-effort text-scraping `exec_command` call in this module, and
  let an empty/failed result trigger whatever fallback is meant for it.
- **A PSF cannot be reconstructed from an OpenMM `System`, only from its
  `Topology` plus the topology files.** `parmed.openmm.load_topology(topology,
  system)` looks like the obvious route for the OpenMM backend and is wrong in
  a way that loads cleanly: measured against psfgen for 1UBQ it gave 2492 bonds
  (vs 1353), 1458 dihedrals (vs 3293) and 1468 impropers (vs 212). Urey-Bradley
  1-3 terms are `HarmonicBondForce` entries in OpenMM's CHARMM port and come
  back as covalent bonds; propers and impropers are the same `PeriodicTorsion
  Force` with nothing distinguishing them; terms the force field had no
  parameter for are simply absent. Atom count, net charge, per-atom charges and
  CMAP all came out *right*, which is exactly why this survives a casual check.
  `psf/openmm_struct.py` rebuilds the bonded sections instead — bonds from the
  Topology, angles/dihedrals enumerated from that graph (this reproduces
  psfgen's `regenerate` exactly), impropers/CMAP from the RTF `IMPR`/`CMAP`
  cards. Don't "simplify" it back.
- **IMPR/CMAP cards are written against CHARMM atom names, not the topology's.**
  `Modeller.addHydrogens()` names a backbone amide hydrogen `H`; every CHARMM
  card says `HN`. Resolving the cards against topology atom names therefore
  drops every improper containing one — `IMPR N -C CA HN` fails while its
  same-line partner `IMPR C CA +N O` succeeds, giving exactly half the expected
  impropers and no error anywhere. Resolve through the canonical names
  `openmm_typer.capture_charmm_types` recovers.
- **Terminal chemistry lives in the terminal patches, not in any residue.**
  A residue's own RESI block has no C-terminal carboxylate improper; `CTER`
  supplies `IMPR C CA OT2 OT1`. Which patch applies is declared by the topology
  files themselves (`DEFA FIRS NTER LAST CTER`, overridden per residue by
  `PATCHING FIRS …`), so read it from there rather than special-casing GLY/PRO.
- **`PDBFile` bonds consecutive residues by sequence, not distance.** A
  structure with an unmodelled loop arrives with a peptide bond spanning the
  gap — 22.8 Å between LEU741:C and ASN768:N in 4MDD. It is invisible in the
  PSF (no coordinates there) and detonates on the first MD step. Detect chain
  breaks by measuring the C–N distance, never by consulting `topology.bonds()`,
  which already contains the error; then split the chain so each side is capped
  as its own terminus, which is what autopsf does. `psf/validate.py` also
  flags any bond over 3 Å as a backstop.
- **Three different questions about a residue, easy to conflate, each with a
  different answer.** In `psf/openmm_psf.py`: (1) *may it be renamed to its
  CHARMM name up front?* — no for standard biopolymer/water PDB names, because
  `Modeller`'s hydrogen placement and its `variants` mechanism are keyed on PDB
  names (renaming HIS→HSD early gives "similar to HSD, but missing 7 hydrogen
  atoms"); (2) *does it need a converted topology?* — no if `charmm36.xml`
  already covers it; (3) *does it need a hydrogen-placement table registered?*
  — yes for every non-standard residue, **even one the force field fully
  covers**, because `Modeller`'s hydrogen database is separate and covers only
  standard biopolymers (heme: "similar to HEME, but missing 30 hydrogen
  atoms"). Collapsing any two of these breaks a different structure class.
- **`charmm36.xml` is much broader than the biopolymer set — don't hardcode a
  "standard residues" list to decide what needs converting.** It carries 801
  templates including the lipids (POPC/POPE/POPS/POPG/DPPC), cholesterol and
  much of CGenFF. A hardcoded list that understates it sends each lipid through
  a CGenFF ligand conversion that pulls in the whole ~2299-residue base library
  *per residue name*, taking minutes to regenerate templates that already
  existed. `_forcefield_resnames()` reads the names out of the XML instead.
- **PDB's resName field is 3 characters; CHARMM lipid names are 4.** Writing an
  intermediate PDB with `app.PDBFile.writeFile` truncates POPC→POP, DPPC→DPP,
  and the residue then matches nothing. MDAnalysis's writer/reader round-trips
  4 characters between themselves, so this only bites at a tool boundary.
  `_complete_partial_residues` restores residue names positionally after its
  PDBFixer round trip (safe because missing *residues* are deliberately not
  built, so residue count and order are unchanged).
- **CHARMM36 vs CHARMM36m is a parameter-file question, not a PSF one.** Both
  share `top_all36_prot.rtf`; a PSF stores atom identity and connectivity with
  no force constants, so it is byte-identical either way. `toppar.py` already
  maps the protein topology to `par_all36m_prot.prm` (and the downloaded pool
  ships only the 36m protein parameters), so NAMD gets 36m.
- **Real structures routinely have partial residues; template matching
  rejects them.** autopsf rebuilds missing side-chain atoms silently
  (`guesscoord`), so the psfgen path never sees the problem; OpenMM refuses the
  residue ("similar to ALA, but missing …"). The OpenMM backend fills these via
  PDBFixer's `findMissingAtoms`/`addMissingAtoms`, but deliberately does *not*
  let it build missing whole *residues* — that is a structure prediction and
  belongs to the user-driven `core/rebuild.py` flow, which reports each gap's
  reliability first.

- **QtWebEngine's GPU compositing can fail silently on some Linux setups,
  and the embedded NGL viewer gives no error when it does — it just never
  paints a frame.** A Mesa/DRM buffer-sharing gap (seen on this app's real
  packaged launch, not the dev `.venv`) makes Chromium fail DMA-BUF (Linux
  zero-copy GPU buffer sharing) acquisition on a retry loop ("Failed to get
  native pixmap due to dma_buf acquisition failure" / "Compositor returned
  null texture" in the log). The structure loads and NGL's parser runs fine
  (so headless tests, which never render, don't catch this), but the
  compositor never hands back a usable frame — the view stays blank and the
  axes gizmo, gated on the same `viewer.ready` signal as the first paint,
  never appears either. The retry churn also measurably slows startup.
  **Workaround**: `--disable-gpu-compositing` — disables only the compositing
  step, not GPU rendering, so WebGL still runs on the GPU (deliberately
  narrower than the test harness's own `--disable-gpu`, which kills WebGL
  outright).

  It is the **"safe" render mode**, and the default — `prothub/app.py` calls
  `viewer_boot.apply_chromium_flags()`, which passes `--disable-gpu-compositing`
  unless `viewer_boot.viewer_render_mode()` is `"fast"`
  (`PROTHUB_VIEWER_MODE=fast`, or `fast` in `~/.config/prothub/viewer_render_mode`
  written by **Settings → 3D viewer → 3D rendering**). Every launcher reads the
  same file. `viewer_boot` is stdlib-only so `app.py` can consult it before
  the PySide6 import (Chromium reads the flag that early). An explicit
  `QTWEBENGINE_CHROMIUM_FLAGS` in the environment wins over all of it.

  "safe" costs rotation smoothness — with compositing off, every frame is
  copied GPU→CPU before it reaches the screen. The default was briefly flipped
  to "fast" and **reverted**: it turns the dma_buf failure from "slow" into
  "blank, no axes" on the machines that have it.

  **What actually differed between the two launchers was the Chromium
  version.** `run.sh` uses `.venv`, a `--system-site-packages` venv that
  borrows anaconda base's (stale) `pyside6` → Qt WebEngine 6.9 / Chromium 130.
  `./install.sh`'s conda env left `pyside6` unpinned, so the solver took the
  newest → 6.11 / Chromium 140, whose Linux GPU buffer path can't be satisfied
  by a pre-2016 driver (940MX) — dma_buf failure, blank, **even with
  `--disable-gpu-compositing`** (the failing allocation is in the GPU process,
  upstream of compositing). Fix: `environment.yml` installs `pyside6` **from
  PyPI** pinned to `6.9.2` (conda-forge keeps only recent `qt6-webengine`
  builds; PyPI keeps every release). conda's `qt6-main` stays for the X11/GL
  client libraries the wheel links but doesn't carry;
  `viewer_boot.configure_qt_paths()` (also called from `app.py`, pre-import)
  points Qt at the wheel's bundled `plugins/` and `libexec/QtWebEngineProcess`
  so Qt's prefix auto-detection doesn't latch onto the conda env root and lose
  them. Bump the pin only after confirming the new Chromium renders on an
  *old* GPU. **Do not** try to "fix" a laggy icon by `conda activate`-ing the
  env in the wrapper or prepending the system glvnd vendor dir — both push the
  viewer onto the system GPU driver, which on the 940MX + newer Chromium is
  the blank-screen path; tried and reverted, the wrapper stays a bare `exec`.
- **Settings live in three stores, split by who reads them.** `prothub.core`
  is Qt-free and `prothub.app` reads config before the PySide6 import, so
  `QSettings` is off-limits there. (1) **`prothub/settings.py`** — a stdlib
  JSON store at `~/.config/prothub/settings.json` — holds everything non-Qt
  code reads: external tool paths (`toolfind.find_binary` consults
  `settings.tool_path(name)` first, wins over `PATH`), the scratch directory
  (`settings.apply_process_defaults()` sets `tempfile.tempdir` once from
  `app.main`), and every entry in **`prothub/core/tunables.py`** — the
  registry that turned ~55 scattered module constants (`bonds.BOND_FUDGE`,
  `clashes.HBOND_ALLOWANCE`, `solvent.BURIAL_*`, `loop_minimize.*`, NMA/
  membrane/hydration defaults, `default_reps` styles, …) into one editable,
  documented list. A `core` module reads a tunable at import
  (`X = tunables.value("key")`, restart to change) or a panel seeds its widget
  from `tunables.value(...)` (live). (2) **`QSettings`** — pure UI state only:
  `paths/last_dir_*`, `window/geometry|state|restore_layout`,
  `viewer/show_axes`. (3) **`viewer_boot`'s one-word file** — the render mode,
  read earliest of all, kept trivially corruption-proof. The **Settings dialog**
  (`ui/settings_dialog.py`, toolbar "Settings…" button — there is no menu bar)
  is the only writer; it renders the tunables registry generically, so adding a
  `Tunable` makes it appear with no dialog change. Deferred (documented, not
  wired): SSH host-key policy, viewer colour de-dup beyond background/highlight,
  a light theme, recent-files. `disulfides.CUTOFF` is shown **read-only** — it
  must match VMD autopsf's own hardcoded value.
- **Dead `QSettings` key removed.** `hpc_controller._restore_sim_settings` read
  `sim/last_cluster_target`, which nothing ever wrote — deleted.
- **A packaged desktop launch never sets `$CONDA_PREFIX`, even though the
  running process's interpreter lives inside the target conda env.** The
  `~/.local/bin/prothub` wrapper (written by `install.sh`) and the desktop
  `.desktop` launcher both `exec` the env's own `bin/prothub` console-script
  directly — nothing in that chain runs `conda activate`, so
  `os.environ.get("CONDA_PREFIX")` is `None` in that process even though
  `sys.executable` is unambiguously inside the env. `find_vmd()`
  (`psf/psfbuilder.py`) and `find_obabel()` (`core/io_mol2.py`) both used to
  fall back to a `$CONDA_PREFIX`-only check once `shutil.which` failed,
  which is silently masked whenever a system-wide copy of the tool also
  happens to be on `PATH` (as it was on this dev machine) and breaks
  outright otherwise. Fixed by deriving the env prefix from
  `Path(sys.executable).resolve().parent.parent` first, falling back to
  `$CONDA_PREFIX` only as a secondary check — robust to how the process was
  launched rather than to whether `conda activate` happened to run.
  `psf/toppar.py`'s topology-file discovery derives its paths from
  `find_vmd()`'s resolved result rather than reading `$CONDA_PREFIX`
  itself, so fixing `find_vmd()` fixed it transitively too.
- **The Structure Report's SSBOND/LINK cross-checks compared the wrong
  numbering scheme once a real PSF exists.** `structure_report.py`'s
  disulfide/metal-link cross-checks compare the deposited entry's header
  (real chainIDs, deposited residue numbers) against a live geometric scan
  (`core/disulfides.py`/`core/metals.py`). A PSF's own coordinate file
  carries no chainID at all — real segmentation moves to segid, already
  documented in `core/labels.py`'s `build_resid_map` docstring — and psfgen
  renumbers any residue downstream of an insertion code, so once a
  structure has gone through Generate PSF, comparing raw `(chain, resid)`
  turned every real, correctly-rebuilt disulfide/metal contact into a false
  "declared but not found" **and** a false "found but not declared" pair
  (reported 3QAK: `71-159` "not found" / `74-146` "not declared", which is
  the exact same SSBOND — chain lost, not a different bond). Fixed with two
  changes in `structure_report.py`: `_pair_matches()` falls back to
  resid-only matching when the geometric side's chain is empty (same
  collision tradeoff `build_resid_map` already accepts), and
  `_deposited_resid()` reads each geometrically-found atom's `resnum`
  (written onto the live universe by `_on_generate_psf`'s
  `LBL.apply_original_numbering` call) instead of its raw, psfgen-renumbered
  `resid`, falling back to `resid` when nothing was restored — safe on any
  universe since MDAnalysis defaults `resnum == resid` until something sets
  it otherwise. `_cis_peptide_findings`/`_omega` were not affected — they
  already try `chainID` → `segid` → unscoped when looking up an atom, a
  pattern worth reusing directly rather than reinventing next time. Covered
  by `tests/test_ui.py`'s `phase_structure_report` (post-PSF block, 3PTB's 3
  insertion-code residues + 6 disulfides) — this scenario had no coverage at
  all before, since the existing test only ever checked findings on a
  freshly-loaded, pre-PSF structure.
- **Insertion-code renumbering happened silently, with no trace in the
  structure's own processing history.** `_renumber_insertion_codes()`
  (`psf/psfbuilder.py`) runs automatically, every time, inside
  `generate_psf()` itself — not a separate user-driven step — whenever the
  input universe has any residue with a PDB insertion code, before psfgen
  ever runs. It was already surfaced two ways (a one-time warning in the
  completion dialog, and a per-residue `RENUMBERED ...` REMARK block in
  exported files via `resid_map=`), but the actual processing-history text
  line built in `_on_generate_psf` (`gen_text`, `main_window.py`) never
  mentioned it, so a component's `_full_history_for()` — the same list every
  export's provenance and every derived component's `history_prefix` reads
  from — silently omitted it too. Fixed by appending a short summary clause
  to `gen_text` when `res.resid_map` is non-empty, the same conditional
  pattern the adjacent resname-alias/patches-applied clauses already use.
  Covered by the same `phase_structure_report` post-PSF block above
  (asserts `"renumbered for insertion codes"` appears in `_full_history_for`
  for 3PTB, which has 3 such residues).
- **An edit made after Generate PSF left the attached PSF stale, so export
  paired an edited PDB with a PSF describing a different atom set.**
  `Component.psf_path` is a static file written once; every later edit
  (water/ion cleanup, altloc resolution, construct trim, arbitrary
  selection-based delete — all funnel through `commands.prune_command`) swapped
  `comp.universe` for a smaller one but never touched `comp.psf_path`, and
  `export_pdb` blindly `shutil.copy2`'d that stale file alongside the freshly
  edited PDB (`main_window.py:1464`). Fixed at the one place both
  `prune_command` and every direct `EditComponent` construction go through
  (`commands.py`): `EditComponent` now takes `atoms_changed` (default `True`)
  plus an optional already-rebuilt `new_psf`/`new_psf_pdb` pair, and when the
  component has a PSF attached, either swaps it in lockstep with the universe
  or — if no replacement was given — detaches it (`psf_path = None`) rather
  than carrying it forward silently wrong. `prune_command` is the only edit
  that can supply a replacement: it calls `psf/resync.py`'s
  `strip_linked_psf()`, which loads the current PSF with `parmed` and strips
  it to the exact same `keep_indices` array used to build the pruned
  universe — safe *only* because psfgen writes a PSF in exactly its input
  universe's atom order, and every derived-component universe is loaded
  straight back from that same PSF+PDB pair (`_on_generate_psf`), so the
  index correspondence holds from creation and is preserved through every
  resync after. Atom-*adding* edits (gap filling, mutation revert — build via
  PDBFixer directly, never through `prune_command`) get the detach behavior
  for free from `EditComponent`'s default `atoms_changed=True`, no call-site
  change needed — new atoms need real CHARMM topology assignment, which only
  psfgen can do, so silently patching them into an existing PSF isn't
  possible. The one edit that touches a universe without changing its atom
  set (`selections.build_set_scalar_column`, occupancy/beta) explicitly opts
  out with `atoms_changed=False`, since a PSF carries no coordinates or PDB
  columns and is never invalidated by it. Covered by `tests/test_core.py`'s
  PSF-sync block: generates a real PSF for 1UBQ, strips its psfgen-added TIP3
  waters via `prune_command`, and asserts the re-synced PSF's atom count and
  order match the pruned universe exactly (round-tripped through `parmed`),
  that undo/redo swap the PSF pointer back and forth correctly, and that a
  simulated atom-adding edit detaches it.
- **`tleap` silently merges a protein chain's last residue into whatever
  HETATM follows it, unless the PDB has an explicit `TER` record — and
  nothing in ProtHub had ever needed to write one before.** `core/io_pdb.py`'s
  writer (used everywhere, CHARMM path included) never emits `TER` at all:
  VMD's `autopsf` splits a structure into chains from its own segid/chain
  logic and has no use for the PDB convention. `tleap`'s `loadpdb` has no
  equivalent — it infers polymer chain breaks, and which residues get
  N-/C-terminal templates (an `OXT` slot, extra `H`s), purely from `TER`
  records, and otherwise treats consecutive residues as one continuous,
  bonded polymer. Discovered concretely building the `amberff` tleap backend
  (Phase 3): a live run on 3PTB (bovine trypsin) failed with `FATAL: Atom
  .R<ASN 299>.A<OXT 15> does not have a type.` — the structure's real
  C-terminal Asn was immediately followed, with no `TER` between them, by a
  calcium ion that happens to share the same PDB chain letter. With no break
  marked, `tleap` treated the ion as continuing the polypeptide chain one
  residue past where it actually ends, so the real last residue never got
  its C-terminal template (no `OXT` slot) and the ion's own atom was left
  with no type at all. **Fixed** in
  `builds/amberff/chemistry.py::ter_after_resindices()`
  (which protein residue needs a `TER` immediately after it: the next
  residue either isn't part of the protein polymer, i.e. water/ion/ligand,
  or belongs to a different `(segid, chainID)`) plus
  `builds/amberff/backend.py::_write_pdb_with_ter()` (inserts them into the
  plain text `io_pdb` already writes, in lockstep with
  `universe.atoms.resindices`).
  A gap *within* an otherwise-continuous chain (missing loop residues, same
  chain letter on both sides) is not specially detected as a break by this
  logic — same accepted risk class as the "`PDBFile` bonds consecutive
  residues by sequence, not distance" entry above; `builds/amberff/validate.py`'s
  bond-length sanity check is the safety net for both, same as
  `builds/charmm/validate.py`'s is for that one.
  **Second occurrence, M33**: the identical missing-TER fact bit
  `core/rebuild.py`'s own PDBFixer-based gap scan too — a ligand sharing a
  chain's own letter got mistaken for that chain's next polymer residue, for
  the same underlying reason. Fixed locally there
  (`_polymer_hetero_boundary_resindices`/`_pdb_text_with_ter`) rather than
  in `io_pdb.py` itself, same reasoning as here: this writer's behavior is
  relied on unchanged by everything else that reads its output. Covered by
  `tests/test_amber_ff.py::test_ter_after_resindices`
  (exact expected break positions on 3PTB) and
  `test_build_protein_disulfides_ion` (the full build succeeds end to end).

- **A structure loaded through the app's normal path already carries
  geometry-perceived bonds (for the viewer/clash detection), and writing
  them through as PDB `CONECT` records into a file `tleap` parses makes it
  treat them as real covalent bonds.** `core/bonds.py`'s bond perception is
  a generous, coordinate-only heuristic for rendering — never meant to
  assert real chemistry (see the NGL-cartoon and `guess_bonds` entries
  above) — and `io_pdb.universe_to_pdb_string(..., conect=False)`'s
  `conect` parameter only controls whether *new* bonds get guessed; it does
  **not** stop bonds already attached to the universe from being written
  as `CONECT` records (`_KEEP_RECORDS` keeps `CONECT` unconditionally).
  A real Ca2+ ion's ordinary crystallographic coordination (nearby water
  oxygens, a Glu carboxylate) — perceived as "bonds" purely so the viewer
  can draw them — came through as `CONECT` records in the PDB the AMBER
  backend wrote, and `tleap` then tried to build real bonded parameters
  for them: `Could not find angle parameter for atom types: O - Ca2+ - OW`,
  followed by a fatal `1-4: cannot add bond`. The same site is already,
  correctly, a plain nonbonded ion on the CHARMM path (see the metal-site
  scope-boundary design in the Phase 3 plan) — this was purely a
  file-writing leak, not a modeling disagreement between the two force
  fields. **Fixed** in `builds/amberff/backend.py::_write_pdb_with_ter()`:
  drop any `CONECT` line unconditionally, since `tleap` must derive all
  topology itself (its own residue templates plus this module's explicit
  disulfide `bond` commands) and should never see a rendering-only guess.
  Discovered building the same real-3PTB end-to-end case as the `TER`
  entry above — `tests/system.pdb`, the fixture used until then, has no
  crystallographic waters near its lone ion, so nothing was ever close
  enough to get perceived-bonded to it.

- **`tleap`'s `bond unit.N.SG unit.M.SG` addresses residues by neither PDB
  `resid` nor load-order position — it is a single counter across the
  *whole* loaded unit that starts at the first-loaded residue's own
  deposited `resid` and increments by exactly 1 per residue from there,
  discarding every later residue's own `resid` entirely (`TER` records
  don't advance it, since they aren't residues).** An early validation run
  used a structure whose first residue happened to be `resid` 1, where
  this scheme is indistinguishable from plain `resindex + 1` — the
  coincidence masked the real rule and shipped a wrong formula that
  "worked" by accident. Confirmed wrong, and the real rule confirmed
  correct, with `tleap`'s own `desc` command against a structure with a
  realistic starting `resid` (3PTB's mature chain begins at residue 16,
  common for expressed/processed proteins): `desc x.1` failed ("STRING
  with no reference"), `desc x.16` resolved to the first residue, and — on
  a deliberately gapped 3-residue file numbered 5/10/15 — only `desc x.5`
  (the first-loaded residue's own number) resolved; `desc x.1`/`x.2`/`x.10`
  all failed, ruling out both plain position and plain `resid` as the
  whole story. The live symptom was a fatal `bond: Argument #1 is of type
  String must be of type: [atom]` — the referenced `x.N` simply didn't
  exist under the wrong formula. **Fixed** in
  `builds/amberff/chemistry.py::tleap_positions()`, the one shared source
  of truth both `disulfide_bond_lines()` and `generate_amber()`'s own
  `resid_map` are built from now, so the two can never drift apart again.
  Covered by `tests/test_amber_ff.py::test_disulfide_bond_lines` (pinned
  expected positions for a structure starting at `resid` 1) and
  `tests/test_ui.py::phase_amber_generate` (the real end-to-end case that
  caught this — 3PTB loaded through the app's normal path, starting at
  `resid` 16).

## 6. Conventions

- Keep `core/` Qt-free and headless-testable; put Qt in `ui/`/`viewer/`.
- New user-facing edits must be **undoable commands**, not direct model mutation.
- After any model change, reconcile the viewer through `_sync_all`, not ad hoc.
- Prefer MDAnalysis selection language for user input; convert to NGL `@index`
  for viewer highlighting.
- **The live universe is always the source of truth.** External tools
  (PDBFixer, VMD, PropKa, Meeko, ...) only ever accept files, so some
  serialize-out-and-reparse round trip is unavoidable when driving one — but
  that round trip's own output must never become the new universe wholesale.
  A plain PDB has no concept of altLocs or insertion codes, so anything that
  passes through one loses them silently, for every atom that passed
  through, not just the ones the tool actually needed to touch. When a tool
  is only asked to build or rebuild a subset (a mutated side chain, a filled
  gap), merge just that subset back into the original universe —
  `core/residue_splice.py`'s `splice_residues` is the reusable pattern
  (used by `core/mutations.py` and `core/rebuild.py`) — so everything the
  tool wasn't asked to touch keeps every attribute the live universe already
  carried for it. When a tool's job *is* to replace the whole structure
  (psfgen/OpenMM building a PSF), the same principle applies as "capture
  what the new format can't represent, restore it after" instead —
  `core/labels.py`'s `apply_original_numbering` is that pattern for
  deposited residue numbering lost to psfgen's `(segid, resid)` keying.
- **A tool panel's content must never force horizontal overflow of the
  Tools dock**, even at its hard 340px minimum width
  (`tool_stack.setMinimumWidth(340)`) with a vertical scrollbar also
  present — which steals another ~14-20px of viewport width the moment any
  one section is tall enough to need one, so a panel that only just fits
  at 340px still overflows in practice. Concrete causes found across six
  tabs so far, all in this same shape: more than two labeled widgets
  (spinbox/combo/button) side by side in one `QHBoxLayout` — split into two
  rows rather than one wide one; a `QTreeWidget` column left at Qt's
  ~100px default meant for text when it only ever holds a checkbox —
  set an explicit narrower width; a `QComboBox` sized to its single
  longest item — cap with `setSizeAdjustPolicy(AdjustToMinimumContents
  LengthWithIcon)` + `setMinimumContentsLength`; a `QLabel` holding a
  sentence of description with no `setWordWrap(True)`; a `QPushButton`
  label that's fine alone but, retargeted longer for one build target
  (AMBER's "Parameterize (antechamber)…"), pushed the row it shares with
  a sibling button (`pdbqt_btn`) past budget — buttons never wrap, so a
  retargeted label needs checking against its row's *other* occupants,
  not just against the panel in isolation. Diagnose by querying a
  `CollapsibleSection`'s content `minimumSizeHint()` against the scroll
  area's actual viewport width, not by eyeballing a screenshot at a
  generous window size — every instance found so far was invisible above
  ~700px wide and only appeared once the dock was pushed toward its real
  minimum. When several widgets in the same `QVBoxLayout` all report
  suspiciously identical widths in a diagnostic dump, that's the layout
  stretching every child to its own shared column width, driven by
  whichever *one* row is actually too wide — don't chase the others.
  Nominally enforced by `tests/test_ui.py`'s `phase_no_panel_overflow`,
  which expands every section of every tool tab at once at a narrow
  window size and asserts no horizontal scrollbar appears — **but this
  assertion was a silent no-op for an unknown span of time before it was
  fixed**: `hbar.isVisible()` requires the widget's entire ancestor chain
  up to a genuinely `show()`n top-level, and `test_ui.py` never calls
  `win.show()` anywhere — confirmed directly by injecting a deliberately
  absurd 400-character label and observing `isVisible()`/`maximum()`
  stay `False`/`0` regardless. Calling `win.show()` on the whole
  `MainWindow` to fix this is *not* the answer — it reliably crashes this
  sandbox (`Trace/breakpoint trap`, no Python traceback) because it pulls
  the QtWebEngine-hosted NGL viewer dock into a real paint attempt with
  no GPU/Vulkan/dbus available. The working fix: detach each tab's
  `QScrollArea` from the (still-never-shown) `MainWindow`, `show()` that
  standalone at the dock's exact 340px minimum for the duration of one
  tab's check, then reparent it back — needs nothing from the viewer, so
  the crash never triggers. Sanity-check any future change to this
  mechanism the same way this one was verified: deliberately reintroduce
  a known-bad wide label and confirm the check actually flags it before
  trusting a green run. Run it (or add a case to it) after adding any new
  panel content — including a build-target-conditional relabel, which is
  exactly the kind of change `phase_no_panel_overflow` needs to be run
  *per target*, not just once, to catch.
- **Adding a build target (a new entry in the System-building panel's
  target picker — CHARMM/AMBER today, GROMACS or docking input files
  later): every place a target's own facts or behavior are used must
  either read from a shared source or explicitly branch on
  `current_build_target()` — never assume, by omission, that "whatever
  isn't AMBER is CHARMM".** That assumption is exactly what produced a
  string of real, separately-discovered bugs when AMBER became the
  second target: a "Check loaded structure" button that only existed
  inside a CHARMM-only container, silently taking AMBER's own ligand-list
  refresh trigger with it when that container was hidden; "View
  topology" reading the CHARMM pool and telling the user to "parameterise
  it on the CGenFF server" regardless of which target was selected; the
  readiness strip's coverage/aliases chips always running the CHARMM-pool
  check even though AMBER has no such pool; half a dozen status messages
  hardcoding "Generate PSF" even when the on-screen button said "Generate
  topology…". Each was individually small, but the pattern was the same
  every time: CHARMM was the unlabeled `else`, so any call site that
  simply forgot to add an AMBER branch kept doing CHARMM's thing under
  the AMBER target, and each one only surfaced after a user hit it live.

  Two mechanisms now exist specifically to keep this from recurring, and
  a new target should use both rather than reaching for another `if
  target == "amber"` scattered inline:
  - **`core/build_targets.py`** — a plain registry (`BuildTarget(key,
    label, description, available, generate_verb, ligand_action_label,
    ligand_section_label, ligand_section_help)`), mirroring
    `core/build_backends.py`/`core/artifacts.py`'s existing "register at
    import time, look up by key" shape. Holds only *data* — the strings
    that differ per target but never differ in *kind* of thing. A new
    target registers its own entry (see
    `builds/charmm/ui_target.py`/`builds/amberff/ui_target.py` for the
    pattern — a small module whose only job is the registration side
    effect, imported the same `# noqa: F401` way `resync.py` already is)
    and every reader — `SystemBuildPanel.set_target_labels()`,
    `SystemBuildController._generate_verb()`, `_build_target_options()`
    — picks it up automatically. There is no hardcoded two-way branch
    left to forget a third arm for.
  - **`SystemBuildPanel._scope_to_targets(widget, {keys})` /
    `set_visible_for_target(target)`** — a widget that only makes sense
    for some subset of targets registers which ones once, at
    construction time; `set_visible_for_target` (called from
    `_on_build_target_changed`, including once explicitly at controller
    startup — see its own comment on why the combo's own initial
    `setCurrentIndex` can't trigger this itself) toggles all of them
    together. A widget that's never registered stays visible for every
    target, which is the correct default for genuinely shared content —
    the Ligands list itself, "Check loaded structure", Docking prep. This
    replaced an earlier `set_charmm_only_sections_visible(bool)` that
    could only ever mean "CHARMM's own sections, exactly inverse of
    AMBER's" — a shape with no room for a third target without a new
    parameter.

  What's deliberately **not** in either mechanism, because the facts
  above cover only label-swapping, not behavior: what "View topology"
  actually shows, what the readiness strip's coverage chip means, what
  Generate does. That's real per-target behavior, and stays as explicit,
  colocated dispatch methods on `SystemBuildController` — e.g.
  `_on_view_topology` branching to `_on_view_topology_charmm`/
  `_on_view_topology_amber`, `_gather_charmm_patches`/
  `_gather_amber_chemistry` — matching this codebase's established "one
  controller, paired per-target methods" shape (chosen deliberately over
  per-target sub-controllers earlier in Phase 3). The policy for *that*
  half is procedural, not structural: **every such dispatch must
  explicitly match on `current_build_target()`, never fall through an
  unconditional trailing `else` that quietly means "do what CHARMM
  does."** A target-specific concept that doesn't apply to some other
  target (CHARMM36 pool coverage, under AMBER) should say so explicitly
  (`"Not applicable for this build target."`, e.g. in
  `_refresh_readiness`'s coverage/aliases branch) rather than silently
  running the wrong target's check or silently omitting the check
  entirely — both look identical to "nothing to report" from the UI, and
  neither is honest about *why*.

  Before shipping a new target (or new functionality added to an
  existing one), audit every signal `SystemBuildPanel` emits and every
  handler `SystemBuildController` connects to it, and ask: does this
  behavior/label/visibility genuinely apply to every registered target,
  or does it need to branch? `tests/test_ui.py::phase_amber_generate`'s
  own assertions (target-switch relabeling, section visibility, readiness
  chip wording, "View topology" content, status-message wording) are the
  concrete template for what a new target's own equivalent phase should
  check.

## 7. Milestone log

Chronological, oldest first. Each `M<n>` entry records what changed and why; source comments cite them by tag. Everything here is done — this is a record, not a to-do list.

- [x] **M0** Viewer skeleton: embedded NGL, load PDB, default reps, click-pick,
      Python↔JS bridge (ready-handshake + call queue).
- [x] **M1** Canonical model; multi-load; structure list + visibility;
      representation toggles; Delete/Keep-only + presets (waters/ions/H/altlocs/
      duplicates); undo/redo. Clean-PDB serialization.
- [x] **M2** Selections as first-class objects.
      - `NamedSelection` = per-component MDAnalysis expression map (edit-robust:
        re-evaluated against current universes).
      - **Set algebra** component-wise: union `(a) or (b)`, intersection
        `(a) and (b)`, difference `(a) and not (b)` (`selections.OPS`).
      - Scope a selection to the current structure or **all structures**.
      - Highlight in the viewer via `@index` selections (translucent overlay).
      - Multi-component Delete / Keep-only (undoable via `MacroCommand`):
        Keep-only removes non-participating components entirely.
      - **Interactive picking** (added post-M2): the click payload carries
        `ctrlKey`/`shiftKey` (NGL `PickingProxy` exposes them). `Ctrl+click`
        adds an atom, `Shift+click` adds the whole residue/ligand, both toggle,
        into a live index-based selection named `picked` (`_pick_sets` in
        MainWindow → `index …` expressions). Index-based, so it's a *working*
        selection — best built before pruning that component.
      - `SelectionStore` + `ui/panels/selection_panel.py`. `self._current` is
        authoritative from the Structures panel selection and is re-synced on
        every rebuild — set it via `structure_panel.select(name)`, not by
        calling the `_on_current_changed` slot directly.
- [x] **M3** Order-independent **merge** + **clean PDB export**.
      - `core/io_pdb.py` owns `clean_pdb` / `universe_to_pdb_string` / `write_pdb`
        (`assembly.py` delegates to it — do not reintroduce COMPND).
      - `core/merge.py`: `merge_universes(components)` = `mda.Merge` (one segment
        per source) then reassign **unique segids** (prefer original, else pooled
        4-char) and **unique per-segment chainIDs**; components processed in
        name-sorted order for determinism (order-independent labelling).
      - `build_merge_command` is **non-destructive**: it's an `AddComponent` that
        adds the merged copy as a NEW structure and keeps the originals (so you
        can build several prepared systems in one session). Undo removes just the
        merged copy.
      - UI: **"Merge all"** (every structure) and **"Merge selected"** (the
        checked/visible ones — `[c for c in components if c.visible]`), both via
        `MainWindow._merge`, which hides the sources afterwards for a clean view.
      - **Export/PSF target the *selected* structure** (`_export_target` →
        `self._current`), not a merge-all — merge first, then export/PSF the
        merged structure. `export_pdb` and `generate_psf(universe, …)` take one
        structure. (Note: autopsf re-segments by molecule type, so we don't.)
- [x] **M4** Transforms of the current structure or highlighted selection.
      - `core/transforms.py`: `translation_matrix`, `rotation_matrix(axis, deg,
        center)`, `targets_centroid`. `AXES` maps x/y/z.
      - `commands.TransformCommand(targets, matrix, text)` mutates positions in
        place (`pos @ R.T + t`); **undo restores an exact position snapshot**
        (chosen over the planned inverse-matrix to avoid float drift over
        repeated do/undo). Correct because of LIFO undo order.
      - UI `TransformPanel`: numeric x/y/z translate, ±axis nudge buttons,
        angle/axis/centre rotate with ± nudges; target = current structure or
        highlighted selection.
      - **Coordinate-only viewer path**: `Command.coords_only` (True for
        `TransformCommand`) routes through `MainWindow._refresh_after` →
        `viewer.update_coordinates` (NGL `structure.updatePosition` +
        `updateRepresentations({position:true})`) instead of a reload. Keeps the
        camera, representations and highlights; no re-parse. Atom order sent =
        universe order = NGL parse order.
      - **Camera preservation**: `loadStructure` only calls `autoView()` when a
        structure is *first added* (`auto_view=first_time` in `_sync_all`);
        reloads (prune/merge) keep the current view.
      - **Orientation widget** (VMD-style): a fixed 2D `<canvas id=axiswidget>`
        overlay in the bottom-left, NOT part of the 3D scene (unaffected by
        zoom/pan). `NGLApp.drawAxisWidget` computes each world axis's
        **camera-space direction with rotation only** (orthographic):
        `d = camQ⁻¹ · rgQ · axis` where `rgQ = rotationGroup.getWorldQuaternion`
        and `camQ = camera.getWorldQuaternion` (conjugate = inverse for unit q).
        Draws `(cx + d.x·L, cy − d.y·L)`, **not normalised** (foreshortening;
        avoids jitter), depth-ordered by `d.z` (full brightness, no dimming).
        Composing BOTH rotations makes it
        correct whether NGL rotates the model or the camera. Two earlier tries
        failed: (a) `rotationGroup.quaternion·axis` ignored the camera; (b)
        `localToWorld`+perspective `project` skewed the axes (perspective + off-
        centre origin) and jittered (normalising near-zero vectors). Don't
        reintroduce either. Redrawn on `viewer.signals.rendered` +
        `viewerControls.signals.changed`; needs a live WebGL stage → not
        headless-verifiable.
      - TransformPanel defaults Target to **Highlighted selection**; translate
        controls are laid out one column per axis (X|Y|Z: value, +, −).
      - **Deferred**: mouse-drag 3D gizmo (needs an NGL overlay + drag→world
        mapping over the bridge; high effort).
- [x] **M5** Clash detection (`core/clashes.py`).
      - `find_clashes(components, tolerance)` → `(clashes, highlight_map,
        n_total)`. scipy `cKDTree.query_pairs`, clash iff
        `r(i)+r(j) − d − allowance > tolerance` (default 0.6 Å). Runs over ALL
        components together (inter-structure contacts caught); only intra-
        component bonded pairs excluded.
      - **Not naive vdW**: cations use **ionic radii** (Ca 1.14, Mg 0.86, … —
        neutral vdW radii flagged all metal *coordination* as clashes), and an
        **H-bond allowance** (0.4 Å) is subtracted when both atoms are polar
        (N/O/S/F), so H-bonds and salt bridges at ~2.6–3.0 Å aren't clashes.
        Clean crystal structures now read ~0 clashes.
      - **Exclusion** = bond-graph distance ≤ 3 (1-2/1-3/1-4, BFS so aromatic
        rings are handled) + **disulfides** (S–S ≤ 2.4 Å, which the distance
        guesser misses and would else read as clashes).
      - **Bonds are FIXED topology, cached per `id(universe)`** (`_component_data`
        / `ensure_bonds`). Critical: re-guessing bonds on moved coordinates would
        "bond" a ligand jammed into a protein and hide the clash. Transforms keep
        the same universe (cache reused); prunes swap it (recomputed). UI primes
        via `CL.ensure_bonds(c)` in `_sync_all` (clean geometry).
      - UI `ClashPanel` (tolerance, Detect, Clear, Live, count, pair list);
        viewer `set_clashes`/`clear_clashes` = yellow translucent spacefill.
        `_refresh_clashes` after every command: re-detect if Live else clear.
- [x] **M6** Alignment/superposition (`core/align.py`).
      - `kabsch(mobile, ref)` → (4x4 matrix, RMSD) via SVD, reflection-corrected.
        Matrix uses the TransformCommand convention (`pos @ R.T + t`).
      - `build_align_command(assembly, mobile, reference, scope)`: pairs the two
        selections by ascending index (must be equal atom count, ≥3), computes
        the fit, and returns a **`TransformCommand`** (so undo + coord-only
        viewer update + live-clash all come for free). `scope="structure"` moves
        the whole component(s) of the mobile selection; `"selection"` moves only
        the mobile atoms. Returns (cmd, rmsd_before, rmsd_after).
      - UI `AlignPanel` (mobile/reference selection combos fed from the store,
        scope, RMSD label). Correspondence is by order — pick equivalent atoms
        (e.g. `protein and name CA`); no sequence alignment yet.
- [x] **M7** CHARMM36 pool + **PSF generation** (`prothub/psf/`).
      - **Backend = VMD `autopsf`/psfgen**, driven as a subprocess
        (`vmd -dispdev text -e run.tcl`). VMD is installed at `/usr/local/bin/vmd`
        and already bundles the whole CHARMM36 pool
        (`/usr/local/lib/vmd/plugins/noarch/tcl/readcharmmtop1.2/top_all36_*.rtf`
        + `toppar_water_ions_namd.str`) — nothing to download. Chose autopsf over
        hand-rolled psfgen because it does segmentation, PDB→CHARMM aliasing
        (HIS→HSD, water/ions), terminal patches, disulfides and H-guessing.
      - `psf/toppar.py`: `topology_files()` = bundled CHARMM36 + user drop-ins in
        `prothub/resources/toppar/`; `known_residues()` parses RESI/PRES;
        `check_residues()` returns (matched, unmatched) using an alias table.
      - `psf/psfbuilder.py`: `generate_psf(universe, out_psf)` → `PSFResult`
        (takes ONE universe — the UI passes the selected structure via
        `_export_target`). Writes a clean input PDB, runs autopsf **in a temp
        cwd** (autopsf writes `out_formatted_autopsf.{psf,pdb}` to CWD — quirk),
        moves outputs to `out_psf`/`.pdb`, loads the PSF to report atoms + net
        charge, and surfaces guessed-coordinate warnings / unparameterised
        residues. Unknown ligands (e.g. benzamidine BEN) are flagged, not
        silently dropped — user strips them or adds a `.str` to the drop-in dir.
      - UI: toolbar "Generate PSF…" (`MainWindow._on_generate_psf`), wait-cursor +
        result dialog. **TODO**: run it on a QThread (it blocks the UI for a few
        seconds); v1 is synchronous.

- [x] **M8** Topology pool expansion + metal-coordination patches (`prothub/psf/`,
      `core/metals.py`, `ui/panels/psf_panel.py`). Extends M7's autopsf backend.
      - **Full CHARMM36 pool via download, not scraping.** `psf/toppar_download.py`
        fetches the newest `toppar_c36_*.tgz` from the MacKerell lab
        (`download.php?filename=CHARMM_ff_params_files/…`; login-free, licensed —
        the same set CHARMM-GUI's membrane builder draws from). `latest_tarball_name()`
        parses the listing page (year-then-month key); `extract_tarball()` keeps only
        `top_all36_*`/`par_all36_*` + `stream/{lipid,carb,na,prot,misc}/*.str`,
        skipping bulk-metal surface models, Drude/CHEQ/GBSW, cphmd duplicates and
        `*_for_new_psf_gen_code*` variants, with path-traversal guards. Lands in
        `resources/toppar/charmm36/` (~3900 residues). Chose this over scraping
        CHARMM-GUI (login-gated, ToS, fragile) — user agreed.
      - **`toppar.py` rewritten** to a 3-layer pool (base → downloaded stream tree →
        user drop-ins in `resources/toppar/user/`), indexed by RESI/PRES with an
        mtime-signature cache (`refresh()` after download/import). Key addition:
        `select_topologies(resnames, extra_pres)` — a **minimal-cover resolver**:
        always include base files, then add a stream/user file only if it contributes
        a not-yet-covered residue (or a wanted patch). This is essential — handing
        psfgen all ~200 pool files triggers duplicate-RESI errors; we hand it ~6–8.
      - **Metal detection** (`core/metals.py`, Qt-free): `detect_sites(universe)` finds
        each coordinating metal (Fe/Zn/Cu/Mn/Co/Ni/Mo/W/V/Cd/Mg/Ca) and its N/O/S
        donors within a per-metal cutoff (cKDTree), **excluding the metal's own
        residue** (so a heme's 4 pyrrole N — already in HEME topology — aren't taken
        as external ligands). Heme recognised by resname or ≥3 in-residue N (porphyrin).
        Each ligand carries a *suggested* deprotonation (Cys SG→del HG1, His NE2→del
        HE2 / ND1→del HD1) — a hint, confirmed in the UI, never auto-applied.
      - **Patch generation** (`psf/patches.py`): `build_patches(sites)` → abstract
        specs; `render(ps, resolve)` concretises them. Two mechanisms: **generic**
        metals get an auto `PRES` (`BOND 1<metal> N<donor>` + optional `DELETE ATOM`)
        and rely on `regenerate angles dihedrals`; **canonical heme+His** uses the
        library `PHEM` patch (His=res1, HEME=res2, `no_regenerate` — it carries its own
        angles). Non-standard heme names (HDD/HEB) fall back to generic.
      - **Hybrid builder** (`psf/psfbuilder.py`): `generate_psf(u, out, patches=None)`.
        No patches → autopsf as in M7 (but fed `select_topologies`, not all files).
        With patches → a **second psfgen pass** `readpsf`/`coordpdb`/`patch`/`regenerate`
        on the autopsf output. **Key gotcha:** autopsf aliases atom/residue names
        (CA→CAL, water O→OH2, adds H) and assigns its own segids, so PRES atom names
        and patch segids are only known *after* autopsf — `_atom_resolver` matches each
        target's original coordinate against the autopsf PDB (coords are preserved) to
        recover `(segid, resid, name)`. First attempt baked pre-alias names into the
        PRES and silently added **0 bonds**; coordinate-resolved names fixed it.
      - **Novel-ligand MOL2 export for CGenFF** (`core/io_mol2.py`, Qt-free):
        `ligand_groups(u)` lists non-polymer/solvent/ion residues (via the `ligands`
        keyword); `export_mol2(u, resname, path, pH)` writes one molecule (the first
        instance) as a CGenFF-ready MOL2. Primary backend = the **OpenBabel CLI**
        (`obabel in.pdb -O out.mol2 -p <pH>`) — perceives bond orders, adds hydrogens
        at pH, writes SYBYL types (benzamidine → 18 atoms, amidinium net +1). Fallback
        = RDKit (`MolFromXYZBlock` → `DetermineBonds` → `AddHs` + a hand-rolled Tripos
        writer); crystal ligands often lack the H that pin a terminal heteroatom's
        valence, so on perception failure it **degrades** to connectivity-only single
        bonds with an explicit "complete before CGenFF" note rather than crashing.
        Workflow: export → CGenFF server → Import the returned `.str` back into the pool.
      - **UI** (`ui/panels/psf_panel.py`, "PSF" tool tab): pool status +
        Download/Import buttons (the download button **hides once the pool exists** —
        it's one-time setup, no re-download), a residue-coverage report (green covered
        / red unmatched), a **Ligands → CGenFF** list + pH + "Export MOL2…", and an
        editable metal tree (per-site include, per-ligand include + deprotonate
        checkboxes). Metal sites are tied to `id(universe)`; cleared on structure
        change and re-checked; a mismatch at generate time warns to re-scan.
      - Tests: `tests/test_toppar.py` (index/resolver, downloader parse+extract guard
        on a synthetic tarball, 3PTB Ca detection, render incl. deprotonation + PHEM);
        `tests/test_psf.py` gained a VMD-guarded phase asserting the trypsin Ca ends up
        with 6 coordination bonds in the PSF.
      - **TODO**: novel-ligand parameterisation is still out of scope (import a CGenFF
        `.str`); heme uses generic Fe bonds unless the residue is a canonical `HEME`.
- [x] **M9** Protonation (PropKa) as PSF-generation patches + water-box
      solvation + charge neutralization, split across two tabs by what they
      actually operate on: **Topology & PSF** (protonation + Generate PSF) →
      **Modelling** (Solvate / ionize an existing PSF+PDB pair).
      - **First implementation (superseded) and why it was wrong:**
        protonation first shipped as a "Protonate" button in the Preparation
        tab that ran the whole structure through OpenMM/PDBFixer
        `addHydrogens` (reusing `build_minimizer`'s amber machinery) and added
        a *new component* with literal hydrogens attached. That structure then
        fed into "Add water box", which built its own CHARMM PSF on the fly via
        `psfbuilder.generate_psf`. The bug: CHARMM encodes protonation state
        *structurally* — histidine's tautomer/charge is a residue identity
        (HSD/HSE/HSP are three separate `RESI` entries) and Asp/Glu/Lys
        protonation is a `PRES` patch (ASPP/GLUP/LSN) applied in psfgen — not
        whatever hydrogens happen to already be sitting in the input PDB.
        autopsf matches atoms into whichever topology the residue *name*
        selects and aliases any plain `HIS` to the default `HSD` regardless of
        input; any extra amber-named hydrogen psfgen doesn't recognize is just
        an unmatched atom in the log. So the old "Protonate" step's result was
        silently discarded by every downstream PSF build — it never affected
        the actual simulated system. Caught by re-examining the pipeline (not
        by a failing test) when asked whether protonating before or after
        solvation made chemical sense.
      - **Fix: `psf/protonation.py`** — `predict(universe, pH)` runs PropKa
        once on the protein/nucleic part of the structure and returns a
        `Verdict` per Asp/Glu/Lys/His residue (pKa + which CHARMM state it
        implies at that pH: `ASPP`/`GLUP`/`LSN`/`HSP`, or `default`). No
        OpenMM/amber involved at all — this only needs PropKa. Two outputs:
        `apply_his_states()` renames a confirmed HSP verdict's residue on a
        *copy* of the universe (resname rewrite, done before autopsf runs —
        autopsf's own aliasing only touches plain `HIS`, so an already-HSP
        residue survives it untouched, verified empirically in
        `tests/test_protonation.py`); `patches.build_protonation_patches()`
        turns confirmed Asp/Glu/Lys verdicts into `PatchCall`s consumed by the
        *same* second psfgen pass already built for metal-coordination patches
        (`psf/patches.py`) — a protonation patch is structurally identical (a
        named library patch resolved by atom coordinate), it just needed
        `render()`'s `regenerate angles dihedrals` gate fixed to also fire for
        named-but-regen-needing patches (previously only "generic" metal
        patches counted; PHEM was the only named patch and deliberately
        suppresses it via `no_regenerate`, so this case was never exercised
        before). PropKa itself only estimates charged-vs-neutral at a pH from
        burial/H-bond/charge environment — it says nothing about His tautomer
        (delta/HSD vs epsilon/HSE), so an unflagged His is left as CHARMM's own
        default (HSD) rather than guessing a tautomer with no real signal for
        it. UI: a "Protonation (PropKa)" section in the **Topology & PSF**
        tab (`psf_panel.py`), mirroring the existing metal-coordination
        scan/confirm/tree pattern — scan at a chosen pH, confirm which
        residues to apply via checkboxes, then Generate PSF merges confirmed
        protonation patches with any metal patches and applies the His
        rename, all in one `psfgen` build. Verdicts are tied to `id(universe)`
        same as metal sites — cleared on structure switch, warns to re-scan if
        stale at generate time.
      - **Solvate / ionize now require an explicit CHARMM PSF+PDB pair**
        (`Modelling` tab — renamed from "Preparation"), rather than building
        one on the fly from whatever's selected: with protonation/metal
        patches now only correct at PSF-generation time, having solvate quietly
        rebuild its own separate PSF risked silently dropping them. The panel
        holds explicit PSF/PDB path fields, auto-filled from the most recently
        generated PSF (`MainWindow._on_generate_psf` pushes its output into
        `modeling_panel.set_solvate_inputs`) and Browse-able to any other pair;
        Ionize auto-chains onto Solvate's own output the same way. `core/solvate.py`
        itself is unchanged — it always only ever took a PSF+PDB pair; the
        coupling to `generate_psf` only existed in `MainWindow._on_solvate`'s
        orchestration, and is now gone.
      - **Bug caught earlier by testing against a real charged structure, not
        just checking `ok=True`:** `IonizeResult.n_ions_added` was first
        computed as a before/after atom-count delta, which is *wrong* —
        autoionize **replaces** nearby water molecules with ions rather than
        only adding atoms (e.g. 3PTB, net +8, went from 5416→5400 atoms: -16,
        not +8). Fixed by counting `resname {cation} {anion}` directly in the
        output PSF instead of inferring it from a delta.
      - **Solvate/ionize/Generate PSF all add a new structure rather than
        exporting/replacing in place** (`MainWindow._add_derived_component`),
        matching how **Merge** already works: the result is `AddComponent`-ed
        as a brand-new structure (`<name>_solvated`/`_ionized`/`_psf`, via
        `Assembly._unique_name`), the currently-selected source is hidden
        (kept, not deleted), and the new structure is auto-selected. Fully
        undoable and chainable. **Generate PSF** gained this last — it always
        wrote the PSF/PDB to disk, but the built structure (psfgen's added
        hydrogens, renamed waters/ions, applied patches) only lived on disk
        until the user separately loaded it; now `_on_generate_psf` loads its
        own output back in via the same `_load_psf_universe` helper
        solvate/ionize already use, falling back to a dialog note (files
        still written, just not reloaded) if MDAnalysis can't parse the
        result.
      - **Protonation vs. metal coordination conflict check**, added after the
        user spotted a real case: in 3PTB, GLU 70 coordinates the Ca²⁺ (via
        OE1) *and* is independently PropKa-flagged for protonation at pH 7
        (pKa 7.06). PropKa only ever sees the isolated protein — it has no way
        to know that residue's carboxylate lone pair is spoken for by a bound
        metal, and protonating it would defeat the very electron donation the
        metal patch depends on. `protonation.flag_metal_conflicts(verdicts,
        metal_sites)` cross-references confirmed non-default verdicts against
        confirmed metal ligands (`site.include`/`ligand.include` — i.e. what
        would actually become a metal patch) by `(chain, resid)`; a newly
        detected conflict is flagged (`Verdict.conflict`, shown as a
        "⚠ metal ligand — verify" suffix + orange text in the psf_panel list)
        and defaults to unconfirmed *once* — a user who deliberately
        re-confirms it afterward is not silently overridden on a later
        rescan, since only the no-conflict→conflict transition forces
        `include=False`. `MainWindow._refresh_protonation_conflicts` re-runs
        this from whichever scan (metals or protonation) just changed, so
        either scan order catches it, plus a final no-dialog safety-net call
        at the top of `_on_generate_psf` for a metal ligand toggled after both
        scans without either being re-run. Applies uniformly to Asp/Glu/Lys/
        His (a metal-coordinating His going doubly-protonated, HSP, is an
        even more direct conflict — no lone pair left to donate at all).
      - Tests: `tests/test_protonation.py` (new, Qt-free, PropKa-gated) —
        verdict-per-residue accounting, deterministic pH-0/pH-14 extremes,
        `apply_his_states` copy semantics, `build_protonation_patches`
        excluding HIS/unconfirmed entries, the GLU-70/Ca²⁺ conflict case
        (flag on first detection, override respected on rescan, clears when
        the metal ligand is unconfirmed), and (VMD-gated) two PSF-integration
        checks: an ASPP/GLUP patch changes the built PSF's atom count by
        exactly the expected +1-per-patch, and a forced HSP resname really
        does survive autopsf intact rather than being aliased back to HSD.
        `tests/test_solvate.py` unchanged (it already only exercised
        `core/solvate.py` directly). `tests/test_ui.py`:
        `phase_protonation_scan` (checkbox round-trip, per-universe staleness
        reset, confirmed verdicts reaching `generate_psf` as patches),
        `phase_protonation_metal_conflict` (3PTB's GLU 70 flagged regardless
        of whether metals or protonation is scanned first), and a rewritten
        `phase_solvate_ionize_wiring` (explicit-PSF-field guard messaging,
        auto-chaining Solvate→Ionize, add-as-new-structure/undo) — all gated
        on PropKa/VMD being installed, matching the existing
        `test_psf.py`/`test_ui.py` split. The old `protonate_structure`
        function, its `ProtonateResult` dataclass, and their tests were
        removed outright (superseded, not kept for back-compat).
- [x] **M10** "Minimize clashing atoms" (Clashes tab) — a short local AMBER
      minimization targeting whichever residues currently have a clashing
      atom, generalizing M9's own investigation (Generate PSF's guessed
      hydrogens are frequently clashy — see the two Gotchas entries below) to
      an actual fix, plus a real, unrelated bug the same investigation
      surfaced along the way.
      - **Bug found first, unrelated to this feature**: `_on_detect_clashes`
        passed *every* component, including hidden ones, into `find_clashes`.
        Since Merge/Solvate/Ionize/Generate-PSF all hide their source
        component while adding a derived one at nearly identical coordinates,
        that hidden source sat almost exactly on top of its visible
        successor — and since components are never "bonded" to each other,
        their near-total self-overlap was counted as real clashes. Measured
        on a plain Generate PSF (1UBQ): 67 real clashes became 5085 once the
        auto-hidden source was counted too. Fixed by filtering to
        `c.visible`, matching what `_merge` already did.
      - **`core/loop_minimize.py::build_clash_minimizer(universe,
        clash_atom_indices, ...)`** — same local-region AMBER refinement
        shape as `build_minimizer` (region = target residues + shell,
        `ignoreExternalBonds`, freeze outside the shell, restrain the shell
        toward crystal positions), reusing `LoopMinimizer`, but generalized
        in ways that turned out to matter for a psfgen-built universe rather
        than a freshly-rebuilt one — each found by testing against real
        structures (1UBQ, 3PTB), not assumed from reading the old code:
        - **Target identity by `resindex` + atom position, not (chainID,
          resid).** A psfgen-built universe has no `chainID` at all (only
          `segid`, and different segments — protein vs. water — can share a
          `resid`); writing it through an intermediate PDB for PDBFixer
          collapses everything to one placeholder chain "X" regardless, so
          (chain, resid) round-tripped through PDBFixer's topology isn't
          trustworthy here. Atom identity is instead established by exact 3D
          position — PDBFixer/`addHydrogens` preserve the coordinate of every
          pre-existing atom even when renaming it (e.g. CHARMM `HN`/`HB1` →
          amber `H`/`HB3`), confirmed empirically to sub-Ångström precision.
        - **Water kept in the amber system** (`amber14/tip3p.xml` alongside
          `amber14-all.xml`, confirmed to combine and build cleanly) rather
          than stripped — guessed water hydrogens are one of the most common
          post-psfgen clash sources, and hydrogens map back too (not just
          heavy atoms), since the target universe already has its own.
      - **`LocalEnergyMinimizer` alone gets numerically stuck on severely
        overlapping starting geometry.** On 1UBQ, direct minimization ran
        5000 iterations against a 200,000 kJ/mol/nm force and produced
        *zero* displacement on the worst pair — a known failure mode of
        quasi-Newton line search handed a pathological starting point, not a
        bug. Fixed with a brief warmup first: 500 steps (250 fs) of
        low-temperature (50 K) Langevin dynamics before minimizing, standard
        MD-prep practice — confirmed the same pair separated from 1.46 Å to a
        normal 4.5 Å once added. Only `build_clash_minimizer` needs this;
        `build_minimizer`'s PDBFixer-built starting point is never this
        severely overlapping.
      - **Disulfide-bonded Cys breaks `createSystem` under
        `ignoreExternalBonds=True`.** A disulfide-bonded Cys (CYX) and a
        deprotonated thiolate (CYM) both lack the SG hydrogen and are
        otherwise atom-for-atom identical — normally disambiguated by the
        inter-residue S-S bond, but `ignoreExternalBonds=True` (needed so our
        own spatial region-extraction cutting the chain elsewhere is
        tolerated) blinds the template matcher to *that* bond too, so
        `createSystem` raises "multiple matching templates" on any
        disulfide-bonded protein — i.e. most real ones (3PTB has several).
        Adding the bond explicitly didn't help (still ignored); the fix is
        `forcefield.createSystem(..., residueTemplates={residue: "CYX"})`,
        which sidesteps the matcher entirely for the two residues in each
        detected SG...SG contact (`_disulfide_residue_templates`).
      - **The clash-detection cache hides a minimizer's own success.**
        `clashes.py`'s bond-perception cache is deliberately sticky across
        in-place position changes (`id(universe)` unchanged) — correct for
        drags/transforms, where reusing bonds from the clean starting
        geometry is what keeps a dragged-in overlap visible as a clash
        instead of vanishing. But a minimization can genuinely fix a
        badly-stretched bond (crystal gaps in 3PTB's loop regions had a
        peptide C-N pair 3.2 Å apart — non-physical for a real bond, but also
        far too long for distance-based bond perception to have ever
        recognized it as one); once minimized back to ~1.3 Å, the *new*
        bond still wasn't recognized because the cache never re-perceived
        it, so it kept reading as a severe clash despite the fix actually
        working. First measured this as "27 → 21 clashes" (unconvincing);
        adding `clashes.invalidate_bonds(component)` (clears the cache
        without needing `id(universe)` to change) before the post-minimize
        `_refresh_clashes()` revealed the real result: 27 → 3. Applied in the
        shared `_min_tick` completion path, so it also (correctly) benefits
        the existing gap-fill "Minimize new residues" flow, which had the
        same latent staleness.
      - **`clashes.py`'s H-bond allowance didn't cover the donor
        hydrogen itself**, a related but separate detection-accuracy fix
        that came out of the same investigation: `HBOND_ALLOWANCE` only
        widened the tolerance for heavy-atom-to-heavy-atom polar contacts
        (O···O, O···N), not for a donor hydrogen sitting close to an acceptor
        — exactly the geometry of a normal, healthy H-bond (donor-H at
        ~1.7-2.1 Å). Fixed with `_donor_hydrogens()` (an H covalently bonded
        to a polar heavy atom) and extending the allowance to
        heavy-acceptor/donor-H pairs. Dropped 1UBQ's post-PSF clash count
        from 67 to 23 on its own, before any minimization — a meaningful
        fraction of "clashes" reported after PSF generation were never real
        steric problems, just an under-covered detector rule.
      - **Real, honest end-to-end numbers** (both fixes + minimizer
        together): 1UBQ 67 → 2 clashes (~2.6 s minimizer time), 3PTB
        (disulfide-bonded, has a Ca²⁺/benzamidine the amber system can't
        represent so leaves untouched) 27 → 3 clashes (~5.4 s). The Langevin
        warmup's random-number seed is fixed
        (`LM.WARMUP_SEED`) rather than left to draw a fresh one each run —
        deterministic/reproducible beats "maybe a bit better, maybe a bit
        worse" for a quick prep-time cleanup step, and it kept these numbers
        from wobbling between test runs.
      - **New undo mechanism**: `commands.CoordinateSnapshot` — a plain
        before/after positions snapshot (like `TransformCommand`, but for an
        edit that already progressed the universe's positions in place
        before an undo record was needed, e.g. a live-streamed minimization
        that only knows it's "done" afterward). `MainWindow._start_min_stream`
        gained an `on_done(frames)` callback + a `label` string (so the same
        streaming/tick machinery serves both "new residues" and "clashing
        residues" with the right wording); the *existing* gap-fill minimizer
        still doesn't push an undo command (unchanged, out of scope — Undo
        there reverts the Fill step that preceded it), only the new
        clash-minimize path does, since it isn't preceded by an operation the
        user would expect to jointly undo.
      - Tests: `tests/test_clash_minimize.py` (new, Qt-free) — a synthetic
        donor-H/acceptor pair confirming the H-bond-allowance fix precisely
        (and that a non-donor contact at the same distance still clashes),
        plus (OpenMM+VMD-gated) the real 1UBQ and 3PTB numbers above, with an
        explicit assertion that Ca²⁺/benzamidine survive `build_clash_minimizer`
        completely untouched. `tests/test_ui.py::phase_clash_visibility`
        (hidden-component bug regression: two exact-duplicate loads clash
        everywhere, hiding one drops back to baseline) and
        `phase_clash_minimize` (guard messaging, live-stream wiring, the new
        undo/redo round trip) — gated on OpenMM/VMD, matching the
        established split elsewhere.
- [x] **M11** Simulation Setup: CHARMM parameter pool + coverage, categorized
      settings tabs, FEP forward/backward stage kinds.
      - **Parameter pool reuses the existing topology pool wholesale** — the
        CHARMM36 `toppar_download.py` fetch already bundles `.prm` files
        right alongside the `.rtf`s (verified on disk), and every `.str`
        stream file (lipid/carb/NA extras, user-imported CGenFF ligands) is
        self-contained — verified by content: each carries both a
        `read rtf card append` and a `read para card flex append` section.
        So no new pool/download mechanism was needed: `toppar.py` gained
        `select_parameters()`/`parameter_files()`, pairing each selected base
        `.rtf` with its correspondingly-named `.prm` via `_BASE_RTF_TO_PARAM`
        (stream/user `.str` files need no separate entry — they already have
        one, in themselves). One real edge case handled: VMD's own bundled
        topology fallback (used before the CHARMM36 pool is downloaded) ships
        no `.prm` files at all, so a residue can have topology coverage
        without any parameter coverage — `select_parameters` reports every
        residue unmatched in that case rather than silently reusing
        `select_topologies`' (topology-only) unmatched list.
      - `MainWindow._sim_set_structure` (already loading the PDB as an
        MDAnalysis universe for `n_atoms`) now also calls
        `select_parameters()` on its resnames and auto-populates
        `SimProject.parameter_files`, replacing (not merging with) whatever
        was there — same "re-scan is authoritative" convention as "Check
        loaded structure" in the Topology & PSF tab. `sim_setup_panel.py`
        gained a "Parameter pool" coverage report mirroring `psf_panel.py`'s
        residue-coverage section; manual `Add files…`/`Add folder…`/`Remove`
        stay as an override/addition path, same relationship the PSF tab has
        between its pool and "Import topology…".
      - **Categorized settings tabs**: `hpc_defaults.COMMON_GENERAL_FIELDS`
        (12 fields) replaced by `GENERAL_FIELD_GROUPS`, ~93 fields across 8
        `QTabWidget` tabs, derived directly from the vendored engine's own
        `default_settings()` comment groupings (Output & Restart, Integrator
        & Nonbonded, Electrostatics, Boundary & Implicit Solvent, Temperature
        & Pressure, Constraints & Restraints, SMD & Colvars, FEP) rather than
        invented categories — deliberately excludes the polymer-building bash
        variables (`resnames`, `polbuild_*`, `firstrun`), which steer an
        unrelated VMD step, not NAMD parameters. Field defaults match
        `default_settings()`'s real defaults, not whatever
        `sim_example/equi.sh`/`FEP.sh` happen to override (e.g. engine
        default `GENERAL_rigidbonds="none"`, not the example's `"all"`). The
        raw `KEY=value` passthrough box stays, now a true edge-case escape
        hatch rather than where most settings lived.
      - **FEP settings reworked per user feedback**, based on
        `sim_example/FEP.sh` read line-by-line: a full FEP run is `FEPmin` →
        a forward leg (`lambdastart=0.0`, `lambdaend=1.0`,
        `lambdawindow=+size`) → a backward leg (`1.0`/`0.0`/`-size`) — the
        *only* thing that meaningfully varies between the two legs. Every
        other `FEP_*` field is untouched in that reference example, relying
        entirely on `default_settings()`'s defaults. So the stage-kind combo
        now offers `"FEP forward"`/`"FEP backward"` (UI-only labels — both
        map to the one real engine kind `"FEP"`; `StageSpec.kind`/
        `hpc_project.STAGE_KINDS` never see the UI labels) and auto-derives
        that stage's `FEP_lambdastart`/`lambdaend`/`lambdawindow` with no
        dedicated widgets at all, using one curated "λ window size" field
        (default `0.01`, matching the reference) for the magnitude.
        Re-opening a saved FEP stage in the editor infers forward vs.
        backward from its own stored `lambdastart`/`lambdaend`
        (`start < end` → forward) rather than storing the direction
        separately anywhere. The remaining, rarely-touched `FEP_*` fields
        (`FEPmin_minsteps`, `alchequilsteps`, `alchoutfreq`,
        `alchvdwshiftcoeff`, `alchvdwlambdaend`, `alcheleclambdastart`,
        `alchdecouple`, `pressurecontrol`) moved into the general-settings
        "FEP" tab as ordinary project-wide `general_overrides` — "treated the
        same as the other parameters," per the request — and the stage
        editor's old conditionally-shown FEP form is gone entirely; a
        one-off per-stage FEP tweak now goes through the same
        stage-specific raw-overrides box every other stage already has.
      - Tests: `tests/test_toppar.py::test_parameter_pool` (protein+water+
        CGenFF-ligand resolves the 5 base `.prm` + CGenFF increments; the
        self-contained water/ligand `.str` files are *not* duplicated as
        separate parameter files; graceful no-pool degradation).
        `tests/test_hpc.py::test_general_field_groups` (no duplicate keys
        across the ~93-field table; "FEP forward"/"FEP backward" never leak
        into the real engine-kind list). `tests/test_ui.py::phase_sim_setup`
        extended: parameter auto-population against a real structure (1UBQ),
        and the FEP forward/backward derivation driven through the actual
        widget path (not a hand-built overrides dict) — including the
        re-open-preselects-the-right-direction round trip.

- [x] **M12** Structures-panel PSF tracking (icon + attach + dedicated load
      button), box-dimensions viewer preview, Export structure, toolbar
      cleanup, launcher log noise.
      - **`Component` gained `psf_path`/`psf_pdb_path`** (`prothub/core/assembly.py`)
        — optional, set only when a component *is* a generated/attached PSF
        pairing (Generate PSF/Solvate/Ionize auto-tag their derived
        component; a new **"Attach PSF…"** toolbar action lets the user tag
        an *already-loaded* structure with an existing PSF+PDB pair found on
        disk, in place — no duplicate structure created). The Structures
        panel (`model_panels.py`) shows a small green dot icon next to any
        tagged entry.
      - Iterated per feedback: the first pass added a combined "Load PDB/PSF
        into Solvate/Sim Setup" button in the Structures panel and an
        "Import PSF/PDB…" action that re-loaded files as a **new** duplicate
        structure; both were reworked — the load button is now dedicated to
        Simulation Setup only and lives *in* the Simulation Setup tab itself
        ("Load PDB/PSF from selected structure", next to "Use most recent
        PSF"/"Browse…"), and importing became "Attach PSF…" (tags the
        existing selected component in place, no duplicate).
      - **Simulation Setup box-dimensions preview**: "Draw box" (next to
        "Estimate from structure", box-dims fields moved to their own row
        above both buttons to fix a toolbar/panel width overflow) draws a
        yellow wireframe cuboid in the NGL viewer — `ViewerWidget.set_pbc_box`/
        `clear_pbc_box` (`viewer_widget.py`) → `NGLApp.setPbcBox`/`clearPbcBox`
        (`ngl_host.html`), 12 edges via `NGL.Shape.addCylinder` (NGL's `Shape`
        has no line/wireframe primitive — `addLine` doesn't exist on this
        NGL build despite an unrelated OBJLoader method of the same name;
        confirmed by grepping the bundled `ngl.js`'s actual `Shape` class
        methods, not just a substring match). Centered on the atom
        bounding-box centroid of whichever structure is currently selected in
        the Structures panel (same source as "Estimate from structure") —
        deliberately explicit-button-triggered, not live-on-keystroke (an
        earlier version auto-drew on every box-field edit; reworked to a
        dedicated button per feedback, which also resolved an ambiguity
        about *which* structure's centroid to use).
      - **Export structure** (renamed from "Export PDB", moved to a green
        button pinned to the toolbar's far right via an expanding spacer
        widget) now also copies the selected structure's attached PSF
        alongside the exported PDB (same stem) if one is attached, and shows
        a completion dialog (mirroring "PSF generated") listing the exported
        path(s) — kept in the button handler (`_on_export_structure`), not
        the shared `export_pdb()` method, so calling `export_pdb()` directly
        (tests, programmatic use) stays dialog-free.
      - Toolbar decluttering: removed the "Generate PSF…" toolbar action —
        it's already available as its own button inside the Topology & PSF
        tab (`psf_panel.py`'s `gen_btn`), so nothing was lost.
      - `run.sh`: launching ProtHub always logged three benign lines (Chromium
        GPU-backend selection, a Three.js deprecation notice bundled in
        `ngl.js`, and a D-Bus connection error). Root-caused the D-Bus one
        (not just suppressed): `.venv` is a `--system-site-packages` venv on
        top of the unactivated anaconda3 base install (`pyvenv.cfg` confirms
        — PySide6/its bundled Chromium actually live in anaconda3's
        site-packages), so the conda-forge Chromium build expects conda's own
        activation scripts to have set `DBUS_SYSTEM_BUS_ADDRESS`/started a
        bus under `$CONDA_PREFIX`, which never happens since we invoke
        `.venv/bin/python` directly. Fixed by exporting
        `DBUS_SYSTEM_BUS_ADDRESS` at the real system socket (only if unset
        and that socket exists) — verified the error disappears with no
        other effect. The other two lines are filtered from stderr only
        (verified real tracebacks still pass through and the exit code is
        preserved). *(Later: the D-Bus fix moved into
        `viewer_boot.configure_dbus()`, called from `app.py` so every launch
        path gets it, not just `run.sh` — see §4's launch-method policy. The
        stderr filter stays in `run.sh`.)*
      - Tests: `tests/test_ui.py::phase_clash_minimize` extended (structure
        PSF-attach tagging/icon/button-enable state, "Attach PSF…" in-place
        attach with an atom-count-mismatch warning, "Export structure" +
        attached-PSF copy + notification dialog); `phase_sim_setup` extended
        ("Load PDB/PSF from selected structure" driven through the real
        signal, "Draw box" drawing/refusing based on selection + dims state).

- [x] **M13** Disulfide-bridge patches; two real PBC bugs found via user
      testing (box-dims double-padding, uncentered PSF output); PBC box as a
      real Representations-panel entry; General Settings dropdowns.
      - **Disulfide bridge detection + confirm-before-apply**
        (`prothub/core/disulfides.py`, new): geometry-only Cys SG-SG candidate
        detection (`detect_pairs`, `cKDTree.query_pairs` within the same 3.0 Å
        cutoff VMD autopsf's own `find_ssbonds` hardcodes), plus
        `flag_metal_conflicts` mirroring the protonation/metal cross-check.
        **Key discovery (verified against the real VMD binary, not just
        read from source):** autopsf already auto-detects and auto-patches
        every disulfide unconditionally — this feature is really "make that
        already-automatic behavior visible and overridable," not "add
        disulfide patching." `psfbuilder.generate_psf` gained
        `manage_disulfides: bool = False` (default preserves today's
        behavior exactly); when `True`, a `proc ::autopsf::find_ssbonds
        {...} { return {} }` override is injected into the generated Tcl
        right after `package require autopsf` (Tcl procs resolve at call
        time, so this neuters the automatic pass), and the user's confirmed
        `patch DISU` selection (`patches.build_disulfide_patches` — a named
        library patch; `render()` needed no changes) applies instead.
        `psf_panel.py` gained a "Disulfide bridges" section (flat checkable
        list, mirrors the protonation list) and `main_window.py` wires
        scan → conflict-check → `Generate PSF`, warning (not silently
        falling back) if the structure changed since the last scan.
      - **Box-dims estimate was double-padding already-solvated structures**
        (found by the user testing a real solvated 3PTB: reported
        ~87×83×94 Å for an actual 67.5×63.0×73.7 Å water box).
        `hpc_workflow.box_dims_from_universe` always added the bare-solute
        solvation-padding heuristic (+10 Å/side) on top of the bounding box,
        even when bulk solvent already filled it to the intended size. Fixed
        by checking `presets.water_drop`'s atom count against a
        `_BULK_WATER_ATOMS` threshold (1500 — comfortably between "a few
        crystallographic waters" and "an explicit-solvent box"): above it,
        the bounding box is reported as-is; below it, the original padding
        heuristic is unchanged.
      - **Generated PSF/PDB output wasn't centered at the origin** — found
        while diagnosing *why* the box-dims bug mattered: the vendored NAMD
        engine's `cellOrigin` defaults to `(0, 0, 0)`
        (`00_generate_setup.sh`'s `default_settings`), but raw PDB/crystal
        coordinates are essentially never centered there on their own (the
        test structure's solvated centroid was ~22 Å off in *z*), silently
        misaligning the periodic cell from the actual system. Fixed at the
        root, per the user's suggestion, rather than by also auto-filling
        `xorigin`/`yorigin`/`zorigin`: `psfbuilder.generate_psf` now
        translates its working universe so its bounding-box midpoint sits at
        the origin before handing it to autopsf, so a downstream solvate
        pass pads symmetrically and the solvated system naturally stays near
        `(0, 0, 0)` — the existing origin-field defaults become correct
        automatically, with nothing for the user to remember to set. Always
        copies first (never mutates the caller's universe in place).
      - **PBC box is now a real Representations-panel entry**, not a
        viewer-only overlay independent of the molecular model. "Draw box"
        stores the box as a `RepEntry` (reserved sentinel style `"PBC box"`,
        not a real NGL representation type) owned by whichever structure was
        selected when drawn (`main_window._pbc_box_owner`); it's listed
        (checkable) in the Representations panel only while that structure
        is selected, its checkbox reaches a new `viewer.set_pbc_box_visible`/
        `NGLApp.setPbcBoxVisible` (`viewer_widget.py`, `ngl_host.html`)
        instead of the atom-selection rendering path, and deleting the row
        clears it. Hiding or removing the owning structure cascades to the
        box too (`_on_visibility`, `_sync_all`'s cleanup loop, `clear_all`),
        so it can't become an orphaned overlay. Editing the row's
        selection/style/color is a deliberate no-op (`_on_rep_update`) since
        none of those apply to a box.
      - **General Settings: non-numerical fields as constrained dropdowns.**
        Every `"onoff"`-kind field (~25 of them) was, surprisingly, a plain
        `QLineEdit` where a typo silently produced an invalid NAMD config —
        now a `QComboBox` offering whichever on/off-vs-yes/no vocabulary that
        field's own schema default already uses (`sim_setup_panel._onoff_choices`).
        Six `"text"`-kind fields that are actually a small real NAMD enum
        (confirmed against NAMD keyword semantics and, for
        `GENERAL_restarttype`, against `00_generate_setup.sh`'s own
        three-way branch) also became dropdowns via a new
        `hpc_defaults.TEXT_FIELD_CHOICES` map: `GENERAL_restarttype`,
        `GENERAL_rigidbonds`, `GENERAL_exclude`, and the three PDB-column
        selectors (`GENERAL_excludefrompressurecol`/`conskcol`/`fixedatomscol`).
        Genuinely freeform text (file paths, coordinate/argument vectors)
        deliberately stays `QLineEdit`.
      - Tests: `test_toppar.py` (disulfide detection/patch-render/metal-
        conflict, Qt-free), `test_psf.py` (full 3PTB disulfide
        confirm/exclude round trip proving the suppression wiring actually
        suppresses, not just that DISU rendering works; centering
        regression), `test_hpc.py` (box-dims double-padding regression),
        `test_ui.py` (disulfide scan → Generate PSF, PBC-box-as-
        representation linkage/visibility/removal, General Settings
        dropdown fields).

- [x] **M14** Resource-panel rework (target/setup split, one persistent
      connection, discovered-not-recorded simulation list, run diagnostics);
      CGenFF/metal-coordination parameter-coverage fixes; trajectory
      playback; UI polish.
      - **Resource panel restructure**
        (`prothub/core/hpc.py`, `hpc_cluster.py`, `hpc_local.py` (new),
        `hpc_project.py`, `sim_setup_panel.py`, `main_window.py`): the old
        Connect/Browse/Scan-per-dialog + separate stage/push/submit/pull
        flow collapsed into `ResourceTargetDialog` (name, local toggle,
        ssh-config-inferred login preview, identity-file override, work
        directory) + `ResourceSetupDialog` (partition/account/walltime/
        nodes/modules, scans once on open) + one panel-level persistent SSH
        connection (`resource_client()`) + a single "Run simulation" action
        (stage → push → submit, or stage → launch locally) + a simulation
        list *discovered* by scanning `target.work_dir` rather than a local
        JSON registry (survives reinstalls/other machines/runs started
        outside ProtHub), recovering a submitted job's id from a
        `.prothub_job_id` marker file dropped alongside each run.
        `ClusterTarget.default_remote_dir` renamed to `work_dir` (doubles as
        the local run root when `is_local`); `SimProject.remote_host_alias`/
        `remote_base_dir`/`local_staging_dir` removed, superseded by
        `target.work_dir` + `project.simname`.
      - **`job_status` was leaking scheduler errors into the parsed state.**
        `squeue -j <id> ... 2>&1` merged stderr into stdout, so once a job
        aged out of squeue's live-queue view (normal shortly after it
        finishes) the literal string `"slurm_load_jobs error: Invalid job id
        specified"` was returned as if it were the job's state, instead of
        falling through to the `sacct` fallback meant for exactly that case.
        Fixed by dropping `2>&1` (→ `2>/dev/null`) on both the `squeue` and
        `sacct` calls. Regression test: aged-out job (empty stdout + that
        error text on stderr) must still resolve via `sacct`.
      - **Simulation list now resolves real job status up front**, not a
        "submitted (refresh for status)" placeholder — the same refresh that
        runs automatically right after Connect already calls `job_status`
        per row, so the list is accurate the moment the resource connects,
        not only after a manual per-row "Refresh status" click.
      - **"Load Structure"** (replaces the old "Refresh list" button — the
        list already auto-refreshes on Connect/target-switch/Run/Delete, so
        a standalone manual refresh added nothing): loads the *input*
        PDB+PSF `stage_project()` staged alongside a job (original
        filenames kept, under `<sim>/input/`) back into the Structures
        panel — local reads the file directly; remote pulls just that one
        subfolder (`HPC.pull_directory`, not the whole simulation) into a
        dedicated app-owned cache, `prothub/resources/pulled_sims/`
        (gitignored, regenerated on demand, mirrors `toppar.py`'s
        `EXTRACTED_PARAMS_DIR` precedent) — no destination prompt, since the
        loaded component's `psf_path` needs a stable file to keep pointing
        at and this needs to stay one click.
      - **Current stage + last-N-lines log tail** (`prothub/core/sim_log.py`,
        new): shows which stage a simulation is in and the tail of that
        stage's own NAMD log — enough to diagnose a failure without leaving
        the app. **Non-obvious layout fact, verified against the real
        `sim_example/` reference on disk, not just read from the vendored
        script:** the vendored engine (`00_generate_setup.sh`'s `main()`)
        nests one level deeper than the staged project root —
        `mkcd $simname` makes *another* directory named after the
        simulation before any stage runs — so a simulation `X` staged at
        `work_dir/X` actually writes its per-stage run directories to
        `work_dir/X/X/<NN>_<kind>/<NN>_0<rep>.log` (rep bumps on restart).
        `input/`/`parameters/`/`00_Common_Setup/`/`02_Simulation_Setup/` are
        siblings of the inner `X/` at the outer level, unaffected. **Logs
        get huge** — the real reference example's first-stage log is
        314 MB — so tailing never reads/transfers a whole file: locally,
        a bounded seek-from-end read; remotely, server-side `tail -n 20`
        over SSH (`HPC.tail_remote_text`/`remote_stage_tail`, new). No
        separate failure-classification logic — the engine itself has no
        exit code or done-marker for a stage, only log text
        (`"End of program"` vs. `ERROR:` lines), so the raw tail already
        carries whatever it decided.
      - **CGenFF base-parameter coverage was silently incomplete.** A
        CGenFF-server `.str`'s own bundled parameter block can be
        structurally present but empty (penalty=0.000 terms are "by
        analogy" to base CGenFF, not new data) — `toppar.py::select_parameters`
        now (a) extracts a stream's own parameter block into a standalone
        `.prm` when it has real entries (cached under
        `prothub/resources/toppar/extracted/`, never alongside a possibly
        read-only source file), and (b) always pulls in the base
        `par_all36_cgenff.prm`/`_increments.prm` pair for any user-pool
        import, regardless of whether some other loaded residue happened to
        trigger it coincidentally.
      - **Generic metal-coordination bonds defaulted on with no real CHARMM36
        parameters behind them** — found via a real NAMD failure (a calcium
        ion coordinating Glu70 + a water in 3PTB, both bonds unparameterized).
        `prothub.core.metals.Ligand` gained a second, deliberately independent
        field: `include` (is this really a coordinating contact — a
        geometric fact, used by the protonation/disulfide metal-conflict
        cross-checks regardless of bonding) vs. `bond` (should an explicit
        patch bond be generated — a parameter-availability decision,
        defaults `False` for everything except a canonical heme's axial His,
        which has real parameters via CHARMM's library `PHEM` patch).
        `patches.py::build_patches` now gates on `.bond`, not `.include`.
      - **Trajectory (DCD/XTC/TRR) playback** (`prothub/core/trajectory.py`,
        `prothub/ui/panels/trajectory_panel.py`, new): attach a trajectory to
        a loaded structure and play/scrub it via the same `update_coordinates`
        per-frame push already used for live minimization animation — never
        touches the structure's own (editable) coordinates, so downstream
        tools keep seeing the real structure regardless of playback state.
        "Export structure…" gained a "current trajectory frame" option
        (writes a `.copy()` snapshot, never the live universe). Caught only
        by actually looking at rendered screenshots, not by data-level
        assertions: manually scrubbing the frame slider didn't update the
        "Frame k / N" label (only playback ticks did), and detaching a
        trajectory left the 3D view frozen on the last-shown frame instead
        of reverting to the real structure — both fixed, both now covered
        by dedicated regression assertions.
      - **UI polish**: dark theme reworked (red accent → muted teal,
        `prothub/ui/theme.py`) with `QToolBox`/collapsible-section styling
        added; `prothub/ui/no_scroll_widgets.py` (new) — Qt bakes
        wheel-scroll-changes-the-value into combo/spin/slider widgets
        unconditionally, easy to trigger by accident scrolling past one on a
        long docked panel — adopted across every panel's combo/spin/slider.
      - Tests: `test_hpc.py` (job-status stderr regression, `sim_log`
        selection logic + bounded local tail incl. a large-log proof,
        `tail_remote_text`/`remote_stage_tail` against a combined fake
        SFTP+exec client), `test_trajectory.py` (new — synthetic DCD
        round-trip, atom-count mismatch/corrupt-file rejection),
        `test_toppar.py`/`test_psf.py` (CGenFF base-parameter inclusion,
        metal `include`/`bond` split), `test_ui.py` (Resource-panel
        restructure end to end incl. Load Structure and stage-log-tail for
        both local and remote targets, trajectory playback/export-frame/
        detach-revert).

- [x] **M15** Engineered-mutation revert; Modelling tab restructured into
      collapsible sections + a "?" help-icon rollout across every panel with
      long explanatory text; solvate+ionize merged into one button; receptor
      and ligand PDBQT preparation for docking (Meeko); sequence-based
      structural alignment for mismatched atom counts; per-structure
      "focus view" button; whole-structure (not shell-based) clash
      minimization.
      - **Engineered-mutation revert** (`prothub/core/mutations.py`, new):
        `detect_mutations` parses a PDB's own `SEQADV` records for
        `ENGINEERED MUTATION` lines (common in crystal constructs — a
        thermostabilizing or crystallization mutation the experimentalist
        introduced on purpose) and `revert_mutations` mutates checked
        residues back to wildtype via PDBFixer, keyed by (chain, resid) —
        surfaced as a checklist in the Modelling tab next to the existing
        gap-filling tool, since both read the same PDB metadata.
      - **`modeling_panel.py` restructured into a `QToolBox`** (Fill
        gaps / Fix mutations / Waterbox as separate collapsible pages) —
        purely a layout change, every existing signal/attribute name is
        unchanged so `test_ui.py` didn't need touching for this part.
      - **`HelpButton`** (`prothub/ui/help_button.py`, new): a small "?"
        `QToolButton` + `QMenu`-wrapped `QLabel` popup, click-to-show,
        dismisses for free via `QMenu`'s native popup behavior. Rolled out
        wherever a panel had a long inline explanatory paragraph
        (`psf_panel.py`, `modeling_panel.py`, `clash_panel.py`,
        `sim_setup_panel.py`), each converted to a short title + "?" instead
        of a permanent text block. The "Topology & PSF" panel/tab was
        renamed to **"Sim prep"** throughout (title, tab label, status
        messages) — the old name was a holdover from before PSF generation
        grew ligand/protonation/disulfide/metal handling.
      - **Solvate + ionize merged into one button** (`solvateRequested`,
        `_on_solvate` in `main_window.py`): the two were always run back to
        back in practice, so `ionizeRequested`/`_on_ionize` were removed
        rather than kept as unreachable dead paths; one derived component
        (`<name>_solvated_ionized`) with a combined status message instead
        of two.
      - **Receptor + ligand PDBQT preparation** (`prothub/core/docking.py`,
        new) via Meeko: "Generate PDBQT…" (Sim prep panel, reuses the same
        psfgen protonation state as Generate PSF — protein-only, rigid,
        no torsion tree) and "Export ligand PDBQT…" (next to Export MOL2…,
        flexible, full `ROOT`/`BRANCH`/`TORSDOF` tree). Needed translating
        CHARMM's protonation-variant resnames (`HSD`/`ASPP`/`GLUP`/`LSN`) to
        Meeko's AMBER-style templates (`HID`/`ASH`/`GLH`/`LYN`), renaming a
        disulfide-bonded `CYS` to `CYX` (detected via the real SG-SG bond,
        never by name), and setting a PDB `elements` topology attribute
        MDAnalysis otherwise leaves blank (Meeko's parser errors on a blank
        element rather than guessing). Ligand prep goes through SDF, not
        MOL2 — OpenBabel's MOL2 writer encodes a charged group (e.g.
        benzamidine's amidinium) in a way both RDKit's strict reader and
        Meeko's own MOL2 reader reject.
      - **Meeko's own inter-residue bond detection is pure 3D distance, with
        no sequence awareness — confirmed to misfire on a real structure.**
        A user's real receptor (8E9Z, a GPCR with a tightly packed
        transmembrane helix bundle) crashed `Polymer.from_pdb_string` with
        `"adjacent_mol doesn't contain the mapped atoms in
        adjacent_smartsmol"`. Root-caused by reproducing the identical crash
        against the *raw, unprocessed RCSB coordinates* with no prothub/psfgen
        involvement at all: two residues merely close in space (not a
        sequence gap, not a guessed-hydrogen artifact) get misread as
        covalently bonded by Meeko's `find_inter_mols_bonds`, which corrupts
        the residue graph its peptide-capping step relies on. Meeko's own
        `bonds_to_delete` escape hatch turned out to be insufficient (one
        flagged residue pair had 3 clashing atom-index pairs; the API only
        supports deleting single-contact pairs). Fixed by building the
        bond graph ourselves (`_real_inter_residue_bonds`) from real
        chemistry instead — backbone links from sequence adjacency + atom
        name (C-N), disulfides from real S-S distance — bypassing
        `find_inter_mols_bonds` entirely. Regression test bundles a small
        31-residue fragment (`prothub/examples/8E9Z_frag.pdb`) that reliably
        reproduces the crash under the old approach.
      - **Sequence-based structural alignment** (`prothub/core/align.py`): the
        existing Kabsch align required equal atom counts, paired by order —
        unusable for aligning e.g. a mutant against wildtype, or two
        different constructs. New "Match by: Sequence alignment" mode
        extracts a one-letter CA sequence per side (mapping CHARMM
        protonation variants to one letter each, so a protonated structure
        still matches a plain one), aligns with an affine-gap
        Needleman-Wunsch/Gotoh implementation, then Kabsch-fits the
        corresponding CA atoms with a few rounds of outlier rejection
        (PyMOL-`align`-style). A flat linear gap penalty was tried first and
        rejected: on a sequence with an internal repeat it found a
        tied-score but structurally nonsensical alignment (mismatching
        residues 34 apart) — affine gaps (steep open, shallow extend) fixed
        it and is now a regression test.
      - **Per-structure "focus view" button** (`model_panels.py`): a small
        corner-bracket/viewfinder icon next to each structure in the
        Structures panel, calling a new per-component `NGLApp.
        autoViewComponent`/`ViewerWidget.focus`. Required switching
        `StructurePanel` from native checkable `QListWidgetItem`s to
        `setItemWidget` composite rows (to fit an extra button per row),
        which silently dropped the theme's "selected row -> white text"
        styling (native item-painted text vs. a child `QLabel` the
        stylesheet selector no longer reaches) — fixed by restyling the
        label by hand on selection change. The checkbox's checked color was
        also changed off the shared teal ACCENT for this one panel only
        (`QCheckBox#structureVisibilityCheck`), since a checked box on a
        selected (teal-highlighted) row was reading as one indistinct blob.
      - **`_on_align`'s reference structure is now auto-focused** after
        aligning (camera snaps to the base/reference, not wherever it was),
        and **deleting a selection's atoms now also removes the selection**
        from the Selections list (`_on_delete_selection_atoms` ->
        `_on_remove_selection`) instead of leaving a stale, always-empty
        entry behind.
      - **`build_clash_minimizer` (`loop_minimize.py`) switched from a
        shell-based to a whole-structure minimization.** The shell approach
        (freeze outside a radius, restrain a surrounding shell) often
        introduced *new* clashes: atoms just outside the extracted region
        exert no repulsion at all, and a restrained/frozen boundary atom
        can't get out of the way of something that needs to move toward it.
        Minimizing every atom removes both boundary effects, at the cost of
        a bigger system per minimization.
      - Tests: `test_docking.py` (new — receptor/ligand PDBQT incl. the
        8E9Z bond-detection regression), `test_align.py` (sequence-mode
        alignment on a truncated selection), `test_ui.py` (focus button +
        row-click-still-selects, sequence-align mode, delete-selection-
        removes-it, mutation scan/revert), `test_rebuild.py`/
        `test_clash_minimize.py`/`test_transforms.py` updated for the
        above.
- [x] **M16** Report residues by the number their deposition uses, and read
      the rest of what a deposited PDB header says about itself — findings,
      a construct-sequence trim, and two of ProtHub's own geometric detectors
      cross-checked against what the entry declares.
      - **Why**: psfgen keys residues by `(segid, resid)` with no concept of
        a PDB insertion code, so `psfbuilder._renumber_insertion_codes`
        shifts every residue from the first inserted one onward by one. That
        renumbering was then reported straight back to the user — trypsin's
        catalytic Asp189 read as "191", and two insertion codes in a COX-2
        entry (`5F1A`) relabel **1366** residues. Separately, ProtHub read only
        two records off a deposited header (`SEQADV` for mutations, `SEQRES`
        for gaps) and discarded the rest — including statements the
        coordinates cannot recover, like a ligand modelled with atoms
        missing (`REMARK 610`, present in 24 of 85 panel structures) or the
        depositors' own declared errors (`CAVEAT`).
      - **Deposited numbering restored** (`core/labels.py`, new): the
        topology keeps psfgen's unique integers — it needs them — and the
        deposited number rides alongside on the universe in MDAnalysis' own
        `resnums` (independent of `resids`, survives `copy()`/`Merge`) plus
        `icodes`. `resid_label`/`residue_label`/`atom_label` read it with a
        fallback to `resid`, so they're safe on any universe, restored or
        not. `_renumber_insertion_codes` now returns the map; `PSFResult`
        and `Component.resid_map` carry it through solvate/ionize, which
        inherit the renumbering from the PSF they rebuild. The map key
        omits chain (psfgen's output PDB doesn't preserve one); two chains
        colliding is harmless while they agree — a homodimer renumbers
        identically on both copies, folding COX-2's 1366 shifted residues to
        704 keys with zero disagreement — and an entry where they genuinely
        disagree is dropped rather than guessed. Restored codes are stripped
        before serialising (`io_pdb._writable`): left in, MDAnalysis' PDB
        writer would emit an insertion code beside the *topology* resid,
        agreeing with neither numbering and no longer matching the paired
        PSF.
      - **The map is written into the PDB itself** (`core/provenance.py`,
        `build_renumbering_remarks`/`parse_renumbering_remarks`): a tagged
        `REMARK 1 RENUMBERED <resid> <resname> <deposited>` row per
        renumbered residue, so the deposited numbering survives in the file
        rather than only in the session that produced it — reopening the
        pair later, or attaching it via "Attach PSF", recovers it with no
        map in hand.
      - **PDB header parsing** (`core/pdb_header.py`, new): one pass,
        `read(source) -> Header`, covering `CAVEAT`, `REMARK 610/465/470/
        375/525/620/350/280`, `MODRES`, `SEQADV`, `DBREF`, `SSBOND`, `LINK`,
        `CISPEP`, `NUMMDL`/`MDLTYP`/`SPLIT`/`OBSLTE`, and the formal-charge
        column (79-80, filtered later to non-standard residues — see below).
        Reads from `Component.source` since `io_pdb.clean_pdb` strips the
        header and MDAnalysis retains none of it, the same convention
        `mutations.py`/`rebuild.py` already use. Lines are padded to 80
        columns before slicing (trailing blanks are routinely stripped) and
        het codes are matched as "plausible", not "alphabetic" — PDB ligand
        codes like `12P`/`1PE` start with a digit, and requiring letters
        silently skipped exactly the incomplete-ligand rows worth finding.
      - **Structure report** (`core/structure_report.py`,
        `ui/structure_report_dialog.py`, new; "Structure report…" button
        beside "Waters & ions…" in the Modelling tab): every finding is
        cross-checked against the loaded structure so it only appears while
        still true (an incomplete ligand matters only if it's still present;
        a `SEQADV` for a residue that's since been pruned is not a finding
        about this structure). `Generate PSF` now builds findings first and
        asks before proceeding if any are `error` severity — it warns, never
        blocks.
      - **Cross-checks, each calibrated against the 85-structure panel
        before being trusted**: `SSBOND` vs `disulfides.detect_pairs` (323
        declared, 0 disagreements — independent confirmation the geometric
        detector matches the depositors' own assignment); `LINK` vs
        `metals.detect_sites`, scoped to *exactly* the metals the detector
        covers (`metals.COORDINATING_METALS` deliberately excludes Na/K, so
        an unscoped comparison read 33 of 44 "disagreements" as sodium —
        noise, not signal; scoped: 11 real disagreements in 146 relevant
        contacts, all Ca/Mg); `CISPEP` vs the current omega dihedral, scoped
        to the residue's own chain (an unscoped selection matches every copy
        in a homodimer, which produced 64 false flips across the panel
        before being fixed — 0 after).
      - **Construct-sequence trimming** (`core/construct.py`, new): `SEQADV`
        `EXPRESSION TAG`/`CLONING ARTIFACT` rows and `DBREF` stretches
        mapping to a second database accession (a fusion partner — 2RH1
        carries 160 residues of T4 lysozyme, 4EIY carries BRIL) become
        `ConstructPart` runs the report dialog can remove as one reversible
        prune. Three rules: only a run at a *chain end* defaults on (an
        internal run leaves a break needing capping/gap-filling); the
        residue number's sign is never the criterion (4EIY's tag runs
        `-1, 0, 1` — the last positive and still artificial; a zymogen's
        negative numbering is real sequence); a fusion partner defaults off
        regardless of position (measured 27-49 Å from the ligand across the
        panel — not a docking-correctness fix, so not a decision to make on
        the user's behalf).
      - **The rest of the header, each also calibrated rather than
        assumed**: `REMARK 350` only flags a missing biological assembly
        when the operation count exceeds chains *actually loaded* — most
        multi-operation entries already deposit every biological copy as
        separate chains (measured: only 3 of 10 panel structures with >1
        operation genuinely need symmetry expansion); the formal-charge
        column is filtered to non-standard residues, since 1834 of 1860
        raw entries across the panel were `ASP`/`ARG`/`GLU`/`LYS` —
        refinement software auto-filling the ordinary ionisable sidechain
        charge, not a meaningful declaration (the same shape of mistake as
        the sodium false positives above); `REMARK 465`/`470` are reported
        as one aggregate count each rather than per-residue (a single
        complex can carry thousands — 2912 unmodelled residues in one real
        panel structure — and unlike an incomplete ligand this is the
        routine gap ProtHub's own gap-filling already exists to close);
        `MODRES`/`REMARK 375`/`525`/`280` and Asn-NAG `LINK` pairs round out
        the report, `280` (crystallisation conditions) shown verbatim since
        it's real evidence for telling a catalytic ion from an additive,
        which this module deliberately never decides on its own; `NUMMDL`/
        `MDLTYP` guard against an NMR ensemble or CA-only trace being
        silently treated as one all-atom structure (untriggered by this
        panel, tested with synthetic fixtures instead).
      - Tests: `test_labels.py` (new), `test_pdb_header.py` (new — parser
        column layouts against a real file, every finding category, the
        construct-trim safety rules), `test_provenance.py` (renumbering
        REMARK round-trip), `test_psf.py` (negative-resid recovery unit
        test), `test_interactions.py` (Asp189 now reports as 189 over
        topology resid 191 — previously asserted as 191, the bug this
        milestone fixes), `test_ui.py` (`phase_structure_report`: populated
        header, no-source-file, construct trim + undo, the pre-PSF gate).

- [x] **M17** Restructured Modelling/Sim prep into Structure repair/System
      building, split at the real pipeline boundary instead of historical
      accretion order, and made the chemistry-assignment staleness state
      that `_gather_psf_patches` already tracked internally visible
      proactively instead of only as a warning at Generate-PSF time.
      - Why: "Modelling" mixed pre-topology structure repair with post-PSF
        work that hard-requires `comp.psf_path` — clash minimization, global
        minimization, conformer bursts, hydrogen-position optimization, and
        solvation all explicitly checked for a PSF and told the user to go
        generate one in the *other* tab first. "Optimize hydrogen positions"
        existed as two identical buttons in two tabs driving one handler.
        Docking prep was split: box definition in Modelling, receptor PDBQT
        in Sim prep, backed by two independently-scanned ligand lists built
        from the identical `IM.ligand_groups` call. Sim prep was also the
        only tool tab using zero `CollapsibleSection`s — eleven blocks
        permanently expanded in one scroll.
      - **Tab boundary** chosen as pre- vs. post-topology, not by which
        external tool is involved, specifically because it survives a
        future second force-field backend: "Structure repair" never touches
        topology/parameters at all (gap filling, mutation revert, altloc/
        water cleanup, structure report — plain coordinates/sequence via
        MDAnalysis), so it stays force-field-agnostic regardless of how many
        backends "System building" eventually grows, even though every
        module behind that second tab is CHARMM-specific today (topology
        pool, PSF output, chemistry as CHARMM patches, OpenMM refinement
        against CHARMM parameters). Considered a 3-tab split (peeling
        post-PSF work off again); rejected because the readiness state
        (below) stays exactly as relevant after the build as before it, and
        splitting would force either two disconnected readiness displays or
        one reaching across tabs.
      - **Structure repair** (`modeling_panel.py`, was "Modelling"): 3
        sections — Gap filling, Engineered mutations (promoted out of a
        merged "Structure preparation" section since the two already have
        independent scans/lists/done-states), Cleanup (altlocs/waters &
        ions/structure report/presets, relocated out of the gaps page it
        only shared by history). Lost the grafted clash panel, Waterbox, and
        Docking box sections entirely.
      - **System building** (`psf_panel.py`, was "Sim prep"): every section
        wrapped in `CollapsibleSection` (`ui/collapsible_section.py` gained
        `set_expanded`/`set_badge`), then grouped down to six top-level
        sections instead of the original eleven, since eleven separately-
        collapsed toggles for what are really three or four decisions read
        as more granular than the underlying workflow — a second pass after
        user feedback on the first cut. **"Topology & coverage"** merges the
        old Topology pool / Residue & parameter coverage / Ligands → CGenFF
        (all three answer "does the pool have what this structure needs").
        **"Chemistry assignment"** merges Protonation / Disulfide bridges /
        Metal coordination — the three detectors that already cross-check
        each other's confirmed state (`_refresh_protonation_conflicts`/
        `_refresh_disulfide_conflicts`), so showing them together makes that
        relationship visible instead of hiding it behind three separate
        toggles. **"Generate PSF"** and **"Docking prep"** (box definition +
        receptor PDBQT merged, both reading the same Ligands → CGenFF list —
        `ModelingPanel.docking_ligands`/`scanLigandsRequested`/
        `selected_ligand_resname` deleted outright, verified both lists were
        built from the identical `IM.ligand_groups` call) are unchanged from
        the first pass. Two guest sections via `add_geometry_refinement_
        section`/`add_waterbox_section` (same `insertWidget` idiom
        `ModelingPanel.add_clashes_section` used): `refinement_panel.py`
        (`ClashPanel` renamed `RefinementPanel`) and `waterbox_panel.py`
        (solvate/neutralize lifted out of `modeling_panel.py`) — hydrogen-
        position optimization ended up in `RefinementPanel`, not its own
        top-level section, restoring its original pre-M17 co-location with
        the other post-PSF geometry tools now that "one section per button"
        was itself an instance of the over-granularity being fixed.
      - **Readiness strip** (`ui/readiness_strip.py`, new): five chips
        (Coverage/Protonation/Disulfides/Metals/Aliases), grouped into two
        rows matching the same Topology/Chemistry split as the sections
        below, surfacing the same `id(universe)` comparisons
        `_gather_psf_patches` already made at Generate-PSF time via a new
        `MainWindow._refresh_readiness`, pinned above the tab's sections plus
        mirrored onto two section headers as a badge (`set_section_badges`)
        so the state stays visible once scrolled past. Reuses the app's
        existing 3-color vocabulary (gray/green/amber) rather than inventing
        a fourth state for "stale" vs. "needs review" — disambiguated by
        tooltip only. One design correction made mid-implementation: the
        plan assumed in-place edits (gap fill, mutation revert, ...) left
        this state silently stale because they don't change the Structures
        panel's selected row. Empirically false — `_refresh_structure_panel`'s
        call to `set_components` unconditionally re-emits `currentChanged` on
        every `_sync_all` regardless of whether the selection actually
        changed, so `_on_current_changed`'s own reset (already calling
        `_on_check_residues`) already ran after every edit. The strip's value
        is making that existing reset legible and proactive (a visible chip
        flip instead of a QMessageBox only at build time), not closing a gap
        that turned out not to exist — the redundant hook originally added to
        `_sync_all` was removed once this was confirmed with a direct
        reproduction.
      - **Horizontal-overflow bug, found and fixed after the first pass**:
        opening several sections showed a horizontal scrollbar across the
        whole dock. Not the section content itself (every section's own
        content comfortably fit) but the readiness strip's original single
        row of five chips needing 408px minimum — just enough to survive the
        dock's own ~432px baseline, but not the ~14-20px a vertical
        scrollbar steals from the viewport the moment any one section makes
        the panel tall enough to need one, which cascaded into a *second*,
        horizontal scrollbar for the whole tab regardless of which section
        was open. Splitting the strip into two rows (same grouping as the
        sections) was most of the fix; two genuinely-too-wide rows also
        contributed (the metal-coordination tree's `Bond`/`Deprotonate`/
        `Receptor` columns defaulted to Qt's ~100px per-column width meant
        for text despite holding nothing but a checkbox — explicit narrower
        widths plus `header().setStretchLastSection(False)` fixed it; the
        conformer-burst Frames/Steps/Pocket-cutoff row and the ligand-list's
        three action buttons each packed too much labeled content into one
        `QHBoxLayout` and were split across two). Diagnosed by querying each
        `CollapsibleSection`'s content `minimumSizeHint()` against the
        scroll area's actual viewport width programmatically (screenshots
        alone don't show *why* a scrollbar appeared) — verified clean down
        to the dock's hard 340px minimum width with every section expanded
        at once.
      - Tests: `test_ui.py`'s `phase_clash_visibility`/`phase_clash_minimize`
        (renamed `clash_panel` → `refinement_panel`), `phase_solvate_ionize_
        wiring` (renamed `modeling_panel` → `waterbox_panel`), `phase_docking_
        box` (rewritten to read `psf_panel.ligands`/`current_ligand_resname`
        instead of the deleted scan-and-list-separately mechanism). Verified
        against the real panel via headless (`QT_QPA_PLATFORM=offscreen`)
        screenshots of both tabs, including an ampersand-in-a-section-title
        bug (`&` reads as a Qt mnemonic unless escaped `&&`) only visible
        that way.

- [x] **M18** ("Phase 6b") Gap-fill backends: `core/rebuild.py`'s missing-
      residue coordinate placement (used for both ordinary crystallographic
      gaps and, eventually, a stabilizing-construct's excised native
      sequence once its identity is known) becomes pluggable, the same
      registered-backend pattern the build-target work above already
      established. PDBFixer's own placement (a straight line/arc between
      the two anchors, idealized per-residue template geometry, peptide
      bonds forced trans, no Ramachandran or clash awareness at all —
      confirmed by reading `_addMissingResiduesToChain` in the installed
      `pdbfixer.py` directly) stays the always-available default.
      - Landed: `core/build_backends.py` gained `kind="gapfill"` entries
        (reusing the existing registry rather than a parallel one — its own
        docstring already anticipated generalizing this way) and a new
        `all_backends(kind)` accessor (every registered backend regardless
        of availability, for a picker whose key set isn't a fixed tuple the
        way PSF's psfgen/openmm pair is). New `GapSpec` dataclass
        (`chain`/`anchor_before`/`anchor_after`/`resnames`) is the
        backend-agnostic shape every `kind="gapfill"` `build()` receives,
        built from the existing `Gap.identity`. `fill_gaps(..., backend=
        "pdbfixer")` — detection (the SEQRES-vs-modeled alignment scan) is
        unchanged and backend-independent; the pre-existing `_apply_fill`
        became the `"pdbfixer"` backend's own `build()`. `modeling_panel.py`
        gained a "Fill using" combo (`set_fill_backend_options()`/
        `current_fill_backend()`, mirroring `system_build_panel.py`'s
        PSF-backend/build-target pickers exactly — unavailable options
        listed disabled with the reason, never hidden), wired through
        `StructureRepairController`.
      - **Landed: `"promod3"`, a real, working, open-source loop-closure
        backend** — `core/gapfill_promod3.py`. Session handoff originally
        pointed at MODELLER as the live next task ("lets implement MODELLER
        now"), but MODELLER's academic license — free, but registration-
        gated (a real name/email submitted to salilab.org for a key) — was
        real friction the user asked to route around by asking for an
        open-source alternative instead. Found ProMod3
        (openstructure.org/promod3, Apache-2.0, `conda install -c bioconda
        promod3`, no registration at all): the loop-modelling engine behind
        SwissModel, so a real, mature, physics/statistics-based tool, not a
        toy. Spiked directly (this session's "spike before committing"
        discipline, same as the AmberTools spike in 3b) before writing any
        production code, and found three real, non-obvious things:
        1. **Install-time ABI break**: bioconda's `promod3`/`openstructure`
           declare `openmm >=8.2.0,<9.0a0` in their own metadata, but the
           compiled extension is linked against an older OpenMM ABI —
           installing plain `promod3` pulls in OpenMM 8.6 (newest available)
           and crashes on import (`undefined symbol
           ...MonteCarloBarostat...`). `openmm=8.5.2` resolves cleanly and
           imports correctly (a real `>=8.3.1` floor exists on the
           actually-solvable build too, so anything below that is out
           regardless).
        1b. **`promod3`/`openstructure` cannot live in ProtHub's own conda
           environment at all — a real, confirmed conflict, not a packaging
           inconvenience worked around with a version pin.** First attempt
           (bump `environment.yml`'s existing `openmm=8.3.0` to `8.5.2` and
           add `promod3`) looked like it would work — the isolated trio
           (`promod3`+`openmm=8.5.2`+`pdbfixer=1.12`) solved and imported
           cleanly together — but a full-environment solve including
           ProtHub's actual `qt6-webengine`/`rdkit` stack failed
           (`qt6-main`/`rdkit` version conflict). Four separate attempts
           before concluding this is real: the unmodified `environment.yml`
           solves cleanly (baseline); adding `bioconda` as a general channel
           breaks the full solve; scoping to just `bioconda::promod3` (channel
           not listed generally) hits the identical conflict; bioconda alone
           *without* promod3 solves fine (rules out "any bioconda package"
           as the cause, isolating blame to promod3/openstructure's own
           transitive deps); and even an *incremental* `conda install` of
           promod3 into an already-fully-solved real `prothub` env on this
           machine still fails (rules out "needs a from-scratch joint solve"
           specifically, which is usually a much easier solve — confirmed
           separately that adding `pdbfixer` that way to an isolated promod3
           env succeeded fast). **Fix**: ProMod3 now runs as a **subprocess
           against a separate, dedicated conda environment**
           (`prothub-promod3`, `conda create -n prothub-promod3 -c bioconda
           -c conda-forge promod3 "openmm=8.5.*"`, override via
           `$PROTHUB_PROMOD3_PYTHON`) — the same "external tool, shelled out
           to, never imported in-process" posture already established for
           VMD/tleap/antechamber, just applied to a *Python* dependency
           instead of a compiled binary for the first time. New
           `core/toolfind.py::find_sibling_env_python(env_name,
           override_env_var)` (same `sys.executable`-first derivation as
           `find_binary`, resolving a *sibling* env dir instead of this
           process's own prefix) does the discovery.
           `resources/promod3_worker.py` is the actual subprocess script —
           deliberately self-contained (only `ost`/`promod3` + stdlib, no
           MDAnalysis/`prothub` import, since it can't assume `prothub` is
           even installed in that separate env): takes one chain's current
           PDB + target/template alignment strings + a model-position ->
           real-resid map (all built from the live universe by
           `gapfill_promod3.py`, which keeps every MDAnalysis-dependent
           piece — the split falls at a natural seam that already existed in
           the module), runs `BuildRawModel`/`CloseGaps`/`BuildSidechains`,
           and writes the new residues back out as plain PDB text with real
           resids already substituted via direct text-column rewrite (PDB's
           `resSeq` field, columns 23–26 — avoids needing MDAnalysis in the
           worker purely to relabel one column), reporting one JSON line on
           stdout (`{"ok": true}` / `{"ok": false, "error": "..."}`) so the
           caller never has to scrape a bare traceback. `environment.yml`
           itself is untouched by any of this (reverted the `openmm`
           bump/`promod3` dependency/`bioconda` channel it briefly gained —
           none of it belongs there once the design moved to a separate
           env), with a comment pointing at the separate-env creation
           command instead. One real, honest cost of the subprocess design:
           ProMod3's own fragment/structure/torsion databases (~825MB on
           disk, ~1.2s to load) are reloaded **fresh in every worker
           invocation** rather than cached across a whole `build()` call the
           way the original in-process design could — a small per-gap tax
           worth knowing about, not hidden.
        2. **The obvious API doesn't work; the real one does.** The
           direct-anchor entry point, `modelling.LoopCandidates
           .FillFromDatabase(n_stem, c_stem, seq, frag_db, structure_db)`,
           returned **zero** candidates on every real test case tried (a
           trivial 1-residue gap in 1UBQ, with and without `extended_search`,
           with proper `ost.conop` bond processing) — not fully
           root-caused. The real, working path is ProMod3's own
           homology-modelling pipeline run *on itself*: build a
           self-alignment (the structure's current sequence as both target
           and template, `-` at the gap positions) via
           `modelling.BuildRawModel`, then `modelling.CloseGaps` +
           `modelling.BuildSidechains` on the resulting `ModellingHandle`
           (`CloseGaps` alone only builds backbone+CB — confirmed directly,
           a filled Lys came back with 5 atoms instead of the real 9 until
           `BuildSidechains` was added as a required second step, not
           optional polish). Verified on real cases: a 1-residue gap in
           1UBQ closed within **0.16 Å** of the true crystallographic Cα,
           an 8-residue internal gap within **mean 0.39 Å / max 0.75 Å**,
           both essentially instant (~1s each including a ~1.2s one-time DB
           load) — dramatically better geometry than PDBFixer's arc
           placement, at psfgen/tleap-like speed.
        3. **Real performance cliff on multi-gap calls.** A *single*
           `CloseGaps` call handling two trivial 1-residue gaps across two
           chains took **169.76s** (vs ~1s for one gap alone) — closures
           were still accurate, so this is a cost cliff, not a correctness
           bug, cause not fully root-caused (suspected: `CloseGaps`'s own
           gap-merge/Monte-Carlo-fallback logic scales badly past one gap
           per call). Sidestepped structurally rather than chased: `build()`
           runs its own `BuildRawModel`/`CloseGaps`/`BuildSidechains` cycle
           **once per `GapSpec`**, folding each result into the universe
           before the next — keeps every individual call in the fast,
           spiked regime, so a "Fill all" across several gaps is still O(n)
           *fast* blocking calls rather than one slow one, and needs no
           async/HPC-style UI treatment (settling that question, at least
           for the realistic gap counts/sizes this app deals with). A real
           two-gap `fill_gaps()` call through the finished subprocess
           pipeline measured 3.65s end to end (two worker invocations, each
           paying its own ~1.2s DB-reload cost per 1b above) — still
           comfortably a blocking call.
        4. **Three more real bugs, found only by testing the actual
           production module against real MDAnalysis universes — not
           present in the standalone spike script, which never exercised
           chaining or module-boundary text handling.** (a) `rebuild()`'s
           own `universe_to_pdb_string()` writes a trailing `END` record;
           naively concatenating [existing atoms' PDB text] + [new atoms'
           PDB text] to build the spliced universe put the first blob's
           `END` in the *middle* of the combined file, which MDAnalysis's
           PDB reader mis-parses (its pre-count pass and its fill loop
           disagree about where the file ends → `IndexError`) — fixed by
           stripping `END`/`ENDMDL`/`MODEL` from both halves before joining
           and adding exactly one real `END` at the true end. (b) ProMod3
           numbers every residue in a chain 1..N *positionally* by alignment
           order, not by real resid (already known — see point 2) — but
           relabelling a newly-built residue from its model-native position
           to its real resid **in place**, on the full model, can collide
           with some *other*, untouched residue already sitting at that
           same model-native number (concretely: a gap at real resid 6 sits
           at model position 5 when the chain's modelled stretch starts at
           real resid 2, but Thr7 — modelled all along — sits at model
           position 6, so relabelling the gap residue 5→6 collided with Thr
           already being 6, and both ended up reported as resid 6) — fixed
           by extracting the new residues into their own isolated PDB/
           universe *before* relabelling (nothing left to collide with) and
           remapping via one frozen old→new lookup table applied in a single
           pass rather than sequential in-place assignment (avoids the same
           collision class *within* one multi-residue gap, where an earlier
           residue's target could equal a later one's still-unprocessed old
           value). (c) A newly-spliced residue landed at the *end* of the
           universe's atom/file order (correct resid, wrong file position),
           since the naive text concatenation always appends the new atoms
           last — invisible for a single gap-fill, but ProMod3's own
           alignment walks a structure in **file order**, not resid order,
           so on a *second*, chained `fill_gaps()` call the resid-sorted
           target/template strings no longer matched the view's actual walk
           order, surfacing as a real `"alignment is 'L' structure residue
           is 'T'"` mismatch — fixed by reordering the spliced universe's
           residues by `(chainID, resid)` before handing it to
           `splice_residues()`. Caught (b) and (c) via a dedicated two-gap
           `fill_gaps()` regression test (`tests/test_rebuild.py`) that
           wouldn't otherwise exist — worth the reminder that a backend's
           own isolated spike proving the core algorithm works is not the
           same bar as the production module actually behaving correctly
           across the app's real call patterns (chaining, multi-gap
           batches).
        5. **A fourth real bug, found by the user on the actual real 3QAK
           structure this whole phase's motivation section is about** — the
           very first real-world try broke on the fusion/chimera chain
           whose non-monotonic numbering (receptor 2..208, T4-lysozyme
           1002..1161, receptor 222..316, all one PDB chain) is *why*
           ProMod3 was wanted in the first place: `"ProMod3 could not close
           the gap on chain 'A': Alignment-structure mismatch at pos 206 in
           chain A, alignment is 'R' structure residue is 'N'."` Root cause:
           `_close_one_gap` built its alignment target/template strings by
           sorting the chain's existing residues **by resid value**
           (`ordered = sorted(merged)`) — correct for an ordinary
           monotonically-numbered chain (every earlier test case, including
           the fusion-numbering *detection* tests, which only exercise
           `rebuild.py`'s own already-identity-based scan, not this
           module), but wrong for 3QAK's chain: numeric sort puts the whole
           low-numbered receptor range (2..316) before the T4-lysozyme
           insertion (1002..1161), even though the insertion sits *between*
           two parts of the receptor in the real chain — scrambling the
           alignment string against what the view (which walks the
           structure in real file order) actually contains. **Fixed** by
           abandoning resid-based ordering entirely: `_close_one_gap` now
           walks `universe`'s residues for the chain in their real **file
           order**, finds `anchor_before`'s position in that order (real,
           correctly-identified resids from `rebuild.py`'s own
           identity-based detection — see that module's docstring — which
           are adjacent in file order by construction, since that is what
           "the residue immediately before/after the gap" means), and
           splices the new residues in at that file *position* rather than
           by resid value — so a chain segment elsewhere with unrelated,
           non-monotonic numbering is never disturbed. Verified against the
           real 3QAK file (not just a synthetic repro): a 9-residue gap
           that previously hit this exact error now closes correctly
           (~3.9s); an 18-residue gap on the same chain correctly fails
           closure for a different, legitimate reason (ProMod3's own
           search genuinely couldn't close it — already flagged
           "unreliable" by this app's own gap-quality heuristic before any
           of this), confirming the fix addresses the alignment-corruption
           bug specifically, not just making failures disappear. Also
           fixed in the same pass: a cosmetic but confusing duplicate-
           message bug surfaced by that second case
           (`"ProMod3 could not close the gap on chain 'A': ProMod3 could
           not close the gap on chain 'A'"` — the caller was unconditionally
           re-wrapping the worker's own already-complete error string in an
           identical prefix). Regression test:
           `tests/test_rebuild.py` reuses the existing
           `_make_fusion_gapped({5: 1005, 6: 1006, 7: 1007},
           drop_resids=(9,))` fixture (already present for `rebuild.py`'s
           own detection tests, just not previously exercised through the
           promod3 backend) — same non-monotonic shape at a testable scale.
        6. **A fifth real bug — the exact same mistake as #5, in a second
           spot, found by proactively auditing for siblings after fixing
           #5** (prompted by the user asking "can you think of similar
           errors that might be fixable right now" — worth doing after any
           fix in this family, not just this once). The "reorder before
           splicing" step added earlier to fix the two-gap chaining problem
           (see the untitled bug above about a residue landing at the end of
           the file) reordered the spliced universe by sorting `(chainID,
           resid)` **numerically** — precisely the same corruption #5's fix
           had just eliminated from the alignment-string construction, just
           relocated to a different line. It produced no error (unlike #5,
           which crashed loudly), so it was caught only by explicitly
           checking file order after the #5 fix, not by any test failure:
           filling a real 3QAK gap left chain A's `residues.resids` in
           strictly ascending numeric order, when the real deposited file
           never is — the T4-lysozyme insertion (1002–1161) silently moved
           to sort after residue 316 instead of staying in its real position
           between 208 and 222. **Fixed** by replacing the numeric sort with
           the same whole-universe (not per-chain, so any *other* chain's
           relative position stays untouched too), insertion-based splicing
           already used for the alignment string — a `(chainID, resid)` key
           lookup into the freshly-parsed `rebuilt`, never a sort. Verified
           directly against real 3QAK: the output now matches an
           independently-computed expected order (the original file order
           with the new residues spliced in at the correct position) byte-
           for-byte. The existing `_make_fusion_gapped` regression test from
           #5 was strengthened to assert the *exact* expected file order
           (`[2, 3, 4, 1005, 1006, 1007, 8, 9, 10, 11]`, derived independently
           from the fixture's own documented construction, not copied from
           a run's output) rather than only resid membership — the weaker
           check would not have caught this bug at all, since a wrong order
           can easily still contain the right *set* of resids.
        `core/align.py`'s `_THREE_TO_ONE` residue-name table was made
        public (`THREE_TO_ONE`, no other change) so `gapfill_promod3.py`
        becomes a second *caller* of the existing 20+-entry mapping rather
        than a second copy of it. Explicit scope boundary: ProMod3's
        `CloseGaps` does not close terminal gaps by design (its own
        docstring says so) — `build()` raises a clear, specific error for
        any spec missing an anchor rather than silently no-opping or
        mis-closing it; use "pdbfixer" for a terminus.
        Tests: `tests/test_rebuild.py` extends the existing registry-shape
        block (now asserts all four keys, checks promod3's `available()`
        shape without hardcoding an outcome since most dev/CI machines
        won't have the separate `prothub-promod3` env set up) plus a block
        gated on a real `available()` call (mirrors `test_amber_ff.py`'s
        `HAVE_AMBERTOOLS` guard in spirit, just dynamic rather than a static
        import flag now that availability means "can the subprocess
        actually run") that does a real build when it *is* present: asserts
        the full 9-atom Lys sidechain, sub-Angstrom distance to the known
        native Cα, the terminal-gap rejection path, and the two-gap chained
        fill regression case above. `tests/test_ui_structure_repair.py`'s
        `phase_gapfill_backend_picker` updated for the 4-entry (not
        3-entry) combo.
      - Real, non-obvious gotcha found and guarded against, MODELLER-
        specific: PyPI's `pyrosetta` package doesn't exist (real PyRosetta
        is license-gated, never on PyPI), but PyPI's same-named `modeller`
        package *does* install — an unrelated, tiny decoy project, not the
        Sali-lab tool. `core/rebuild.py`'s `_real_modeller_available()`
        checks for `modeller.environ` (the class every real MODELLER
        script starts from) specifically so a naive `pip install modeller`
        is never mistaken for a working install.
      - **PyRosetta backend landed as a second real loop-closure peer**,
        user-requested and user-installed directly ("please install it and
        implement it in ProtHub"). Installed via `pip install pyrosetta
        --find-links
        https://west.rosettacommons.org/pyrosetta/quarterly/release` (a
        real, working wheel — PyPI itself has no `pyrosetta` package at
        all, unlike MODELLER's own PyPI decoy). Free for academic/
        non-profit use under the PyRosetta Non-Commercial License;
        commercial use needs a separate license via UW CoMotion.
        - **Needs no separate conda environment, unlike ProMod3** —
          confirmed directly, not assumed: installing the pip wheel into
          this project's own dev environment left every existing
          dependency (PySide6, rdkit, openmm, MDAnalysis, pdbfixer)
          importing cleanly, `pip check` showed nothing related. A pip
          wheel is self-contained C++ with no native-library ABI
          dependency on ProtHub's own Qt stack, unlike `promod3`/
          `openstructure`'s real conda-solver-level conflict — so
          `core/gapfill_pyrosetta.py` imports `pyrosetta` directly,
          in-process, no subprocess/worker script needed. Installed into
          both the dev environment and the user's own real `prothub` conda
          env (the one the installed desktop app actually runs from), so
          the feature is usable immediately, not just present in code.
        - **API shape, confirmed by spiking against a real 2026.29
          install** (the pyrosetta.org docs site is JS-rendered and
          unfetchable, same as it was for ProMod3): the convenience entry
          point is `pyrosetta.rosetta.protocols.loop_modeler.LoopModeler`
          (a `Mover`, `setup_kic_config()` for the modern next-gen-KIC
          configuration), built from a `pyrosetta.rosetta.protocols.
          loops.Loop(start, stop, cut)` in Rosetta's own pose numbering
          (`pose.pdb_info().pdb2pose(chain, resid)` converts from PDB
          numbering). `pyrosetta.rosetta.core.import_pose.pose_from_pdb`
          does not exist under that name in this release (confirmed:
          `AttributeError`, `pose_from_file` is its replacement there) —
          the top-level convenience `pyrosetta.pose_from_pdb` still works
          and is what the module uses. A `Pose` has no concept of a
          missing residue at all (unlike a PDB file's own SEQRES-vs-ATOM
          gap) — every residue needs *some* starting coordinates before
          `LoopModeler.apply()` can refine them, so `build()` first calls
          the "pdbfixer" backend's own `build()` for a crude placeholder,
          then hands each spec's own loop to PyRosetta for real KIC
          sampling — the same crude-placeholder-then-real-refinement
          relationship `core/loop_minimize.py` already has with PDBFixer,
          not a novel pattern for this codebase.
        - **A real, measured performance cliff, worse than ProMod3's and
          load-bearing for the design**: a single-residue closure (1UBQ's
          Lys6, the same case ProMod3 was validated against) took 55s and
          landed 0.31 Å from the true crystallographic position on a small
          (10-residue) pose — but the *identical* call on a real
          ~196-residue receptor chain (3QAK's own, minus its fusion
          partner) took 295s and landed only 0.96 Å from native. Pose
          *size*, not just loop length, dominates the cost — confirmed
          directly by holding loop length fixed at one residue and varying
          only how much surrounding structure was loaded. Fixed by
          extracting a local region (the same shell/buffer radii
          `core/loop_minimize.py` already uses for its own AMBER
          refinement) around each gap before building a Rosetta pose,
          rather than loading the whole chain — the region-extracted
          case's own precise timing wasn't independently re-benchmarked
          given how much wall-clock the two data points above already
          cost, so "under a minute for one residue" is a reasonable
          expectation from the small-pose result, not a separately
          verified number for the region-extraction path specifically. A
          multi-residue closure's own cutpoint uses the standard Rosetta
          convention (the middle residue of the missing span) but was not
          independently spike-verified at that scale either — only the
          single-residue case was, end to end, through the real
          `fill_gaps(backend="pyrosetta")` entry point (0.23-0.24 Å from
          native across two separate runs, 9 correct Lys heavy atoms,
          ~48-50s).
        - **The two flanking anchors' own backbone atoms are grafted back
          alongside the newly-built residues', but never their sidechains**
          — a real connectivity bug, found by the user testing the real
          3QAK 149-157 gap directly, and fixed in two steps. `Loop(before,
          after, cut)` puts *both* anchors inside KIC's own mobile span, not
          just the missing residues between them, so closure is free to
          shift them and, on that real case, measurably did: leaving the
          anchors untouched (the original design, matching
          `core/gapfill_promod3.py`'s own "never touch a resolved atom"
          principle, which holds for ProMod3 but not here) left a 2.2-3.6 Å
          "peptide bond" to the new loop, while the loop's own internal
          bonds all came out a correct ~1.3 Å — only the seam to an
          untouched anchor broke. Grafting the *whole* anchor residue back
          fixed the bond geometry but overcorrected: the anchor's backbone
          barely moves under closure (CA shift ~0.0-0.01 Å on that same
          case) while its sidechain can get repacked several Å by
          PyRosetta's own fullatom refinement stage clearing a clash with
          the new loop — a bigger, more surprising change than the
          connectivity fix actually needs. The final design grafts the
          anchor's backbone only (N/CA/C/O); this is still coordinate-only,
          matched by (chain, resid, atom name), not `splice_residues()`
          itself — that function's own "the rebuilt structure must account
          for every existing residue" contract assumes a *full* chain
          reconstruction, which a deliberately-local region deliberately is
          not. Re-confirmed end to end on the exact case the user reported
          (3QAK, chain A, 149-157): both new bonds land at 1.36/1.30 Å,
          anchor CA shift stays ~0 (0.0/0.0014 Å), and the regression test's
          own sidechain-isolation check (`tests/test_rebuild.py`, the
          `PROTHUB_TEST_PYROSETTA_REAL_BUILD=1` block) passes on 1UBQ —
          anchor sidechain atoms measured within 0.01 Å of their pre-fill
          positions, confirming only backbone atoms move.
        - Scope boundary, same as ProMod3: `Loop`/KIC closure is
          fundamentally about closing a gap *between* two fixed anchors, so
          `build()` raises a clear error for a terminal-gap spec (checked
          before `pyrosetta` is even imported, so this guard needs no
          install to test).
        - **Test-suite design deliberately diverges from ProMod3's own
          pattern**: ProMod3's real-build tests run automatically whenever
          `available()` is true, since ~1-4s per gap is barely noticeable.
          PyRosetta's own ~50s/gap is a qualitatively different cost — auto-
          running it on every future `test_rebuild.py` run on any machine
          that happens to have PyRosetta installed (this dev environment,
          now, included) would silently add the better part of a minute to
          a normally-fast test file, exactly the kind of test-suite
          slowdown this project's own testing discipline exists to avoid.
          The terminal-gap guard rail (no install needed) still runs
          unconditionally; the real build is gated behind *both*
          `available()` and an explicit `PROTHUB_TEST_PYROSETTA_REAL_BUILD=1`
          opt-in.
        - MODELLER remains the one still-genuinely-unimplemented peer —
          `available()` correctly reports "not yet implemented"; `build()`
          still raises `NotImplementedError` defensively, unreachable from
          the UI since the picker disables it regardless of what's
          installed. It remains a possible future peer option, needing its
          own live spike against a real licensed install first, same bar
          ProMod3 and PyRosetta were each held to.
      - Output handling for every backend reuses
        `core/residue_splice.py::splice_residues()` unchanged for PDBFixer/
        ProMod3/`mutations.py` — confirmed genuinely tool-agnostic across
        those three real callers, not just the two it was written against.
        PyRosetta's own local-region design deliberately does *not* go
        through `splice_residues()` (see above) — its own coordinate-only
        copy is the odd one out among the four callers, for a real,
        documented reason (a local region is not a full reconstruction),
        not an oversight.
      - **Native-gap detection, the second half of Phase 6b, landed after
        M19's RCSB acquisition made it possible**: closes the loop the
        plan's own motivation section opened with 3QAK — ProtHub can now
        actually rebuild the receptor loop the T4-lysozyme fusion excised,
        end to end, verified on the real file.
        - `core/pdb_header.py`'s `DbRef` gained `db_start`/`db_end` (DBREF's
          `dbseqBegin`/`dbseqEnd` columns, 56-60/63-67) alongside the
          existing auth-numbered `start`/`end` — a real gap found by
          reading the parser directly, not assumed: only auth numbering was
          ever captured, and 3QAK's own fusion partner proves the two
          genuinely diverge (auth 1002-1161, db 2-161 in its own UniProt
          entry) — computing a hole "in accession coordinates" needs both.
        - New `core/construct.py::fusion_holes(universe, header,
          reference_sequences) -> List[FusionHole]`: for every chain/
          accession with two or more db-numbered DBREF stretches, a gap in
          consecutive stretches' db-side coverage is native sequence that
          exists in the reference but was never part of the deposited
          construct — pure DBREF arithmetic, no network, matching the
          plan's own "needs no network by itself" framing exactly.
          `reference_sequences` (`{accession: sequence}`) is deliberately
          source-agnostic (the plan's "from 6a's cache, or a user-supplied
          FASTA import" framing) — resolves `resnames` when available,
          leaves them empty otherwise so the hole is still reported, just
          not yet fillable. `FusionHole.ready` tracks whether the anchors
          are currently file-adjacent (the fusion partner has actually been
          removed) — filling a hole that isn't ready would splice the new
          residues in among the still-present partner rather than in its
          place. A hole already filled (the live structure now has real
          residues exactly matching the expected span, by number and
          count) is left out of the result entirely, mirroring how a
          filled crystallographic gap drops out of `rebuild.scan_gaps`'s
          own list — found by testing the real fill through the UI, not
          assumed: without this check the hole kept reporting itself
          forever, since DBREF arithmetic alone has no memory of what
          filled it.
        - `core/align.py` gained `ONE_TO_THREE` (the reverse of the
          existing public `THREE_TO_ONE`, standard 20 residues only —
          **not** a blind invert, which would collide on `THREE_TO_ONE`'s
          protonation-variant spellings like HSD/HSE/HSP all mapping to
          "H") — turns a fetched one-letter reference sequence back into
          resnames a gap-fill backend expects.
        - New `core/rebuild.py::fill_fusion_hole(universe, hole, backend)`:
          builds one `GapSpec` from a `FusionHole` and dispatches through
          `_dispatch_build`, a small helper factored out of `fill_gaps`'s
          own tail so both entry points share it. Bypasses `fill_gaps`'s
          own SEQRES-vs-modeled detection entirely — structurally
          impossible for a fusion hole, whose excised residues were never
          in the deposited SEQRES at all. **`"pdbfixer"` is refused
          explicitly** rather than attempted and left to fail confusingly:
          its own `build()` matches a spec's identity against a SEQRES-
          derived dict a fusion hole was never going to be in; every other
          backend (confirmed for "promod3") builds straight from a spec's
          own resnames with no SEQRES step, so this restriction is
          PDBFixer-specific, not structural to the kind.
        - **A real, found-not-assumed correctness trap, discovered by
          testing against the actual live 3QAK structure**: once the
          fusion partner is pruned from the live universe, `rebuild.
          scan_gaps` (SEQRES-vs-modeled, unchanged) reports the partner's
          *own* leftover sequence as a spurious "gap" at the exact same
          `(chain, anchor_before, anchor_after)` identity the real fusion
          hole occupies (3QAK: a bogus 160-residue "gap" of T4-lysozyme
          sequence, right where the real 13-residue native loop belongs).
          Offering both at the same identity would let a user silently
          graft the wrong identity in. Fixed in
          `StructureRepairController._on_scan_gaps`/`_on_fill_all`: both
          now cross-reference `fusion_holes()`'s own identities and drop
          any matching entry from the regular gap list/"Fill all" targets,
          regardless of whether that hole is itself resolved/ready yet —
          it is never correct to offer either way.
        - **A second, more serious correctness trap in the same area, this
          time found on the real 3QAK structure**: once a fusion-excised
          native loop is actually *built*, `rebuild.scan_gaps`'s SEQRES-
          vs-modeled alignment can misreport an *unrelated, distant* gap
          elsewhere on the same chain — 3QAK's own real, correct 9-residue
          crystallographic gap at 149-157 (confirmed against the file's own
          `REMARK 465`) inflated to a spurious 217-residue one, with
          `g.filled=True` and no blocking `reason` — clickable and silently
          wrong, not caught by any size/span guard.

          Root cause, confirmed by direct DP inspection, not guessed: once
          the native loop is filled, its own two flanking (anchor) residues
          become file-adjacent to it — exactly the condition
          `_align_missing`'s own existing "never insert a deletion between
          two already file-adjacent residues" safeguard (added earlier this
          phase for the non-monotonic-chain bug) is designed to forbid.
          That safeguard is correct in general, but here it blocks the one
          seam where a real deletion legitimately belongs: the excised
          fusion partner's own ~150 leftover SEQRES entries, no longer
          matched by anything modeled, have nowhere left to go — the
          minimum-cost alignment relocates them to whichever other position
          still permits a deletion, inflating that position's reported
          size. Confirmed this is fusion-specific, not a general property
          of filling any gap: filling an ordinary, unrelated gap elsewhere
          on the same real 3QAK chain (with the fusion partner and 149-157
          both left untouched) never disturbs 149-157's own count, since an
          ordinary fill's resnames come directly from SEQRES and leave
          nothing orphaned to relocate.

          Fixed at the root rather than by hiding the symptom: `core/
          construct.py` gained `fusion_hole_boundaries(header)`, a
          header-only sibling to `fusion_holes()` that names every fusion
          seam's own two anchor resids regardless of live fill state
          (`fusion_holes()` itself stops reporting a hole the moment it's
          filled, which is exactly why a live-state-dependent signal can't
          be used here — confirmed directly, an earlier attempt using
          `fusion_holes()` lost the exclusion the instant the fill
          succeeded). `core/rebuild.py::_find_missing_residues` threads
          this through to `_align_missing` as a new `force_delete_ok` set,
          waiving the file-adjacency ban specifically at these seams —
          matched by anchor resid, not the literal anchor-pair, since the
          fill itself is exactly what splits that pair apart. Verified this
          is precise, not just "safe": relaxing *only* the true fusion
          seams (confirmed by comparing against relaxing the ban
          everywhere, which independently reproduced a *worse* corruption
          — several small spurious gaps scattered through the newly-built
          loop's own interior) restores 149-157's exact correct 9-residue
          identity with zero effect on any other gap on the chain. The
          earlier "modeled count exceeds SEQRES" guard (previous paragraph)
          stays as an independent, still-valid defensive backstop for
          whatever it alone catches; `StructureRepairController` still
          excludes an ordinary gap that starts or ends at a known hole's
          own anchor (the fusion partner's leftover content can land at
          either seam, or split across both — the DP's own tie-break
          decides), which is what actually keeps the excluded leftover
          entries out of the merged list the user sees.

          **A design correction along the way**: an initial fix excluded
          every ordinary gap on a chain carrying a fusion hole at all,
          which the user immediately caught as regressing real, legitimate
          gaps on that same chain (149-157 included) — "it only detects
          the native gap and no others." The root-cause fix above replaced
          that blunt exclusion.
        - **UI, revised after first landing as its own collapsible section**:
          a native gap is listed in the *same* `modeling_panel.py` gap list
          as ordinary crystallographic gaps, not a separate section — the
          user's own observation that the two "looked essentially the
          same" and RCSB acquisition (M19) already supplies a native gap's
          identity right at scan time, so there is no reason for it to be
          a second, differently-shaped workflow. `set_gaps()` entries
          gained a fourth field (`"gap"` or `"hole"`, a new `_KIND` item
          role) so `_on_fill_selected` can dispatch to `fill_gaps` or
          `fill_fusion_hole` by identity; a native-gap entry is prefixed
          "native loop: " and shown blocked/grayed (reusing the existing
          `Gap.blocked` styling) until `resolved and ready`, the same
          mechanism a physically-unclosable ordinary gap already uses.
          "Fill all" stays ordinary-gaps-only by deliberate choice, not an
          oversight — a native gap is always a real loop-closure build
          (seconds to tens of seconds, never PDBFixer), a one-at-a-time
          action via Fill selected rather than folded into a bulk "quick
          cleanup" button; `_on_fill_all`'s own targets were already
          exclusively ordinary `Gap` identities, so no dispatch change was
          needed there, only the same fusion-hole-identity exclusion
          `_on_scan_gaps` already applied. `StructureRepairController.
          _compute_fusion_holes` (header re-parse + `RCSB.
          cached_entry_for_source` lookup + `fusion_holes()`) is now pure
          state computation with no panel/status side effects of its own —
          `_on_scan_gaps` is the single place that turns gaps + holes into
          one merged list — and runs automatically after any prune
          (`_run_prune`, the one shared choke point every cleanup path
          already goes through, now triggering a full re-scan) and after
          any successful fill of either kind. New `core/rcsb_fetch.py::
          cached_entry_for_source(path)` resolves a `Component.source` path
          to its cached RCSB metadata (if it lives under
          `CACHE_DIR/<PDB_ID>/` as that entry's own coordinate file)
          without `Component` needing a new field to track its own PDB ID.
        - Tests: `tests/test_pdb_header.py` (`db_start`/`db_end` against
          the file's own real fixture, whose second DBREF row already had
          genuinely divergent auth/db numbering by coincidence; a dedicated
          `fusion_holes()` block reusing the existing fusion-construct
          fixture's exact chain shape, covering detection, reference-
          sequence resolution, and the not-ready → ready transition via a
          second, already-pruned universe). `tests/test_rebuild.py`
          (`fill_fusion_hole` guard rails with no backend/universe needed;
          a real end-to-end build via ProMod3, gated on `GP3.available()`
          like every other real-build check in this file, using a small
          real-atoms fixture with DBREF headers and no SEQRES at all; a
          second real-atoms-plus-SEQRES fixture reproducing the modeled-
          count-exceeds-SEQRES regression end to end — build a real hole
          via ProMod3, then assert `scan_gaps` afterward reports nothing at
          all for that chain; a third, deliberately larger real-atoms
          fixture — sized so modeled count stays *below* SEQRES's declared
          count even after the fill, which is what actually exercises
          `fusion_boundaries` rather than being masked by the second
          fixture's own guard — with a real, separate ordinary gap planted
          far from the fusion seam, asserting it keeps its own correct
          identity and resname after the fusion-hole fill, not just "no
          phantom").
          `tests/test_ui_structure_repair.py::phase_fusion_hole_gapfill`
          (a native gap appears in the *merged* list already blocked, stays
          the only entry once the fusion partner is pruned even though the
          leftover-SEQRES bug is confirmed still present in the raw scan,
          un-blocks once a reference sequence resolves it, and pdbfixer is
          refused through the same Fill selected slot every gap uses) —
          wiring only, monkeypatches the RCSB lookup rather than needing a
          real cache, and never triggers a real ProMod3 build (already
          covered Qt-free by test_rebuild.py). Verified against real 3QAK
          by hand throughout development (spike-before-committing
          discipline): the 13-residue hole detects correctly, resolves to
          the real excised loop sequence from the already-cached UniProt
          fetch, and a live ProMod3 build through `fill_fusion_hole` closes
          it correctly (14.5s, one `BuildRawModel`/`CloseGaps`/
          `BuildSidechains` cycle) with no phantom gap left behind
          afterward. Full `tests/run_tests.sh` green, config
          md5 unchanged.

- [x] **M19** ("Phase 6a") RCSB structure + supporting-data acquisition: a
      new "Load from PDB ID…" toolbar action, additive alongside "Open…" —
      loading a local file with no network involvement stays exactly as it
      works today, per the user's own "still allowing to setup custom
      systems" requirement.
      - The plan flagged this as **not yet spiked, needs to be before
        implementation starts** — done first, live against the real API
        (3QAK, the same fusion-construct example Phase 6's own motivation
        section uses), not assumed. Confirmed directly: RCSB's Data API
        `rcsb_polymer_entity_align` (`data.rcsb.org/rest/v1/core/
        polymer_entity/<id>/<entity>`) gives SIFTS-derived alignment
        *ranges* only (`entity_beg_seq_id`/`ref_beg_seq_id`/`length` per
        region, indexed into the entity's own numbering, not auth resid) —
        never the reference sequence itself, so resolving an actual
        identity for a hole needs one further call per accession to
        UniProt's own REST API (`rest.uniprot.org/uniprotkb/<accession>
        .fasta`), exactly the "if not, a second call" branch the plan's own
        open question anticipated. For 3QAK this round-trips correctly
        end to end: entity 1's alignment covers UniProt P29274 (adenosine
        A2A) residues 2–208 and 222–316 with no aligned region in between,
        and P00720 (T4-lysozyme, the fusion partner) 2–161 — the 209–221
        gap in ref coverage is exactly the real 13-residue excised loop the
        motivation section describes, confirmed by literally slicing the
        fetched UniProt sequence at those positions (`KQMESQPLPGERA`, 13
        residues). Coordinate-file fallback (legacy `.pdb` first, `.cif` on
        a 404) confirmed against the live `files.rcsb.org` endpoint.
      - New `core/rcsb_fetch.py`. Two independent things fetched together
        per entry and cached under `~/.config/prothub/rcsb_cache/<ID>/` —
        never under `prothub/resources/`, same posture `core/hpc_cluster.py`
        already takes for cluster targets (fetched per-user runtime data,
        not app source): the coordinate file itself, and a `<ID>.rcsb.json`
        holding every polymer entity's alignment (accession, database,
        region list) plus every referenced UniProt accession's resolved
        reference sequence + FASTA description line. Cache invalidation is
        pure existence-check, no mtime/hash staleness logic — RCSB entries
        are immutable once deposited, exactly the "likely simpler than the
        AMBER ligand content-hash cache" the plan anticipated; a cached
        entry only ever refreshes via an explicit `force=True`. Follows
        `builds/charmm/toppar_download.py`'s established convention for a
        guarded, user-triggered fetch: an `ok`-first `FetchResult`
        dataclass, `warnings: List[str]` for a partial success (e.g. one
        accession's database isn't UniProt, or one UniProt lookup fails —
        never lets one bad accession sink the whole fetch), no exception
        ever escapes to the caller.
      - JSON parsing is kept deliberately pure and separate from the live
        `requests` calls (mirroring `toppar_download.py`'s own
        `latest_tarball_name(page_html=...)` shape) specifically so it's
        testable against a real captured response with no network in the
        loop — `parse_entity_json`/`parse_fasta` are plain functions, only
        `fetch_entry`'s own thin `requests.get` wrapper touches the network.
      - UI: `SessionController.load_from_pdb_id()` (new toolbar action next
        to "Open…" in `main_window.py`) — `QInputDialog` for the ID, wait-
        cursor + status-bar message while fetching (mirrors
        `SystemBuildController._on_download_toppar`'s exact pattern), a
        `QMessageBox` for warnings (not just a status-bar flash, which
        `_load_path`'s own "Loaded …" message would immediately overwrite —
        found by reading `_load_path` before wiring this, not after) or the
        fetch error, then `_load_path(res.coord_path)` — the exact same
        Component-creation pipeline a local file uses, so no other part of
        the app needed to change to support this new entry point.
      - Tests: `tests/test_rcsb_fetch.py` (new, added to
        `tests/run_tests.sh`) — `parse_entity_json` against a real trimmed
        3QAK entity-1 fixture (not invented: a direct copy of the live
        response captured during the spike above, dual-accession shape and
        all), a malformed-region guard (one bad region among good ones is
        dropped with a warning, not a crash), `parse_fasta`, a full cache
        write→`result_to_json`→disk→`cached_entry` round-trip, corrupt-
        cache and missing-coordinate-file guards, and an offline ID-
        validation guard on `fetch_entry` (fails fast before any network
        call). No test hits the live network — matches `test_toppar.py`'s
        own split between injectable/pure logic and the untested live
        transfer. Full round trip against the real API additionally
        verified by hand (not just the offline suite): a real `fetch_entry
        ("3QAK")` call reproduced the spike's own findings exactly, and a
        second call correctly hit the cache (`from_cache=True`) rather than
        re-fetching. `tests/test_ui_session.py` gained a wiring-only phase
        (`phase_load_from_pdb_id_wiring`) confirming the toolbar action
        exists and reaches `SessionController.load_from_pdb_id` via
        `MainWindow.__getattr__` — deliberately never triggers the action
        for real, since that would open a blocking `QInputDialog` (hangs
        offscreen, same reason a modal `QMessageBox` needs mocking before a
        failure path) and hit the live network, neither of which belongs in
        the automated suite. Full `tests/run_tests.sh` green (one more suite
        than M18's own last count, the new file), config md5
        unchanged, no stray `~/.config/prothub/rcsb_cache` created by the
        test run.
      - Deliberately out of scope for this phase, left for 6b's own
        "native-gap detection" half (still not started): actually reading
        this cache from `core/construct.py` to compute a fusion-excised
        hole and resolve it to an explicit `(chain, insertion_point) ->
        [resname, ...]` entry — 6a's job per the plan was acquisition and
        caching only ("Once this is fetched and cached, `core/construct.py`
        's fusion-hole detection (new, see 6b) reads the cached
        alignment..."), not the arithmetic that consumes it.
      - **A newly-spliced residue's `segid` didn't inherit its chain's own
        convention**, a real bug found by comparing ProMod3 against
        PyRosetta on the same structure: `core/residue_splice.py`'s
        `splice_residues()` carefully preserves every other TopologyAttr an
        unchanged residue already carries, but a genuinely *new* residue has
        no live-universe `segid` of its own to preserve, and PDBFixer's own
        round trip happens to leave it matching its neighbours by
        coincidence while ProMod3's subprocess round trip leaves it blank.
        VMD's `autopsf` keys its own PSF segmentation off `segid`
        independently of bond geometry or resid continuity, so a blank
        `segid` on an otherwise perfectly-bonded residue split it into its
        own one-residue segment — reproduced directly: two 1-residue gaps
        filled with ProMod3 on 1UBQ turned a should-be-one-segment PSF into
        five (`AP1`-`AP5`, sizes 5/1/33/1/36). Fixed by having
        `splice_residues()` look up the `segid` each chain already uses in
        the live universe and stamp it onto any newly-inserted residue
        before merging (`AtomGroup.segments.segids = ...`, not
        `AtomGroup.segids = ...`, which MDAnalysis rejects), backend-
        agnostic so it also forecloses the same bug for any future backend.
        Verified against both the ProMod3 repro (now one clean 76-residue
        segment) and the PDBFixer path (unchanged, already correct).
      - **The gap-fill panel's "Minimize new residues" button and "Max gap
        length" field were removed** (user request: PyRosetta/ProMod3 now
        do their own real physics-based refinement, so the separate crude
        local AMBER minimization step this offered is no longer needed; and
        the length cap was a historical default rather than a real
        constraint now that both real backends handle gaps far longer than
        the old default of 5). `core/rebuild.py`'s `rebuild()`/`scan_gaps()`/
        `_scan_from_fixer()` no longer take `max_len` at all — a gap of any
        length is scanned and, if physically closable between its two
        anchors (`_span_reason`'s existing check, untouched), offered as
        fillable; the `quality` tier (`_quality()`, also untouched) still
        flags a long build as reliable/use-with-care/unreliable for the
        list label. The panel lost its `max_len` spinbox, its whole "Refine
        (AMBER ff14SB...)" block (`shell` spinbox, `min_btn`), the
        `minimizeRequested` signal, and `set_minimize_enabled()`;
        `scanRequested`/`fillAllRequested` shrank from `Signal(int, bool)`
        to `Signal(bool)`. `StructureRepairController` lost `_on_minimize`
        and `_invalidate_pending_min`; `ctx._pending_min` (the "which
        component/residues are armed for the next Minimize click" state) is
        gone from `ui/context.py`, and `session_controller.py`'s
        `_sync_all` no longer invalidates it. `_start_min_stream`/
        `_stop_min_stream` — the animated-refinement streaming machinery
        this button drove — stay: `system_build_controller.py`'s own three
        minimize flows (clashing residues, whole structure, hydrogen
        positions) call them via `MainWindow.__getattr__`'s controller
        forwarding, so they were never gap-fill-specific despite living in
        `structure_repair_controller.py`; `_start_min_stream`'s `label`
        parameter lost its now-unreachable `"new residues"` default since
        every remaining caller already passes its own. Tests: the dedicated
        "3-residue gap skipped at max_len=2, built at max_len=3" case in
        `test_rebuild.py` was removed (nothing left to test); every other
        `max_len=N` call argument across `test_rebuild.py` and
        `test_ui_structure_repair.py` was simply dropped, since none of
        those tests relied on the cap itself. Full `tests/run_tests.sh`
        green throughout, config md5 unchanged.

- [x] **M20** Remove PyRosetta, PDBFixer, and the still-unimplemented
  MODELLER stub as selectable gap-fill backends, leaving ProMod3 (Studer
  et al. 2021, `literature/references.bib`'s `Studer2021` entry) as the
  only one the "Gap filling" panel offers -- decided on real evidence, not
  a hunch. Completed in **M23** below (bundled with a real root-cause fix
  found along the way), not left "Not started" as this entry originally
  said -- see M23 for what actually happened; this entry's own value is the
  benchmark rationale it records. A
  head-to-head benchmark (synthetic gaps of 1/3/5 residues excised from
  1UBQ, so the true crystallographic coordinates were known ground truth;
  3 trials per backend per gap length) found ProMod3 more accurate at
  *every* length tested (backbone RMSD 0.21-0.42 Å vs. PyRosetta's
  0.94-4.25 Å, PyRosetta getting *worse* rather than better as the gap
  lengthened), 2-3 orders of magnitude faster (2-4s vs. 200-1300s per gap),
  and fully deterministic across repeated trials where PyRosetta's
  stochastic KIC sampling varied by up to 3.3 Å peak-to-trough on an
  identical input. Full numbers in `literature/notes.md`'s `Studer2021`
  entry. Originally deferred -- the user was actively using the live app
  when the decision was made -- then completed in M23. Scope as originally
  planned here (M23 ended up going further, see its own entry):
  - `core/gapfill_pyrosetta.py`, `core/gapfill_promod3.py`'s PDBFixer-
    placeholder codepath in `_pdbfixer_gapfill_build`/`_apply_fill` (if
    nothing else still needs it -- check `core/mutations.py`'s revert
    flow and `rebuild()`'s own scan-only path first, both of which may
    depend on PDBFixer independently of the backend-picker), and the
    `"modeller"` stub registration in `core/rebuild.py` all get removed
    from the `kind="gapfill"` registry.
  - `ui/panels/modeling_panel.py`'s "Fill using" `QComboBox` picker likely
    becomes unnecessary once there is only one real option -- simplifies to
    a fixed label, or the picker goes away entirely (open question: worth
    a quick check of whether `_gapfill_backend_options()`
    (`structure_repair_controller.py`) is used anywhere else before ripping
    the combo out).
  - **Open design question, deliberately left unresolved here**: what
    happens when the `prothub-promod3` conda environment isn't set up (a
    real possibility -- it's a bring-your-own separate install, not bundled)
    once it's the *only* backend? Either gap-filling becomes unavailable
    entirely until that environment exists (a harder requirement than
    today, where PDBFixer's always-on fallback means the feature never
    fully disappears), or some fallback story still needs deciding. Worth
    raising with the user before implementing, not assuming either way.
  - Tests: `test_rebuild.py`'s registry-shape assertions (currently
    `{"pdbfixer", "promod3", "modeller", "pyrosetta"}`) and
    `test_ui_structure_repair.py`'s `phase_gapfill_backend_picker` both
    hardcode the current 4-backend shape and will need rewriting, not just
    trimming.

- [x] **M21** Two real gaps found and fixed on a genuinely new test
  structure (7YMH, alpha1A-adrenergic receptor), plus a real second
  fusion-hole detection path built on the second one's own root cause.
  - **Insertion-code-packed gaps were silently dropped entirely.** 7YMH
    lists a 125-residue gap (chain A, Glu214-Leu262) using insertion codes
    (215, 215A, 215B, ..., 215Z, 216, ...) rather than plain sequential
    numbers -- a real, legitimate PDB convention for packing more residues
    into a numeric range than integer numbering alone allows. Two
    independent places in `core/rebuild.py` silently misread this as "no
    room for a gap here," since `_res_id()` drops insertion codes entirely:
    a sanity guard capping a reported gap at `anchor_after - anchor_before
    - 1` residues (47, here) dropped the whole gap outright when the real
    count (125) exceeded it; and `_align_missing`'s own file-adjacency
    safeguard (two *numerically consecutive* modeled residues can't have a
    real gap between them) refused to even place missing residues there in
    a from-scratch synthetic repro using a smaller, single-integer-bucket
    version of the same pattern. Both now cross-check against the entry's
    own REMARK 465 block (`core/pdb_header.py`'s `Header.missing_residues`,
    which keeps each entry's insertion code separate from its integer
    number) via two new helpers, `_declared_missing_residue_count` and
    `_insertion_coded_resids`, both header-only and state-independent like
    `fusion_hole_boundaries`. Confirmed against the real file (`A 214 262
    125 True unreliable`, not silently absent) and locked in with two
    self-contained regression tests (`test_rebuild.py`).
  - **A fusion partner with no numbering signal of its own.** The 125
    residues turned out not to be pure native sequence at all: per the
    structure's own paper (Nature Communications,
    10.1038/s41467-023-39310-x) and RCSB's entry summary, a minimal T4
    lysozyme (mT4L) was spliced into ICL3 as a crystallization chaperone --
    the same general trick as 3QAK's own T4-lysozyme fusion, just inserted
    mid-loop rather than replacing a terminus. Unlike 3QAK, this
    construct's legacy `DBREF` is a single self-referencing stretch (`DBREF
    7YMH A -23 378 PDB 7YMH 7YMH -23 378`) with no split at all, so
    `construct.py`'s existing `fusion_holes()` (dual-DBREF-stretch
    detection) finds nothing here -- a real, structural limitation, not a
    bug in that function.
  - **Fixed by a second, complementary detection path,
    `construct.py::accession_fusion_holes()`, built on RCSB's own
    per-accession sequence alignment** (`rcsb_fetch.py`'s already-cached
    `EntityInfo.alignments`/`AlignedRegion` -- SIFTS-derived, entity-
    sequence-indexed, independent of whatever the file's own legacy DBREF
    says). Live-tested against the real cached fetch: RCSB's own alignment
    cleanly separates chain A into `P35348` (ADA1A_HUMAN) covering entity
    positions 25-246/253-257/364-473, and `D9IEF7` (bacteriophage T4
    endolysin) covering 263-363 -- no custom sequence-alignment algorithm
    needed on ProtHub's own side at all, just consuming data already
    fetched.
    - **The bridge from "ordinary gap" to "entity-sequence position"**:
      `rebuild.py`'s `_align_missing` already tracks, per missing run
      during its own DP backtrack, which SEQRES positions it consists of
      (a one-line addition, since the backtrack loop already visits that
      index) -- surfaced as a second return value threaded through
      `_find_missing_residues` and exposed via a new
      `rebuild.gap_entity_ranges(universe, source)`. Reusing this instead
      of a second, independent name-based alignment in `construct.py`
      matters concretely: entity-sequence order is *not* generally
      recoverable by sorting auth `(resid, icode)` pairs, since a chimera-
      renumbered chain (a fusion partner given its own disjoint numbering
      range, e.g. 3QAK's 1002-1161) breaks that ordering outright -- only
      the name-based alignment this module already had to build for the
      numbering-restart case handles both correctly.
    - **The linker-boundary design question, resolved empirically rather
      than by picking a heuristic.** Naively, the accession segmentation
      leaves ambiguous edges: a 6-residue and a 5-residue stretch flanking
      the T4L insert align to *neither* accession (cloning linkers), and a
      curious 5-residue stretch between them still aligns to the *native*
      accession despite sitting in the middle of the excised region.
      Checked directly rather than guessed: none of those residues have
      real coordinates (`_find_missing_residues` already reports the whole
      214-262 span as a single missing run, with no break at the tiny
      native hit), so nothing is lost by ignoring the deposited sequence's
      own messy internal structure entirely. The rule that follows: an
      accession-run only counts as a real *anchor* if it is both aligned
      *and* resolved; walking from one resolved-native anchor to the next
      absorbs every foreign, unaligned, or unresolved-native run in
      between into one hole, regardless of how many labels it passes
      through. The hole's own reference range is then computed purely from
      the two flanking native anchors' own alignment (`ref_start =
      last_native_ref + 1`, `ref_end = next_native_ref - 1`) -- *not* from
      the foreign region's extent or the deposited gap's own residue count
      -- which on the real file recovers the *true* 47-residue native gap
      (UniProt P35348 positions 215-261) from what the deposited SEQRES
      reports as 125 residues. A resolved-but-sandwiched native run
      (hypothetical -- not observed on any real structure yet) would
      correctly *not* be swallowed, by the same resolved-check, splitting
      what would otherwise be one hole into two; this is asserted by
      construction, not by a length threshold or other heuristic that
      would need separate justification.
    - **Deliberately layered onto the existing detection, not a
      replacement for it** (a design question raised and answered before
      implementing): `accession_fusion_holes()` needs RCSB alignment data
      that only exists once a structure has actually been fetched via
      "Load from PDB ID..." and cached, so it cannot replace the file-only
      paths (`_align_missing`'s own SEQRES-vs-ATOM scan, or
      `fusion_holes()`'s DBREF-based detection) -- both remain the
      always-available baseline for a plain local file with no RCSB cache.
      `structure_repair_controller.py`'s `_compute_fusion_holes` now runs
      both detection paths and merges the results, de-duplicating by
      identity should the same span turn up in both (expected to be rare
      in practice, since a construct usually needs one path or the other
      to be findable at all).
  - Tests: a self-contained `accession_fusion_holes` regression in
    `test_rebuild.py` (a synthetic 2-residue-modeled gap paired with hand-
    built `EntityAlignment`/`AlignedRegion` objects -- no network, no real
    file), asserting the hole's reference range comes from the native
    accession's own flanking positions rather than the foreign region's
    extent or the deposited gap's own count, plus a no-entities/single-
    accession-chain guard-rail case. Full `tests/run_tests.sh` green
    throughout (one transient, previously-diagnosed `test_openmm_psf.py`
    resource-contention failure during a parallel run, reproduced as
    passing cleanly in isolation -- not a regression), config md5
    unchanged.

- [x] **M22** A backend can report success while leaving a gap's own seam
  genuinely disconnected -- found on the real M21 hole (7YMH, 47-residue
  native gap), fixed with a general, backend-agnostic safety net, which
  then surfaced a real, unresolved ProMod3 limitation the "Fill all"
  feature was quietly relying on working around.
  - **The finding**: filling the 47-residue hole via ProMod3 looked
    reasonable except Glu214 wasn't bonded to the first new residue
    (Ser215) -- measured at 4.55 Å, nowhere near a real ~1.33 Å peptide
    bond -- while the other seam (Leu261-Leu262) closed correctly.
    Neither anchor's own atoms had moved (ruled out directly, the same way
    the PyRosetta anchor-grafting bug was diagnosed): this is not that bug
    -- the *new* residue itself landed unconnected. ProMod3's own
    `CloseGaps` reported success (`mhandle.gaps` empty), which is the only
    thing `resources/promod3_worker.py` checks -- so a backend's own
    "gap closed" signal apparently tracks structural completeness (every
    atom got coordinates), not bond-geometry correctness.
  - **Fix: `core/rebuild.py::_check_seam_bonds()`**, called from
    `_dispatch_build` -- the shared tail both `fill_gaps()` and
    `fill_fusion_hole()` funnel through -- so it applies to every backend
    automatically, not just ProMod3, and to any future one. Measures the
    actual C-N distance at both of a gap's seams after a backend reports
    success; anything outside 1.2-1.5 Å turns the result into a real,
    specific `RebuildResult.error` instead of a silently broken structure.
  - **This immediately surfaced a second, unrelated, previously-invisible
    bug**: `test_rebuild.py`'s own two-gap "Fill all"-style regression
    (`fill_gaps()` called once with two separate gaps' identities) now
    reproducibly fails the same way -- whichever gap ProMod3 closes
    *first*, while a second, completely unrelated gap is still open
    elsewhere on the same chain, comes back with a broken seam (2.4-3.3 Å)
    every time; closed alone, or closed *second* (after the sibling gap is
    already resolved), the same gap closes correctly every time. Root
    cause not fully pinned down (suspected: OpenStructure's own view
    construction reacting to a numbering discontinuity elsewhere in the
    chain that ProtHub's own target/template alignment strings never
    mention at all, since `gapfill_promod3.py`'s per-spec-loop design
    exists specifically to dodge a *different*, already-documented
    ProMod3 performance cliff on multi-gap `CloseGaps` calls -- not
    something to be fully spiked given the practical resolution below).
    Three of the module's own existing toy-fixture regression tests
    (small, synthetic ~10-residue chains, not real proteins) turned out to
    have the *same* class of imperfect-seam issue independently of the
    multi-gap question -- all now verify their own actual point (wiring,
    file order, post-fill gap-scan correctness) via `gapfill_promod3.build()`
    directly, with the real `fill_gaps()`/`fill_fusion_hole()` entry
    points separately confirmed to correctly refuse each fixture's own
    seam rather than silently accepting it. Whether real (non-toy)
    structures share this same fragility is still an open question -- the
    only real-structure case measured, 1UBQ's own single-residue closure,
    is fine every time; only synthetic fixtures and the real, unusually
    long 7YMH case showed it.
  - **Resolution: removed "Fill all" entirely** (user's own call, given
    the above -- "filling all gaps blindly is a feature no one should use
    ... should be done with care and iteratively"), rather than chase the
    multi-gap root cause further. `ui/panels/modeling_panel.py` lost the
    "Fill all" button, its `fillAllRequested` signal, and its `_fill_all`
    emitter; `ui/controllers/structure_repair_controller.py` lost
    `_on_fill_all`, and `_fill_targets`/`_format_boundaries` simplified
    from list-of-targets to a single identity, since nothing calls either
    with more than one anymore. `core/rebuild.py::fill_gaps()`'s own
    multi-target API is untouched (still generically useful, e.g. for the
    now-direct-`build()`-based test coverage above) -- only the UI path
    that could reach it with more than one identity is gone. The seam-bond
    check stays regardless of this removal: it protects "Fill selected"
    and native-hole fills too, not just the removed bulk action.
  - Tests: `test_rebuild.py`'s two-gap ProMod3 test and the two 217-bug
    regression fixtures all switched from the bond-checked entry points to
    `gapfill_promod3.build()` directly for wiring verification, with a
    parallel assertion that the real entry point now correctly refuses
    each one's own known-imperfect seam. Full `tests/run_tests.sh` green
    both without ProMod3 installed and with it actually available and
    exercised end to end, config md5 unchanged.

- [x] **M23** M22's "root cause not fully pinned down" root-caused and
  fixed, and PDBFixer/MODELLER/PyRosetta removed as gap-fill backends
  entirely, leaving ProMod3 as the only one.
  - **Real root cause, superseding M22's "second gap" hypothesis**:
    `CloseGaps` routinely re-idealizes the backbone of the residue(s)
    immediately flanking a gap by up to ~1 Å, to make the closure
    geometrically achievable at all -- confirmed directly, atom-by-atom,
    on a *single, fully isolated* gap with no second gap anywhere on the
    chain (residues 2 positions out came back bit-identical; 1 position
    out moved up to ~1 Å). `gapfill_promod3.py::_close_one_gap` extracted
    only the newly-built residue from ProMod3's output and spliced it
    against `universe`'s original, un-nudged anchor -- exactly the
    mismatch that broke one seam of the real M21 hole and, separately,
    both toy-fixture and real two-gap-in-one-call cases from M22. The
    "second gap" correlation in M22 was real but not causal -- it simply
    made the bug easier to trigger on that particular fixture, not the
    mechanism itself.
  - **Fix**: `_close_one_gap` now also re-extracts ProMod3's own copy of
    up to 2 residues on each side of the gap (`STEM_WINDOW`), passing them
    through the worker's existing `--pos-map` mechanism and widening
    `splice_residues`'s `changed_keys` to include them -- so the new
    residue and both its real neighbours come from the same internally-
    consistent reconstruction, rather than a stale original mixed with a
    ProMod3 output built assuming the nudged version. The genuinely new
    residues reported back (`built_keys`, used for the UI highlight and
    `filled_residues`) stay unchanged -- a stem residue is refreshed, not
    reported as "filled". Verified against the exact real repro (single
    isolated gap, and the M22 two-gap fixture, both previously-broken
    seams now measuring ~1.32-1.35 Å) and against the two 217-bug
    fixtures and `_make_fusion_hole_fixture`, all of which now succeed via
    the real `fill_gaps()`/`fill_fusion_hole()` entry points instead of
    being refused -- `test_rebuild.py` updated accordingly (assertions
    flipped from "correctly refused" to "seam bonded correctly", two of
    the fixtures switched from `gapfill_promod3.build()` back to the real
    entry points now that there's nothing left for them to be refused
    for). `_check_seam_bonds` itself is untouched and kept as a permanent,
    backend-agnostic safety net regardless.
  - **A parallel investigation into PDBFixer's own gap-fill path
    (`_apply_fill`) found a similar-looking but mechanistically different,
    unrelated flake**: a chained two-internal-gap PDBFixer fill measured
    1.14-1.20 Å at one seam on roughly half of repeated runs (just under
    `_check_seam_bonds`'s 1.2 Å floor). Direct measurement ruled out the
    same cause: `addMissingAtoms()` moves *zero* existing anchor atoms
    (confirmed atom-by-atom, unlike ProMod3's real ~1 Å nudge) -- so an
    analogous stem-window fix was implemented, confirmed to be a pure
    no-op against this flake, and reverted rather than left as dead
    complexity in a function `mutations.py`'s revert feature also
    depends on. The real cause is PDBFixer's own "crude arc placement"
    (already documented as such in this module's docstring) simply being
    imprecise for the new residue itself, not a splicing bug -- a
    different, open problem, mooted by the backend removal below before
    it needed solving.
  - **PDBFixer/MODELLER/PyRosetta removed as gap-fill backends** (the
    user's own call, given the above): `"pdbfixer"`'s own
    `_pdbfixer_gapfill_build`/`available()` and registration, MODELLER's
    always-unavailable stub, and PyRosetta's registration and its
    dedicated `gapfill_promod3` sibling module (`gapfill_pyrosetta.py`,
    added this same session, deleted before ever being committed) are all
    gone from `core/rebuild.py`'s `kind="gapfill"` registry, which now
    holds exactly one entry: `"promod3"`. `fill_gaps()`/
    `fill_fusion_hole()`'s own `backend` parameter defaults to
    `"promod3"` instead of `"pdbfixer"`; `fill_fusion_hole`'s dedicated
    "refuse pdbfixer for a fusion hole" guard is gone too, since that key
    can no longer even be selected. PDBFixer itself is *not* removed as a
    library dependency -- `_apply_fill` (its low-level placement) is still
    used directly by the legacy, UI-unreachable `rebuild()` function and
    by `mutations.py`'s revert feature, and PDBFixer's own SEQRES-vs-
    modeled scan is still what every gap-fill backend's *detection* step
    reuses regardless of which one places the coordinates.
  - **Consequence, accepted deliberately rather than worked around**:
    ProMod3's own `CloseGaps` refuses terminal gaps by design ("except
    termini"), and there is no fallback left for one -- a terminal gap
    (an open chain end) is no longer fillable through this app at all.
    `ui/panels/modeling_panel.py` lost the "Include termini" checkbox
    entirely (scanning is now always internal-gaps-only from the UI) and
    the "Fill using" backend picker (`fill_backend_combo`,
    `set_fill_backend_options`, `current_fill_backend`) -- nothing left to
    pick. `ui/controllers/structure_repair_controller.py`'s
    `_gapfill_backend_options()` is gone; `_on_scan_gaps`/`scanRequested`
    dropped their `include_termini` bool entirely; `_fill_target`/
    `_fill_hole` hardcode `backend="promod3"`. `core/rebuild.py::scan_gaps`
    itself keeps its own `include_termini` parameter (still a real,
    lower-level capability, e.g. for `test_rebuild.py`'s own direct checks)
    -- only the UI's way of reaching a terminal gap is gone.
  - Tests: `test_ui_structure_repair.py`'s `phase_gapfill_backend_picker`
    (multi-backend combo assertions) replaced with `phase_gapfill_ui`
    (scan/select/fill wiring only, dynamically handling ProMod3 installed-
    or-not); its "refuse pdbfixer for a fusion hole" block in
    `phase_fusion_hole_gapfill` removed (unreachable now). `test_rebuild.py`'s
    backend-registry test narrowed to the single `"promod3"` key; its
    "per-gap fill accumulates" test (relies on `fill_gaps()`'s now-ProMod3
    default) moved behind a `GP3.available()` gate, matching every other
    real-ProMod3-build test in the file; the standalone `pyrosetta`
    guard-rail/real-build blocks removed along with the module. Full
    `tests/run_tests.sh` green both without ProMod3 installed and with it
    actually available and exercised end to end.

- [x] **M24** First real slice of the "Jobs" tab redesign (see
  `~/.claude/plans/hidden-strolling-narwhal.md` Phase 4): a generic,
  Apptainer/Singularity container `JobKind`, spiked and proven end to end
  against a real cluster before any UI work, per the user's own explicit
  request to start there.
  - **Real spike against Rosa (University of Oldenburg HPC,
    `rosa.hpc.uni-oldenburg.de`) before writing any production code**:
    confirmed `singularity-ce 4.5.0` already on `$PATH` (no module load
    needed) but **no `apptainer` binary at all** -- a real, not hypothetical,
    site-to-site naming difference the design below builds around rather
    than assumes away. Confirmed Slurm (`sbatch`/`squeue`/`sinfo`), a real
    GPU partition (`all_gpu.p`/`mpcg.p`, 8 nodes -- directly relevant to a
    future Boltz job kind), DNS + outbound HTTPS to `ghcr.io` from both the
    login node and a real compute node, and a real `docker://ghcr.io/
    apptainer/lolcow` pull-and-run succeeding both interactively and via a
    genuine `sbatch` submission. Found that the image cache under `$HOME`
    is shared between login and compute nodes (a job reusing an
    already-pulled image sees an instant "Using cached SIF image").
  - **`core/container_jobkind.py`** (new): `ContainerJobSpec(image_ref,
    command, bind_paths)` + `invocation_for(spec)` building the
    `StagePlan.cluster_invocation` tail -- mirrors `namd_jobkind.py`'s own
    split with `hpc_cluster.generate_cluster_script`'s job-kind-agnostic
    `#SBATCH`/module preamble exactly. The generated line detects the
    runtime binary at *job* run time (`command -v apptainer || command -v
    singularity`) rather than assuming one name at script-generation time,
    directly because of the Rosa finding above. Also registers a minimal,
    genuinely reusable `"container"` `JobKind` (`ContainerProject`,
    `validate_project`, `_plan_stage`) for a plain "run this image with this
    command on this cluster" job with no tool-specific module of its own --
    a real, useful capability on its own, not just test scaffolding; a
    future tool-specific kind (docking, Boltz) is expected to build its own
    project shape directly on `invocation_for`/`manifest_text` rather than
    on `ContainerProject` itself, the same way it would own everything else
    about itself.
  - **Zero changes needed to `hpc.py`, `hpc_engine.py`, or
    `hpc_cluster.py`** -- confirmed, not assumed: Phase 1's job-kind-
    agnostic design held up exactly as intended the first time a second
    kind was actually added. `hpc_engine.py` gained one import (registering
    `"container"`, mirroring the existing NAMD one) and an updated
    docstring; that's the entire footprint outside the new module.
  - **`tests/test_hpc.py`**: three pure, no-network tests
    (`test_container_invocation`, `test_container_cluster_script_generation`
    against a real GPU-target shape, `test_container_stage_project` through
    the real registered `"container"` kind -- the same
    `hpc_engine.stage_project()` path `test_stage_project` already exercises
    for `"namd"`, now proving it's genuinely job-kind-agnostic rather than
    incidentally only ever tested against one kind) plus a new real,
    opt-in, `PROTHUB_TEST_SSH_HOST`-gated end-to-end pilot
    (`test_real_container_job_pilot`, optionally `PROTHUB_TEST_SSH_PARTITION`)
    -- connect, stage, push, submit, poll to a real terminal state, pull,
    verify the real `/etc/os-release` content pulled back from inside the
    container, then clean up the remote directory. Run for real against
    Rosa this session (`PROTHUB_TEST_SSH_HOST=rosa
    PROTHUB_TEST_SSH_PARTITION=rosa_express.p`): job completed, output
    verified, remote directory confirmed deleted afterward. Full
    `tests/run_tests.sh` green.
  - **Deliberately not yet done, per the user's own chosen sequencing**:
    no UI work (job-kind selector, "Simulations"→"Jobs" rename, a real
    tool-specific container image/Dockerfile) -- the user explicitly asked
    for the container mechanism proven first, UI wiring deferred as a
    separate follow-up slice.

- [x] **M25** The UI slice deferred in M24: "Simulations"→"Jobs" rename and
  a real job-kind selector, so the "container" `JobKind` from M24 is
  actually reachable and usable from the app, not just from tests.
  - **Rename, scoped to exactly what the plan called for** (not a sweep of
    every NAMD-flavored internal identifier -- `_on_run_namd_job`,
    `runSimulationRequested`, `sim_run_list`, etc. all stay named after
    what they still, correctly, are, the same way `_generate_charmm_psf`
    stayed CHARMM-named once `psf_panel.py` became
    `system_build_panel.py`): `sim_setup_panel.py`/`SimSetupPanel` →
    `jobs_panel.py`/`JobsPanel`; `hpc_project.SimProject` → `JobProject`;
    `AppContext`'s `_sim_project`/`_sim_local_*` → `_job_project`/
    `_job_local_*`; `PULLED_SIMS_DIR` → `PULLED_JOBS_DIR`; the tightly-
    coupled `sim_panel` attribute/parameter name (referencing the panel
    instance itself) → `jobs_panel` everywhere, including
    `tests/test_ui_hpc.py`/`test_ui_refinement.py`'s own `win.sim_panel`
    references. Visible strings updated too: the tab label, the panel's
    own group-box title, its inner "Simulations" run-history header (→
    "Runs", to avoid reading as "Jobs → Jobs"), and 13 `QMessageBox`
    dialog titles in `hpc_controller.py`. `hpc_local.py`'s hardcoded
    `namd_local_run.log` output filename generalized to `local_run.log`
    now that `run_local()` is genuinely shared by two job kinds (confirmed
    nothing else in the codebase hardcoded the old name before renaming
    it).
  - **Job-kind selector**: `core/hpc_jobkind.py`'s `JobKind` gained
    `description`/`run_verb` fields (mirroring `BuildTarget`'s own shape
    exactly) and `all_keys()` (registration order = picker display order,
    same convention as `build_targets.all_keys()`). `JobsPanel` gained a
    "Job kind:" combo at the very top (mirrors `SystemBuildPanel`'s own
    build-target combo construction line for line) plus
    `_scope_to_job_kinds()`/`set_visible_for_job_kind()`/
    `set_job_kind_options()`/`current_job_kind()`/`set_run_verb()` --
    the exact same "register a widget's kind-set once, toggle them all
    together on switch, anything unregistered stays visible" mechanism
    `SystemBuildPanel._scope_to_targets` already established, reused
    rather than reinvented. NAMD's "Input Files"/"MD Settings"/"Simulation
    stages" sections scoped to `{"namd"}`; a new, minimal "Container job"
    section (image + command fields) scoped to `{"container"}`; the job
    name field and the resource-connection/run/run-history sections stay
    unscoped (genuinely shared). `HpcController` gained the matching
    `_job_kind_options()`/`_on_job_kind_changed()` pair, mirroring
    `system_build_controller.py`'s own `_build_target_options()`/
    `_on_build_target_changed()` line for line, including the same
    "call it once explicitly at startup, since `set_job_kind_options`'s
    own initial `setCurrentIndex` runs with signals blocked" gap that
    precedent already found and worked around.
  - **A real, non-obvious cross-file registration-order bug, found and
    fixed the same way `build_targets.py`'s own precedent already
    documents**: `JK.all_keys()` returns registration order, and
    registration happens as a side effect of whichever module imports
    `namd_jobkind`/`container_jobkind` *first* -- since Python resolves a
    file's own `import` statements in file order, not by dependency, and
    this codebase's own convention is alphabetically-sorted imports,
    `container_jobkind` (a straight alphabetical accident) was registering
    *before* `namd_jobkind` everywhere it was tried, putting the
    experimental generic kind ahead of NAMD in the picker. Fixed the same
    way `system_build_controller.py` already fixes the identical problem
    for CHARMM/AMBER/Docking: explicit, deliberately out-of-alphabetical-
    order, `# noqa: F401`-commented imports (NAMD first) in
    `hpc_controller.py` specifically, the one canonical place the Jobs tab
    controller is constructed -- not a scattered fix, and not "more
    robust" than the accepted precedent, just consistent with it.
  - **`_on_run_simulation` is now a thin dispatcher** on
    `current_job_kind()` (renamed the NAMD-specific body to
    `_on_run_namd_job`, byte-identical otherwise) plus a new
    `_on_run_container_job` sibling -- explicit `if`/`else` naming both
    branches, never an unconditional trailing "else" that would quietly
    keep doing NAMD's own thing under a different kind, the same policy
    `DEVELOPMENT_NOTES.md` already states for build targets. The container
    path reuses the exact same stage → push/submit (remote) or stage →
    launch (local) machinery, but reads the cluster-script/workflow-file
    names back from `StageResult` rather than assuming NAMD's own
    `00_Common_Setup/<target>.sh` / `<simname>.sh` naming convention
    (which `_on_run_namd_job` itself still hardcodes, unchanged, since
    that convention is real and correct for NAMD specifically -- only the
    new, second caller needed to stop assuming it applies universally).
  - **Deliberately not wired up**: a container job's run does not appear
    in the NAMD-shaped run-history list, and gets no status-polling/
    pull-back -- both assume NAMD's own nested run-directory and log-
    tailing shape (`_local_sim_status`/`sim_log.py`), which a container
    job has no equivalent of. A real per-job-kind "what came back and what
    do I do with it" hook is the Jobs-tab plan's own `collect_results`
    design work, deliberately not designed in detail there either --
    tracked as real, separate future work, not silently half-implemented
    against the wrong shape here.
  - **Verify**: `tests/test_ui_hpc.py` gained a new block (job-kind combo
    contents/order, section visibility round-tripped namd→container→namd,
    run-button relabeling, a local container-job run through
    `_on_run_simulation`'s real dispatch with `stage_project` faked the
    same way the pre-existing NAMD local-run test already fakes it,
    reading the real subprocess output back from `local_run.log`) —
    careful to restore both the job-kind selection and the shared job-name
    field afterward, since every later phase in that same file assumes
    NAMD is selected and `sim_name` still reads "test_equi" (a real,
    caught-by-running-it test-isolation gap, not assumed clean). Full
    `tests/run_tests.sh` green, `~/.config/ProtHub/ProtHub.conf` untouched
    (mtime predates this session's own testing).

- [x] **M26** A real "log-in panel" for the Jobs tab's resource-connection
  UI, drafted as a visual mockup first, then refined by direct feedback
  before writing any Qt code.
  - **Drafted as a Claude Design canvas mockup** (three states -- disconnected,
    connected, local target) before touching real code, built from
    `prothub/ui/theme.py`'s actual color tokens/fonts/radii rather than a
    generic aesthetic, so it read as a real evolution of this app's own
    look. Approved, then refined by direct user feedback before
    implementation started for real: **(1)** the connection/target section
    moves to the very top of the whole panel, above even the job-kind
    picker -- a user who only wants to check on an already-submitted job
    shouldn't have to configure one first; **(2)** the existing "Runs"
    history list is recycled as that status list, positioned right under
    the login it belongs to (same reasoning), expanded by default rather
    than behind a click; **(3)** the work directory setting stays with the
    login (set once per target); **(4)** "Resource setup…" (account/
    partition/walltime/CPUs/GPUs/modules) moves *away* from login,
    down next to the Run button -- logging in and dialing in one run's own
    compute request are different moments for a user, even though both
    edit the same `ClusterTarget`.
  - **`JobsPanel`**: the old single "Ressource" `CollapsibleSection`
    (which had bundled target management, connection, work directory,
    resource setup, Run, *and* Runs into one block) is gone, split into:
    an always-visible "Resource" block at the top (target combo + New/
    Edit/Delete, connection status, a single toggling Connect/Disconnect
    button, work directory); an expanded-by-default "Runs"
    `CollapsibleSection` right under it; the existing job-kind picker/job
    name/job-kind-specific sections unchanged in between; and a small
    "Run" block at the end holding "Resource setup…" plus the Run button.
  - **Two separate `connect_resource_btn`/`disconnect_resource_btn` merged
    into one `connect_toggle_btn`** (text/enabled state driven by
    connection state, hidden entirely -- not just disabled -- for a local
    target, since neither connecting nor disconnecting means anything for
    one) plus a real status indicator: `_set_connection_status(text,
    state)` prefixes the label with "●" and colors it, reusing
    `ui/readiness_strip.py`'s own three-state color vocabulary (gray/green/
    amber) rather than inventing a new one. `_update_local_mode()` is now
    the single authoritative place that sets "Not connected"/"Local — no
    connection needed" whenever nothing more specific applies, closing a
    real staleness gap the old two-button version had (a local target
    previously still read "Not connected", which reads as wrong once a
    local target has its own accurate message to show instead).
  - **Verify**: `tests/test_ui_hpc.py` updated in place (renamed button
    references, added a `connect_toggle_btn.isHidden()` check for the
    local-target case -- `isHidden()` specifically, not `isVisible()`,
    the same never-`show()`-n-offscreen-window gotcha
    `phase_no_panel_overflow` already found and worked around). Full
    `tests/run_tests.sh` green.

- [x] **M27** NAMD containerized for real (no more separate bare-host
  mechanism), Boltz-2 added as a second, genuinely different container job
  kind, and the status.json/`JobOutputSpec` generic status/pull contract
  (sketched in M24/M25, deliberately left unbuilt then) implemented and
  wired into every container-backed job kind uniformly. Done on a branch cut
  specifically to explore this (`containerized-jobs-exploration`), under the
  explicit assumption that NAMD redistribution permission is secured (see
  the branch's own email exchange with the NAMD team) -- the assumption is
  about future license status, not about possessing an actual licensed
  binary today, so nothing proprietary is vendored anywhere in this repo.
  - **The status/output contract, `core/job_status.py` (new)**: every
    container-backed job kind's own entrypoint script maintains a
    `status.json` (`{"state": "running"|"completed"|"failed", "message":
    ..., "updated_at": ...}`) in its current working directory throughout
    the run -- Apptainer/Singularity's default CWD-preserving bind already
    makes that the staged job directory, both locally and remotely, no
    extra `--bind` needed. This supersedes `sim_log.py`'s own NAMD-specific
    `classify_run`/`classify_stage_log`/`local_stage_tail` (removed, along
    with `hpc.py`'s `remote_stage_tail`/`tail_remote_text`), which existed
    only to work around a real problem unique to NAMD's *old* bare-host
    invocation: `$namdexecution ... || echo ...` swallowed NAMD's real exit
    code, so a batch script that crashed NAMD mid-run still exited 0 and
    Slurm still reported COMPLETED, forcing the Python side to re-derive a
    real verdict by tailing and grep'ing raw log text. Once each
    container's own entrypoint determines its own success/failure directly
    (full, zero-network-latency access to whatever logs it produces) and
    writes that verdict straight to `status.json`, there is nothing left
    for the Python side to re-derive -- `HpcController._local_job_status_text`/
    `_remote_job_status_text`/`_refresh_stage_log` now just read it, layering
    Slurm's own queue state (`squeue`/`sacct`, unchanged) only for what a
    container's own tracker has no way to know about (PENDING while queued,
    CANCELLED/TIMEOUT/OUT_OF_MEMORY -- scheduler-level events, not the
    container's own to report). `sim_log.py` itself survives trimmed down to
    just `discover_trajectory_files` and its pure ordering helpers, still
    genuinely needed to locate a pulled NAMD run's trajectory files in
    stage/restart order -- nothing else in it was still used by anything.
  - **The output-declaration half, `hpc_jobkind.JobOutputSpec`**: `(key,
    kind, label, discover)`, `kind` from a fixed vocabulary
    ("structure"/"trajectory"/"file") that drives what ProtHub offers to do
    with a found file; `discover: (run_dir, job_name) -> [Path]` rather than
    a static path, since most job kinds have simple fixed-pattern output
    (`hpc_jobkind.glob_output()` covers those) while NAMD's own multi-stage,
    restart-numbered trajectory needs real discovery logic (reuses
    `sim_log.discover_trajectory_files` directly). Declared once per
    `JobKind` at registration time; `job_status.collect_outputs()` resolves
    every declared spec against an already-pulled local directory (a pull is
    already a full recursive `HPC.pull_directory`, so no second selective
    copy is needed -- collection is pure local filesystem discovery).
    `HpcController._offer_load_pulled_sim` (generalized from its old NAMD-
    only self) reads which `JobKind` produced a pulled directory from a new
    `.prothub_job_kind` marker file (written by `hpc_engine.stage_project`
    into every staged directory, survives a pull unchanged like any other
    file -- avoids guessing from directory contents or trusting whatever
    kind happens to be selected in the picker *at pull time*, which may have
    changed since submission) and loads whatever "structure"/"trajectory"
    outputs it finds via `Assembly().load()` + `TR.open_trajectory_files`,
    generically, no per-job-kind branching left in this method at all.
  - **NAMD containerized (`containers/namd/`, new)**: `Dockerfile` +
    `entrypoint.sh`, bundling only `namd3` + its runtime deps -- the vendored
    `resources/namd_engine/02_Simulation_Setup/` pipeline is *not* baked in,
    it stays bind-mounted as part of the staged directory exactly as before,
    so an engine-pipeline change never needs an image rebuild. The real
    NAMD tarball is registration-gated and cannot be fetched from a public
    URL: the Dockerfile takes it from a gitignored `dist/` build-context
    subdirectory the user populates themselves (documented in
    `containers/namd/README.md`), the same "bring your own install"
    posture this codebase already has for VMD/AmberTools/MODELLER/
    PyRosetta, now extended to a container build rather than a local
    `$PATH` lookup. **One image, both binary variants baked in side by
    side** (`/opt/namd/cpu/`, `/opt/namd/cuda/`) -- a CPU multicore NAMD
    binary and a CUDA-enabled one are genuinely different binaries, not a
    runtime flag on the same one, but per explicit user direction this is
    one published tag (`prothub-namd:latest`), not two: `entrypoint.sh`
    switches which one goes on `PATH` via `NAMD_VARIANT`, which
    `namd_jobkind._namd_invocation` sets explicitly (alongside
    `NAMDEXECUTION`) from the `exec_style` it already knows at script-
    generation time -- deliberately not a run-time hardware probe, since a
    node can have a GPU physically present without a given job actually
    being allocated it, which would make guessing genuinely ambiguous.
    `entrypoint.sh` reimplements the fatal-
    error/clean-completion check in bash (the container has no other reason
    to need Python) and runs a background tracker loop that reflects the
    *current* stage into `status.json` every 5s while the vendored pipeline
    runs, then writes a final completed/failed verdict and propagates a
    real exit code -- fixing NAMD's old exit-code-masking problem as a side
    effect of containerizing it, not a separate fix.
    `namd_jobkind._namd_invocation`'s per-exec-style command string itself
    is unchanged (`namd3 +p<N>`/`+devices 0`/`mpirun namd3`); it now reaches
    the entrypoint via a new `ContainerJobSpec.env` field (`--env
    NAMDEXECUTION=...`, a real Apptainer/Singularity flag) instead of being
    exported directly into a shell that ran namd3 directly. Multi-node MPI
    runs `mpirun` *inside* the container (Apptainer's documented "bind
    model" for MPI) -- real, standard functionality, but genuinely site-
    dependent (the image's own MPI must be ABI-compatible with the target
    cluster's), left untested since this exploration has no real multi-node
    cluster access; documented as an unverified capability in
    `containers/namd/README.md`, not claimed as proven.
  - **Verified for real against a genuine production system, not a
    synthetic fixture**: once the user supplied real, licensed NAMD 3.0.3
    tarballs, the CPU image was built for real and run against a real
    110,496-atom membrane-protein-lipid FEP setup (`2_4-DPF-QO`, borrowed
    from the user's own real research directory specifically to get past
    the exact edge cases a synthetic PSF/PDB fixture can't exercise -- real
    CHARMM36 force-field parsing across 15 real parameter files, real
    duplicate-bond/dihedral warnings for heme parameters, a real severely-
    clashing starting structure). A short (200-step) minimization staged
    through the real `hpc_engine.stage_project()` and run through the real
    container reached real, correctly converging output (atoms with bad
    contacts dropping from 4712 to 9 over the first ~17 steps, energies
    stabilizing smoothly) with `status.json` correctly tracking "running"
    with the real current-stage message throughout -- confirmed the whole
    mechanism end to end without needing all 200 steps to finish.
  - **A real fork-bomb during this testing, fully root-caused -- and it
    was not a product bug.** Manually invoking the container via
    `docker run IMAGE /opt/namd/entrypoint.sh "workflow.sh"` (redundantly
    naming the entrypoint script as an argument on top of the image's own
    configured `ENTRYPOINT`) makes Docker pass *both* as arguments to that
    same entrypoint -- so `$1` inside the script resolved to the
    entrypoint's own path, and `source "$WORKFLOW"` sourced (and therefore
    re-ran) the entrypoint script from within itself, recursively, forking
    a fresh background tracker subshell at every level. This does not
    happen through ProtHub's own real invocation path (`apptainer exec
    <image> <command> <args>` replaces the entrypoint/runscript entirely,
    unlike Docker's CMD-appended-to-ENTRYPOINT semantics), nor through a
    correct plain `docker run IMAGE "workflow.sh"` -- confirmed by
    re-running the identical real system with the correct invocation and
    watching it proceed cleanly (7 processes after 3s, real NAMD startup
    output, no recursion). An instructive trap for manually testing a
    Docker `ENTRYPOINT` image, not a lesson about the container itself.
  - **A second, real, small bug the same testing did catch**:
    `write_status`'s temp filename used `$$`, which bash documents (and
    this confirmed live, via an actual "mv: cannot stat
    status.json.tmp.1" failure) as the *top-level* script's PID even
    inside a forked `( )` subshell -- so the main script's initial
    `write_status` call and the background tracker's periodic ones could
    race on the same temp filename. Fixed with `$BASHPID` (always the
    actual running process's own PID) in both `containers/namd/
    entrypoint.sh` and `containers/boltz2/entrypoint.sh` (same pattern,
    copied); re-verified after the fix with zero race errors over a real
    run.
  - **Boltz-2 added (`containers/boltz2/`, `core/boltz2_jobkind.py`, both
    new)**: the concrete second pilot M24 called for, to prove the
    abstraction handles a genuinely different result shape than a
    trajectory, not just "a second MD engine." Boltz's own code and weights
    are MIT-licensed (confirmed directly from `github.com/jwohlwend/boltz`'s
    own README this session: "can be freely used for both academic and
    commercial purposes") -- unlike NAMD, this image is fully self-
    contained and freely redistributable, no bring-your-own-binary step.
    Real CLI/input schema verified directly from the project's own docs
    (`docs/prediction.md`), not assumed: `boltz predict <input.yaml>
    --use_msa_server`, YAML `sequences:`/`templates:` keys, output at
    `predictions/<stem>/<stem>_model_0.cif`. Scope deliberately narrow for a
    first pilot -- a single protein chain's sequence plus an optional CIF
    template (Boltz-2's own real template-conditioning input); whether
    Boltz-2 specifically ever becomes a gap-fill backend (the idea explored
    earlier this session) stays the separate, unresolved question Phase 6b
    already frames it as, not something this pilot wires up. Model weights
    are **not** pre-fetched at build time -- an earlier version of this
    Dockerfile did that (a build-time CPU-only warmup prediction, to work
    around the same egress-restriction risk `container_jobkind.py`'s own
    module docstring flags for locked-down HPC compute nodes), but running
    that locally means actually downloading a multi-GB checkpoint *and*
    running real inference during the build, which is real memory/CPU load,
    not just a slow download -- confirmed the hard way, see the real-build
    log below. Per explicit decision, this build now only builds; weights
    download on the container's first real run instead, verified on Rosa
    (real, confirmed network access) rather than warmed up on a machine that
    shouldn't be carrying that load. `$BOLTZ_CACHE` still gets a fixed,
    predictable location in the image for whenever that first download
    happens. `entrypoint.sh` is much simpler than NAMD's own:
    `boltz predict` already reports failure via a real exit code, no log-
    content sniffing needed for a trustworthy verdict, only to surface
    progress *while* it runs (tails its own stdout into `status.json`'s
    message field).
  - **`.github/workflows/build-containers.yml` (new)**: one parameterized
    GH Actions workflow (matches M24's own stated design) building
    `containers/boltz2` and pushing to `ghcr.io/noahrick1/prothub-boltz2`.
    The NAMD job is written but left `if: false` -- this repo has no secret
    holding a download URL/credential for the registration-gated tarball
    yet, so it's the documented concrete next step rather than something
    pretended to work today.
  - **A real, self-inflicted registration-order bug, caught by the
    picker-order test, not assumed fixed**: `namd_jobkind.py` and
    `boltz2_jobkind.py` both import `container_jobkind` for its own
    `ContainerJobSpec`/`invocation_for` builder functions -- and
    `container_jobkind.py`'s old top-level `JK.register(...)` call fired
    the moment *either* of them was imported, registering "container"
    before either module's own registration ran, regardless of what order
    `hpc_engine.py`/`hpc_controller.py` listed their own imports in (the
    established "import order controls picker order" convention this
    codebase already uses for CHARMM/AMBER/Docking assumes no job kind
    imports another for its own building blocks -- Boltz-2 and
    containerized-NAMD both now do, breaking that assumption for real, not
    hypothetically). Fixed at the root, not by reshuffling imports again:
    each job-kind module now exposes its own `register()` function instead
    of registering at import time, so importing one for its classes/
    functions has no registration side effect at all; `hpc_engine.py` is
    now the one place that calls `namd_jobkind.register()`,
    `boltz2_jobkind.register()`, `container_jobkind.register()`, in that
    explicit order -- robust regardless of what any other module imports in
    what order.
  - **A second real bug from the same refactor, caught by the local-run UI
    test**: unifying NAMD's own run path with the generic container job's
    (both now funnel through one `HpcController._run_staged_job`, removing
    real duplication between what used to be `_run_simulation_local`/
    `_run_simulation_remote` and `_on_run_container_job`'s own copy of the
    same stage/launch logic) initially used `stage_res.cluster_script_path
    .name` for the script passed to `hpc_local.run_local`/`HPC.submit_job` --
    correct for container/Boltz-2's own flat naming convention, silently
    wrong for NAMD's nested `"00_Common_Setup/<target>.sh"` one (`.name`
    truncates the subdirectory away). Fixed with `.relative_to(dest)` /
    `.relative_to(tmp)` instead of `.name`, correct for both conventions.
  - **Verify**: `tests/test_hpc.py` -- new `test_namd_container_invocation`,
    `test_boltz2_jobkind`, `test_job_status_module`, `test_collect_outputs`,
    `test_discover_trajectory_files`; `test_cluster_script_generation`/
    `test_local_cluster_script_generation` rewritten for the containerized
    invocation shape; `test_container_invocation` extended for the new
    `env` field; `test_run_classification`/`test_local_stage_tail`/
    `test_tail_remote_text`/`test_remote_stage_tail` removed (tested code no
    longer exists). `tests/test_ui_hpc.py` -- job-kind picker order
    (namd/boltz2/container), a Boltz-2 section visibility/field round-trip
    check, local+remote stage-log display rewritten against `status.json`
    content instead of raw NAMD log text, the pulled-trajectory fixture
    updated with a `.prothub_job_kind` marker. Full `tests/run_tests.sh`
    green. A real `docker build` of `containers/boltz2` was attempted on
    this machine as a genuine spike rather than stopping at "authored," in
    two rounds:
    - **Round 1** hung completely at `apt-get install`'s `dpkg` package-
      database read (zero progress for 10+ minutes, process still alive) --
      root-caused for real, not shrugged off as environmental: `apt-get`
      blocking on a debconf prompt (tzdata) with no TTY attached during a
      `docker build` is a well-known, fixable cause, not an infrastructure
      limit. Fixed with `ENV DEBIAN_FRONTEND=noninteractive` (added to both
      Dockerfiles); confirmed on NAMD's own (much lighter) build first, then
      the same fix let Boltz-2's build past the identical step.
    - **Round 2** got all the way through `pip install boltz[cuda]`'s
      multi-GB PyTorch/CUDA download and into the (then-still-present)
      build-time weight-warmup step, which was actively downloading the
      real model checkpoint and running genuine CPU inference when this
      machine reported real distress (load average ~895, real swap
      thrashing) -- confirmed as the actual cause (a leftover forgotten test
      container also contributed, unrelated to Boltz-2 itself) by killing
      the build and watching memory/swap/load recover immediately. This is
      what motivated dropping the build-time warmup entirely (see above):
      not a hypothetical concern, a real incident on the machine building
      it. Round 2 was stopped deliberately, not completed.
    Net: this build has never finished end to end, but for well-understood
    reasons at every point it stopped, not because the Dockerfile itself is
    broken -- a real rebuild (build-only, no warmup step now) and the actual
    inference/runtime/status-tracker verification are the deliberately
    deferred next step, planned for Rosa rather than this machine. NAMD's
    own image could only be verified structurally either way (no licensed
    binary available in CI to actually build against), though the *local*
    NAMD build (using the user's own downloaded tarballs) was completed and
    verified for real against a genuine 110k-atom system -- see the next
    milestone below.

- [x] **M28** Boltz-2's own inference/runtime/status-tracker verification on
  Rosa -- the deliberately deferred next step M27 called for -- run for
  real, through the actual `hpc_engine.stage_project()` -> push -> submit
  -> poll -> pull pipeline, against a real 20-residue test sequence
  (Trp-cage/TC5b, a standard small fast-folding benchmark peptide) on
  Rosa's `qblg.p` GPU partition. Real, publicly-pullable
  `ghcr.io/noahrick1/prothub-boltz2:latest` (no credentials needed on
  Rosa's side, confirmed separately just before this) staged and run
  through a real `sbatch` job requesting a real GPU, not a synthetic/dry
  run. Four real bugs found and fixed, none caught by M27's NAMD-only
  testing (which never requested a GPU or exercised anything Boltz-specific):
  - **No GPU passthrough at all**: `container_jobkind.invocation_for` never
    passed Apptainer/Singularity's `--nv` flag, so a CUDA-based image had no
    way to see the host driver/devices under a container runtime -- unlike
    `docker run`, which needs `--gpus` explicitly too but was never the
    runtime in question here. Fixed by adding `--nv` unconditionally to the
    generated exec line (confirmed a safe no-op on a node with no NVIDIA
    driver present, so every container job gets GPU access for free if its
    node happens to have one).
  - **`--gpus=...` rejected outright by Rosa's real Slurm**: `sbatch: error:
    Requested GRES option unsupported by configured SelectType plugin` --
    this site's scheduler predates `select/cons_tres`. Confirmed
    `--gres=gpu:...` is the syntax it actually accepts (a quick manual
    `sbatch --wrap=... --gres=gpu:1` completed successfully before touching
    the real code); `hpc_cluster.generate_cluster_script` now renders
    `--gres=gpu:{target.gpus}` instead of `--gpus={target.gpus}` --
    `target.gpus`'s own value format ("H100:1", or a bare count) slots into
    either flag identically, only the flag name changed.
  - **`BOLTZ_CACHE` pinned to a read-only path**: `boltz predict` crashed
    immediately (`OSError: [Errno 30] Read-only file system:
    '/opt/boltz_cache'`) trying to create its weight-cache directory at the
    fixed in-image path `containers/boltz2/Dockerfile` set `$BOLTZ_CACHE`
    to. Apptainer/Singularity mounts a SIF image read-only at run time,
    unlike `docker run`'s writable container layer -- the fixed path was
    chosen specifically to avoid depending on `$HOME` resolution, which
    turned out to be exactly backwards for this runtime. Fixed by dropping
    the override entirely: boltz's own default (`~/.boltz`) lands in the
    real, writable, persistent `$HOME` Apptainer auto-binds by default --
    confirmed directly with a real write on Rosa before relying on it.
  - **Wrong assumed output path**: even after the three fixes above let a
    real prediction complete (`status.json` correctly tracking
    `unknown` -> `running` -> `completed`, with real PyTorch Lightning log
    lines surfacing live through the tracker's message field), the pulled
    run's `collect_outputs()` came back empty for both declared outputs
    despite the files genuinely existing. Boltz's real default output
    layout wraps everything in its own `boltz_results_<input stem>/`
    directory (`boltz_results_job/predictions/job/job_model_0.cif`), not
    `predictions/<stem>/...` directly under the run directory as
    `boltz2_jobkind.py` first assumed from the docs page its own module
    docstring cites (which doesn't mention this wrapping directory --
    either missed on first reading or a behavior the installed boltz
    version added since). Fixed by adding the `boltz_results_{_INPUT_STEM}/`
    prefix to both declared `JobOutputSpec` glob patterns; re-verified
    directly against the real pulled directory from this run, not just a
    synthetic fixture.
  - **Real result**: a genuine completed prediction -- `job_model_0.cif`
    (15.9 KB) and `confidence_job_model_0.json` (`confidence_score` 0.87,
    `complex_plddt` 0.96 -- plausible numbers for a short monomeric
    peptide, not nonsense) -- both correctly discovered by the fixed
    `collect_outputs()`. The whole status.json/output-manifest contract is
    now confirmed end to end for *both* container-backed job kinds this
    codebase has (M27 only ever confirmed it for NAMD).
  - **Verify**: `tests/test_hpc.py` -- `test_container_invocation`'s exact-
    string assertion updated for `--nv`; `test_container_cluster_script_
    generation` updated for `--gres=gpu:1`; new `test_boltz2_collect_
    outputs` (mirrors `test_collect_outputs`'s own structure, against the
    real `boltz_results_<stem>/predictions/<stem>/` layout). Full
    `tests/test_hpc.py` green. NAMD's own `--nv`/`--gres` fixes apply
    identically to it (same `container_jobkind.py`/`hpc_cluster.py`) but
    remain unverified against a real GPU run -- M27's real NAMD test only
    ever used the CPU image/exec style, so `namd_jobkind._namd_invocation`'s
    `"gpu"` exec-style path (the one that would actually exercise `--nv`/
    `--gres` for NAMD) is still unconfirmed on real hardware, left as a
    follow-up rather than assumed fixed by analogy.

- [x] **M29** The pull-a-container-image UI (M28's own next logical step)
  redesigned once, mid-implementation, per explicit user correction: first
  built as a per-job-kind section (visible only for whichever kind the Jobs
  tab's own picker had selected), then as a fully separate "Containers" top-
  level tab with its own independent SSH connection -- both wrong per the
  user's own framing: pulling is *resource*-specific, not job-kind-specific,
  so it belongs right after the Jobs tab's own "Resource" login, reusing
  that one connection, not a second tab/connection of its own. Landed as a
  new "Containers" `CollapsibleSection` in `jobs_panel.py`, sitting between
  "Resource" and "Runs" -- one card per registered `JobKind` with a curated
  image (`core.hpc_jobkind.JobKind.image_ref`, simplified from a per-project
  callable to a plain `Optional[str]` now that nothing needs to resolve it
  against a live project anymore), built generically from
  `HpcController._container_options()` the same "controller computes,
  panel just renders a plain list" boundary `set_job_kind_options()` already
  established -- a third curated container needs only its own `image_ref`
  registration, no panel/controller change. Pull/status dispatch
  (`HpcController._on_pull_container`/`_on_refresh_container_status`) reuses
  `core.image_pull` unchanged and `jobs_panel.py`'s existing
  `resource_client()`/`current_cluster_target()`, tracking one local
  subprocess per container key (`self._container_pulls`, keyed dict) rather
  than the single slot a real local job uses, since several containers can
  reasonably be pulling to a local target at once.
  - **Also decluttered the rest of the Jobs tab**, per explicit request: the
    job-kind picker, job name field, and the five mutually-exclusive
    per-kind sections (Input Files/MD Settings/Simulation stages/Container
    job/Boltz-2 prediction) are now wrapped in one visually distinct "Job
    configuration" group sitting between Runs and Run -- a pure layout
    change, no widget/signal touched, so every existing
    `_scope_to_job_kinds`/`set_visible_for_job_kind` toggle keeps working
    unmodified.
  - **A real, if minor, layout regression caught by `test_ui_layout.py`'s
    own `phase_no_panel_overflow`**: the first version wrapped both the new
    "Job configuration" group and each container card in a real `QGroupBox`
    -- its border/content-margin (nonzero, unlike `CollapsibleSection`'s own
    deliberate zero margins) was enough on its own to push the Jobs tab over
    this dock's hard 340px minimum width, since NAMD's own MD Settings
    fields already need close to all of it. Fixed by using a plain `QWidget`
    with a bold header (`_hdr()`) instead of `QGroupBox` in both places --
    same visual grouping, no width cost -- confirming this panel's existing
    "every section avoids QGroupBox, only CollapsibleSection/plain QWidget"
    convention is load-bearing, not incidental.
  - **Verify**: `tests/test_hpc.py` -- `test_job_kind_image_ref` updated for
    the now-plain `image_ref` field. `tests/test_ui_hpc.py` -- the
    Containers section's cards (namd/boltz2 only, not the generic
    "container" kind), unaffected by job-kind switching, plus a real local
    pull dispatched through the actual UI handler. Full `tests/run_tests.sh`
    green, including the layout regression test that caught the `QGroupBox`
    bug above.

- [x] **M30** "Use current structure" for the Boltz-2 template -- a third
  button next to Browse…/Clear in the Jobs tab's Boltz-2 section that writes
  whichever structure is selected in the Structures panel straight to an
  mmCIF file and sets it as the template, so a structure prepared in the same
  session can condition its own prediction with no manual export + Browse
  round trip.
  - **New `core/io_cif.py` (`write_cif(universe, path)`)**: the first mmCIF
    *writer* in the app. MDAnalysis has no CIF reader or writer (CIF *input*
    goes through gemmi in `core/cif_convert.py`), so this serialises the
    universe to the same clean
    PDB string everything else writes (`io_pdb.universe_to_pdb_string`, the
    one source of truth) and converts it with **gemmi** -- already in the
    stack as a hard dependency of prolif, now also declared explicitly
    (`environment.yml`/`pyproject.toml`, `gemmi>=0.7.5`, matching prolif's own
    lower bound) since it's a direct import.
  - **The non-obvious bit**: `gemmi.Structure.setup_entities()` does *not*
    populate `_entity_poly_seq`, so a consumer that aligns against the
    template's sequence -- which is exactly what Boltz-2's `parse_mmcif` does
    -- reads the chain back as zero-length and templating silently does
    nothing. `write_cif` fills each polymer entity's `full_sequence` from its
    own residues before writing. Verified by replaying Boltz-2's own gemmi
    calls (`make_structure_from_block` -> cleanup -> per-entity
    `full_sequence`) on the output, both in `tests/test_io_cif.py` and
    directly against boltz 2.0.3's real `src/boltz/data/parse/mmcif.py`.
  - **Protein/nucleic only, via a fresh `mda.Merge`** (in
    `HpcController._on_boltz2_use_current_structure`, not `write_cif` itself
    -- the filtering is caller policy). Boltz-2 templates only ever condition
    polymer chains (its parser filters to `mol_type == PROTEIN`), and a
    non-standard ligand -- routine in a CHARMM-prepped system -- would fail
    Boltz-2's CCD lookup during template parsing and abort the whole run.
    Waters/ions/ligands in a template are pure downside.
  - **Wiring**: new `JobsPanel.boltz2UseCurrentStructureRequested` signal +
    `set_boltz2_template(path, caption)` (Browse/Clear refactored onto it;
    `caption` lets the label read "structure name (current structure)" rather
    than an opaque temp path). The `.cif` lands in a session-lived
    `tempfile.mkdtemp()` dir (`_boltz2_template_dir()`, reused, one file
    overwritten each click) because staging only copies `template_path` in
    when the job is actually run -- it has to outlive the click handler. The
    template row's label moved to its own line above the buttons, same
    narrow-dock reasoning as the Structure section's own two-row split.
  - **Verify**: `tests/test_io_cif.py` (new -- 1UBQ + 3PTB round trips, exact
    atom count, polymer sequence survives Boltz-2's parse steps; added to
    `run_tests.sh`). `tests/test_ui_hpc.py` -- the Boltz-2 section phase now
    also loads 1UBQ, fires the signal through the real panel/controller, and
    asserts the produced `.cif` passes `boltz2_jobkind.validate_project` and
    is carried through `_build_current_project()`. `test_hpc.py` unchanged
    (the job kind itself never needed to change). Visual placement of the new
    button not yet confirmed on a real display.

- [x] **M31** Containerized job kinds no longer inherit NAMD's cluster-script
  preamble, and Boltz-2 always requests a GPU -- both found by a real failed
  Boltz-2 run on Rosa (`No supported gpu backend found!` from PyTorch
  Lightning; the run had reached inference, MSA + template parsing already
  done, so the mmCIF template from M30 was fine). Root cause: a job kind's
  cluster script was built purely from the `ClusterTarget` preset, which the
  user had set up for NAMD -- so a Boltz-2 script `module load`ed
  `NAMD/3.0b4-multicore-CUDA`, exported NAMD's `SLURM_CPU_BIND=none`, and --
  because the preset carried no GPU count -- emitted no `#SBATCH --gres` line
  at all, landing the job on a CPU-only allocation.
  - **`StagePlan` gains `containerized` and `needs_gpu`** (`hpc_jobkind.py`),
    both read by `hpc_cluster.generate_cluster_script` (new keyword args,
    defaulted so every existing direct-call test and NAMD's own path are
    byte-unchanged). `containerized` drops the whole host software-environment
    block -- `module purge` / `module load <target.modules>` / NAMD's
    `SLURM_CPU_BIND=none` -- since a job running wholly inside its image needs
    none of it and the target's module list is a NAMD-era artefact. `needs_gpu`
    forces `#SBATCH --gres=gpu:1` when the target names no GPU count of its own
    (an explicit `target.gpus` still wins, and the `--gres=gpu:` not `--gpus=`
    lesson from M28 is unchanged).
  - **Boltz-2 sets both** (`boltz2_jobkind._plan_stage`): it cannot run
    without a GPU and is fully self-contained. **The generic `container` kind
    sets `containerized=True` only** -- whether its arbitrary image wants a
    GPU is unknowable here, so that stays with `target.gpus` (`--nv` in the
    exec line is already a safe no-op without one).
  - **NAMD deliberately left as-is** (`containerized=False`): its bind-mounted
    `02_Simulation_Setup/` pipeline still runs on the host, and the `"gpu"`
    exec style's real `--nv`/`--gres` path is still unverified on hardware
    (M28). Dropping NAMD's host module block is a separate, testable change,
    noted in `namd_jobkind._plan_stage`.
  - **Verify**: `tests/test_hpc.py` -- new `test_containerized_script_shaping`
    (module block skipped, NAMD env gone, `--gres` forced when absent, not
    doubled when present, applies to local targets too, NAMD's own script
    unchanged); `test_boltz2_jobkind`'s staging block now stages against a
    NAMD-configured no-GPU target and asserts the result has `--gres=gpu:1`
    and no `module load`. Full `tests/run_tests.sh` green. Not yet re-run
    against a real Rosa submission.
  - **Follow-up, same debugging session, next run**: with a GPU now attached
    (`GPU available: True (cuda)`, A100), the job hung at `Predicting
    DataLoader 0: 0%` and `status.json` stopped advancing. `boltz_run.log`
    carried PyTorch's own warning twice -- *"This DataLoader will create 2
    worker processes... suggested max ... is 1 ... might get DataLoader
    running slow or even freeze"* -- because the script requested no
    `--cpus-per-task` (Slurm default 1) while `boltz predict`'s DataLoader
    defaults to `num_workers=2`; a 1-CPU request also gets minimal per-job
    memory under a DefMemPerCPU scheduler (a plausible OOM that would also
    kill the status tracker). **Two-layer fix**: (a) new
    `StagePlan.min_cpus` -- a floor on `--cpus-per-task` (target's own larger
    value still wins), Boltz-2 sets `min_cpus=8`, comfortably within any GPU
    node; (b) `containers/boltz2/entrypoint.sh` now passes `--num_workers 0`
    so the DataLoader runs in the main process -- a single-input prediction
    gains nothing from worker subprocesses and loses the whole deadlock
    class. (b) needs an image rebuild + push to take effect; (a) helps the
    existing image immediately. `test_containerized_script_shaping` gains
    `min_cpus` floor/override assertions; `test_boltz2_jobkind` asserts
    `--cpus-per-task=8`.
  - **Follow-up, run after that**: past the DataLoader now (no worker warning,
    reached the model forward pass), the run failed with `RuntimeError:
    Failed to find C compiler. Please specify via CC environment variable`.
    Boltz-2's `[cuda]` extra pulls `cuequivariance`/trifast triangular-
    multiplication kernels that Triton JIT-compiles on the first prediction;
    Triton's driver init (`CudaUtils`) compiles a small C shim and
    `containers/boltz2/Dockerfile` (`FROM nvidia/cuda:12.4.1-runtime-...`)
    installed only `python3 python3-pip` -- no compiler. **Fix (Dockerfile,
    needs rebuild + push)**: `build-essential` + `python3-dev` + `ENV CC=gcc
    CXX=g++`. Base stays `-runtime`: reading Triton's `runtime/build.py`
    directly, the shim compile needs only `gcc`/`$CC`, `Python.h`, and
    Triton's *own bundled* `cuda.h` (`backends/nvidia/include/`); the kernel
    compile itself uses Triton's bundled `ptxas`, not `nvcc`, and links
    `-lcuda` against the driver `--nv` injects at run time -- so `-devel`
    (nvcc, system CUDA headers, +~4 GB on an already-large image) buys
    nothing here. First cut of this fix over-reached to `-devel` "to be
    safe" and was walked back after actually checking what Triton needs.
    Not covered by a test (image builds need Docker + a GPU); confirmed by
    the traceback pinpointing Triton's `_build` and by that module's source.

- [x] **M32** `containers/README.md`: the standard procedure for adding a new
  containerized job kind, requested explicitly so a third tool (after NAMD
  and Boltz-2) doesn't need its pattern reverse-engineered out of M24–M31's
  own milestone history. Documents, as one linear read plus a checklist: when
  to skip building anything at all (the generic "container" kind already
  covers image+command-only tools, §0); the image itself (noninteractive
  apt, `-runtime` vs `-devel` -- don't reach for `-devel` defensively, per
  M31's own walk-back -- no build-time weight warmup, per M27's real
  swap-thrashing incident); input handling (`StagePlan.copy_files`/
  `copy_trees`/`generated_files`); output handling (`JobOutputSpec` +
  `glob_output`, and to confirm the real path against one actual run rather
  than the tool's own docs, per M28's wrong-assumed-path incident); the
  `status.json` contract end to end (why the container decides success/
  failure rather than Slurm's own exit code, the `set -uo pipefail`/
  `$BASHPID`/tracker-loop shape, both worked examples); `containerized`/
  `needs_gpu`/`min_cpus` and why each exists (M31, both rounds); the
  `image_ref` pull-card mechanism; UI wiring, only if needed; and the two
  licensing patterns (redistributable -> CI builds it with no extra input;
  registration-gated -> `dist/`, never committed, `if: false` CI job until a
  real secret exists) with the corresponding `.gitignore` rule generalized
  from `containers/namd/dist/` to `containers/*/dist/` so a new gated tool
  needs no per-tool ignore-file edit. Pure documentation + one `.gitignore`
  line -- no runtime code changed, nothing to test.

- [x] **M33** A same-chain-lettered ligand could get mistaken for a gap's own
  anchor, misclassifying a genuine open C-terminal gap as an ordinary
  fillable internal one -- root-caused end to end from a real user report
  ("minimization fails after keeping only chain A and running the general
  prep workflow on 6GDG," the adenosine A2A receptor cryo-EM structure with
  its bound agonist NEC on the same chain letter as the receptor).
  - **Reproduced directly against the real entry** (`RCSB.fetch_entry`,
    no mocking): after pruning to chain A, `scan_gaps` reported
    `('A', 299, 400) 17 res internal (unreliable)` -- but resid 400 is NEC
    itself (confirmed: no CA atom, 32 Å from residue 299's own CA, well
    within `feasible_span`'s generous bound for 17 residues so never
    flagged blocked). The true fact was a genuine, unresolved receptor
    C-terminal tail (residues 300-316, matching COMPND's own "UNP residues
    8-316" fragment boundary exactly: 299+17=316) that should have read as
    an **open, unfillable** terminus (per this module's own documented
    policy: no gap-fill backend left that can close one) -- instead it was
    offered as fillable, and building it would ask ProMod3 to bridge a real
    backbone atom to a small molecule with no backbone geometry at all,
    landing badly enough to fail any later minimization.
  - **Root cause**: `core/rebuild.py::_find_missing_residues`'s own
    docstring already documents the precondition it depends on -- "ATOM
    records for the polymer always precede any same-lettered HETATM
    continuation," split into two separate `topology.Chain` objects by a
    `TER` record, so the second (the heterogen) is correctly skipped rather
    than aligned against SEQRES. The real downloaded 6GDG.pdb genuinely has
    that TER (`TER 1914 PHE A 299`, confirmed by reading the raw file) --
    but `_fixer_from_universe` doesn't feed PDBFixer the raw file, it feeds
    it `io_pdb.universe_to_pdb_string(universe)`, and that writer **never
    emits TER at all** (a fact already discovered once before, in the
    AMBER/tleap backend -- see the "tleap silently merges a protein chain's
    last residue into whatever HETATM follows it" gotcha in §5 -- but never
    fixed at this second, independent call site). Without the TER,
    PDBFixer keeps chain A's protein and its ligand in one continuous
    `Chain` object, NEC lands inside that chain's own `modeled_names`, and
    the SEQRES-vs-modeled alignment's insertion index for the real trailing
    gap resolves against NEC's own resid instead of the true open terminus
    (`anchor_after=None`).
  - **Fix**: two small new functions in `rebuild.py`, not a change to
    `_find_missing_residues`/`_align_missing` itself (safer -- that
    function's own index-space assumptions stay completely intact, since
    the fix just restores the input precondition it already correctly
    handles rather than teaching it a second way to detect the same thing).
    `_polymer_hetero_boundary_resindices(universe)` flags exactly the
    residues that need a `TER` right after them (a polymer residue --
    checked against PDBFixer's own `proteinResidues`/`dnaResidues`/
    `rnaResidues` sets, already imported into this module -- immediately
    followed by a same-chain-lettered non-polymer one), and
    `_pdb_text_with_ter` inserts them into `universe_to_pdb_string`'s own
    output before it reaches PDBFixer. Deliberately a local fix in
    `rebuild.py`, not a change to `io_pdb.py` itself (used everywhere --
    NGL, PSF gen, every export path -- far too wide a blast radius for one
    consumer's need) and not a reuse of the AMBER backend's own
    `ter_after_resindices` (living in `builds/amberff/`, which `core/`
    should not depend on) -- the same "write TER locally, right before the
    one consumer that needs it" pattern that module already established,
    applied at its own second, independent occurrence.
  - **Verify**: reran the real 6GDG repro after the fix -- the gap now
    reads `('A', 299, None) 17 res C-term (chain terminus)`, correctly
    excluded from the fillable list exactly like the structure's genuine
    N-terminal gap. New `tests/test_rebuild.py::_make_hetero_boundary_
    gapped` regression (synthetic 1UBQ-based fixture: a real TER before a
    same-chain-lettered `LIG` HETATM 50 Å away, SEQRES declaring two more
    residues never modeled) asserts `location == "C-term"` and
    `anchor_after is None` post-fix. Full `tests/test_rebuild.py` and
    `tests/test_ui_structure_repair.py` green (no regression in the other
    fusion-hole/insertion-code/accession-alignment cases sharing this same
    function), full `tests/run_tests.sh` green.

- [x] **M34** M33 was a real bug but not the one the user actually hit --
  corrected after they supplied their own real prepared PDB+PSF pair (a
  second project's structure database, `PROPHET/prophet_structure_db_redo_v2/
  .../adenosine_receptor_a2a_active/6GDG.{pdb,psf}`) and reported "many
  clashes after PSF generation," not the fusion-hole gap M33 fixed (its own
  processing-history REMARK block, ProtHub's real provenance record, shows
  only the two genuine internal gaps were ever filled).
  - **Measured directly against the real files, not assumed**:
    `core.clashes.find_clashes` on the real PSF+PDB: 154 clashes (42
    heavy-heavy) at 33.1/1000 atoms -- 3.5x `3QAK.psf`'s 9.5/1000 (same
    directory, same pipeline, a same-target-family structure to compare
    against, ruling out "this is just how membrane proteins look"). The raw,
    unprocessed, as-deposited chain-A heavy atoms have **zero** clashes
    (confirmed against a fresh RCSB fetch) -- so ProtHub's own pipeline
    introduces them, not the deposited geometry, and every one of the 42
    heavy-heavy clashes involves a heavy atom absent from the raw density
    (cross-checked atom-by-atom against the raw file's own atom set) --
    i.e. one `psfgen`'s `guesscoord` placed with no steric awareness, the
    same already-documented "normal, not a bug" mechanism as guessed
    hydrogens, just at unusual scale here (48 residues have incomplete
    sidechain density per REMARK 470 -- 6GDG is 4.11 Å cryo-EM, vs 3QAK's
    2.71 Å X-ray).
  - **The actual failure**: `LM.build_clash_minimizer` -- the documented
    remedy for exactly this ("psfgen hydrogens... run a short minimization
    before dynamics") -- reproducibly diverges on the real structure
    (`frames=1`). Root-caused by instrumenting the pipeline stage by stage:
    starting potential energy 3.6e8 kJ/mol, max force component exactly
    2147483648 (2^31 -- several simultaneous sub-0.9 Å guessed-atom
    contacts, e.g. `VAL8:HG21`-`TRP268:HZ3` at 0.46 Å, each independently
    verified against `LM.severe_contacts`). `_warmup_context`'s fixed-
    timestep (0.5 fs) Langevin burst, given a force this large, moves an
    atom tens of thousands of Å in its very first step -- but stays
    numerically *finite* the whole time (confirmed: `np.isfinite` true
    throughout, `max|pos|` 24,251 Å), so the existing `except Exception`
    fallback (which the module's own comment already documents as the
    intended safety net -- "on a severely-clashing start... the burst
    itself goes unstable and falls back to the raw coordinates... a full-
    length minimization resolves overlaps that severe unaided") never
    fires, and the wrecked post-warmup state is handed to the real L-BFGS
    minimizer with no hope of recovering.
  - **Fix**: `_warmup_context` now checks the post-burst positions
    explicitly (finite, and no atom moved more than `WARMUP_MAX_
    DISPLACEMENT_A` = 50 Å -- generous for a 50 K/250 fs burst, far below
    the actual blowup) instead of trusting an exception to always be
    raised, and falls back to the raw start the same way a caught exception
    already did. A small, targeted fix that restores the module's own
    already-stated intent rather than changing the intent itself -- no
    change to `LoopMinimizer`/`build_clash_minimizer`/
    `build_hydrogen_minimizer` themselves, both share the one function.
  - **Verified against the real structure, before and after**: pre-fix,
    `build_clash_minimizer(...).run()` diverges on frame 1. Post-fix: runs
    to completion (20 streamed frames), 154 -> 5 clashes, max atom
    displacement 5.4 Å (mean 0.85 Å; 55/4656 atoms moved >3 Å -- a
    localised relaxation of the guessed-atom regions, not a structure-wide
    distortion). The 5 residual clashes are all polar/charged contacts
    (Glu/Lys/Tyr salt-bridge geometry at 1.5-2.0 Å, just past
    `find_clashes`'s own H-bond allowance) plus one intramolecular NEC
    contact -- benign, not steric.
  - **Verify**: new regression in `tests/test_clash_minimize.py` calling
    `_warmup_context` directly against a planted severe overlap, asserting
    its output is never further from the start than a real burst could
    move it (the specific *silent, no-exception* numeric regime needs the
    real structure's scale/multiplicity to reproduce exactly -- noted in
    the test itself rather than overclaimed). Full `test_clash_minimize.py`
    and `test_hydrogen_minimize.py` green (both consumers of the shared
    function, no regression in either's existing cases -- 1UBQ 28->5,
    3PTB 32->7, disulfide/ligand handling unchanged). Full
    `tests/run_tests.sh` green.

- [x] **M35** Geometry refinement tab reordered into post-Generate-PSF
  workflow sequence (`ui/panels/refinement_panel.py`), per user report that
  the arrangement -- global minimization, then the conformer burst, then
  clashes, then minimization again -- didn't follow how the tools are
  actually used. Five sections down to three: **Clashes** (detect) ->
  **Minimize** -> **Conformational ensemble**. The Minimize section now
  holds all three minimizations as sibling buttons, since they are the same
  CHARMM mechanism (all load the real PSF via
  `loop_minimize._load_charmm_system`) and differ only in which atoms are
  mobile: "Minimize clashing atoms" (guarded on a detected clash),
  "Minimize whole structure" (the old "Global minimization", unconditional),
  "Optimize hydrogen positions" (heavy atoms frozen). Each button carries
  its own `?` popup spelling out the one distinction that matters when
  picking between them -- the first two move heavy atoms (a real change to
  the resolved coordinates), the third touches nothing experimentally
  resolved. The conformer burst moved to the bottom: it is an MD burst
  asking "is this static pose representative", only meaningful on an
  already-cleaned structure. Signal names and controller handlers unchanged
  (`globalMinimizeRequested`/`_on_global_minimize` kept, only its
  user-facing strings relabelled "whole structure"); the hydrogen help text
  said "AMBER minimization", stale since the CHARMM-native redesign, now
  corrected. Pure layout + copy -- `test_ui_refinement.py`,
  `test_ui_layout.py` (the 340px-overflow check -- three stacked full-width
  buttons stay within it), full `tests/run_tests.sh` green. Visual
  placement not yet confirmed on a real display.

- [x] **M36** `DEVELOPMENT_PLAN.md` renamed to `DEVELOPMENT_NOTES.md`, per
  user observation that it had become a done-milestone log with no open
  items, not a plan. Section 7 "Roadmap" retitled "Milestone log"; the
  Conventions section (which had ended up wedged between M17 and M18) moved
  up to §6 so the whole M0-M35 log is contiguous. `git mv` for history;
  every reference updated in one pass -- ~33 across ~24 repo files
  (docstrings, README, `install.sh`, `containers/README.md`,
  `literature/notes.md`, test comments), plus the three auto-memory files
  that cite it. No code path touched (all references are in comments/prose);
  Python files still compile and import. Open items now live in
  `BACKLOG.md` (new; the notes stay a done-only record).

- [x] **M37** First four items off `BACKLOG.md`, all small UI cleanups the
  user batched together:

  - **Sequence alignment is the default "Match by" mode**
    (`ui/panels/align_panel.py`). The panel opened on "Same order (equal
    atom counts)", which needs the user to have already made the two
    selections atom-for-atom equal; "Sequence alignment" handles the common
    case (mutants, trimmed constructs, loop indels) without that. One line
    (`self.mode.setCurrentIndex(1)`); the two items stay in the same order
    so the existing combo-box-width comment still holds. Controllers/tests
    pass the mode explicitly, so nothing downstream assumed the old default.

  - **psfgen (VMD) is the only PSF backend offered in the UI.** The PSF
    backend picker (psfgen vs. the VMD-free OpenMM backend) is gone from the
    System-building tab -- `charmm_backend_widgets`, `backend_combo`,
    `set_backend_options`/`current_backend`, and the controller's
    `_psf_backend_options()` all removed; `_generate_charmm_psf` now passes
    `backend=BK.PSFGEN` outright instead of the picker's value. The OpenMM
    backend **code** is untouched (`prothub.builds.charmm.backend` still
    registers it, `generate_psf(backend="openmm")` still works,
    `test_openmm_psf.py` still green) -- it is just not user-selectable,
    per the user's call that it "is not really working at the moment". On a
    VMD-less machine Generate PSF now fails cleanly ("VMD not found") rather
    than silently falling back to OpenMM via `default_backend()`.

  - **The Analysis tab's ligand list auto-populates** -- the "Scan for
    ligands" button is gone (`scanLigandsRequested` signal removed).
    `AnalysisController._autoload_ligands()` fills the list from the active
    structure, wired to three triggers: the tool tab-bar's `currentChanged`
    (switching *to* Analysis), and `SessionController._on_current_changed` /
    `_sync_all` (active structure switched / edited). It no-ops unless the
    Analysis tab is the visible one, and memoises `(component name, atom
    count)` so a plain tab revisit doesn't rebuild the list and drop the
    user's ligand selection.

  - **Structural-waters section removed from the Analysis panel** --
    `find_waters_btn`, the cutoff spin box, the `waters` list, the
    `findWaterCandidatesRequested`/`waterSelectionChanged` signals,
    `set_water_candidates` and friends, and the controller's
    `_on_find_water_candidates`. The **backend**
    (`core.docking.estimate_binding_site_waters` / `WaterCandidate` /
    `select_waters_by_identity`) is kept but is now UI-orphaned -- only
    `test_docking.py` exercises it; noted in `BACKLOG.md` as a removal
    candidate pending user confirmation. Receptor-PDBQT water inclusion is
    unaffected (it never went through this scan -- whatever water is in the
    structure is what the receptor gets).

  `test_ui_analysis.py` reworked (drives the tab-bar trigger, asserts the
  auto-load, waters phase deleted); `test_ui_system_build.py` lost its
  backend-picker-hidden assertion; `test_align.py`/`test_ui_session.py`
  unaffected. Full `tests/run_tests.sh` green. Visual layout of the
  reworked Analysis tab not yet confirmed on a real display.

- [x] **M38** The "Interactions" representation now also shows the protein
  residues that take part, per `BACKLOG.md` item 2 ("show the interacting
  residues"). The user's steer: don't add a panel widget, fold it into the
  existing "Interactions" row in the Representations panel so it shares the
  one checkbox / delete. Implementation: that row was a pure pseudo-rep
  (drove only `viewer.set_interactions`, the line-shape slot, and
  `session_controller._viewer_reps` skipped it). Now `_viewer_reps` emits an
  ordinary licorice atom rep for it — `InteractionResult.protein_atom_indices()`
  (new: sorted/deduped union of every interaction's protein side) expanded to
  whole residues, element-coloured, so it flows through the normal
  `set_representations` path and rides structure-visibility, the row checkbox
  (`_on_rep_visibility` now re-pushes reps for this style too), and delete
  (`_clear_interactions_rep` re-pushes after removing the entry) for free.
  The pseudo-rep's stored `color` went `"—"` → `"element"` so the row label
  is honest and `_viewer_reps` can read it; the emitted rep dict carries
  `params={"interactions": True}` so it's identifiable among any other
  element-coloured licorice. `_interactions_residue_rep`
  swallows a stale-index `IndexError` (a structural edit after detection
  doesn't clear the rep — same latent staleness the interaction *lines*
  already have; not fixed here). Tests: `test_interactions.py` covers
  `protein_atom_indices()`; `test_ui_analysis.py` asserts the licorice rep
  appears on detection, covers several whole residues, and toggles/removes
  with the row. Full `tests/run_tests.sh` green. Not confirmed on a real
  display.

- [x] **M39** Interaction lines in the viewer now label themselves on
  hover/pick. Each was an unnamed NGL `Shape.addCylinder`, so the built-in
  tooltip fell back to `"cylinder: <n> (interactionLines)"` (NGL's
  `Primitive.objectFromShape` default when no `name` was stored). Fix
  threads a label end to end: `AnalysisController._interaction_line_spec`
  adds `"label"` (e.g. `"Salt bridge: BEN – ASP189, 3.1 Å"`, via a new short
  `_INTERACTION_NAMES` map — donor/acceptor and the two ionic directions
  collapse to one term), `viewer_widget.set_interactions` passes it through
  in the JSON payload, and `ngl_host.html setInteractionLines` gives it as
  the 5th arg to `addCylinder` (every dash segment of the same line gets the
  same name, so a pick anywhere on it labels the whole interaction). NGL's
  cylinder `fields` doesn't list `name`, but `objectToShape` stores it
  separately anyway and `getLabel()` reads it back — verified against the
  vendored `ngl.js`. `test_ui_analysis.py` asserts each spec carries a
  label naming the interaction and residue. Rendering itself is unverified
  offscreen as always.

- [x] **M40** The 2D interaction diagram (`BACKLOG.md` item 2) was rebuilt
  native, Maestro-LID style. It was ProLIF's `LigNetwork` rendered by a ~680 KB
  vendored `vis-network` JS bundle inside a `QWebEngineView` — force-directed (a
  different, often overlapping picture every open), ProLIF's colours not the
  app's, PNG-only export. Now `prothub.core.interaction_diagram.build_interaction_diagram_svg(result, *, dark=False)`
  (Qt-free, returns an SVG string) draws the ligand's 2D structure with RDKit
  (`rdCoordGen`, composited from `MolDraw2DSVG` via `ElementTree`) and lays out
  the binding site around it:
    - each contacting residue is a rounded node **coloured by residue class**
      (`residue_class()` → hydrophobic / acidic / basic / polar / glycine),
      placed on an ellipse sized to clear the molecule and the labels —
      residues ordered by contact direction, then spread evenly and the whole
      ring rotated to best match those directions, so the layout is fully
      deterministic;
    - **directional** interactions (H-bond, salt bridge, pi-stacking,
      pi-cation, water bridge) get connector lines coloured/dashed per type
      (`interaction_color()`, theme-tuned — the old pale-yellow H-bond went
      magenta so it reads on white; distinct from the 3D lines'
      `interaction_style.INTERACTION_COLORS`); solid connectors drawn first so a
      dashed one to the same residue (e.g. the H-bond riding an amidinium salt
      bridge) stays visible on top;
    - **hydrophobic** contacts get *no* line — instead a soft green
      "environment" wash (`<radialGradient>` blobs, one per contact, merging)
      is laid under the ligand where they cluster.
  Two palettes: `dark=True` (dark ground, RDKit `SetDarkMode`) for the on-screen
  dialog, the default light one for both exports. The dialog
  (`interaction_diagram_dialog.py`) is a `QGraphicsView` + `QGraphicsSvgItem`
  (Ctrl+wheel zoom, drag pan, dark `backgroundBrush`) that holds both SVGs and
  writes the light one to SVG **and** PNG (`QSvgRenderer` → 2× `QImage`).
  `interaction_style.py` keeps the 3D colour/name maps (was inline in
  `analysis_controller`, dead-duplicated in `main_window` — both cleaned up)
  plus `dash_style`/`line_width`/`display_name`. New `Interaction.lig_atom_mol_indices`
  field (ProLIF-local atom positions into `result.lig_mol[0]`, captured next to
  the existing global-index mapping) is the depiction-atom seed; a ligand H
  (e.g. an HBDonor donor H) redirects to its heavy neighbour after `RemoveHs`.
  vis-network files `git rm`'d, `resources/*.css` package-data glob dropped
  (matched only those). Verified in the venv: QtSvg renders `<radialGradient>` +
  `stop-opacity`; RDKit `SetDarkMode` exists. v1 simplifications: the
  environment wash is a blob union, not a true hydrophobicity isocontour, and
  there is no charged-environment shading or solvent-exposure (needs per-atom
  SASA); water bridges are one dashed connector with a `W` marker, not a
  two-hop layout; a very crowded site grows the figure rather than packing a
  second ring. Tests: new `test_interaction_diagram.py` (Qt-free, real
  3PTB/BEN — well-formed SVG both themes, right background per theme, node per
  residue incl. ASP189, salt-bridge connector, env wash, legend,
  byte-determinism, `None` on empty/failed); `test_interactions.py` locks the
  `lig_atom_mol_indices` ↔ `lig_mol[0]` contract; `test_ui_analysis.py` checks
  dark-display/light-export and round-trips both exports. Full
  `tests/run_tests.sh` green. Rendered by hand to PNG during development (real
  3PTB/BEN + a 14-residue synthetic case, both themes); layout quality on a
  real display not yet confirmed by the user.

  **Follow-up (same session):** the diagram now shows the *whole* binding site,
  not only the residues ProLIF flagged. `detect_interactions` gained
  `_pocket_residues()` (MDAnalysis `around 4.0 group ligand`, `byres`, nearest
  ligand atom + distance via `distance_array`) → `InteractionResult.pocket_residues:
  List[PocketResidue]`. The diagram merges those with the interaction residues
  (dedup on chain/resname/label), draws a node for each — pocket-only ones get a
  dashed border and a legend row — and builds the green hydrophobic wash from
  **every** hydrophobic residue (interaction or pocket-only), so the hydrophobic
  pocket reads as one contour like Maestro's. `_MAX_NODES=16` trims the farthest
  pocket-only nodes; the ring packs tighter (`_RING_MARGIN` 84→46, gap 6°→3.5°).
  Also: the SVG is now **ASCII-only** — `Å`/`—` are XML numeric entities
  (`&#197;`/`&#8212;`), so a mis-set reader encoding can't mojibake it (the user
  hit `Å`→`Ã` in an export); distance labels sit beside the connector on the
  perpendicular instead of on top of it; salt-bridge distance labels dropped
  (centroid–centroid, and they collided with the H-bond label on an amidinium);
  connector end-dots pull back ~9 px from a drawn heteroatom label so they don't
  sit inside an "O"/"N" glyph. Still deferred: solvent-exposure shading (needs
  `freesasa` or similar) and charged-environment shading. Tests extended for
  `pocket_residues`, ASCII-only output, pocket-only nodes, the Å entity.

- [x] **M41** Crystallization fusion partners the deposited header doesn't name
  are now found from RCSB's SIFTS alignment. `construct.py`'s three detection
  paths were all metadata-driven — SEQADV (tags), DBREF ≥2 accessions
  (`_fusion_ranges`), SIFTS alignment + a modelled coordinate gap
  (`accession_fusion_holes`) — so a fully-modelled fusion spliced in with no
  SEQADV, one self-referencing DBREF and one UniProt accession went completely
  undetected (6S0L: A2A receptor with an apocytochrome b562RIL insertion in
  ICL3, plus an unannotated N-terminal FLAG tag and C-terminal His10). New
  fourth path: `construct.sifts_unaligned_runs(universe, entities)` — any
  stretch of a deposited chain that aligns to *no* region of the native
  accession is construct (a `ConstructPart`, same shape `scan()` returns);
  terminal + ≤15 aa unmatched → `tag` (drop by default), longer or a
  fusion-library match → `fusion` (off by default, per the existing stance).
  `construct.sifts_fusion_holes()` / `_sifts_hole_ranges()` derive the displaced
  native loop from a jump in the native accession's *reference*-space numbering
  between two aligned regions — same `FusionHole` output the DBREF dual-stretch
  path produces, so the loop is rebuildable after the partner is trimmed.
  `rcsb_fetch.py` now also fetches the per-instance `auth_to_entity_poly_seq_mapping`
  (`EntityInfo.auth_seq_map`) — RCSB's own entity-position ↔ author-seqid table,
  the bridge from SIFTS's entity-indexed regions to the loaded structure's
  author numbering, avoiding a re-derived SEQRES/modeled alignment that could
  disagree with `rebuild._align_missing`. Spurious 3-4 residue SIFTS "matches"
  *inside* a fusion partner (real on 6S0L — the BRIL carried two) are dropped
  via `_SIFTS_MIN_REGION` (10 aa) so the partner stays one run.
  New `core/fusion_partners.py`: bundled sequences for the standard GPCR
  crystallization partners (T4 lysozyme, BRIL, rubredoxin, PGS, flavodoxin —
  the set is from Chun et al. 2012) + `identify()` (longest exact common
  substring ≥18 aa via `difflib` — tolerates the frame shift from a run
  modelled with unresolved loops in the middle) to name a flagged run.
  Wiring: `structure_repair_controller._on_structure_report` merges SIFTS parts
  with header parts (SIFTS dropped where it overlaps a header part — the header
  label is more specific) and no longer gates construct detection on header
  availability, so an mmCIF-only entry with no PDB header still gets it;
  `_compute_fusion_holes` merges the SIFTS holes as a third source;
  `rebuild._fusion_boundaries` unions `sifts_hole_boundaries` so the gap-scan
  seam-waiver works for a SIFTS-only splice too. New `tests/test_construct.py`
  (SIFTS runs: terminal tag / internal fusion / displaced loop / pure insertion
  / fully covered / second accession / missing inputs; `fusion_partners.identify`
  on real BRIL + cys-free T4L); `test_rcsb_fetch.py` (`parse_instance_json`,
  cache round-trip carries `auth_seq_map`); `test_rebuild.py`
  (`sifts_fusion_holes` ref-gap); `test_ui_structure_repair.py` (a SIFTS
  coverage-gap run trims through the same reversible prune). Full
  `tests/run_tests.sh` green. Verified Qt-free against the real fetched entries:
  6S0L / 4EIY (A2A + BRIL) — FLAG tag + BRIL named + the ICL3 loop as a hole;
  3QAK (A2A + T4L) / 2RH1 (β2AR + T4L) — T4L named + hole. Known gap: 7YMH's
  minimal T4L is numbered entirely in insertion codes on one residue, which
  MDAnalysis collapses, so the partner itself isn't trimmable there (the
  displaced-loop hole still is). Not yet exercised in the running GUI.

- [x] **M42** Normal-mode (ANM) flexibility analysis — a **"Flexibility"
  sub-tab in the Analysis panel** (`analysis_panel.py` is now a `QTabWidget`
  with "Interactions" | "Flexibility"; every interaction widget/signal kept as
  an `AnalysisPanel` attribute so `analysis_controller.py` and its tests need
  no change). New `core/normal_modes.py` (numpy + scipy only, no new
  dependency): Anisotropic Network Model (Atilgan 2001) — sparse Hessian from
  `cKDTree.query_pairs`; `eigh` (dense, ≤3000 DOF) / `eigsh(which="SA")`
  (Lanczos, no shift-invert factorisation — ~2× faster; 3PTB heavy-atom ~4 s).
  Selectable node set (`heavy`, default; `ca`, a "Cα only (faster)" checkbox;
  13 Å cutoff either way, adjustable). Sign-canonicalised
  deterministic eigenvectors, per-mode collectivity, per-residue predicted
  mobility (`msf`, ~0.6 Pearson vs 1UBQ's crystallographic B-factors),
  `cross_correlation` DCCM, `perturb` / `generate_ensemble` (Cα-RMSD-scaled
  amplitude, non-node atoms ride their owner), `mode_trajectory` (for the live
  animation), and Qt-free `msf_profile_svg` / `cross_correlation_svg` builders
  (same shape as `interaction_diagram.py`). **Conformational transition** (the
  agonist/antagonist angle for a GPCR panel): `matched_ca` (reuses
  `align._needleman_wunsch` + `kabsch`, `refine=False` so nothing moving is
  fitted away), `transition_analysis` (Tama & Sanejouand overlap +
  cumulative-overlap coefficients → the "activation modes"), `transition_ensemble`
  (project the inter-state Cα difference onto the activation-mode subspace, step
  0→1). Reference state = another loaded component. New
  `ui/controllers/normal_modes_controller.py` + `ui/nma_analysis_dialog.py`
  (trimmed from `interaction_diagram_dialog.py`). Mode-row select → live
  oscillation of that mode in the NGL view via the conformer-burst `QTimer`
  streaming pattern; stops (and restores real coords) on deselect / leaving the
  Analysis tab / structure change / `_sync_all`; only pushes transient viewer
  coords, never a `CoordinateSnapshot`. Ensembles attach as a scrubbable
  trajectory via a new shared `SessionController._attach_frames_as_trajectory`
  (extracted from `system_build_controller._attach_conformer_trajectory`, which
  now calls it) + "Save ensemble…" (multi-model PDB). "Colour structure by
  predicted mobility" writes normalised `msf` to `tempfactors` + flips reps to
  the `bfactor` scheme, restored on toggle-off. Works on a **raw as-loaded PDB**
  — no PSF, no protonation (unlike the Interactions tab and the MD conformer
  burst). New `tests/test_normal_modes.py` (numpy/scipy only, always runs);
  `test_ui_analysis.py` gains `phase_flexibility()` (real CI coverage, no
  VMD/OpenMM/ProLIF). Full `tests/run_tests.sh` green. Literature: Atilgan2001,
  TamaSanejouand2001. `NORMAL_MODES.md` at the repo root documents how the
  approach works end to end — the elastic network model and its math, the
  derived quantities (mobility, collectivity, cross-correlation), the
  perturbation and transition ensembles, the agonist/antagonist application,
  and the implementation choices. Not yet exercised in the running GUI on a
  real GPCR pair.

- [x] **M43** Panel section separators. The tool panels had three grouping
  mechanisms and overused the weakest: a bare bold `QLabel` heading
  (`_hdr`/`_header`, copy-pasted into four panels) with nothing bounding the
  fields under it, so distinct workflows blurred together — only the Transform
  tab, which uses `QGroupBox` throughout, read cleanly. New shared
  `prothub/ui/section.py`: `section_box(title, help=None)` (a theme-styled
  titled `QGroupBox`; a lone `&` in the title auto-escaped; the `?` help button
  sits top-right since a group-box title can't host a widget), `hrule()` (a
  thin divider for sub-groups already inside a box or collapsible), and `hdr()`
  (the bare-label helper, now in the same accent/bold type as a box title so
  bare and boxed headings read as one language). The four private `_hdr`/
  `_header` copies are gone. Applied: **Analysis → Flexibility** (its four
  groups — Normal-mode analysis / Analysis / Perturbation ensemble /
  Conformational transition — are now `section_box`es), **Analysis →
  Interactions** (two boxes), **Jobs** (Resource and Run boxed; Job
  configuration left as a heading because a box's border there pushed the MD
  Settings collapsible past the 340 px dock-width limit — an existing constraint
  noted in that panel), **Geometry refinement** (`hrule`s between Clashes /
  Minimize / Conformational ensemble — it is a page inside a collapsible, so a
  rule not nested boxes). `modeling_panel` / `system_build_panel` headings
  switched to the shared `hdr` for consistent type. `test_ui_layout` (the
  340 px overflow check) and every UI phase still green.

- [x] **M44** Left-dock / Selections tidy-up. (1) **Redundant headings.**
  Structures and Trajectory still showed a `QDockWidget` title bar repeating
  the tab name (Selections/Representations already hide theirs) plus an
  in-panel `QLabel` heading — three copies of the name. Both title bars now
  hidden (`setTitleBarWidget(QWidget())`); the `"Trajectory:"` label dropped
  (its status line leads); the Structures label trimmed to just its legend
  (`check = visible · ● = has PSF · ⛶ = focus view`) as a dim hint. (2)
  **Structures list context menu.** Right-click a row → Duplicate / Attach
  PSF… / Attach trajectory… / Delete. The standalone "Remove structure"
  button and the top-toolbar "Attach PSF…" action are gone (Delete replaces
  the former; the two attach handlers took an optional `name` so the menu can
  target a row). New `SessionController._on_duplicate` — an independent
  `universe.copy()` under a fresh name, carrying provenance (history +
  `resid_map`) but **not** attached artifacts or a trajectory (a duplicated
  universe whose coords then diverge from a shared on-disk PSF is a trap).
  (3) **"Apply to highlighted selection" → clean 2×2.** "Keep only" dropped
  (equivalent to deleting an inverse selection; `build_keep_only` kept for the
  core API/tests). "Set beta / occupancy…" → **"Set value…"**, now a general
  topology-attribute setter: `core/selections.py` `build_set_attribute`
  handles `beta`/`occupancy`/`name`/`chainID`/`element` (atom-level) and
  `resname`/`resid`/`segid` (residue/segment-level, so they rewrite the whole
  residue/segment); the dialog swaps its value widget (text / int / decimal)
  to the chosen attribute. `build_set_scalar_column` is now a thin alias.
  `test_ui_session.py` gains `phase_structure_context_menu`; `test_selections.py`
  covers the new setter; `test_ui_refinement.py` updated for the new dialog.
  (4) **Picked-atom readout.** The 'Picked atom' dock showed only the five
  fields the NGL pick payload carries. `SessionController._describe_picked_atom`
  now resolves the atom in the component's *live* Universe (so occupancy /
  B-factor reflect a later 'Set value…' edit, not the viewer's load-time copy)
  and lists occupancy, B-factor, mass, charge, segid, altLoc, insertion code,
  record type (ATOM/HETATM) and CHARMM atom type where present; falls back to
  the raw payload if the atom can't be resolved. `pick_view` max height 130→230.

- [x] **M45** Implicit-solvent / implicit-membrane minimization. Geometry
  refinement → **Solvent environment** (Vacuum / Implicit solvent (GB) /
  Implicit solvent + membrane) for "Minimize whole structure" and the
  Conformational-ensemble burst — the two whole-structure relaxation flows;
  the targeted clash / hydrogen minimizers stay vacuum. `_load_charmm_system`
  already had an unused `implicit_solvent=` (OBC2 via `CharmmPsfFile.
  createSystem`); it is now threaded through `build_clash_minimizer` /
  `build_conformer_burst`, and the nonbonded cutoff widens 0.9→2.0 nm whenever
  GB is on (a GB pair sum / Born-radius integral needs ~2 nm — this also fixed
  a latent truncation in the existing burst). New
  `prothub/core/implicit_membrane.py`: `MembraneModel` (normal / centre /
  half-thickness / switch width / core dielectric), `infer_membrane` (offline —
  Cα-PCA candidate normals × a slid slab scored by hydrophobic-vs-charged
  contrast; returns a `confidence`, `None` for a non-membrane fold), and
  `apply_membrane_dielectric` — the physics: OpenMM 8.3 has no implicit
  membrane, so the standard OBC2 `CustomGBForce`'s two dielectric energy terms
  are rewritten in place (`setEnergyTermParameters`) to use a position-dependent
  effective solvent dielectric (`ε_core` inside a slab, `ε_water` outside, a
  logistic transition) via a `wMem(x,y,z)` computed value + `mem*` global
  parameters. Dielectric-slab-on-GB = GBSW (Im/Feig/Brooks 2003), a coarse HDGB
  (Tanizaki & Feig 2005) approximation — validated for bounded minimization, not
  free MD. New `prothub/ui/membrane_dialog.py` (review / snap normal to XYZ /
  re-infer) + a wireframe-slab viewer preview (`viewer.set_membrane_slab`,
  `ngl_host.html`, cylinder edges like `setPbcBox`). Membrane plane held on
  `ctx._membrane_model[_for]`, invalidated by atom-count change, slab re-synced
  from `session_controller._sync_all`. New `tests/test_implicit_membrane.py`
  (inference on synthetic bundles always runs; force patch + a real membrane
  minimization gated on OpenMM/VMD — asserts the core physics: burying charge in
  low dielectric is less favourable, fold preserved). `test_clash_minimize.py`
  gains a GB variant; `test_ui_refinement.py` a `phase_solvent_environment`
  (monkeypatched builder — no OpenMM needed for the wiring). `IMPLICIT_MEMBRANE.md`
  documents the method. Literature: Onufriev2004, ImFeigBrooks2003,
  TanizakiFeig2005. In-app only (NAMD GBIS has no membrane).

- [x] **M46** Buried hydration ("Hydrate buried sites…", Structure repair →
  Cleanup). The M45 membrane slab treats a GPCR's orthosteric / sodium pocket
  as lipid, so the pocket's polar anchors relax against ε≈2 unless the buried
  crystal waters that H-bond them are present — and cryo-EM structures resolve
  almost none. New `prothub/core/hydrate.py` (numpy + scipy, Qt-free) places the
  structurally-justified waters prospectively: a geometry-only take on Dowser.
  `find_buried_hydration_sites` — perceive donors/acceptors from a resname+atom
  table (backbone N/O + side-chain polars, CHARMM/protonation variants
  normalised); flag those with **no** complementary partner within 2.5–3.5 Å
  (distance + role, no H, 1-2/1-3 excluded via `clashes._excluded_local`);
  keep only the **buried** ones (≥12 protein heavy atoms in 4.5 Å — reuses
  `solvent.BURIAL_*`); cluster within 5 Å; place one water per cluster from a
  Fibonacci ring of trial positions, keeping the one that bridges ≥`min_hbonds`
  cluster members (default 2) with no clash and no duplicate of an existing
  water; rank by H-bonds + burial. `add_sites` appends oxygen-only `HOH`
  residues (`mda.Merge` + `residue_splice._align_attrs`) — run **before Generate
  PSF**, psfgen builds the hydrogens. New `prothub/ui/hydration_dialog.py`
  (checkbox table, ticks bridging ≥2 by default) + `modeling_panel` button +
  `structure_repair_controller._on_hydrate_buried` (mirrors `_on_review_solvent`:
  scan → dialog with viewer markers → `EditComponent` + yellow ball+stick,
  detaches any PSF). New `tests/test_hydrate.py` (synthetic
  buried/surface/satisfied/clash discriminators + real 3PTB/1UBQ + guards,
  always runs); `test_ui_structure_repair.py` gains `phase_hydrate_buried`.
  `BURIED_HYDRATION.md` documents the method. Literature: Zhang & Hermans 1996
  (Dowser), Morozenko & Stuchebrukhov 2016 (DowserX). Not a full Dowser — no
  grid cavity scan, no energy criterion, no iterative re-placement.
- [x] **M47** Settings system + launch-method parity.
  - **Settings dialog** (`ui/settings_dialog.py`), opened from a toolbar
    "Settings…" button (`Ctrl+,`); the one-item "Viewer" menu bar is gone.
    Tabs: General (scratch dir, restore-layout, axis gizmo), External tools
    (VMD / Open Babel / AmberTools dir / ProMod3 python), 3D viewer (render
    mode + representation/colour defaults), Structure prep, Analysis &
    refinement.
  - **`prothub/settings.py`** — stdlib JSON store at
    `~/.config/prothub/settings.json` for what non-Qt code and the pre-Qt boot
    read (see §5's "three stores" gotcha). **`prothub/core/tunables.py`** — a
    registry that turned ~55 scattered module constants into one editable list;
    `core` modules read `tunables.value("key")`, panels seed their widgets from
    it. `toolfind.find_binary` honours a `tools.*` path (wins over `PATH`).
  - **Launch parity** (§4 policy): `run.sh` and `tests/run_tests.sh` resolve
    the conda `prothub` env's python (recorded in `.prothub_python` by
    `install.sh`), `.venv` only as fallback; `environment.yml` pins
    `python=3.12.*`; the D-Bus fix moved to `viewer_boot.configure_dbus()`;
    `prothub --doctor` + a `[prothub] …` startup line report the resolved
    runtime; wrong "run.sh sets it" comments fixed. `test_ui_*` headers call
    `viewer_boot.configure_qt_paths()` so the suite runs on the PyPI-wheel
    runtime too.
  - New `tests/test_settings.py`, `tests/test_tunables.py`;
    `test_ui_session.py`'s render-toggle phase became `phase_settings_dialog`;
    `test_ui_layout.py` gains `phase_window_state`.
- [x] **M48** "Structure repair" tab renamed **Modeling**. `modeling_panel.py`
  is now a "Structure report…" button (its own window) above 4 independently-
  collapsible `CollapsibleSection`s (same widget `jobs_panel.py` uses): Gap
  filling, Engineered mutations, Cleanup, Hydration. (Two earlier passes this
  same session, both reverted on explicit user feedback: a nested
  `QTabWidget` — Structure-repair used to be modal dialogs, went in wanting
  more of that dialog usability back, not a tab bar; then Structure report as
  a 5th `CollapsibleSection` — its findings table and construct-trim
  checkboxes need more room than the 340px-minimum dock gives a section, and
  the dock only ever showed one row of the Hydration table at a time.)
  - **Structure report** moved off its modal dialog (deleted
    `structure_report_dialog.py`) onto a new **non-modal top-level window**,
    `prothub/ui/structure_report_window.py` (`StructureReportWindow`, shown
    with `.show()`, never `.exec()` — so the 3D viewer stays interactive
    while a finding's residues are highlighted there, resized to 820×680 so
    it actually has room, unlike the 340px dock or the old dialog's cramped
    700×620). One findings table (Severity/Category/Finding, one row per
    finding, vs. the old three height-capped per-severity tables) — row
    selection highlights the finding's residues in the viewer (reuses
    `win._highlight_identities`), construct-trim kept as its own labeled
    section below the table. `ModelingPanel`'s "Structure report…" button
    (`structureReportRequested`) opens the window on first click
    (`structure_repair_controller._on_structure_report_open`, which creates
    it, wires its `rescanRequested`/`trimRequested`/`selectionChanged`
    signals once, then reuses/raises it on later clicks) and always runs a
    fresh scan; a "Rescan" button inside the window covers refreshing after
    an edit made while it's open. New `structure_report.py` finding
    categories, computed even when the header itself is unavailable (unlike
    every other category, altloc/insertion-code read the live structure, not
    the header): `altloc` (reuses `core/altlocs.py`), `insertion_code`.
    Header-derived, from fields `pdb_header.Header` already parsed but never
    surfaced: `experiment` (EXPDTA + REMARK 2 resolution), `entry_status`
    (OBSLTE/SPLIT). New header parsing: `deposit_date` (HEADER),
    `het_names`/`het_formulas` (HETNAM/FORMUL) feeding a new `ligand` finding
    — a full non-water hetero-group inventory, cross-checked against what's
    actually still loaded, water excluded (covered by Waters & ions already).
  - **Hydration** (the M46 "Hydrate buried sites…" workflow) moved out of
    Cleanup and off its modal dialog (deleted `hydration_dialog.py`) onto its
    own embedded, non-modal `CollapsibleSection` — the actual fix for "rotate
    the structure to judge which waters to add": the old `QDialog.exec()` was
    window-modal to `MainWindow`, freezing the NGL viewer dock along with
    everything else, which is why rotation didn't work, not a missing camera
    control. Its results table gained `setMinimumHeight(200)` — a bare
    `QTableWidget`'s tiny `sizeHint()` otherwise left a `CollapsibleSection`
    (`QSizePolicy.Maximum`) showing one candidate at a time no matter how
    many were found; same fix the gap list already had via its own
    `setMinimumHeight(150)`. `structure_repair_controller._on_hydrate_buried`
    split into `_on_hydrate_scan` (populate the table, mark candidates in the
    viewer, no blocking call) and `_on_hydrate_add` (commit the ticked ones).
  - `CollapsibleSection` gained a public `toggled(bool)` signal and
    `is_expanded()` (both trivial additions, used by every existing caller
    unchanged). `structure_repair_controller._on_hydration_section_toggled`
    (wired to both the Hydration section's own `toggled` and to
    `tool_tabbar.currentChanged`, mirroring the existing Analysis-tab hooks)
    clears its markers/table whenever it is *not* currently expanded —
    collapsing it directly, or switching to a different outer tool tab while
    it's still open. Expanding a *different* section leaves it alone: unlike
    a tab bar, more than one section can be open at once.
  - `test_ui_structure_repair.py`'s `phase_structure_report`/
    `phase_hydrate_buried` rewritten off dialog-exec mocking onto
    `StructureReportWindow`'s/the panel's own table/signal API directly.
- [x] **M49** Two small follow-ups. (1) `rebuild_panel.py`/`RebuildPanel`
  renamed `modeling_panel.py`/`ModelingPanel` throughout (the file, the class,
  `main_window.py`'s `self.modeling_panel`, `StructureRepairController`'s
  constructor param/attribute, every docstring mention) — a mechanical rename,
  `StructureRepairController`/`structure_repair_controller.py` itself
  untouched (that name was never "rebuild_panel", just the controller for the
  Modeling tab). (2) A **Font size** setting (`ui.font_size` tunable, group
  "Appearance", default 12, live — `restart=False`): `theme.py`'s
  module-level `STYLESHEET` constant became `stylesheet(font_size=12)`, a
  function, so `SettingsDialog._apply()` can rebuild and re-`setStyleSheet()`
  it immediately on change rather than needing a restart, the same way the
  axis gizmo and viewer prefs already apply live. Rendered in the Settings
  dialog's General tab (`_build_general` calls
  `self._add_rows(page, T.in_group("Appearance"))`, same pattern
  `_build_viewer` already uses for its own extra registry rows).
- [x] **M50** Test-suite trim pass (concrete fixes, not a line-count exercise
  — a research sweep found no dead-feature coverage worth deleting; splitting
  the two largest files, `test_hpc.py`/`test_ui_hpc.py`, deferred as a
  separate follow-up).
  - **Real hang risk fixed**: `test_hpc.py::test_local_image_pull` and
    `test_ui_hpc.py`'s namd real-pull block both attempted a real
    apptainer/singularity container pull unconditionally whenever the tool
    happened to be on PATH, with an unguarded `.wait(timeout=10)` that would
    raise `subprocess.TimeoutExpired` uncaught (crashing the whole suite
    run) if a pull didn't resolve in time. Both now gated behind
    `PROTHUB_TEST_CONTAINER_PULL=1` *and* `shutil.which(...)` — same
    opt-in-only convention as this file's own `test_real_ssh_smoke` (a
    registry pull is a network dependency like SSH, not a purely local tool
    like VMD/AmberTools) — and the `.wait()` calls are now
    `try/except subprocess.TimeoutExpired`-wrapped regardless.
  - **Three duplicate-assertion trims**: `test_ui_system_build.py`'s
    `phase_amber_generate` no longer re-derives the exact BEN atom count
    (18) / SG-SG bond count (6) via `parmed` — that math is
    `test_amber_ligand.py`/`test_amber_ff.py`'s job; now just checks BEN and
    a disulfide bond are *present* (still proves the hybrid-automatic flow
    invoked both subsystems). Its second, purely-redundant
    `disulfide_pairs() == 6` re-check (beyond `phase_disulfide_scan`'s own,
    which stays exact — it's the one actually proving list-widget wiring)
    loosened to a non-empty check. `test_ui_analysis.py`'s
    `n_frames == 2*3+1` (duplicate of `test_normal_modes.py:98-99`)
    loosened to `n_frames > 1` — the exact count is still verified via a
    genuinely different path a few lines later (the written PDB's own
    MODEL-record count).
  - **A false "covered elsewhere" claim corrected, not deleted**:
    `test_ui_structure_repair.py::phase_mutation_scan`'s comment claimed
    `core/mutations.py` detection/revert logic is "covered Qt-free by
    tests/test_toppar.py" — it isn't; there is no `test_mutations.py`, and
    this phase is that module's *only* coverage. Comment corrected so a
    future trim pass doesn't remove it on the mistaken assumption.
  - **Stale docs fixed along the way**: `literature/notes.md`'s Studier2021
    entry said PyRosetta removal was "a planned follow-up" and still
    referenced the "Fill using" picker — both wrong, M23 (below) already
    removed everything and the picker is gone; reworded to past tense.
    M20's checkbox (PyRosetta/PDBFixer/MODELLER backend removal) flipped
    `[ ]`→`[x]` and pointed at M23, which actually completed it — was
    self-contradicting the later, completed M23 entry. Three stale
    "N/N suites green" counters (two "37/37", one "all 35 suites") no
    longer matching the current 45-file suite reworded to drop the specific
    number entirely rather than update it to "45" (which would only go
    stale again next time a file is added or split).
- [x] **M51** Explicit membrane embedding — a **"Membrane" section in
  Modeling**, distinct from the pre-existing GB-slab implicit-membrane
  feature (`core/implicit_membrane.py`, M45): fits a protein into a real,
  pre-built lipid bilayer patch instead of packing lipids live. Packing live
  (`packmol-memgen`) was spiked and shelved earlier (`SchottVerdugo2019`
  note): 8+ minutes even for a minimal case, and ProtHub has zero
  background-thread infrastructure anywhere, so an 8-minute blocking call
  was a hard architectural mismatch, not just slow. The design instead
  keeps a small library of pre-equilibrated patches and, at request time,
  only orients/crops/clash-trims and merges — fast, local, in-process.
  - **`core/membrane_embed.py`**: `plan_embed()` (pure numpy/MDAnalysis —
    backs the instant "Preview" button) rotates a patch's canonical +Z
    normal onto the inferred/hand-set plane (reuses
    `implicit_membrane.infer_membrane()` for the geometry, ignoring its GB
    physics fields), crops to a user-chosen footprint (up to the preset's
    own extent — `membrane_size` in `modeling_panel.py`, default the full
    patch) independently of clash-trimming (any patch residue with an atom
    within `membrane_embed.boundary` Å, default 1.5, of a protein heavy
    atom), and reports both removal reasons separately. `embed()` writes the
    kept subset, builds its PSF via `write_selection()` (a VMD
    atomselect+writepsf beta-mask technique also reused by `trim_patch()`
    and by both download modules below), and merges it with the protein
    through the *existing* `core/merge.py` (`merge_universes` +
    `build_merge_command`) — no VMD-side merge script, no new merge
    machinery. Boundary re-equilibration is explicitly out of scope for v1;
    the status message says so — use the existing whole-structure
    minimization / conformer burst against real lipids afterward instead of
    the GB slab. UI reuses `ui/membrane_dialog.py`'s `MembraneDialog`
    as-is (now takes optional `title`/`show_dielectric` params) for the
    plane picker — the same class the implicit-membrane feature's Refinement
    panel already used, just with the dielectric fields hidden.
  - **Preset registry** (`MEMBRANE_PRESETS`, 21 entries): 3 hand-curated
    (`pope_bilayer` cut from a CHARMM-GUI Membrane Builder box via
    `scripts/trim_membrane_patch.py`; `pseudomonas_aeruginosa`,
    `stratum_corneum` from the Limonada database, `Crowet2021`) plus **18**
    from the CHARMM-GUI biomembrane archive
    (`charmm-gui.org/?doc=archive&lib=biomembrane`, `Pogozheva2022`/
    `Jo2008`) spanning eukaryotic/prokaryotic/archaeal membranes —
    registered via `_charmmgui_archive_presets()`, added to the dict after
    its own factory functions are defined (a literal `**fn()` inside the
    dict would evaluate before `fn` exists). One of the 18
    (`bacterial_thylakoid`) is registered but never downloadable: its
    archive's `last.pdb` (64973 atoms) and `step5_assembly.psf` (67567
    atoms) genuinely disagree — an upstream data inconsistency, confirmed
    by inspecting the tarball directly, not a bug on our side; the download
    path reports a clear error rather than silently building something
    wrong.
  - **`core/membrane_download.py`** — two independent fetch-on-demand
    sources, never redistributed (`.gitignore`'s
    `prothub/resources/membranes/` entry, same "fetch, don't redistribute"
    posture `toppar_download.py` already established for the CHARMM36 force
    field): Limonada's per-entry ZIP (`download_limonada_patch`), and the
    CHARMM-GUI archive's tarball + separately-linked `last.pdb`
    (`download_charmmgui_archive_patch`) — deliberately the *real*
    equilibrated/production PSF+PDB pair from the tarball
    (`step5_assembly.psf`, unchanged through equilibration) rather than
    rebuilding topology from a bare PDB via psfgen, which sidesteps both
    the 4-character PDB resName truncation (`PVCL2`→`PVCL`) and the
    outer-membrane LPS/lipid-A topology-coverage question entirely. Both
    funnel into a shared `_strip_and_write()` tail (VMD strip to
    non-water/ion, recenter to the canonical frame `plan_embed()` assumes).
    `download_patch()` dispatches on whichever source a preset is
    configured for; `source_urls()` returns the exact URL(s) without
    fetching them. The **Download preset…** button's tooltip now shows
    those URLs directly (`modeling_panel.py`, reseeded per-preset in
    `refresh_membrane_preset_state()`) — full transparency about exactly
    what a click fetches and from where, on top of the citation shown in
    the availability label, rather than relying on a redistribution
    argument alone.
  - **`settings.downloads_dir()`** (Settings dialog → General, next to
    scratch dir, "applies on the next launch" like the M47 tool paths):
    one directory that relocates everything ProtHub fetches from the
    internet together — `core/rcsb_fetch.py`'s `CACHE_DIR`
    (`rcsb_cache/`), `builds/charmm/toppar.py`'s `CHARMM36_DIR`
    (`toppar/charmm36/`), and this feature's `_MEMBRANES_DIR`
    (`membranes/`) — via one shared resolution point,
    `settings.downloads_subdir(relative, default)`. Unset (the default)
    changes nothing: each keeps its own pre-existing built-in location.
  - New `tests/test_membrane_embed.py`, `tests/test_membrane_download.py`;
    `tests/test_settings.py` gains downloads_dir/downloads_subdir coverage;
    `tests/test_ui_structure_repair.py`'s Membrane phase covers the preset
    combo (overflow-safe per DEVELOPMENT_NOTES.md §7 — same
    `AdjustToMinimumContentsLengthWithIcon` fix `align_panel.py` already
    used), the Download button's visibility/tooltip/mocked fetch, patch-size
    cropping, and a real preview→embed→undo round trip. Literature:
    `Crowet2021`, `Pogozheva2022`, `Jo2008`, `YuKlauda2018`, `Wang2018a`.
  - **Follow-up: patch tiling**, for a protein too large for one bundled
    patch's own footprint (a multi-pass GPCR was the motivating case — the
    surrounding bilayer belt was too thin at one unit's extent).
    `MembranePreset`s are real, equilibrated periodic systems, so they tile
    seamlessly with themselves at their own real box size — the same
    technique used elsewhere to extend a small equilibrated bilayer.
    `preset_box_xy()` reads that real size from a `{patch_dir}/box.json`
    sidecar the download pipeline now writes (CHARMM-GUI's own
    `step3_size.str` from the same tarball already fetched for the PSF;
    Limonada's `.crd` header comment, from the same zip already fetched —
    both parsed by a shared `_parse_box_ab()` regex, no extra network
    request either way), falling back to the patch's own bounding box when
    neither source recorded one (e.g. the hand-cut `pope_bilayer`). New
    `tile_patch(preset, target_x, target_y, out_dir)` replicates N×M
    translated copies and combines them via a newly extracted
    `core/merge.py::merge_component_psfs()` — the segid-de-collision +
    psfgen `readpsf` combine step `build_merge_command()` already did
    inline, pulled out so tiling (many copies of the *same* PSF) reuses the
    exact mechanism combining *different* components already does, rather
    than a second, bespoke call into `psfbuilder.merge_psfs()`. A no-op
    (returns the preset's own untiled psf/pdb, no VMD call) when the
    request fits in one unit, so the default/common case pays nothing
    extra. No inter-tile clash-trimming: with a real recorded box size,
    adjacent tiles abut exactly as the original periodic simulation would
    continue; with only the bounding-box fallback, any residual seam
    overlap is left to the same post-embed minimization step that already
    heals the protein-patch boundary, not treated as a new failure mode.
    `EmbedPlan` gains a pass-through `patch_psf_path` field so `embed()`
    builds the kept subset's PSF against the *tiled* topology when
    `plan_embed()` was run against one, not the untiled `preset.psf_path`.
    UI: the single "Patch size" field split into independent **Patch X**/
    **Y** spinboxes (`modeling_panel.py`'s `membrane_size_x`/`_y`,
    `current_membrane_size()`), capped at 4× one unit's extent per axis (a
    UI-only guard against a runaway tile count — `tile_patch()` itself has
    none) rather than the old hard cap at exactly one unit; the preview
    summary now says when tiling actually happened (`"patch tiled N×M"`).
  - **Follow-up: bundled parameters added to the pool automatically.** A
    downloaded CHARMM-GUI archive system's own tarball carries the *exact*
    CHARMM36 stream files (`toppar/*.str`) it was built with — confirmed a
    real, concrete gap this closes: ProtHub's own separately-downloaded
    MacKerell pool (`toppar_download.py`) turned out to be missing
    `archaeal`/`dag`/`hmmm`/`lnp`/`mycobacterial`/`tag`, so the `archaeal`
    preset's own lipids (`ARCL2`, `AROL`, ...) had no parameter coverage
    for a later NAMD-input build. New
    `membrane_download._import_charmmgui_toppar_extras()` copies any
    `toppar/*.str` basename the pool doesn't already have (checked via
    `toppar.topology_files()`) into `USER_TOPPAR_DIR` as a drop-in — base
    `top_all36_*`/`par_all36_*` files skipped (already covered from
    elsewhere), already-covered basenames left alone, no extra network
    request (same tarball bytes already fetched for the PSF).
    `MembraneDownloadResult` gains `added_toppar_files`; the Download
    button's status message names what got added. Limonada's package
    carries no such bundle, so this is CHARMM-GUI-only. Full
    `tests/run_tests.sh` green.
  - **Follow-up: fixed a real bug found via a user report** — tiling
    `mammalian_plasma_membrane` to 150×150 Å failed with psfgen's
    "MOLECULE DESTROYED BY FATAL ERROR!". Root cause was general-purpose,
    not membrane- or tiling-specific: that preset's PSF is in `EXT`
    (extended) format with real segids over 4 characters
    (`GLPA1`..`GLPA4`) — any PDB writer (VMD's own included, confirmed
    directly) must collapse those to the identical, ambiguous 4-character
    `GLPA`, a hard PDB-format limit. `psfbuilder._rename_pdb_segids()` used
    to look up each atom's rename by that already-collapsed PDB text, so
    it could only ever rename *one* of several originally-distinct
    segments — leaving the renamed PSF and an under-renamed PDB disagreeing
    on how many segments exist, which is what psfgen's fatal error actually
    was, not a real topology problem. Fixed at the source:
    `_rename_psf_segids()` now also returns each atom's original
    (pre-rename) segid in file order — the PSF's own ground truth — and
    `_rename_pdb_segids()` takes that as an optional `psf_segids` param to
    rename *positionally* instead, matching how `readpsf ... pdb ...`
    itself pairs the two files. This is `merge_psfs()`'s own mechanism, so
    it's fixed for every merge in the app with an extended-format PSF
    involved, not just membrane tiling — confirmed 6 of the 18 CHARMM-GUI
    archive presets (currently downloaded ones checked) have segids over 4
    characters, so this would have broken even an *untiled* embed's final
    protein+patch merge for any of them, just never exercised until tiling
    landed. New coverage: `tests/test_merge.py` (hand-built minimal
    PSF/PDB text proving the positional fix, plus a real merge of two
    `mammalian_plasma_membrane` copies), `tests/test_membrane_embed.py`'s
    `test_tiling()` (the exact reported 150×150 Å scenario, end to end
    through `tile_patch()`). Full `tests/run_tests.sh` green.
- [x] **M52** GROMACS as a first-class job kind in the UI. The backend
  (`prothub/builds/gromacsprep/`, `core/gromacs_jobkind.py`,
  `core/sim_engines.py`, `core/sim_prepare.py`, `containers/gromacs/`) existed
  but nothing in `ui/` reached it. Now, with the Jobs tab's job-kind picker on
  **GROMACS**, a "GROMACS simulation" section (`jobs_panel.py`, scoped via
  `_scope_to_job_kinds` like Boltz-2's) offers stage checkboxes (minimize /
  nvt / npt / production, run in that order), **Prepare from selected
  structure…**, and a picker of saved input bundles with Delete.
  - **Prepare** (`HpcController._on_gromacs_prepare`) converts the selected
    structure's attached `psf` artifact (preferred) or `amber` artifact via
    `gromacsprep.backend.prepare_gromacs_input`, writing one `.mdp` per checked
    stage (`01_minimize`, `02_nvt`, …) and saving a `SimInputBundle` under the
    simulation name (sanitized — it becomes a directory under
    `resources/sim_inputs/`). PSF input needs a box: estimated with
    `box_dims_from_universe(padding=10)`, which skips the padding when bulk
    water is present; AMBER takes its box from the inpcrd. Validator findings
    go to the Jobs log, never block. Runs on the UI thread under a wait cursor,
    like the other build actions, so a very large system blocks while it
    converts.
  - **Run** builds a `GromacsProject` from the selected bundle
    (`_gromacs_project`; bundle `paths` keys are `top`, `gro`, `mdp:<stage>`,
    dict order = run order) and goes through the shared `_run_staged_job`.
  - Not wired: the native `pdb2gmx` backend (`native.py`, protein-only,
    needs the CHARMM36-for-GROMACS port fetched) has no UI entry point.
    Multi-node MPI stays rejected by the job kind.
  - New coverage: `tests/test_ui_gromacs.py` (section scoping, both guard
    messages, a real PSF→bundle prepare through the UI, project build and
    validation, delete; redirects `sim_prepare`'s paths to a temp dir) and
    `tests/test_gromacs.py`, neither previously in `tests/run_tests.sh` — both
    added. Still unverified against reality: the container image has not been
    built or run on a real cluster (see `containers/gromacs/README.md`), and the
    AMBER→GROMACS path and `pdb2gmx` backend skip when `tleap`/`gmx` are absent.
- [x] **M53** Preparing the first public release. NAMD stays supported, but
  nothing NAMD-licensed ships.
  - **Licensed NAMD/VMD distribution files untracked** (kept on disk, gitignored):
    `namd_engine/02_Simulation_Setup/{libpsfgen.so, namdcph/, namdcph.tcl, fep.tcl}`.
    The remaining engine scripts (`00_generate_setup.sh`, `replica.tcl`,
    `rest2_remd.tcl`, `zWalls_tclBC.tcl`) are NAMD_AutoConf's, MIT-licensed
    (Oldenburg), with the notice in `namd_engine/LICENSE`. `containers/namd/`
    stays as the recipe for a licensed user; ProtHub publishes no NAMD image
    (CI job disabled; `PROTHUB_NAMD_IMAGE` points at a user-built one).
  - **NAMD "Export folder…"** (Jobs → NAMD kind): stages the project with the
    existing `hpc_engine.stage_project` into a chosen directory and launches
    nothing. `JobProject.bare_host` makes `namd_jobkind._plan_stage` emit the
    bare-host cluster script (the user's own `namd3`, no container) instead of
    the container invocation. With no resource selected a generic Slurm target
    (`namd_jobkind.default_export_target`) is used. A configured FEP stage with
    `fep.tcl` absent blocks a *run* (`namd_jobkind._validate`) but only warns on
    an *export*, writing `README_FEP.txt` into it.
  - **VMD is user-installed, like NAMD:** `vmd` removed from `environment.yml`;
    `install.sh` no longer mentions pulling it and ends with a note if `vmd`
    isn't on PATH; `VMD.md` "Getting it" rewritten (register at UIUC, then PATH
    or Settings → External tools). `toolfind.find_binary` already resolved a
    user-installed `vmd` (Settings path, PATH, env `bin/`, `/usr/local/bin`),
    so no code change.
  - **Publication hygiene:** Apache-2.0 `LICENSE` (canonical text, verified
    sha256) and `NOTICE`; `pyproject.toml` license/urls (setuptools >= 77 for
    the SPDX string); `toppar/user/` is ignore-by-default with only `BEN.str`
    (needed by the 3PTB example/`test_psf`) tracked, so CHARMM36-derived files and
    CGenFF ligand streams aren't redistributed; `CLAUDE.md` is `export-ignore`d
    from `git archive`; container workflow is `workflow_dispatch`-only;
    README rewritten (status/limitations, VMD/NAMD licensing); the private
    pointers to a private reference vault were removed from `literature/` and docs.
  - **Fresh-clone test run found a gap:** run from a snapshot of the publishable
    tree (no CHARMM36 pool, which is downloaded on demand), seven suites failed or
    hung — they were gated on VMD but built a PSF and then needed the `.prm` pool,
    and an unmocked error dialog hung `test_ui_refinement` offscreen. They now
    skip via the shared `tests/_charmm36.py` gate (`have_pool()`); on a machine
    with the pool the real checks still run.
  - **NAMD image only listed when user-built:** `namd_jobkind.image_ref` is set
    only when `PROTHUB_NAMD_IMAGE` is (`image_configured()`), so NAMD no longer
    appears under Containers with a pull for an unpublished image, and **Run**
    for NAMD explains this and points to Export folder…. `test_hpc.py` and
    `test_ui_hpc.py` set the variable to exercise the licensed-user run path.
  - **UI no longer freezes on long operations:** the GNOME "not responding"
    prompt came from every slow call (solvate, PSF generation, ligand
    parameterization, SSH, ...) running on the UI thread behind a wait cursor.
    `prothub/ui/background.py::run_blocking` runs the call on a worker thread
    under a local event loop that ignores user input (so a slot can't re-enter
    itself) and shows a busy dialog after ~0.4 s; exceptions are re-raised in
    the caller, so call sites stay synchronous. `on_main_thread` wraps callbacks
    that open dialogs (PSF segment confirmation). All 40 former wait-cursor
    sites use it. Worker functions must not touch widgets: widget reads are
    evaluated as call arguments on the UI thread. Covered by
    `tests/test_background.py`.
  - **The freeze persisted after that (e.g. refreshing a container's status with
    nothing loaded), because the first sweep only found calls behind a wait
    cursor.** The real offenders were the *passive* remote reads: the container
    status check, the simulation-list refresh (one listing plus several SSH round
    trips *per entry*, run on every connect/target change), the stage-log
    refresh on every selection change, the delete guard and remote delete, and
    the remote folder creation -- all now go through `run_blocking`, as do
    `_load_path` (file parsing) and `export_pdb`. Regression:
    `tests/test_ui_responsiveness.py` fakes slow remote calls and asserts the UI
    thread's longest gap stays tiny (and fails with the old synchronous call).
  - **`prothub/ui/stall_watchdog.py`**, started in `app.main()`: a heartbeat
    timer on the UI thread plus a daemon watcher; if the UI thread is silent for
    >2 s it writes the exact stack it is stuck in to
    `~/.local/state/prothub/ui-stalls.log` (and a one-line notice to stderr),
    then notes how long the stall lasted. `run_blocking` calls never trigger it.
    This is how any remaining freeze should be diagnosed. Known remaining
    UI-thread work: `_run` (executing an edit command, incl. the ParmEd PSF
    resync on atom removal, and the viewer load of a new structure).
  - **Recent-history dropdowns (Open…, Load from PDB ID…) went blank or filled with
    junk:** `recent_items` stored a Python list in `QSettings`, whose INI backend
    does not round-trip lists -- a one-item list is read back as a bare string
    (`list("3QAK")` -> `3, Q, A, K`) and an empty list (after "Clear recent") as
    `None`, which made `recent()` and `add_recent()` raise forever, so the menu
    never populated again. Now stored as a JSON string; the reader accepts every
    older shape, never raises, and drops the single-character leftovers.
    Covered by a two-process round trip in `tests/test_recent_items.py` and a
    dropdown-content check in `tests/test_ui_session.py`.
  - **...and the dropdown still failed on the user's Wayland session: the popup menu
    opened and accepted clicks but was never drawn** (confirmed from a screenshot --
    clicking where an entry would be loaded it). Pre-populating it and restyling the
    arrow did not help, so the toolbar no longer uses popup menus for history at all:
    "Load from PDB ID…" opens `ui/pdb_id_dialog.py` (recent IDs listed in the prompt:
    click fills, double-click/Enter loads, Clear recent), and a separate **Recent…**
    button opens `ui/recent_files_dialog.py` (newest first, folder shown, double-click
    opens). Dialogs are ordinary top-level windows, which render. Other `QMenu` popups
    (e.g. the Structures-list context menu) are untouched; if those also fail to draw on
    Wayland the problem is general, not specific to these buttons.
  - **Known limit of `run_blocking`: native code that holds the GIL.** A worker thread
    cannot keep the UI thread alive while it is inside a C/C++ call that does not release
    the GIL (gemmi's mmCIF conversion, parts of MDAnalysis' parsing of very large
    structures): the stall watchdog recorded a 3.9 s UI stall inside `run_blocking`
    while loading a large PDB entry, and a 150k-atom load shows UI gaps up to ~1.3 s even
    offscreen. Moving such work to a separate process is the remaining fix.
  - **`test_ui_hpc` flaked under parallel load (2/6 -> fixed, 18/18):** not just timing -- two real
    defects behind it. `_on_sim_local_tick` (the 2 s timer for a tracked local run) refreshed the stage
    display for *that run* whatever simulation or target was selected, overwriting a selected remote
    simulation's stage with "unknown"; and when the local process had exited it refreshed the
    *current* target's simulation list even if that was a remote cluster (a pointless round of SSH
    calls, and in the test it emptied the list mid-phase). Both now only act when the current target is
    the local one (and, for the stage display, the tracked run or nothing is selected); the test also
    stops the leftover timer after its local phases. Covered by `tests/test_ui_stage_tick.py`.
    Method worth remembering: compare the same test under identical parallel load with the suspect
    change on and off, then log every write to the failing widget.
  - **Open: one timing-dependent check in a clean-clone run.** Run from a snapshot of the publishable
    tree under heavy load, `tests/test_ui_session.py::phase_align_by_sequence` once failed with the
    status bar reading "Ready" instead of "Align:" -- the 3D viewer's late "ready" signal overwrote
    the message. It passes on its own in the snapshot (2/2) and in every working-tree full run. Not
    yet determined whether the threaded loads make it likelier; a same-load comparison was abandoned
    because the development machine (4 cores, little free RAM) could not run six Qt processes in
    parallel. Run the suite in CI (clean environment, more headroom) to settle it.
  - **CI (`.github/workflows/tests.yml`)** runs the full suite on every push in a clean
    environment built from `environment.yml` (ubuntu-24.04, no VMD, no CHARMM36 pool). Its first run
    exposed gaps a developer machine hides, now fixed: tests needing the base CHARMM topologies
    (`test_toppar`, `test_openmm_psf`; helper `tests/_charmm36.have_topologies`) and VMD
    (`test_ui_hpc`'s pulled-simulation block) skip when those are absent, and the layout test pins
    Noto Sans 9 pt (skips if absent; CI installs `fonts-noto-core`). Emulating a runner locally
    needs VMD hidden *and* `toppar._vmd_top_dirs` emptied -- a VMD under `/usr/local/lib/vmd` is
    found regardless of `find_binary`.
  - **Known layout limits (follow-up):** the tool-dock panels overflow horizontally at the dock's
    minimum width with a wider font (DejaVu Sans: Jobs by ~41 px), and with the *real stylesheet*
    applied even on Noto Sans the System-building tab overflows by ~10 px -- the layout test does
    not apply the theme, so it does not see this.
  - **Repository presentation:** README rebuilt around a pitch, a "first five minutes" tour, a stage table, folded
    install/requirements details and a troubleshooting section (screenshot slot left commented until images exist);
    added `CONTRIBUTING.md`, issue forms and a PR template, `CHANGELOG.md`, a `docs/README.md` index, GitHub topics,
    and `prothub --version` (`tests/test_cli.py`). **Correction:** earlier notes and `VMD.md` said a "VMD-free
    OpenMM PSF backend" is available. It exists in code (`builds/charmm/openmm_psf.py`) but the UI hardcodes
    psfgen (`system_build_controller`: `backend=BK.PSFGEN`; BACKLOG, M37), so the **CHARMM build in the app needs
    VMD**; without VMD the AMBER build, GROMACS input from it, docking, repair and analysis still work. The README's
    old "quick-load buttons for the bundled examples" did not exist either (`load_example` is only called by tests).
  - **Jobs tab: per-resource container downloads.** The job-kind dropdown and the Containers cards became one
    list (`ui/job_kind_list.py`): a kind with a fixed `image_ref` has a Download button and is grey + unselectable until
    its image is on the connected resource. Each resource keeps images in `<work_dir>/.prothub_containers/<name>.sif`
    (`hpc_cluster.CONTAINER_DIR_NAME`); `image_pull.scan_remote/scan_local` list it (one directory listing, plus a status
    read only for an image whose download job exists without a file) on every `targetChanged`, i.e. connect, disconnect,
    target switch, work-dir change. A pull writes `<name>.sif.part` and `mv`s it on success, so a `.sif` is always
    complete; a poll timer re-scans every 5 s while a download is running. **Jobs now run the file**
    (`ContainerJobSpec.use_sif`: `"$PROTHUB_CONTAINER_DIR/<name>.sif"`, exported by every generated cluster script, `~`
    handled by `hpc_cluster.shell_path`) instead of `docker://` at run time; the generic Container job keeps `docker://`.
    Not connected = unknown: kinds stay selectable (so GROMACS input can be prepared offline) with Download disabled;
    `_run_staged_job` refuses a kind whose image is not on the resource. The list remembers the kind the user last
    chose and restores it when it becomes selectable again (found when a test fell through to "Container job").
    Tests: `test_job_kind_list.py`, `test_ui_containers.py` (real Connect + scan against a fake SSH resource),
    image-pull cases in `test_hpc.py`. Not yet verified against a real cluster: the `apptainer pull ... .sif.part`
    rename on a real Slurm node, and running jobs from the `.sif`.
  - New coverage: `tests/test_ui_namd_export.py`, `tests/test_repo_hygiene.py`
    (no licensed file tracked), and `test_hpc.py`'s
    `test_namd_export_and_fep_script_gating`.
