# ProtHub — Backlog

Open items not yet started. `DEVELOPMENT_NOTES.md` is the done-record; this is
the to-do list. Each entry notes the intent, the code it touches, and whether
it is ready to implement or still needs a design decision. Delete an entry when
its milestone lands in `DEVELOPMENT_NOTES.md` §7.

---

## Project files (save / reopen a working session)

**Status:** design agreed, not started. Needs an explicit go-ahead to build.

**Intent:** save the current work so it can be continued later, and use the
toolbar's **Recent…** button for it (today it only lists structure files).

**Scope**
- A single-file `.prothub` project (zip; a plain folder is the alternative to
  confirm before building). Contents: each structure's current coordinates as
  PDB with its PSF/other artifact files copied in; structure order, visibility,
  current structure; selections; representations; the Jobs/NAMD setup.
- **Edit history is stored as a readable per-structure log** (ordered command
  titles, including each structure's pre-derivation history, i.e. the existing
  `Component.history_prefix` plus `UndoStack.history_for`), shown in a
  read-only History view and still written into exported PDB provenance. It is
  *not* a functional undo stack: edit commands hold object references
  (universes, position arrays), so persisting undo would mean snapshotting every
  state (hundreds of MB for a membrane system). After reopening, the opened
  state is the new undo baseline.
- Not saved: running jobs, normal-mode results; trajectories are kept as a path
  and re-attached if the file still exists.
- Menu/toolbar: Save Project, Save Project As, Open Project; Recent lists
  projects first, then recent files, dropping entries whose file is gone.
  Unsaved-changes prompt on quit / opening another project.
- Build in two steps: (1) structures, selections, representations, visibility,
  history log, Recent; (2) Jobs/NAMD setup and artifact files. Tests: save →
  open round-trips per step.

**Touches:** `ui/controllers/session_controller.py` (`open_recent_dialog`,
`open_recent_file`), `ui/recent_items.py`, `ui/recent_files_dialog.py`,
`ui/context.py` (state to serialise), `core/assembly.py`, `core/history.py`,
`core/hpc_project.py`, new `core/project_file.py`.

---

## Done — see `DEVELOPMENT_NOTES.md` §7

- Sequence alignment is the default "Match by" mode in the Align panel (M37).
- psfgen (VMD) is the only PSF backend offered in the UI; the OpenMM backend
  stays in `prothub.builds.charmm` but has no picker (M37).
- The Analysis tab's ligand list auto-populates from the active structure —
  no "Scan for ligands" button (M37).
- The structural-waters section was removed from the Analysis panel; the
  `docking.estimate_binding_site_waters` backend is now UI-orphaned (kept for
  now, only its own `test_docking.py` uses it) (M37).
- The "Interactions" representation now also draws the participating protein
  residues as element-coloured licorice — rides the same checkbox / delete as
  the interaction lines (M38).
- Interaction lines name themselves on hover/pick ("Salt bridge: BEN – ASP189,
  3.1 Å") instead of NGL's "cylinder N" fallback (M39).
- The 2D interaction diagram is now a native, deterministic Maestro-LID-style
  SVG (RDKit ligand + the whole pocket as residue-class-coloured nodes + typed
  connectors + a soft hydrophobic-environment wash), replacing ProLIF's
  vis-network `LigNetwork`; dark on screen, white on export; SVG + PNG (M40).
