# ProtHub — Backlog

Open items not yet started. `DEVELOPMENT_NOTES.md` is the done-record; this is
the to-do list. Each entry notes the intent, the code it touches, and whether
it is ready to implement or still needs a design decision. Delete an entry when
its milestone lands in `DEVELOPMENT_NOTES.md` §7.

---

_No open items._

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
