# ProtHub

ProtHub is a desktop app for preparing protein structures for computational
biology and drug design — molecular dynamics, docking, and the pipelines
built on top of them. Load one or more PDB structures, clean them up, and
take them all the way to whatever a downstream tool needs, without leaving
the app or hand-editing scripts.

Today that means a simulation-ready system for the **CHARMM** or **AMBER**
force field, input files for **GROMACS** and **NAMD**, or a receptor/ligand
PDBQT for **AutoDock Vina** docking (via Meeko) — more force fields and
pipelines are on the way; `docs/DEVELOPMENT_NOTES.md` records the design
rationale and how each piece got built.

> **Status: first public release.** It is research software under active
> development. See [Status and limitations](#status-and-limitations) for what
> is and isn't verified.

It's built around one idea: everything you load goes into a single editable
model, every edit is undoable, and the final PSF is always regenerated from
that current model — so it never depends on the order you loaded things in,
and you're never stuck with a mistake you can't take back.

## Quick install

```bash
./install.sh
```

That's the whole stack except VMD, which is proprietary and which you
install yourself (see [VMD.md](VMD.md)) — one command creates the `prothub`
conda environment and sets things up so `prothub` works as a plain terminal
command and shows up in your application menu with an icon. See
[Installation](#installation) below for what it needs on your system and
the pip-only alternative.

## What you can do with it

- **Load and edit structures.** Open any number of PDB files at once, merge
  them (no external TopoTools step), delete/keep-only by selection, apply
  quick presets (strip waters/ions/hydrogens, resolve alternate locations,
  drop duplicate atoms), transform (translate/rotate/nudge, or center a
  structure at the origin) — all undoable.
- **Select anything.** Named selections in MDAnalysis's selection language,
  combinable with union/intersection/difference across structures, with a
  built-in syntax reference. Selections drive representations, deletion, and
  alignment.
- **Align structures.** Kabsch/SVD superposition of a mobile selection onto a
  reference, either atom-for-atom (equal counts) or by sequence — the latter
  aligns a mutant against wildtype, or two different constructs, by matching
  residues first (Needleman-Wunsch) and fitting on the corresponding atoms,
  with outlier rejection for flexible loops.
- **Fix structural issues.** Detect steric clashes (VDW-overlap, with the
  right 1-2/1-3/1-4/disulfide exclusions) and relax them locally with a short
  AMBER minimization; fill missing-residue gaps; revert engineered mutations
  (parsed straight from the PDB's own `SEQADV` records) back to wildtype.
- **Prepare for simulation.** Protonate at a given pH (PropKa), resolve
  disulfide bridges and metal coordination, and generate a CHARMM PSF (VMD's
  psfgen, or a VMD-free OpenMM backend) from the CHARMM36 topology pool — which
  is downloaded on first use from the MacKerell lab, not bundled — plus your
  own `.rtf`/`.str` drop-ins, or an AMBER prmtop/inpcrd via AmberTools. It
  reports net charge and flags anything unparameterized before you commit to
  it.
- **Prepare simulation input.** Convert a built CHARMM or AMBER system into
  GROMACS `.top`/`.gro` plus one `.mdp` per stage, or export a prepared
  **NAMD** simulation folder (stage scripts, inputs, parameters, a Slurm
  script) for your own NAMD installation.
- **Prepare for docking.** Write a receptor PDBQT straight from your
  simulation-ready, protonated structure, or a flexible ligand PDBQT with its
  full rotatable-bond tree — both via Meeko.
- **Run jobs on HPC.** Stage a GROMACS or Boltz-2 job (or any container
  image), push it to a SLURM cluster over SSH or run it locally, monitor it
  from inside the app, and pull results back — or attach and scrub a finished
  trajectory (DCD/XTC/TRR) frame by frame. (Running NAMD itself needs your own
  NAMD license; see below.)
- **See what you're doing.** An embedded, fully interactive 3D viewer (NGL)
  with per-structure representations, click-to-inspect atoms, live clash
  highlighting, and a periodic-box overlay — including a one-click "focus
  view" on any loaded structure.

## Requirements

ProtHub itself is Python + Qt (PySide6). A few pieces of the workflow need
external tools — the app tells you what's missing and disables just the
affected button rather than failing outright, so you don't need everything
below to get started.

| Needed for | Tool |
|---|---|
| Everything | Python 3, PySide6, MDAnalysis, RDKit, NumPy |
| PSF generation via psfgen (optional) | [VMD](https://www.ks.uiuc.edu/Research/vmd/) — proprietary, install it yourself, see [VMD.md](VMD.md) |
| AMBER build target | [AmberTools](https://ambermd.org/AmberTools.php) (`tleap`, `antechamber`) |
| Water-box solvation | [GROMACS](https://www.gromacs.org/) (`gmx solvate`) |
| Clash repair, mutation revert, protonation-conflict resolution | [OpenMM](https://openmm.org/) + PDBFixer |
| pH-based protonation | [PropKa](https://github.com/jensengroup/propka) |
| Receptor/ligand PDBQT for docking | [Meeko](https://github.com/forlilab/Meeko) (+ [OpenBabel](https://openbabel.org/) recommended) |
| HPC/SLURM simulation runs | `paramiko` (SSH) |

Everything above except VMD is open source (MIT/BSD/LGPL/Apache/GPL) and is
installed for you by `install.sh`. **VMD and NAMD are proprietary
(University of Illinois, non-commercial) and ProtHub neither installs nor
ships either one.** VMD is optional (see [VMD.md](VMD.md)); NAMD is only needed
if you want to run the exported simulation folder, with your own license.

## Installation

**Recommended:**

```bash
./install.sh
```

Requires `conda` or `mamba` on `PATH`. This one script does everything: it
creates (or, on re-run, updates) the `prothub` conda environment from
`environment.yml` — Python, PySide6, RDKit, OpenMM, PDBFixer, MDAnalysis,
and the rest (not VMD) — sets up a second, separate `prothub-promod3`
environment for the optional ProMod3 gap-fill backend (it genuinely can't
share the main environment — see `environment.yml`'s own comment, or
`docs/DEVELOPMENT_NOTES.md`'s Phase 6b, for why; `--skip-promod3` skips this one
step if you don't want the extra ~640MB download), then sets up
`~/.local/bin/prothub` so plain `prothub` works in any terminal without
activating the environment first, and adds ProtHub to your application
menu/search with an icon (Linux desktop integration; user-level only, no
`sudo` — see `install.sh` for exactly what it touches).

**Alternative — pip-only**, if you'd rather use a plain venv and are willing
to source PySide6/RDKit/OpenMM/PDBFixer yourself (and VMD, if you want it) (they don't all
wheel reliably via pip on every platform, so they're deliberately left out
of `pyproject.toml`'s dependency list). This path skips the `prothub` command
and desktop icon — start the app with `./run.sh` instead:

```bash
python -m venv .venv
.venv/bin/pip install -e .
# then install PySide6, RDKit, OpenMM, PDBFixer by whatever means works on
# your platform; VMD optionally, per VMD.md
```

## Running

After `./install.sh`, start ProtHub by running `prothub` in a terminal, or from
your application menu/search. `./run.sh` does the same thing — it runs the conda
`prothub` environment when one exists (so it matches the `prothub` launcher and
the icon exactly), and only falls back to a pip-only `.venv`. Override the
interpreter with `PROTHUB_PYTHON=/path/to/python ./run.sh`.

`prothub --doctor` prints the resolved runtime (interpreter, Qt/Chromium
version, external tool paths, settings) — useful in a bug report; a condensed
`[prothub] …` line also prints on every launch.

### Settings

The toolbar's **Settings…** button (or `Ctrl+,`) opens a preferences dialog:
external tool paths (VMD, Open Babel, AmberTools, ProMod3), a scratch directory,
window-layout restore, the UI font size, the 3D render mode, and every algorithm
parameter ProtHub uses (bond/clash tolerances, burial radii, minimizer and NMA
defaults, …).

If QtWebEngine fails to create a GL context on your machine:

```bash
QTWEBENGINE_CHROMIUM_FLAGS="--no-sandbox" prothub
```

The 3D viewer defaults to a conservative "safe" render mode (software
compositing) — it always paints, but rotation is less smooth. If your machine
handles full GPU compositing (most do), set **Settings → 3D viewer → 3D
rendering → Fast** and restart. If the 3D pane then comes up blank or black
(a Mesa/DRM buffer-sharing gap on some Linux setups), switch it back. The
setting persists; for a one-off, `PROTHUB_VIEWER_MODE=fast prothub`.

## A typical workflow

1. **Load** your structure(s) — the toolbar has quick-load buttons for the
   bundled examples, or use **Open…** for your own PDB files.
2. **Clean up**: delete waters/ions/crystallization additives you don't want,
   merge multiple chains/structures if needed, and check for clashes.
3. **Select** the parts you care about and, if working from a mutant or a
   trimmed construct, **align** it onto a reference.
4. In **System building**: resolve protonation, disulfides, and metal
   coordination, then build the system for your force field (CHARMM PSF or
   AMBER).
5. From there, go to **Jobs** to prepare GROMACS input and run it locally or
   on a cluster, or to export a NAMD simulation folder — or, for docking,
   generate a receptor and/or ligand PDBQT directly from the same prepped
   structure.

## Testing

```bash
./tests/run_tests.sh
```

A headless suite covering the model, selections, and UI wiring end to end.
Rendering (WebGL) can't run offscreen, so visual behavior is confirmed on a
real display separately. Checks that need an optional external tool (VMD,
AmberTools, GROMACS, ...) or the CHARMM36 parameter pool (downloaded on first
use, not shipped) skip with a message when it is missing, so the suite passes
on a fresh clone and exercises more once those are installed.

## Project layout

```
prothub/
  core/      canonical model, commands+undo, selections, align, clashes,
             mutations, PDB/mmCIF I/O, HPC job kinds
  builds/    build targets: charmm/ (PSF), amberff/, gromacsprep/, docking/
  viewer/    embedded NGL viewer (QtWebEngine) + Python<->JS bridge
  ui/        PySide6 main window, panels and controllers
  resources/ ngl.js (vendored), NAMD stage scripts (see NOTICE), user toppar drop-ins
  examples/  bundled example structures
```

**Stack:** PySide6 + embedded NGL (viewer) · MDAnalysis/ParmEd + RDKit
(structure logic) · psfgen or OpenMM (CHARMM PSF) · AmberTools (AMBER) ·
Meeko (docking prep) · OpenMM (clash repair) · paramiko (HPC).

For the full architecture, design rationale, and milestone-by-milestone
history, see [DEVELOPMENT_NOTES.md](docs/DEVELOPMENT_NOTES.md).

## Status and limitations

- **GROMACS container image** (`containers/gromacs/`) has not been built or
  run on a real cluster; the upstream image tags and install layout are
  unverified. Multi-node MPI is not supported.
- **AMBER → GROMACS conversion** and the native `pdb2gmx` route are covered
  by tests that skip when `tleap`/`gmx` are not installed. The `pdb2gmx` route
  has no UI entry point.
- **NAMD:** ProtHub does not ship NAMD, a NAMD container image, or the NAMD
  distribution files its constant-pH and free-energy (FEP) stages source
  (`fep.tcl`, `namdcph/`, `libpsfgen.so`). *Export folder…* writes a complete
  simulation folder for your own licensed NAMD; for FEP stages you copy
  `fep.tcl` from your NAMD distribution into `02_Simulation_Setup/`. To run
  NAMD jobs through ProtHub, build `containers/namd/` yourself (it needs the
  NAMD tarballs, which are registration-gated) and set `PROTHUB_NAMD_IMAGE`.
- **VMD** is optional and user-installed; features that need it are disabled
  when it is missing.
- Visual behaviour (3D rendering) is confirmed manually, not in the test suite.

## License

ProtHub is licensed under the [Apache License 2.0](LICENSE). Third-party
components bundled with it, and the proprietary tools it can call but does not
include, are listed in [NOTICE](NOTICE).
