<p align="center">
  <img src="prothub/resources/icon.svg" alt="ProtHub" width="96">
</p>

<h1 align="center">ProtHub</h1>

<p align="center">
  <b>Take a protein structure from "just downloaded" to "ready to simulate or dock" — in one desktop app.</b>
</p>

<p align="center">
  <a href="https://github.com/noahrick1/ProtHub/actions/workflows/tests.yml"><img alt="Tests" src="https://github.com/noahrick1/ProtHub/actions/workflows/tests.yml/badge.svg"></a>
  <a href="LICENSE"><img alt="License: Apache-2.0" src="https://img.shields.io/badge/license-Apache--2.0-blue"></a>
  <img alt="Python 3.12" src="https://img.shields.io/badge/python-3.12-blue">
  <img alt="Platform: Linux" src="https://img.shields.io/badge/platform-linux-lightgrey">
</p>

<!-- Add a screenshot: save it as docs/images/overview.png, then delete these comment markers.
<p align="center">
  <img src="docs/images/overview.png" alt="ProtHub main window: structure list, 3D viewer and the System building tab" width="900">
</p>
-->

ProtHub loads one or more structures, lets you clean and repair them, then builds
exactly what a downstream tool needs: a **CHARMM** or **AMBER** system, input files
for **GROMACS**, a prepared **NAMD** simulation folder, or receptor/ligand files for
**AutoDock Vina** docking. You never leave the app or hand-edit a script.

- **One editable model.** Everything you load lives in a single model. Every edit is
  undoable, and the final topology is always rebuilt from the *current* model, so it
  never depends on the order you did things in.
- **It tells you what's wrong before you commit.** Net charge, unparameterized
  residues, clashes, missing atoms and protonation conflicts are reported up front.
- **See what you're doing.** An interactive 3D viewer is built in, with click-to-inspect
  atoms and live clash highlighting.

> **Status: first public release.** Research software, under active development.
> [What is and isn't verified](#status-and-limitations) is listed below.

## Quick start

```bash
git clone https://github.com/noahrick1/ProtHub.git
cd ProtHub
./install.sh        # needs conda or mamba; sets up the `prothub` command and a menu entry
prothub
```

Linux is the supported platform (developed on Ubuntu/GNOME). VMD is optional and is **not**
installed for you — see [what needs it](#what-works-without-vmd).

### Your first five minutes

1. **Load** a structure: **Open…** (it starts in the bundled `prothub/examples/` folder; try
   `3PTB.pdb`, trypsin with a bound benzamidine) or **Load from PDB ID…**. **Recent…**
   reopens earlier files.
2. **Clean up and repair** (*Modeling* tab): strip waters and ions, resolve alternate
   locations, check for clashes, fill missing residues, revert engineered mutations.
3. **Solvate** (*Modeling* tab, Waterbox section). A lipid bilayer is solvated above and
   below only, in the membrane's own periodic box.
4. **Build the system** (*System building* tab): check protonation (PropKa), disulfides and
   metals, then build for **AMBER**, **CHARMM** (needs VMD) or **Vina docking**. For a CHARMM
   system, **Neutralize** then adds ions: it reads the exact net charge from the built PSF.
5. **Hand off** (*Jobs* tab): prepare **GROMACS** input and run it locally or on a SLURM
   cluster, or export a **NAMD** simulation folder.

## What it does

| Stage | What you can do |
|---|---|
| **Load and edit** | Open any number of structures (PDB, mmCIF), merge, delete or keep by selection, strip waters/ions/hydrogens, resolve alternate locations, translate/rotate/center. All undoable. |
| **Select and align** | Named selections in MDAnalysis syntax, combinable across structures. Superpose by atoms or by sequence (mutant vs. wild type, different constructs), with outlier rejection. |
| **Repair** | Detect steric clashes and relax them locally, fill missing-residue gaps (ProMod3), revert engineered mutations from the PDB's own `SEQADV`, find buried water sites, embed in a membrane. |
| **Build a system** | Protonate at a given pH, resolve disulfides and metals, build a CHARMM PSF or an AMBER prmtop/inpcrd, parameterize ligands, then neutralize with ions. |
| **Prepare input** | GROMACS `.top`/`.gro` plus one `.mdp` per stage; a NAMD simulation folder for your own NAMD; receptor and ligand PDBQT for Vina (via Meeko). |
| **Run jobs** | Download a job's container to a resource once (the Jobs tab shows which ones each resource already has), then stage a GROMACS or Boltz-2 job (or any container image), push it to a SLURM cluster over SSH or run it locally, monitor it, pull results back. |
| **Analyze** | Normal-mode flexibility (ANM), conformer ensembles, 2D protein–ligand interaction diagrams, trajectory playback (DCD/XTC/TRR). |

### What works without VMD

VMD is proprietary (University of Illinois, non-commercial), so ProtHub never installs or ships
it — see [VMD.md](VMD.md). **Without it you can still** build with AMBER, prepare GROMACS input
from an AMBER build, dock, repair and analyze structures, and solvate. **With it** you also get
the CHARMM build, and with that GROMACS input from CHARMM and the NAMD folder export.

## Install in detail

<details>
<summary><b>What <code>install.sh</code> does, and the pip-only alternative</b></summary>

Requires `conda` or `mamba` on `PATH`. The script creates (or, on re-run, updates) the
`prothub` conda environment from `environment.yml`, sets up a separate `prothub-promod3`
environment for the optional ProMod3 gap-fill backend (`--skip-promod3` skips that ~640 MB
step; it cannot share the main environment, see `environment.yml`), then installs
`~/.local/bin/prothub` and a menu entry with an icon. It touches only your home directory
and needs no `sudo`.

**pip-only**, if you prefer a plain venv and will source PySide6, RDKit, OpenMM and PDBFixer
yourself (they do not wheel reliably on every platform, so `pyproject.toml` leaves them out):

```bash
python -m venv .venv
.venv/bin/pip install -e .
# then install PySide6, RDKit, OpenMM, PDBFixer by whatever means works on your platform
```

Start with `./run.sh` on this path. `PROTHUB_PYTHON=/path/to/python ./run.sh` overrides the
interpreter.

</details>

<details>
<summary><b>External tools and what needs them</b></summary>

The app tells you what is missing and disables only the affected button.

| Needed for | Tool |
|---|---|
| Everything | Python 3.12, PySide6, MDAnalysis, RDKit, NumPy |
| CHARMM build | [VMD](https://www.ks.uiuc.edu/Research/vmd/) (psfgen), optional, install it yourself |
| AMBER build and ligand parameters | [AmberTools](https://ambermd.org/AmberTools.php) (`tleap`, `antechamber`) |
| Solvation | [GROMACS](https://www.gromacs.org/) (`gmx solvate`) |
| Clash repair, mutation revert | [OpenMM](https://openmm.org/) + PDBFixer |
| pH-based protonation | [PropKa](https://github.com/jensengroup/propka) |
| Docking input | [Meeko](https://github.com/forlilab/Meeko) (+ [OpenBabel](https://openbabel.org/)) |
| Cluster runs | `paramiko` (SSH) |

Everything except VMD is open source and installed by `install.sh`. VMD and NAMD are
proprietary and are never installed or shipped by ProtHub. The CHARMM36 force-field files are
downloaded on first use from the MacKerell lab and are not part of this repository.

</details>

## Troubleshooting

- **Something looks wrong?** `prothub --doctor` prints the interpreter, Qt and Chromium
  versions, tool paths and settings; `prothub --version` prints the version. Include both in a
  bug report.
- **The window froze or said "not responding".** ProtHub logs where the UI thread was stuck to
  `~/.local/state/prothub/ui-stalls.log`. Attach that file to a bug report.
- **The 3D viewer is blank or fails to start.** Try `QTWEBENGINE_CHROMIUM_FLAGS="--no-sandbox"
  prothub`. The viewer starts in a conservative "safe" render mode (software compositing);
  **Settings → 3D viewer → 3D rendering → Fast** enables GPU compositing, and
  `PROTHUB_VIEWER_MODE=fast prothub` tries it once. If the pane then goes blank, switch back.
- **Settings** (toolbar **Settings…**, `Ctrl+,`): tool paths, scratch directory, font size,
  3D render mode and every algorithm tolerance ProtHub uses.

## Status and limitations

- **GROMACS container image** (`containers/gromacs/`) has not been built or run on a real
  cluster; the upstream image tags and layout are unverified. Multi-node MPI is not supported.
- **AMBER → GROMACS conversion** and the native `pdb2gmx` route are tested only where `tleap` /
  `gmx` are installed. The `pdb2gmx` route has no UI entry point.
- **NAMD:** ProtHub ships no NAMD, no NAMD container image, and none of the NAMD distribution
  files its constant-pH and FEP stages source (`fep.tcl`, `namdcph/`, `libpsfgen.so`).
  **Export folder…** writes a complete simulation folder for your own licensed NAMD; copy
  `fep.tcl` from your NAMD distribution into `02_Simulation_Setup/` for FEP stages. To run NAMD
  jobs through ProtHub, build `containers/namd/` yourself and set `PROTHUB_NAMD_IMAGE`.
- **Layout:** with a font wider than the design font, a few tool panels overflow horizontally at
  their minimum width.
- 3D rendering cannot run in the headless test suite and is checked by hand.

## Documentation

- [`docs/`](docs/README.md): design notes, the milestone log, and write-ups of the implicit
  membrane, buried hydration and normal-mode features.
- [`VMD.md`](VMD.md): what needs VMD and how to get it. [`NOTICE`](NOTICE): third-party
  components and the proprietary tools ProtHub does not include.
- [`CONTRIBUTING.md`](CONTRIBUTING.md) and [`CHANGELOG.md`](CHANGELOG.md).

## License

Apache License 2.0, see [LICENSE](LICENSE). Third-party components bundled with ProtHub, and the
proprietary tools it can call but does not include, are listed in [NOTICE](NOTICE).
