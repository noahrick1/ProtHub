# Changelog

All notable changes to ProtHub are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Changed
- **Jobs tab: containers are downloaded per resource, and the job-kind list shows it.** The job-kind
  dropdown and the separate Containers section are replaced by one list. A kind that runs in a container
  has a **Download** button; until its image is on the connected resource, the kind is dark grey and cannot
  be selected. Connecting to a resource (or switching resource or work directory) checks the resource's
  container folder, `<work dir>/containers/`, and shows which images are already there. A download
  writes the image there as a `.sif` (renamed into place only when complete), shows its progress, and
  unlocks the kind when it finishes. Jobs now run that downloaded file instead of pulling from the registry
  when they start. The kind you last chose comes back when you return to a resource that has its image.
- **Jobs tab: runs are grouped by job kind, and the container folder is visible.** A run now lives in
  `<work dir>/<job kind>/<run name>/` (for example `namd/test_equi`). ProtHub checks whether the job-kind
  folder exists when a job is launched and creates it if it does not; the Runs list reads only those
  folders, so the container folder and anything else in the work directory are never mistaken for runs.
  Runs already in the old flat layout are not listed until they are moved into their kind's folder.
  Downloaded containers are in the plain, visible folder `<work dir>/containers/` (previously the hidden
  `.prothub_containers`), each download's script and log in `<image>.download/` beside its image. The Jobs
  tab shows that folder's path, each downloaded image's size, and a **Delete** button that removes the image
  after confirmation, and refuses while a run of that kind is still queued or running. Images already in the
  old hidden folder are not found: download them again or move them into `containers/`.

- **Neutralize moved to the System building tab and now reads the exact net charge from the built
  topology.** The previous estimate came from a residue table and could not account for lipids,
  ligands or glycans: on a membrane-embedded receptor it reported +8 e where the PSF's own charge is
  −51 e, which would have added chloride instead of sodium. Neutralize is enabled once the selected
  structure has a PSF or prmtop and shows its net charge. Ions replace waters; for a CHARMM PSF the PSF
  is edited in place (each replaced water's oxygen becomes the ion, in an `IONS` segment), so confirmed
  disulfides and metal patches survive and nothing has to be scanned or generated again. For an AMBER
  topology the ions are placed and the topology is detached, to be generated again. Solvate stays on the
  Modeling tab, so water is in the PSF before it is neutralized. Divalent neutralising ions are counted
  by their charge. The residue-table estimator and its test are removed.

### Added
- **Membrane-aware solvation.** Solvate now recognises a lipid bilayer (any residue name that occurs many
  times with lipid-sized copies, not just a fixed list, so PAPE, PAPS or NSM from a membrane preset count).
  It rotates the result so the membrane normal is Z and adds water above and below the membrane only, in a
  box whose x/y is the membrane's own periodic repeat, so lipids continue across the box edge and no water
  band sits beside the bilayer. z spans the outermost atoms plus the **Membrane water layer** (default
  20 Å). Water that lands among the lipid tails is removed from the hydrophobic core, which starts 4 Å
  inside the phosphate planes; water lining a protein cavity (a channel or receptor pocket) is kept. The
  box is written as the structure's periodic cell, and neutralising ions can only land in the water
  layers. A structure's own box is used when it has one; otherwise it is estimated from the lipid
  spacing, and the result says so. Untick **Detect membrane automatically** for the old padding on every
  side. Both numbers are in Settings → Solvation.

### Removed
- The plant/algal plasma membrane preset. Its glycosylated sterols have atom names that start with a
  digit, which psfgen cannot read, so a PSF could not be built from it.

### Fixed
- **A protein no longer turns into dozens of chains after loop rebuilding.** Splicing rebuilt residues
  into a structure (gap filling, mutation reversion, rebuilt fusion-partner holes) used to give every
  residue its own segment. Embedding such a protein in a membrane then listed one chain per residue in
  the Selections panel. Segments now stay as they were in the original structure.
- **Membrane lipids missing from the CHARMM36 pool are now covered.** The downloaded pool's stream files can
  be older than the ones a CHARMM-GUI membrane was built with (the mammalian plasma membrane's PAPE and PAPS
  were undefined). Downloading a CHARMM-GUI membrane now replaces a same-named pool stream file with the
  archive's copy when that copy keeps everything the old one defines and adds more.
- **A membrane-embedded protein no longer builds into hundreds of PSF segments.** Lipid types are
  interleaved in a membrane, and the PSF builder opens a new segment wherever a residue number is not the
  previous one plus 1. Lipids and ligands are now numbered as one run per chain, so a mammalian plasma
  membrane around a protein builds 6 segments instead of 110 (29 instead of hundreds for a 3x3 tiled patch).
- **Residue names longer than four characters are no longer cut in the PSF build.** The PDB name column is
  four characters wide, so `CER160` became `CER1`, a different CHARMM ceramide, and psfgen built that
  one without complaint; `PAIPE` and `PAIPG` both became `PAIP`. Each long name now goes through the build
  under a unique four-character stand-in that keeps its leading letters (`CER160` as `CER0`), and the
  PSF carries the real name. The build warnings list each stand-in.
- **Glycolipids keep their sugar-ceramide bond in the PSF.** A glycolipid is two CHARMM residues (a
  sugar and a ceramide) joined only by the CERA/CERB patch. The PSF build now applies it wherever a sugar
  sits at bond distance from a ceramide, so the ceramide no longer gets an invented `O1`/`HO1` and the
  sugar is no longer left unbonded. Embedding in a membrane now drops a glycolipid's two halves together.
- **The GROMACS container image can be built.** Its Dockerfile copied GROMACS out of official Docker Hub
  images and tags that do not exist (the official images stop at 2022.2), so the image was never
  published and pulling it failed. It now compiles the pinned 2024.3 source release, once for CPU and once
  for CUDA 12.4. The workflow can build a single image (`all`, `boltz2` or `gromacs`).
- **A running container download no longer interrupts you.** While an image downloads, ProtHub re-checks
  the resource's container folder to unlock the kind when it finishes. That check used to put up a wait
  cursor and block input every 5 seconds, with a busy dialog whenever the connection was slow. It now runs
  silently in the background every 10 seconds, one check at a time, and the log reports a problem once
  instead of on every check.
- **A cancelled container download no longer shows as downloading.** A cancelled job whose process will not
  exit stays "completing" in Slurm's queue, which the app read as still running, so the row never offered
  Retry. The job's recorded end state is now used, and a cancelled, failed or timed-out download shows as
  failed with Retry.
- **Container downloads can no longer wedge a cluster node.** On a cluster whose home directory is on a
  parallel filesystem, the runtime's default cache under `~/.singularity` left a download idle and
  impossible to kill, and the node then could not take new jobs. A download now keeps the runtime's cache,
  build directory and home in a private folder under `$TMPDIR` (node-local scratch) and deletes it
  afterwards, builds the image on that local disk and copies only the finished file to the shared folder
  (under a per-job name, renamed into place), runs at the lowest CPU priority under a hard time limit, and
  is submitted as a one-CPU, one-hour job with no GPU and no software modules.
- **Container downloads on a remote resource run on its login node over SSH by default.** The same download
  script is started detached (`nohup`/`setsid`), so it needs no scheduler partition, no queue wait and no
  node of its own, and it keeps running if the connection drops. It is followed by its process id and
  log. A resource can still use a small Slurm job instead (`pull_method` = `job` in its saved target).
- Merging components gives one chain letter per original chain instead of one per segment.

## [0.1.0] - 2026-12-15

First public release.

### Added
- Load, merge, select, align, transform and edit structures, every edit undoable, with an
  embedded 3D viewer.
- Structure repair: clash detection and relaxation, missing-residue filling (ProMod3), engineered
  mutation revert, buried-water sites, membrane embedding, implicit solvent/membrane minimization.
- System building for CHARMM (psfgen, needs VMD), AMBER (tleap) and AutoDock Vina docking; PropKa
  protonation, disulfide and metal handling, ligand parameterization, solvation and neutralization.
- GROMACS input preparation from a CHARMM or AMBER build (`.top`/`.gro` plus one `.mdp` per stage).
- NAMD simulation-folder export for your own NAMD installation (`Export folder…`).
- Jobs tab: stage and run GROMACS, Boltz-2 or any container job locally or on a SLURM cluster over
  SSH; pull results back.
- Analysis: normal-mode flexibility (ANM), conformer ensembles, 2D interaction diagrams, trajectory
  playback.
- `prothub --version` and `prothub --doctor`; a stall watchdog that logs UI freezes to
  `~/.local/state/prothub/ui-stalls.log`; a GitHub Actions workflow that runs the test suite.

### Notes
- VMD and NAMD are proprietary and are not shipped or installed. See `VMD.md` and `NOTICE`.
