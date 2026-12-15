# Changelog

All notable changes to ProtHub are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Changed
- **Jobs tab: containers are downloaded per resource, and the job-kind list shows it.** The job-kind
  dropdown and the separate Containers section are replaced by one list. A kind that runs in a container
  has a **Download** button; until its image is on the connected resource, the kind is dark grey and cannot
  be selected. Connecting to a resource (or switching resource or work directory) checks the resource's
  container folder, `<work dir>/.prothub_containers/`, and shows which images are already there. A download
  writes the image there as a `.sif` (renamed into place only when complete), shows its progress, and
  unlocks the kind when it finishes. Jobs now run that downloaded file instead of pulling from the registry
  when they start. The kind you last chose comes back when you return to a resource that has its image.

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
