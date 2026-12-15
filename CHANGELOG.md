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
