# VMD

ProtHub uses [VMD](https://www.ks.uiuc.edu/Research/vmd/) locally mainly for
PSF generation (`psfgen`/`autopsf`). It also uses VMD's `atomselect`/
`writepsf`/`writepdb` for a couple of narrower, offline data-prep tools: cutting
a fresh membrane-patch preset out of a reference system
(`scripts/trim_membrane_patch.py`) and stripping solvent from a newly
downloaded patch (`core/membrane_download.py`). Water-box solvation and
neutralizing ionization, and the live, per-session membrane-embedding trim, no
longer need VMD at all — see `core/solvate.py` (built on `gmx solvate` plus a
self-contained net-charge/ion-placement scheme) and `core/membrane_embed.py`'s
`embed()` (built on a plain `MDAnalysis.Merge`). If VMD isn't found, ProtHub
still runs; only the buttons that need it are disabled, with a message
pointing back here.

(`.cif`/`.mmcif` structure files used to be read through VMD's `pdbx` plugin
too — that plugin is a hand-rolled parser that chokes on valid mmCIF, so
CIF input now goes through **gemmi** instead, `core/cif_convert.py`.)

## License

VMD is proprietary software from the University of Illinois, **not**
open source, and ProtHub does not bundle or redistribute it. Quoting its own
license directly (the same text ships with every VMD install, at
`<vmd-install>/LICENSE`):

- **Non-commercial use only** (§1): *"a restricted, non-exclusive,
  non-transferable license to use the Software for academic, research and
  internal business purposes only, e.g. not for commercial use."*
- **Commercial use needs a separate license from Illinois** (§7), covering
  both integrating VMD into a product you sell/license, and distributing
  VMD to third parties who need it to commercialize their own product.
  Contact `vmd@ks.uiuc.edu` if that's your situation.
- **Redistribution is restricted even for non-commercial use** (§4): *"Licensee
  agrees to provide the Software only to any other person or entity who has
  registered with Illinois."* This is why ProtHub can't fetch or bundle VMD
  on your behalf as part of its own installer — you need to obtain it
  yourself, under your own registration.
- **Modifying VMD yourself is explicitly allowed** (§2): *"Licensee may, at
  its own expense, modify the Software to make derivative works,"* as long as
  the result is *"clearly marked and renamed to notify users that it is a
  modified version and not the original Software"* and carries Illinois'
  required acknowledgement text in its documentation. This does **not** open
  the door to redistributing VMD itself, though — the same clause caps free
  redistribution at *"up to 1/2 of their non-comment source code derived from
  at most 1/10 of the non-comment source code developed by Illinois"* (i.e.
  embedding a small fragment of VMD's own source in an otherwise-original
  program), and states plainly that *"any other distribution of the Software
  or any derivative work requires a separate license with Illinois."* ProtHub
  calls the external `vmd` executable as a subprocess rather than embedding
  any of its source, so this carve-out doesn't apply either way — the
  bundling restriction above still stands.

**Does bundling just `psfgen` (rather than all of VMD) change any of this?
No.** VMD's plugin-tree page states plugins default to the permissive UIUC
Open Source License, *"with the exception of specifically marked plugins or
source files which have different license terms."* psfgen is one of those
exceptions — marked the ordinary way source trees mark it, not on that
summary webpage: VMD's own actual plugin source
(`plugins/psfgen/LICENSE` in the official VMD source tree, e.g. as mirrored
at
[`thatchristoph/vmd-cvs-github`](https://github.com/thatchristoph/vmd-cvs-github/blob/master/plugins/psfgen/LICENSE))
ships its own `LICENSE` file directly alongside the code, and it is the
*"University of Illinois NAMD Molecular Dynamics Software Non-Exclusive,
Non-Commercial Use License"* — structurally identical to the VMD license
quoted above: same non-commercial restriction, same narrow redistribution
carve-out, same "separate license with Illinois" requirement for anything
beyond it. (The standalone, VMD-independent repackaging at
[`Eigenstate/psfgen`](https://github.com/Eigenstate/psfgen), also on
`conda-forge`, ships the byte-identical `LICENSE` file — confirming it
carried forward Illinois' own terms rather than choosing them
independently; `conda-forge`'s feedstock metadata separately classifies the
package's license as `VMD` too.) The plugin *index* page's generic "open
source, exceptions marked" blurb just doesn't surface this specific
exception — what a piece of software actually ships with in its own
`LICENSE` file governs, not a summary page elsewhere on the
site. (The same applies to a standalone psfgen package: its license is the
same, so ProtHub would treat it exactly like VMD itself — user-installed,
never fetched or bundled by ProtHub.)

None of this is legal advice — if you're at all unsure whether your use
case is covered, `vmd@ks.uiuc.edu` (invited directly by §7 of the license)
is the actual authority.

## Getting it

ProtHub never installs, downloads or bundles VMD — not in `install.sh`, not in
`environment.yml`. You obtain it yourself, under your own registration and
acceptance of Illinois' license:

1. Register and download from
   [ks.uiuc.edu/Research/vmd](https://www.ks.uiuc.edu/Research/vmd/) (VMD's
   own distribution channel), then follow its install instructions.
2. Make the resulting `vmd` executable known to ProtHub, either by putting it
   on your `PATH` or by setting **Settings → External tools → VMD executable**.
   (ProtHub also looks next to its own Python environment and in
   `/usr/local/bin`; see `find_binary()` in `prothub/core/toolfind.py`.)

If you obtain VMD through a package manager such as conda-forge, the same
license applies to you — that is your own install, not something ProtHub does
on your behalf.

**What stops working without VMD:** the CHARMM PSF build (the app builds CHARMM
systems with psfgen, `prothub/builds/charmm/psfbuilder.py`) and two offline
membrane-preparation tools. Anything that starts from a CHARMM PSF -- GROMACS
input from a CHARMM build, the NAMD folder export -- therefore needs a PSF made
elsewhere (attach one with the Structures list's "Attach PSF…") or VMD.

**What works without VMD:** the AMBER build target (AmberTools' `tleap`) and
GROMACS input prepared from it, docking (Vina/Meeko), structure repair, solvation
and ionization, alignment, normal-mode analysis, and the 3D viewer. (An OpenMM
based PSF writer exists in the code, `prothub/builds/charmm/openmm_psf.py`, but
the app does not currently offer it as an option.) The affected buttons are
disabled with a message pointing back here.

## A note on version

ProtHub is developed against VMD 1.9.3 and later. `psfgen` and the
`atomselect`/`writepsf`/`writepdb` commands are long-stable VMD features and
should behave the same across current releases.
