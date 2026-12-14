#!/usr/bin/env python3
"""Cut a small, centered rectangular patch out of a large reference membrane
system (e.g. a CHARMM-GUI Membrane Builder box) for bundling as a
prothub.core.membrane_embed preset.

Patches are not committed to git (see .gitignore, prothub/resources/membranes/)
— this script is the documented, reproducible way to (re)produce one locally.

Example: the first "pope_bilayer" preset was cut from a 200x200x47 A
CHARMM-GUI POPE box -- step4_lipid, the pre-solvation lipid-only assembly,
not step5_assembly (which also has TIP3 water and KCl mixed in; membrane
presets are bare lipid, solvated later via the app's own Waterbox panel)
-- with:

    python scripts/trim_membrane_patch.py \\
        /path/to/step4_lipid.psf /path/to/step4_lipid.pdb \\
        prothub/resources/membranes/pope_bilayer/patch \\
        --half-x 50 --half-y 50
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from prothub.core.membrane_embed import trim_patch


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("psf", help="Input PSF (the large reference system)")
    ap.add_argument("pdb", help="Input PDB (matching coordinates)")
    ap.add_argument("out_prefix", help="Output prefix; writes {out_prefix}.psf/.pdb")
    ap.add_argument("--half-x", type=float, required=True,
                     help="Half-width of the kept window in X, Angstrom")
    ap.add_argument("--half-y", type=float, required=True,
                     help="Half-width of the kept window in Y, Angstrom")
    ap.add_argument("--center-x", type=float, default=0.0)
    ap.add_argument("--center-y", type=float, default=0.0)
    args = ap.parse_args()

    res = trim_patch(args.psf, args.pdb, args.out_prefix,
                      half_x=args.half_x, half_y=args.half_y,
                      center_x=args.center_x, center_y=args.center_y)
    if not res.ok:
        print(f"FAILED: {res.error}", file=sys.stderr)
        return 1

    print(f"Wrote {res.psf_path}")
    print(f"Wrote {res.pdb_path}")
    print(f"{res.n_atoms} atoms, box {res.box_dims[0]:.1f} x "
          f"{res.box_dims[1]:.1f} x {res.box_dims[2]:.1f} A")
    for resname, count in sorted(res.resname_counts.items()):
        print(f"  {resname}: {count}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
