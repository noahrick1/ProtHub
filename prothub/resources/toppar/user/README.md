# User topology / parameter drop-ins

Put your own CHARMM topology and parameter files here (`.rtf`, `.prm`, `.str`,
`.top`), for example CGenFF stream files for a ligand, or CHARMM36 lipid sets
you downloaded. ProtHub picks them up automatically when it builds a PSF.

Everything in this folder except `BEN.str` (needed by the bundled 3PTB
example) is ignored by git, so your files are never committed by accident. The
base CHARMM36 pool is not stored here; ProtHub downloads it on first use.
