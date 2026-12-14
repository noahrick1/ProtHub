"""ProtHub's core, Qt-free model/algorithm layer."""
# Register the custom selection keywords (ligands/ions/lipids) with MDAnalysis
# as a side effect of importing this package, so they work in every
# select_atoms -- moved to prothub/core/__init__.py rather than the top-level
# prothub/__init__.py specifically so it doesn't run as a side effect of
# `from prothub import viewer_boot` (prothub/app.py's deliberately-first,
# stdlib-only Qt/Chromium environment setup); every real use of
# select_atoms already goes through something under prothub.core anyway.
from prothub.core import mda_selections as _mda_selections  # noqa: F401
