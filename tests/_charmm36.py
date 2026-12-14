"""Shared gate for tests that need the CHARMM36 parameter (.prm) pool.

The pool is third-party content ProtHub downloads on first use (Structure
prep -> Download CHARMM36) and never ships in the repository, so a fresh
clone does not have it. A test that minimizes or converts a real CHARMM system
needs it; without it that test must skip, not fail.
"""
from prothub.builds.charmm import toppar as TP

POOL_SKIP = ("SKIP: CHARMM36 parameter pool not downloaded -- ProtHub fetches it on "
             "first use; this check needs it")


def have_pool() -> bool:
    return bool(TP.parameter_files())


TOPOLOGY_SKIP = ("SKIP: no CHARMM topology files (neither the downloaded CHARMM36 pool nor VMD's "
                 "bundled set) -- this check needs them")


def have_topologies() -> bool:
    """The base CHARMM topologies (ALA, TIP3, ...) come from the downloaded pool or from a VMD
    install; a machine with neither (e.g. a CI runner) has none."""
    return "ALA" in TP.known_residues()
