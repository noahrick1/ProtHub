"""Pick which engine builds the PSF, and validate whatever it produced.

ProtHub has two PSF backends with the same contract
(``generate_psf(universe, out_psf, patches=..., manage_disulfides=...,
resname_aliases=...) -> PSFResult``):

``psfgen``
    VMD's ``autopsf``/``psfgen`` (:mod:`prothub.builds.charmm.psfbuilder`). The
    long-standing default: it is what every existing ProtHub PSF was built
    with, and psfgen is the reference implementation the other backend is
    checked against. Needs VMD, which is proprietary and non-commercial-use
    only (see VMD.md).

``openmm``
    OpenMM's ``ForceField`` (:mod:`prothub.builds.charmm.openmm_psf`). No VMD, so it
    works on a machine that cannot install it -- but it reimplements what
    psfgen does, and covers less: see that module's "known limits".

Both are registered as the "psf" kind in :mod:`prothub.core.build_backends`
(the generic registry this module's own pattern was lifted into) so a
caller never has to know which one it got, and so that
:mod:`prothub.builds.charmm.validate` runs over the result either way -- a backend
checking its own output is worth much less than an independent check that
applies equally to both. The public functions below (``generate_psf``,
``backend_available``, ``available_backends``, ``default_backend``, the
``PSFGEN``/``OPENMM`` constants) are unchanged from before the registry
existed -- every caller keeps working exactly as it did.
"""
from __future__ import annotations

import shutil
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from . import psfbuilder, validate as validation
from ...core import build_backends as BB

PSFGEN = "psfgen"
OPENMM = "openmm"

BACKEND_LABELS: Dict[str, str] = {
    PSFGEN: "psfgen (VMD)",
    OPENMM: "OpenMM (no VMD)",
}

BACKEND_TOOLTIPS: Dict[str, str] = {
    PSFGEN: ("VMD's autopsf/psfgen — ProtHub's original and default PSF builder, "
             "and the reference the OpenMM backend is validated against. "
             "Requires VMD to be installed."),
    OPENMM: ("Builds the PSF with OpenMM instead of VMD, for machines where VMD "
             "isn't available. Verified to reproduce psfgen's output exactly on "
             "protein, disulfide, ligand, ion and heme-coordination test cases, "
             "but covers fewer situations — unusual residues or patches may fail "
             "here and still work via psfgen."),
}


def _psfgen_available() -> Tuple[bool, str]:
    if psfbuilder.find_vmd() is None:
        return False, ("VMD not found — see VMD.md, or: "
                       "conda install -c conda-forge vmd")
    return True, ""


def _openmm_available() -> Tuple[bool, str]:
    # Lazy import: OpenMM is a heavy, optional dependency -- this module is
    # imported often (any PSF-related UI action), so it must not force that
    # import just to check availability.
    from . import openmm_psf
    if not openmm_psf.HAVE_OPENMM:
        return False, ("OpenMM/ParmEd not installed — "
                       "conda install -c conda-forge openmm parmed")
    return True, ""


def _openmm_build(*args, **kwargs):
    from . import openmm_psf
    return openmm_psf.generate_psf(*args, **kwargs)


def _validate_psf_result(result, universe) -> list:
    if not (result.ok and result.psf_path):
        return []
    return validation.validate_psf(result.psf_path, universe, pdb_path=result.pdb_path)


BB.register(BB.BuildBackend(
    kind="psf", key=PSFGEN, label=BACKEND_LABELS[PSFGEN], tooltip=BACKEND_TOOLTIPS[PSFGEN],
    available=_psfgen_available, build=psfbuilder.generate_psf, validate=_validate_psf_result))
BB.register(BB.BuildBackend(
    kind="psf", key=OPENMM, label=BACKEND_LABELS[OPENMM], tooltip=BACKEND_TOOLTIPS[OPENMM],
    available=_openmm_available, build=_openmm_build, validate=_validate_psf_result))


def backend_available(name: str) -> Tuple[bool, str]:
    """``(available, reason)`` — ``reason`` explains what's missing when not."""
    b = BB.get("psf", name)
    if b is None:
        return False, f"unknown backend {name!r}"
    return b.available()


def available_backends() -> List[str]:
    """Backend keys that can actually run here, in preference order."""
    return [b.key for b in BB.available_backends("psf")]


def default_backend() -> str:
    """psfgen when VMD is present, else OpenMM.

    Deliberately conservative: psfgen stays the default wherever it works,
    because it is the reference implementation and every previously-built
    ProtHub PSF came from it. The OpenMM backend takes over only when VMD is
    genuinely unavailable, so a user who never had VMD gets a working
    build instead of an error.
    """
    b = BB.default_backend("psf")
    return b.key if b else PSFGEN


def generate_psf(universe, out_psf, patches=None, manage_disulfides: bool = False,
                 resname_aliases: Optional[Dict[str, str]] = None,
                 backend: Optional[str] = None, run_validation: bool = True,
                 confirm_segments=None):
    """Build a PSF with the chosen backend and check the result.

    ``backend``: ``"psfgen"``, ``"openmm"``, or ``None`` for
    :func:`default_backend`. An unavailable backend is reported through the
    returned ``PSFResult`` rather than raising, so a caller handles it the
    same way it handles any other build failure.

    Validation findings (see :mod:`prothub.builds.charmm.validate`) are prepended to
    ``result.warnings`` so existing callers surface them with no change;
    they never turn a successful build into a failed one, because some are
    legitimately explainable and the file is still the user's to judge.

    ``confirm_segments``, if given, is called as
    ``confirm_segments(List[psfbuilder.SegmentSummary])`` once the build has
    actually finished (whichever backend ran it) but before its output is
    moved to ``out_psf`` -- returning ``False`` cancels the build (the
    returned ``PSFResult`` has ``ok=False``, and nothing is written to
    ``out_psf``) instead of committing it. Segment assignment is a real
    decision the backend makes on the caller's behalf (autopsf's own
    resid-gap/geometry heuristics on the psfgen path -- see
    :mod:`prothub.builds.charmm.psfbuilder`'s module docstring), so this is the
    point to let the caller show the user what actually happened and get a
    chance to back out, rather than only after a file already exists at the
    chosen path. Both backends already just write wherever they're told, so
    this works identically for either -- building to a private temp location
    first and moving it into place only once confirmed, with no backend-
    specific code needed.
    """
    name = backend or default_backend()
    b = BB.get("psf", name)
    if b is None or not b.available()[0]:
        reason = b.available()[1] if b is not None else f"unknown backend {name!r}"
        return psfbuilder.PSFResult(False, error=f"PSF backend {name!r} unavailable: {reason}")

    out_psf = Path(out_psf)
    if confirm_segments is None:
        result = b.build(universe, out_psf, patches=patches,
                         manage_disulfides=manage_disulfides,
                         resname_aliases=resname_aliases)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_psf = Path(tmp) / out_psf.name
            result = b.build(universe, tmp_psf, patches=patches,
                             manage_disulfides=manage_disulfides,
                             resname_aliases=resname_aliases)
            if not result.ok:
                return result
            segments = psfbuilder.summarize_psf_segments(result.psf_path)
            if not confirm_segments(segments):
                return psfbuilder.PSFResult(False, error="cancelled by user")
            out_pdb = out_psf.with_suffix(".pdb")
            out_psf.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(result.psf_path), str(out_psf))
            shutil.move(str(result.pdb_path), str(out_pdb))
            result.psf_path, result.pdb_path = out_psf, out_pdb

    if run_validation and b.validate:
        findings = b.validate(result, universe)
        if findings:
            result.warnings = [str(f) for f in findings] + list(result.warnings)
    return result
