"""Explicit lipid-bilayer embedding: fit a protein into a pre-built membrane
patch instead of packing lipids around it fresh (packing is far too slow for
an interactive tool — see ``literature/notes.md``'s ``SchottVerdugo2019``
entry, and ``docs/IMPLICIT_MEMBRANE.md`` for the *implicit*, no-real-lipids
alternative this module is not).

Four stages:

- :func:`trim_patch` — offline data-prep: cut a small, centered rectangular
  window out of a large reference membrane system (e.g. a CHARMM-GUI
  Membrane Builder box), keeping whole residues only, so the result is a
  manageable patch worth bundling as a preset (see
  ``scripts/trim_membrane_patch.py`` and ``prothub/resources/membranes/``).
- :func:`tile_patch` — optional, request-time: a bundled patch is one small
  periodic unit, too small on its own to surround a large membrane protein
  (a multi-pass GPCR, say) with a realistic bilayer belt. Since every patch
  is a real, equilibrated periodic system, it tiles seamlessly with itself
  at its own real box size (:func:`preset_box_xy`) — the same technique
  used elsewhere to extend a small equilibrated bilayer. Combines N×M
  copies via :func:`prothub.core.merge.merge_component_psfs`, the same
  merge :func:`embed` itself uses below. A no-op when the request fits in
  one unit, so the common case pays nothing extra.
- :func:`plan_embed` — pure numpy/MDAnalysis: orient a bundled (or tiled)
  patch onto a protein's inferred (or manually set) membrane plane and work
  out which patch residues clash with the protein and must be dropped. No
  subprocess, so it is fast enough to re-run on every UI "Preview" as long
  as the patch itself was already loaded.
- :func:`embed` — commit: trim the planned patch down to its kept atoms via
  ``mda.Merge`` (no subprocess, no PSF needed on either side), then hand the
  protein and patch components to :func:`prothub.core.merge.build_merge_command`
  — ProtHub's own merge algorithm (segid/chain de-collision plus, when both
  sides already have one, a psfgen ``readpsf`` PSF concatenation) — rather
  than writing a second, bespoke merge here. The merged result has no PSF of
  its own until Generate PSF is run on it, same as any other atom-subset
  structure in this codebase.

Patches are authored flat, by convention: membrane normal along +Z, midplane
through the origin. :func:`plan_embed` rotates/translates a *copy* of the
patch onto the protein's real plane; the patch's own PSF topology (bonds,
angles, impropers, any patches already applied) is never touched, only
coordinates and which residues survive.
"""
from __future__ import annotations

import json
import math
import subprocess
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from ..builds.charmm.psfbuilder import find_vmd
from .implicit_membrane import MembraneModel
from prothub import settings
from prothub.core import tunables as _t

_DEFAULT_BOUNDARY = _t.value("membrane_embed.boundary")

# The convention every bundled patch is built to: flat, normal +Z, midplane
# through the origin (see scripts/trim_membrane_patch.py).
_PATCH_NORMAL = np.array([0.0, 0.0, 1.0])
_PATCH_CENTER = np.array([0.0, 0.0, 0.0])

_SELECT_TCL = r"""mol new {__PSF__} type psf waitfor all
mol addfile {__PDB__} type pdb waitfor all
set sel [atomselect top "__SELECTION__"]
set n [$sel num]
if {$n == 0} {
  puts "SELECT_STATUS_ERROR empty selection"
} else {
  $sel writepsf {__OUTPSF__}
  $sel writepdb {__OUTPDB__}
  puts "SELECT_STATUS_OK $n"
}
exit
"""


@dataclass
class TrimResult:
    ok: bool
    psf_path: Optional[Path] = None
    pdb_path: Optional[Path] = None
    n_atoms: int = 0
    resname_counts: dict = field(default_factory=dict)
    box_dims: tuple = (0.0, 0.0, 0.0)
    warnings: List[str] = field(default_factory=list)
    error: str = ""
    log: str = ""


def write_selection(psf_path, pdb_path, selection: str, out_prefix) -> TrimResult:
    """Write a self-consistent PSF+PDB for the atoms matching a VMD
    ``atomselect`` expression against ``psf_path``/``pdb_path`` (bonds,
    angles etc. referencing a dropped atom are dropped with it — VMD's own
    ``writepsf`` behaviour on a subset selection). Never raises."""
    vmd = find_vmd()
    if not vmd:
        return TrimResult(False, error="VMD not found (needed to subset the PSF/PDB). "
                           "See VMD.md, or: conda install -c conda-forge vmd")
    psf_path, pdb_path = Path(psf_path).resolve(), Path(pdb_path).resolve()
    if not psf_path.exists() or not pdb_path.exists():
        return TrimResult(False, error=f"Input PSF/PDB not found: {psf_path}, {pdb_path}")

    out_prefix = Path(out_prefix).resolve()
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    out_psf, out_pdb = out_prefix.with_suffix(".psf"), out_prefix.with_suffix(".pdb")
    script = out_prefix.parent / f"{out_prefix.name}_select.tcl"
    script.write_text(
        _SELECT_TCL.replace("__PSF__", str(psf_path))
                   .replace("__PDB__", str(pdb_path))
                   .replace("__SELECTION__", selection)
                   .replace("__OUTPSF__", str(out_psf))
                   .replace("__OUTPDB__", str(out_pdb))
    )
    try:
        proc = subprocess.run([vmd, "-dispdev", "text", "-e", str(script)],
                              cwd=str(out_prefix.parent), capture_output=True,
                              text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return TrimResult(False, error="VMD subset write timed out")
    log = proc.stdout + "\n" + proc.stderr

    if not out_psf.exists() or "SELECT_STATUS_OK" not in log:
        return TrimResult(False, error=_extract_error(log), log=log)

    n_atoms, counts = resname_counts(out_psf)
    box_dims = _box_dims(out_pdb)
    return TrimResult(True, out_psf, out_pdb, n_atoms, counts, box_dims, log=log)


def trim_patch(psf_path, pdb_path, out_prefix, half_x: float, half_y: float,
                center_x: float = 0.0, center_y: float = 0.0) -> TrimResult:
    """Cut a ``2*half_x`` by ``2*half_y`` Å window centered at
    ``(center_x, center_y)`` out of a larger membrane system, keeping whole
    residues only (a residue is kept iff any of its atoms fall inside the
    window — no atom is split from the rest of its own residue). Writes
    ``{out_prefix}.psf``/``.pdb``. Never raises."""
    selection = (f"same residue as (abs(x - ({float(center_x)})) < {float(half_x)} "
                 f"and abs(y - ({float(center_y)})) < {float(half_y)})")
    return write_selection(psf_path, pdb_path, selection, out_prefix)


def resname_counts(psf: Path) -> Tuple[int, dict]:
    try:
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(psf))
        counts: dict = {}
        for res in u.residues:
            counts[res.resname] = counts.get(res.resname, 0) + 1
        return int(u.atoms.n_atoms), counts
    except Exception:
        return 0, {}


def _box_dims(pdb: Path) -> tuple:
    try:
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            u = mda.Universe(str(pdb))
        extent = u.atoms.positions.max(axis=0) - u.atoms.positions.min(axis=0)
        return tuple(round(float(v), 1) for v in extent)
    except Exception:
        return (0.0, 0.0, 0.0)


def _extract_error(log: str) -> str:
    lines = [l.strip() for l in log.splitlines()
             if any(k in l.lower() for k in
                    ("error", "failed", "aborting", "can't", "couldn't", "no atom"))]
    return "\n".join(dict.fromkeys(lines[-8:])) or "VMD did not produce output (see log)."


# --------------------------------------------------------------- presets

@dataclass
class MembranePreset:
    key: str
    label: str
    description: str
    patch_dir: Path
    citation_key: str = ""
    # At most one of these two is set (both empty -> built offline by hand,
    # like pope_bilayer; see scripts/trim_membrane_patch.py). Never bundled
    # into the repo either way -- see .gitignore's
    # prothub/resources/membranes/ entry and membrane_download.py's own
    # module docstring for why.
    #
    # Non-empty -> membrane_download.download_limonada_patch can fetch this
    # one automatically (a stable, unauthenticated per-entry ZIP on
    # limonada.univ-reims.fr).
    download_url: str = ""
    # Non-empty (a CHARMM-GUI archive type code, e.g. "G-IM", "MOM") ->
    # membrane_download.download_charmmgui_archive_patch can fetch this one
    # automatically from charmm-gui.org's own biomembrane archive.
    charmmgui_archive_type: str = ""

    def is_downloadable(self) -> bool:
        """Whether some prothub.core.membrane_download function can fetch
        this preset automatically (as opposed to pope_bilayer's manually-run
        scripts/trim_membrane_patch.py)."""
        return bool(self.download_url or self.charmmgui_archive_type)

    @property
    def psf_path(self) -> Path:
        return self.patch_dir / "patch.psf"

    @property
    def pdb_path(self) -> Path:
        return self.patch_dir / "patch.pdb"

    def available(self) -> bool:
        return self.psf_path.exists() and self.pdb_path.exists()


# relocatable via the downloads_dir setting (prothub.settings.downloads_subdir),
# shared with rcsb_fetch's cache and the CHARMM36 toppar pool.
_MEMBRANES_DIR = settings.downloads_subdir(
    "membranes", Path(__file__).resolve().parent.parent / "resources" / "membranes")

MEMBRANE_PRESETS: Dict[str, MembranePreset] = {
    "pope_bilayer": MembranePreset(
        key="pope_bilayer",
        label="POPE bilayer (symmetric)",
        description="Single-component POPE bilayer, bare (no water/ions -- "
                     "solvate the embedded system afterwards via the "
                     "Waterbox panel), ~120x123x47 Å. Cut from a CHARMM-GUI "
                     "Membrane Builder box's pre-solvation lipid assembly "
                     "(step4_lipid) via scripts/trim_membrane_patch.py -- "
                     "packed and briefly relaxed by CHARMM-GUI, not yet "
                     "through a full MD equilibration protocol.",
        patch_dir=_MEMBRANES_DIR / "pope_bilayer",
    ),
    "pseudomonas_aeruginosa": MembranePreset(
        key="pseudomonas_aeruginosa",
        label="P. aeruginosa inner membrane (planktonic)",
        description="Symmetric bacterial inner-membrane model: POPE 35.6%, "
                     "PCPG 24.4%, POPG 17.8%, PCPE 13.3%, DPPE 8.9% per "
                     "leaflet, bare (water/ions stripped on download -- "
                     "solvate via the Waterbox panel). A real, 400 ns-"
                     "equilibrated system (Yu & Klauda 2018), not a fresh "
                     "unequilibrated pack.",
        patch_dir=_MEMBRANES_DIR / "pseudomonas_aeruginosa",
        citation_key="YuKlauda2018",
        download_url="https://limonada.univ-reims.fr/media/membranes/"
                      "LIM16_Pseudomonas_aeruginosa_planktonic.zip",
    ),
    "stratum_corneum": MembranePreset(
        key="stratum_corneum",
        label="Stratum corneum (T16)",
        description="Simplified skin-barrier lipid matrix: ceramide "
                     "(SPCE) 34%, cholesterol 33%, lignoceric acid (free "
                     "fatty acid) 33%, bare (water/ions stripped on "
                     "download). A real, 350 ns-equilibrated system (Wang "
                     "et al. 2018), not a fresh unequilibrated pack.",
        patch_dir=_MEMBRANES_DIR / "stratum_corneum",
        citation_key="Wang2018a",
        download_url="https://limonada.univ-reims.fr/media/membranes/"
                      "LIM21_Stratum_Corneum_T16.zip",
    ),
}


def _charmmgui_archive_preset(key: str, label: str, biology: str,
                              archive_type: str) -> MembranePreset:
    """Shared boilerplate for a CHARMM-GUI biomembrane-archive preset --
    the realistic membrane systems from Pogozheva et al. 2022 are
    fetched the same way (see membrane_download.download_charmmgui_archive_patch):
    the real equilibrated/production snapshot and its matching PSF, bare
    (water/ions stripped on download -- solvate via the Waterbox panel
    afterwards), not a fresh unequilibrated pack. LPS/lipid-A and other
    non-standard chemistry (the two gram-negative presets) comes through
    as-built -- subsetting an already-built PSF, not reconstructing
    topology from ProtHub's own vendored CHARMM36 pool."""
    return MembranePreset(
        key=key, label=label,
        description=f"{biology} From CHARMM-GUI's own biomembrane archive "
                    "(Pogozheva et al. 2022): the real equilibrated/"
                    "production snapshot and its matching PSF, bare "
                    "(water/ions stripped on download), not a fresh "
                    "unequilibrated pack.",
        patch_dir=_MEMBRANES_DIR / key,
        citation_key="Pogozheva2022, Jo2008",
        charmmgui_archive_type=archive_type,
    )


def _charmmgui_archive_presets() -> Dict[str, MembranePreset]:
    """The systems from CHARMM-GUI's biomembrane archive that ProtHub offers
    (charmm-gui.org/?doc=archive&lib=biomembrane), keyed the same way
    MEMBRANE_PRESETS itself is."""
    entries = [
        # -- eukaryotic --
        ("mammalian_plasma_membrane", "Mammalian plasma membrane",
         "Realistic asymmetric mammalian plasma membrane.", "PMm"),
        ("fungal_plasma_membrane", "Fungal plasma membrane",
         "Realistic asymmetric fungal plasma membrane.", "PMf"),
        ("mammalian_er", "Mammalian endoplasmic reticulum",
         "Mammalian endoplasmic reticulum membrane.", "ERm"),
        ("fungal_er", "Fungal endoplasmic reticulum",
         "Fungal endoplasmic reticulum membrane.", "ERf"),
        ("mammalian_golgi", "Mammalian Golgi",
         "Mammalian Golgi membrane.", "GOLm"),
        ("fungal_golgi", "Fungal Golgi",
         "Fungal Golgi membrane.", "GOLf"),
        ("mammalian_endosome", "Mammalian endosome",
         "Mammalian endosomal membrane.", "ENDm"),
        ("mammalian_lysosome", "Mammalian lysosome",
         "Mammalian lysosomal membrane.", "LYSm"),
        ("plant_vacuole", "Plant vacuole",
         "Plant vacuole (tonoplast) membrane.", "VAC"),
        ("mitochondrial_outer", "Mitochondrial outer membrane",
         "Mitochondrial outer membrane.", "MOM"),
        ("mitochondrial_inner", "Mitochondrial inner membrane",
         "Mitochondrial inner membrane (cristae).", "MIM"),
        ("plant_thylakoid", "Plant/algal thylakoid",
         "Plant/algal thylakoid membrane (photosynthesis).", "THYp"),
        # -- prokaryotic --
        ("bacterial_thylakoid", "Eubacterial thylakoid",
         "Eubacterial (cyanobacterial) thylakoid membrane (photosynthesis).", "THYb"),
        ("gram_negative_inner", "Gram-negative bacteria, inner membrane",
         "Realistic asymmetric gram-negative bacterial inner (cytoplasmic) "
         "membrane -- multiple POPE/POPG/cardiolipin acyl-chain variants.", "G-IM"),
        ("gram_negative_outer", "Gram-negative bacteria, outer membrane",
         "Realistic asymmetric gram-negative bacterial outer membrane -- "
         "E. coli lipid A + core oligosaccharide (LPS) in the outer "
         "leaflet, phospholipids (PE/PG/cardiolipin) in the inner leaflet.", "G-OM"),
        ("gram_positive", "Gram-positive bacteria membrane",
         "Gram-positive bacterial membrane.", "G+PM"),
        # -- archaeal --
        ("archaeal", "Archaeal cell membrane",
         "Archaeal cell membrane.", "aPM"),
    ]
    return {key: _charmmgui_archive_preset(key, label, biology, archive_type)
           for key, label, biology, archive_type in entries}


MEMBRANE_PRESETS.update(_charmmgui_archive_presets())


def available_presets() -> List[MembranePreset]:
    """Presets whose patch files actually exist on disk. Patches are
    gitignored (see .gitignore, ``prothub/resources/membranes/``), so a
    fresh checkout has none until either fetched (see
    :mod:`prothub.core.membrane_download`, for a preset with a
    ``download_url``) or, for ``pope_bilayer``, built by hand via
    ``scripts/trim_membrane_patch.py``."""
    return [p for p in MEMBRANE_PRESETS.values() if p.available()]


def load_patch(preset: MembranePreset):
    """The bundled patch as a fresh MDAnalysis Universe."""
    return load_patch_files(preset.psf_path, preset.pdb_path)


def load_patch_files(psf_path: Path, pdb_path: Path):
    """Same as :func:`load_patch`, but for an explicit PSF/PDB pair rather
    than a registered preset -- used for a :func:`tile_patch` result, which
    is not itself a :class:`MembranePreset`."""
    import MDAnalysis as mda
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return mda.Universe(str(psf_path), str(pdb_path))


_EXTENT_PERCENTILE = 98.0  # see patch_half_extent's docstring


def patch_half_extent(preset: MembranePreset) -> Tuple[float, float]:
    """``(half_x, half_y)`` — the bundled patch's own footprint in its
    canonical frame (built centered at the origin, normal +Z; see
    :func:`trim_patch`). Coordinates only (no PSF/bond parsing), so it's
    cheap enough to call whenever the UI's preset choice changes. No longer
    the hard cap on a :func:`plan_embed` request -- :func:`tile_patch` can
    now go past one unit by replicating the patch (see :func:`preset_box_xy`).

    The 98th percentile of ``|x|``/``|y|``, not the raw maximum: a real
    membrane patch's outermost couple of Å is typically a sparse scattering
    of a handful of lipids' farthest-reaching tail atoms, not the dense bulk
    (confirmed on a real preset: bins right at the raw max held ~10% of a
    bulk bin's atom count). Tiling at the *raw-max*-derived spacing puts two
    of those sparse edges against each other at the seam, which is a real,
    visible density dip in the tiled result — reported directly as "massive
    gaps between the tiles" — not a rendering artifact. The 98th percentile
    empirically closes it almost exactly (measured seam-vs-bulk density
    ratio: 0.31 at the raw max → 1.00 at the 98th percentile) at the cost of
    a handful of that sparse tail's atoms now landing just past the tile
    boundary — a minor clash of the same kind :func:`plan_embed`'s
    protein-side clash-trim already produces and leaves for post-embed
    minimization, not a new failure mode. This also tightens the *untiled*
    default "one unit" size shown in the UI, which is a genuine improvement
    there too, not just a tiling side effect."""
    import MDAnalysis as mda
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # format=: a bare extension-based guess still probes every registered
        # parser (including MDAnalysis.converters.ParmEdParser) for a competing
        # claim on this format, and ParmEdParser's own check imports all of
        # ParmEd -- which imports PyRosetta -- just to answer that. Multiple
        # real seconds, paid by this one call alone since it runs eagerly
        # whenever the Modeling tab's membrane-preset UI is (re)built,
        # including at every app startup.
        # to_guess=(): skips mass/type guessing MDAnalysis otherwise does by
        # default -- genuinely unused below (only positions are read), and
        # not free on a real bilayer patch's tens of thousands of atoms.
        u = mda.Universe(str(preset.pdb_path), format="PDB", to_guess=())
    pos = u.atoms.positions
    return (float(np.percentile(np.abs(pos[:, 0]), _EXTENT_PERCENTILE)),
            float(np.percentile(np.abs(pos[:, 1]), _EXTENT_PERCENTILE)))


def preset_box_xy(preset: MembranePreset) -> Tuple[float, float]:
    """``(box_x, box_y)`` — the patch's own periodic repeat length in the
    membrane plane: the real simulation box size, read from
    ``{patch_dir}/box.json`` when the download pipeline recorded one
    (:mod:`prothub.core.membrane_download` parses CHARMM-GUI's
    ``step3_size.str`` / Limonada's ``.crd`` header at download time -- both
    already inside data it fetches anyway, no extra request). Falls back to
    ``2 * patch_half_extent(preset)`` (the patch's own atom bounding box)
    when unknown -- a close proxy for a properly-packed bilayer with lipids
    filling the box edge to edge, but not necessarily bit-exact, unlike the
    real recorded box size."""
    box_file = preset.patch_dir / "box.json"
    if box_file.exists():
        try:
            data = json.loads(box_file.read_text())
            x, y = float(data["x"]), float(data["y"])
            if x > 0 and y > 0:
                return x, y
        except Exception:
            pass
    half_x, half_y = patch_half_extent(preset)
    return 2.0 * half_x, 2.0 * half_y


@dataclass
class TileResult:
    ok: bool
    psf_path: Optional[Path] = None
    pdb_path: Optional[Path] = None
    nx: int = 1
    ny: int = 1
    box_x: float = 0.0
    box_y: float = 0.0
    error: str = ""
    log: str = ""


def tile_patch(preset: MembranePreset, target_x: float, target_y: float,
               out_dir) -> TileResult:
    """Build an effective patch covering at least ``target_x`` by
    ``target_y`` Å (full width) by replicating ``preset``'s own patch on a
    grid spaced by its real periodic box (:func:`preset_box_xy`) — the same
    technique used elsewhere to extend a small equilibrated bilayer, valid
    because a periodic system tiles seamlessly with itself by construction
    (that is what periodic boundary conditions mean). A no-op — returns
    ``preset``'s own ``psf_path``/``pdb_path`` unchanged, no VMD call — when
    one copy already covers the request, so the common case (a patch sized
    at or under one unit) pays no extra cost.

    Combines the identical topology N×M times via
    :func:`prothub.core.merge.merge_component_psfs` — ProtHub's own merge
    algorithm (the same one :func:`prothub.core.merge.build_merge_command`
    uses for combining *different* components), reused here for copies of
    the same one, rather than a second, bespoke VMD call. No inter-tile
    clash trimming: when the real box size is known, tile N and tile N+1
    abut exactly as the original periodic simulation would continue, so
    there is nothing to trim; when it's only the bounding-box
    approximation, any residual seam overlap is the same kind of local
    boundary defect :func:`plan_embed`'s protein-side clash-trim already
    leaves for post-embed minimization to heal, not a new failure mode.
    Never raises."""
    if not preset.available():
        return TileResult(False, error=f"'{preset.key}' is not downloaded yet.")
    box_x, box_y = preset_box_xy(preset)
    if box_x <= 0 or box_y <= 0:
        return TileResult(False, error=f"'{preset.key}' has no usable extent to tile.")
    nx = max(1, math.ceil(float(target_x) / box_x))
    ny = max(1, math.ceil(float(target_y) / box_y))
    if nx == 1 and ny == 1:
        return TileResult(True, psf_path=preset.psf_path, pdb_path=preset.pdb_path,
                          nx=1, ny=1, box_x=box_x, box_y=box_y)

    from .assembly import Component
    from .merge import merge_component_psfs
    import MDAnalysis as mda

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        base = mda.Universe(str(preset.pdb_path))
    base_pos = base.atoms.positions.astype(float)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    comps = []
    for i in range(nx):
        for j in range(ny):
            dx = (i - (nx - 1) / 2.0) * box_x
            dy = (j - (ny - 1) / 2.0) * box_y
            tile_pdb = out_dir / f"tile_{i}_{j}.pdb"
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                tile_u = mda.Merge(base.atoms)
                tile_u.atoms.positions = base_pos + np.array([dx, dy, 0.0])
                tile_u.atoms.write(str(tile_pdb))
            comp = Component(f"tile_{i}_{j}", tile_u)
            comp.psf_path, comp.psf_pdb_path = preset.psf_path, tile_pdb
            comps.append(comp)

    res = merge_component_psfs(comps)
    if res is None:
        return TileResult(False, error=f"'{preset.key}' has no attached PSF to tile.")
    if not res.ok:
        return TileResult(False, error=f"Could not tile '{preset.key}' to "
                          f"{nx}×{ny}: {res.error}", log=res.log)
    return TileResult(True, psf_path=res.psf_path, pdb_path=res.pdb_path,
                      nx=nx, ny=ny, box_x=box_x, box_y=box_y, log=res.log)


# ----------------------------------------------------------- orient + trim

def _rotation_to_align(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation matrix mapping unit vector ``a`` onto unit vector ``b``
    (Rodrigues' formula). Identity if already aligned; a 180° flip about an
    arbitrary axis perpendicular to ``a`` if exactly opposed."""
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    s = float(np.linalg.norm(v))
    if s < 1e-10:
        if c > 0:
            return np.eye(3)
        perp = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        axis = np.cross(a, perp)
        axis = axis / np.linalg.norm(axis)
        return 2 * np.outer(axis, axis) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * ((1 - c) / (s * s))


@dataclass
class FootprintPreview:
    protein_center: Tuple[float, float, float]
    protein_half_x: float
    protein_half_y: float


def estimate_footprint(protein_universe, plane: MembraneModel) -> FootprintPreview:
    """Cheap, geometry-only sanity check for a membrane-embedding request:
    the protein's own in-plane footprint, so the UI can show it against the
    requested patch size before paying for :func:`tile_patch`/:func:`plan_embed`
    (real patch tiling, a psfgen merge, and per-atom clash detection -- all
    of which :func:`embed` already has to do once anyway, but is wasted work
    to redo on every patch-size/plane tweak just to show a rough preview).
    No patch atoms loaded at all: only the protein's own atoms, already in
    memory, projected onto an arbitrary in-plane basis built from
    ``plane.normal`` (same construction as the viewer's own membrane-slab
    overlay). Restricted to atoms within the membrane slab itself
    (``|displacement along normal| <= plane.half_thickness``) when any fall
    inside it -- those are the ones that actually compete with the patch for
    space -- falling back to every atom otherwise (e.g. before the plane is
    well placed). Never raises."""
    normal = np.asarray(plane.normal, dtype=float)
    normal = normal / np.linalg.norm(normal)
    ref = np.array([0.0, 0.0, 1.0]) if abs(normal[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(ref, normal)
    u = u / np.linalg.norm(u)
    v = np.cross(normal, u)

    center = np.asarray(plane.center, dtype=float)
    disp = protein_universe.atoms.positions.astype(float) - center
    along_n = disp @ normal
    in_slab = np.abs(along_n) <= float(plane.half_thickness)
    sel_disp = disp[in_slab] if np.any(in_slab) else disp

    proj_u = sel_disp @ u
    proj_v = sel_disp @ v
    off_u = float((proj_u.max() + proj_u.min()) / 2.0)
    off_v = float((proj_v.max() + proj_v.min()) / 2.0)
    half_u = float((proj_u.max() - proj_u.min()) / 2.0)
    half_v = float((proj_v.max() - proj_v.min()) / 2.0)

    protein_center = tuple((center + off_u * u + off_v * v).tolist())
    return FootprintPreview(protein_center=protein_center, protein_half_x=half_u, protein_half_y=half_v)


@dataclass
class EmbedPlan:
    ok: bool
    preset_key: str = ""
    plane: Optional[MembraneModel] = None
    boundary: float = _DEFAULT_BOUNDARY
    half_x: Optional[float] = None         # patch footprint actually requested, or None = full patch
    half_y: Optional[float] = None
    patch_universe: object = None          # transformed (rotated/translated), *untrimmed*
    keep_mask: object = None               # bool array over patch_universe.atoms, True = keep
    n_kept_residues: int = 0
    removed_by_resname: dict = field(default_factory=dict)
    n_oversize_residues: int = 0           # of the removed, how many only for being outside half_x/half_y
    n_clash_residues: int = 0              # of the removed, how many only/also for clashing the protein
    warnings: List[str] = field(default_factory=list)
    error: str = ""

    def n_removed_residues(self) -> int:
        return sum(self.removed_by_resname.values())


def plan_embed(protein_universe, patch_universe, plane: MembraneModel,
               preset_key: str = "", boundary: float = _DEFAULT_BOUNDARY,
               half_x: Optional[float] = None, half_y: Optional[float] = None) -> EmbedPlan:
    """Rotate/translate a copy of ``patch_universe`` from its canonical flat
    frame (normal +Z through the origin) onto ``plane``, then work out which
    whole patch residues survive: dropped if any atom falls outside the
    requested ``half_x``/``half_y`` footprint (measured in the patch's own
    canonical frame, *before* the rotation — cropping there means "patch
    size" always means the same thing regardless of which way the plane
    ends up facing, and needs no arbitrary in-plane basis) or within
    ``boundary`` Å of any protein atom. ``half_x``/``half_y`` left ``None``
    keeps the whole patch (only clash-trimmed) — the previous behaviour.

    Pure numpy/MDAnalysis — no subprocess — so it is cheap to call on every
    UI "Preview" as long as ``patch_universe`` was already loaded (tiling
    itself, when needed, is the caller's job before this). Never raises."""
    if plane is None:
        return EmbedPlan(False, error="No membrane plane -- infer or set one first.")
    try:
        import MDAnalysis as mda
        from MDAnalysis.lib.distances import capped_distance
    except Exception as exc:
        return EmbedPlan(False, error=f"MDAnalysis not available: {exc}")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        transformed = mda.Merge(patch_universe.atoms)
        if not hasattr(transformed.atoms, "tempfactors"):
            transformed.add_TopologyAttr("tempfactors")

    # Footprint crop, still in the canonical (pre-rotation) frame.
    canon_pos = transformed.atoms.positions.astype(float)
    oversize_mask = np.zeros(canon_pos.shape[0], dtype=bool)
    if half_x is not None:
        oversize_mask |= np.abs(canon_pos[:, 0]) > float(half_x)
    if half_y is not None:
        oversize_mask |= np.abs(canon_pos[:, 1]) > float(half_y)

    normal = np.asarray(plane.normal, dtype=float)
    normal = normal / np.linalg.norm(normal)
    R = _rotation_to_align(_PATCH_NORMAL, normal)
    pos = (R @ (canon_pos - _PATCH_CENTER).T).T + np.asarray(plane.center, dtype=float)
    transformed.atoms.positions = pos

    protein_pos = protein_universe.atoms.positions.astype(float)
    if protein_pos.size == 0 or pos.size == 0:
        return EmbedPlan(False, error="Empty protein or patch selection.")

    pairs, _dists = capped_distance(pos, protein_pos, max_cutoff=float(boundary),
                                     return_distances=True)
    clash_atoms = np.unique(pairs[:, 0]).astype(int) if len(pairs) else np.array([], dtype=int)
    clash_mask = np.zeros(pos.shape[0], dtype=bool)
    clash_mask[clash_atoms] = True

    resindices = transformed.atoms.resindices
    oversize_resindices = set(np.unique(resindices[oversize_mask]).tolist())
    clash_resindices = set(np.unique(resindices[clash_mask]).tolist())
    drop_resindices = oversize_resindices | clash_resindices
    drop_resindices |= _bonded_partners(transformed, drop_resindices)
    keep_mask = np.array([ri not in drop_resindices for ri in resindices], dtype=bool)

    removed_by_resname: dict = {}
    n_oversize = n_clash = 0
    for res in transformed.residues:
        ri = res.resindex
        if ri in drop_resindices:
            removed_by_resname[res.resname] = removed_by_resname.get(res.resname, 0) + 1
            n_oversize += ri in oversize_resindices
            n_clash += ri in clash_resindices
    n_kept_residues = len(transformed.residues) - len(drop_resindices)

    return EmbedPlan(True, preset_key=preset_key, plane=plane, boundary=float(boundary),
                     half_x=half_x, half_y=half_y,
                     patch_universe=transformed, keep_mask=keep_mask,
                     n_kept_residues=n_kept_residues, removed_by_resname=removed_by_resname,
                     n_oversize_residues=n_oversize, n_clash_residues=n_clash)


def _bonded_partners(universe, dropped: set) -> set:
    """Residues covalently bonded, across residue boundaries, to a residue in
    ``dropped`` -- followed transitively. A glycolipid is two residues (a
    sugar and its ceramide), so trimming whole residues one at a time can keep
    one half and drop the other, leaving a sugar with no lipid under it."""
    if not dropped or not hasattr(universe, "bonds") or len(universe.bonds) == 0:
        return set()
    pairs = universe.bonds.to_indices()
    ri = universe.atoms.resindices
    a, b = ri[pairs[:, 0]], ri[pairs[:, 1]]
    cross = a != b
    links: dict = {}
    for x, y in zip(a[cross].tolist(), b[cross].tolist()):
        links.setdefault(x, set()).add(y)
        links.setdefault(y, set()).add(x)
    out: set = set()
    frontier = list(dropped)
    while frontier:
        for nb in links.get(frontier.pop(), ()):
            if nb not in dropped and nb not in out:
                out.add(nb)
                frontier.append(nb)
    return out


@dataclass
class EmbedResult:
    ok: bool
    command: object = None       # a commands.AddComponent, undoable, not yet applied
    n_atoms: int = 0
    error: str = ""


def _unify_segid(universe, segid: str = "MEMB"):
    """Rebuild ``universe`` with every residue mapped into a single segment
    named ``segid``, renumbering resids 1..N so every (segid, resid) pair
    stays unique. Some of the bundled/downloaded CHARMM-GUI biomembrane
    presets split one conceptual lipid patch across dozens of internal
    bookkeeping segids (confirmed directly: ``fungal_plasma_membrane`` alone
    has 55, ``GLPA1``..``GLPA18`` etc., versus the single ``MEMB`` segid every
    plain lipid-only preset already uses) -- nothing in this codebase reads
    those segid values semantically, but :func:`prothub.core.merge.merge_universes`
    hands out one fresh chain letter per *segment*, so left uncollapsed the
    merged protein+patch system ends up looking split into dozens of chains
    for no real reason.

    Renaming an existing segment's segid (``AtomGroup.segments.segids = ...``,
    or even ``mda.Merge`` of atoms that already share one segid string)
    never reduces the number of *Segment objects* -- confirmed empirically:
    both leave the original segment count exactly as it was. Collapsing
    segment count genuinely requires building a fresh topology with
    ``n_segments=1`` from the start, which is what this does. Bonds are not
    carried over -- this module's own patch-trim step already doesn't need
    them (see :func:`embed`), since the result has no PSF until Generate PSF
    runs on it fresh regardless."""
    import MDAnalysis as mda
    n_atoms = universe.atoms.n_atoms
    n_res = universe.residues.n_residues
    new = mda.Universe.empty(
        n_atoms, n_residues=n_res, n_segments=1,
        atom_resindex=universe.atoms.resindices,
        residue_segindex=np.zeros(n_res, dtype=int),
        trajectory=True)
    new.add_TopologyAttr("names", universe.atoms.names)
    new.add_TopologyAttr("types", universe.atoms.types)
    new.add_TopologyAttr("resnames", universe.residues.resnames)
    new.add_TopologyAttr("resids", np.arange(1, n_res + 1))
    new.add_TopologyAttr("segids", [segid])
    if hasattr(universe.atoms, "masses"):
        new.add_TopologyAttr("masses", universe.atoms.masses)
    if hasattr(universe.atoms, "charges"):
        new.add_TopologyAttr("charges", universe.atoms.charges)
    new.atoms.positions = universe.atoms.positions
    return new


def embed(assembly, protein_component, plan: EmbedPlan,
          preset: MembranePreset, name: str = "membrane_system") -> EmbedResult:
    """Commit an :class:`EmbedPlan`: trim ``plan.patch_universe`` down to its
    kept atoms via ``mda.Merge`` — the same bond-subsetting mechanism
    :func:`prothub.core.merge.build_merge_from_selections` already uses for
    an arbitrary atom subset — collapse the result onto a single segid (see
    :func:`_unify_segid`), then hand the protein and the trimmed patch to
    :func:`prothub.core.merge.build_merge_command`. No subprocess: unlike
    :func:`trim_patch`, this step never needs to *write* a PSF file (there is
    no such thing as an MDAnalysis PSF writer, only a reader), only to pick
    which atoms survive, so — like any other selection-based subset in this
    codebase — the merged result carries no PSF of its own until Generate
    PSF is run on it (:func:`prothub.core.merge.build_merge_command` already
    falls back to this whenever either input lacks a PSF). Returns an
    undoable command the caller still has to run; never raises."""
    if not plan.ok or plan.patch_universe is None or plan.keep_mask is None:
        return EmbedResult(False, error=plan.error or "Plan is not valid.")

    try:
        import MDAnalysis as mda
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            lipid_universe = mda.Merge(plan.patch_universe.atoms[plan.keep_mask])
            lipid_universe = _unify_segid(lipid_universe)
    except Exception as exc:
        return EmbedResult(False, error=f"Could not trim the patch: {exc}")

    from .assembly import Component
    lipid_component = Component(f"{preset.key}_patch", lipid_universe)

    from .merge import build_merge_command
    cmd = build_merge_command(assembly, [protein_component, lipid_component], name=name)
    if cmd is None:
        return EmbedResult(False, error="Merge needs both the protein and the patch.")
    return EmbedResult(True, command=cmd, n_atoms=cmd.component.n_atoms)
