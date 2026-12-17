"""One registry for the algorithm parameters that used to be scattered
module-level constants.

Each :class:`Tunable` carries its key, default (== the literal it replaced),
type, range and a one-line explanation. :func:`value` returns the user's
override from :mod:`prothub.settings` if there is one, else the default. The
Settings dialog renders every entry generically, grouped by ``Tunable.group``.

Qt-free -- imports only :mod:`prothub.settings` (also stdlib). ``core`` modules
read a tunable either at import time (``X = tunables.value("key")``, so a change
needs a restart -- ``restart=True``) or per call where a UI widget already lets
the user override it per run (``restart=False``).

Adding a parameter: append a :class:`Tunable` here and swap the literal for
``tunables.value("<key>")`` at its use site. It then appears in the Settings
dialog automatically.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from prothub import settings as _settings


@dataclass(frozen=True)
class Tunable:
    key: str
    default: Any
    kind: str                     # "float" | "int" | "choice" | "color"
    group: str
    label: str
    help: str = ""
    minimum: float | None = None
    maximum: float | None = None
    step: float | None = None
    decimals: int = 2
    choices: tuple = ()
    restart: bool = True          # False where a live re-read is wired
    readonly: bool = False        # shown but not editable


_STYLE_CHOICES = ("cartoon", "licorice", "ball+stick", "spacefill", "surface",
                  "line", "backbone", "tube", "ribbon", "rope", "hyperball",
                  "point", "trace")
_COLOR_CHOICES = ("element", "resname", "chainname", "sstruc", "bfactor",
                  "hydrophobicity", "residueindex", "uniform")
_ION_CHOICES = ("SOD", "POT", "CLA", "CAL", "MG", "ZN2")


REGISTRY: list[Tunable] = [
    # ---- Appearance (ui/theme.py) ----
    Tunable("ui.font_size", 12, "int", "Appearance", "Font size (px)",
            "Base UI font size, applied via the app stylesheet. Takes effect "
            "immediately.", 9, 20, restart=False),

    # ---- Bond perception (bonds.py) ----
    Tunable("bonds.fudge", 0.55, "float", "Bond perception", "Bond distance factor",
            "A pair bonds if their separation is below this fraction of the summed vdW radii "
            "(0.55 matches MDAnalysis).", 0.30, 0.90, 0.01, 2),
    Tunable("bonds.default_radius", 1.50, "float", "Bond perception", "Default atom radius (Å)",
            "vdW radius used for elements not in the table (kept small so metals don't bond at "
            "coordination distance).", 0.5, 3.0, 0.05, 2),
    Tunable("bonds.lower", 0.40, "float", "Bond perception", "Minimum separation (Å)",
            "Atom pairs closer than this are treated as coincident/degenerate and ignored.",
            0.0, 1.5, 0.05, 2),
    Tunable("bonds.disulfide_max", 2.40, "float", "Bond perception", "Disulfide S–S max (Å)",
            "CYS SG pairs within this are bonded explicitly (they sit just past the distance "
            "factor cutoff).", 1.8, 3.0, 0.05, 2),

    # ---- Clash detection (clashes.py) ----
    Tunable("clash.tolerance", 0.60, "float", "Clash detection", "Overlap tolerance (Å)",
            "vdW spheres may overlap by this much before a pair counts as a clash. Seeds the "
            "Geometry-refinement panel's own control.", 0.0, 3.0, 0.05, 2, restart=False),
    Tunable("clash.hbond_allowance", 0.40, "float", "Clash detection", "Hydrogen-bond allowance (Å)",
            "Extra overlap permitted between two N/O/S/F atoms (or a donor H and an acceptor) "
            "before flagging — a normal H-bond, not a clash.", 0.0, 1.5, 0.05, 2),
    Tunable("clash.default_radius", 1.70, "float", "Clash detection", "Default atom radius (Å)",
            "vdW radius for elements not in the clash table.", 0.5, 3.0, 0.05, 2),

    # ---- Disulfide / metal ----
    Tunable("disulfide.cutoff", 3.00, "float", "Disulfide & metal", "Disulfide detection cutoff (Å)",
            "Fixed to match VMD autopsf's own hardcoded value — changing it would desync PSF "
            "generation from the disulfide list.", 2.0, 4.0, 0.05, 2, readonly=True),
    Tunable("metal.donor_cutoff", 2.80, "float", "Disulfide & metal", "Metal–donor cutoff (Å)",
            "Default first-shell distance for metal coordination (per-element table overrides "
            "this where known).", 1.8, 3.5, 0.05, 2),
    Tunable("metal.donor_lower", 1.30, "float", "Disulfide & metal", "Metal–donor minimum (Å)",
            "Contacts closer than this are treated as overlapping atoms, not coordination.",
            0.5, 2.0, 0.05, 2),
    Tunable("metal.shell_radius", 2.80, "float", "Disulfide & metal", "Ion first-shell radius (Å)",
            "Waters within this of an ion count as first-shell (solvent survey / hydration).",
            1.8, 4.0, 0.05, 2),
    Tunable("metal.ligand_contact", 4.00, "float", "Disulfide & metal", "Ligand-contact radius (Å)",
            "Waters within this of a ligand count as ligand-contacting.", 2.0, 8.0, 0.1, 1),

    # ---- Burial proxy (solvent.py) ----
    Tunable("burial.radius", 4.50, "float", "Burial", "Burial neighbour radius (Å)",
            "Protein heavy atoms within this of a water are its burial neighbours.",
            2.0, 8.0, 0.1, 1),
    Tunable("burial.neighbours", 12, "int", "Burial", "Buried-water threshold",
            "A water with at least this many burial neighbours is 'buried' rather than 'surface'.",
            1, 40),

    # ---- Buried hydration (hydrate.py) ----
    Tunable("hydrate.min_hbonds", 2, "int", "Buried hydration", "Minimum H-bond partners",
            "A placed water must be able to hydrogen-bond to at least this many polar groups "
            "(2 → a bridging water).", 1, 4, restart=False),
    Tunable("hydrate.burial_neighbours", 12, "int", "Buried hydration", "Burial threshold",
            "Only unsatisfied polar groups this buried get a water.", 1, 40, restart=False),
    Tunable("hydrate.hbond_min", 2.50, "float", "Buried hydration", "H-bond min distance (Å)",
            "Lower bound of the heavy-atom hydrogen-bond distance window.", 2.0, 3.2, 0.05, 2),
    Tunable("hydrate.hbond_max", 3.50, "float", "Buried hydration", "H-bond max distance (Å)",
            "Upper bound of the hydrogen-bond distance window.", 3.0, 4.5, 0.05, 2),
    Tunable("hydrate.cluster_dist", 5.00, "float", "Buried hydration", "Cluster distance (Å)",
            "Unsatisfied polar groups within this of each other share one water.", 3.0, 8.0, 0.1, 1),
    Tunable("hydrate.deep_burial", 20, "int", "Buried hydration", "Deep-burial neighbour count",
            "Above this burial, a single H-bond partner is enough to place a water.", 10, 40),

    # ---- Protonation ----
    Tunable("protonation.default_ph", 7.0, "float", "Protonation", "Default pH",
            "Seeds the System-building panel's pH control and the whole-structure minimizer.",
            0.0, 14.0, 0.1, 1, restart=False),

    # ---- Solvation (solvate.py) ----
    Tunable("solvate.padding", 12.0, "float", "Solvation", "Water-box padding (Å)",
            "Solvent shell thickness beyond the solute. Seeds the Water-box panel.",
            5.0, 30.0, 0.5, 1, restart=False),
    Tunable("solvate.cation", "SOD", "choice", "Solvation", "Neutralising cation",
            "Ion added to neutralise net negative charge.", choices=_ION_CHOICES),
    Tunable("solvate.anion", "CLA", "choice", "Solvation", "Neutralising anion",
            "Ion added to neutralise net positive charge.", choices=("CLA",)),
    Tunable("solvate.membrane_layer", 20.0, "float", "Solvation", "Membrane water layer (Å)",
            "Water thickness above and below a membrane system, measured from the "
            "outermost solute atom. Seeds the Water-box panel.",
            5.0, 60.0, 1.0, 1, restart=False),
    Tunable("solvate.membrane_core_margin", 4.0, "float", "Solvation",
            "Membrane core margin (Å)",
            "How far inside the lipid phosphate planes the water-free hydrophobic core "
            "starts. Larger keeps more interfacial water; smaller empties more of it.",
            0.0, 10.0, 0.5, 1, restart=True),

    # ---- Implicit membrane (implicit_membrane.py) ----
    Tunable("membrane.half_thickness", 15.0, "float", "Implicit membrane", "Core half-thickness (Å)",
            "Half the hydrophobic-core span. Seeds the Implicit-membrane dialog.",
            8.0, 25.0, 0.5, 1, restart=False),
    Tunable("membrane.switch_width", 3.50, "float", "Implicit membrane", "Dielectric transition width (Å)",
            "Sharpness of the water→core dielectric switch (headgroup region).", 0.5, 8.0, 0.5, 1,
            restart=False),
    Tunable("membrane.core_dielectric", 2.00, "float", "Implicit membrane", "Core dielectric",
            "Dielectric constant of the membrane interior (~alkane).", 1.0, 20.0, 0.5, 1,
            restart=False),
    Tunable("membrane.water_dielectric", 78.5, "float", "Implicit membrane", "Water dielectric",
            "Bulk-water dielectric constant used outside the slab.", 20.0, 90.0, 0.5, 1),
    Tunable("membrane.min_ca_for_inference", 40, "int", "Implicit membrane", "Min Cα for auto-inference",
            "Below this many Cα atoms, membrane-plane inference is skipped as meaningless.", 10, 200),

    # ---- Membrane embedding (membrane_embed.py) ----
    Tunable("membrane_embed.boundary", 1.50, "float", "Membrane embedding", "Protein–patch boundary (Å)",
            "Patch residues (lipid, water or ion) with any atom closer than this to a protein "
            "atom are removed before embedding.", 0.5, 6.0, 0.25, 2, restart=False),

    # ---- Minimization (loop_minimize.py) ----
    Tunable("minimize.shell_radius", 7.00, "float", "Minimization", "Relaxation shell radius (Å)",
            "Existing residues within this of a newly built/filled atom are also allowed to relax.",
            3.0, 15.0, 0.5, 1),
    Tunable("minimize.restraint_k", 300.0, "float", "Minimization", "Shell restraint (kJ/mol/nm²)",
            "Positional restraint holding the relaxation shell near its crystal geometry.",
            0.0, 2000.0, 25.0, 0),
    Tunable("minimize.iterations", 1000, "int", "Minimization", "Max iterations",
            "L-BFGS iteration cap for a local minimization.", 100, 20000),
    Tunable("minimize.gb_cutoff_nm", 2.00, "float", "Minimization", "GB nonbonded cutoff (nm)",
            "Nonbonded/GB cutoff once implicit solvent is on (GB needs a long cutoff).",
            0.8, 3.0, 0.1, 1),
    Tunable("minimize.nonbonded_cutoff_nm", 0.90, "float", "Minimization", "Vacuum nonbonded cutoff (nm)",
            "Nonbonded cutoff for a vacuum local system.", 0.5, 2.0, 0.1, 1),

    # ---- Conformer burst (conformers.py) ----
    Tunable("conformers.frames", 15, "int", "Conformer burst", "Frames",
            "Number of conformers captured. Seeds the Geometry-refinement panel.", 2, 200,
            restart=False),
    Tunable("conformers.steps_per_frame", 1000, "int", "Conformer burst", "Dynamics steps per frame",
            "MD steps between captured conformers.", 50, 100000, restart=False),
    Tunable("conformers.temperature_k", 300.0, "float", "Conformer burst", "Sampling temperature (K)",
            "Production temperature for the conformer-generating dynamics.", 100.0, 500.0, 5.0, 0),
    Tunable("conformers.pocket_cutoff", 5.00, "float", "Conformer burst", "Pocket cutoff (Å)",
            "Residues within this of the ligand define the flexible pocket.", 2.0, 12.0, 0.5, 1,
            restart=False),

    # ---- Normal-mode analysis (normal_modes.py) ----
    Tunable("nma.cutoff", 13.0, "float", "Normal-mode analysis", "Network cutoff (Å)",
            "Elastic-network contact distance. Seeds the Flexibility sub-tab.", 6.0, 25.0, 0.5, 1,
            restart=False),
    Tunable("nma.n_modes", 12, "int", "Normal-mode analysis", "Number of modes",
            "Low-frequency modes to compute.", 3, 40, restart=False),
    Tunable("nma.perturb_rmsd", 1.50, "float", "Normal-mode analysis", "Perturbation RMSD (Å)",
            "Amplitude of a single-mode perturbation ensemble.", 0.2, 5.0, 0.1, 1, restart=False),
    Tunable("nma.transition_steps", 5, "int", "Normal-mode analysis", "Transition interpolation steps",
            "Intermediate frames along an inter-state interpolation.", 2, 30, restart=False),

    # ---- Docking (docking.py) ----
    Tunable("docking.box_padding", 5.00, "float", "Docking", "Box padding (Å)",
            "Search-box margin around the reference ligand. Seeds the docking panel.",
            2.0, 15.0, 0.5, 1, restart=False),
    Tunable("docking.vina_exhaustiveness", 8, "int", "Docking", "Vina exhaustiveness",
            "AutoDock Vina search effort written into the generated config.", 1, 64),
    Tunable("docking.vina_num_modes", 9, "int", "Docking", "Vina poses",
            "Number of binding modes Vina reports.", 1, 50),
    Tunable("docking.site_water_cutoff", 5.00, "float", "Docking", "Binding-site water cutoff (Å)",
            "Waters within this of the reference ligand count as binding-site waters.",
            2.0, 10.0, 0.5, 1),

    # ---- Interactions (interactions.py) ----
    Tunable("interactions.pocket_cutoff", 4.00, "float", "Interactions", "Pocket cutoff (Å)",
            "Protein residues within this of a ligand atom are pocket residues.", 2.0, 8.0, 0.5, 1),

    # ---- Default representations (representations.py) ----
    Tunable("reps.protein.style", "cartoon", "choice", "Default representations", "Protein style",
            "", choices=_STYLE_CHOICES, restart=False),
    Tunable("reps.protein.color", "sstruc", "choice", "Default representations", "Protein colour",
            "", choices=_COLOR_CHOICES, restart=False),
    Tunable("reps.ligand.style", "licorice", "choice", "Default representations", "Ligand style",
            "", choices=_STYLE_CHOICES, restart=False),
    Tunable("reps.ligand.color", "element", "choice", "Default representations", "Ligand colour",
            "", choices=_COLOR_CHOICES, restart=False),
    Tunable("reps.ion.style", "spacefill", "choice", "Default representations", "Ion style",
            "", choices=_STYLE_CHOICES, restart=False),
    Tunable("reps.ion.color", "element", "choice", "Default representations", "Ion colour",
            "", choices=_COLOR_CHOICES, restart=False),
    Tunable("reps.other.style", "line", "choice", "Default representations", "Water/other style",
            "", choices=_STYLE_CHOICES, restart=False),
    Tunable("reps.other.color", "resname", "choice", "Default representations", "Water/other colour",
            "", choices=_COLOR_CHOICES, restart=False),
    Tunable("reps.opacity", 1.00, "float", "Default representations", "Default opacity",
            "Opacity applied to every seeded representation.", 0.1, 1.0, 0.05, 2, restart=False),

    # ---- 3D viewer (ngl_host.html) ----
    Tunable("viewer.background", "#1a1b1e", "color", "3D viewer", "Background colour", ""),
    Tunable("viewer.highlight_color", "#a64dff", "color", "3D viewer", "Selection highlight colour", ""),
    Tunable("viewer.hover_delay_ms", 200, "int", "3D viewer", "Hover-label delay (ms)",
            "Cursor must rest this long before the atom/residue label appears. NGL's hover pick "
            "is a GPU readback — a longer delay keeps rotation smooth.", 0, 2000),
]

_BY_KEY: dict[str, Tunable] = {t.key: t for t in REGISTRY}


def _coerce(v: Any, kind: str) -> Any:
    try:
        if kind == "float":
            return float(v)
        if kind == "int":
            return int(v)
    except (TypeError, ValueError):
        return None
    return str(v)


def value(key: str) -> Any:
    """The user's override for ``key`` from :mod:`prothub.settings`, else the
    registry default."""
    t = _BY_KEY[key]
    raw = _settings.get(key, None)
    if raw is None:
        return t.default
    coerced = _coerce(raw, t.kind)
    return t.default if coerced is None else coerced


def default(key: str) -> Any:
    return _BY_KEY[key].default


def spec(key: str) -> Tunable:
    return _BY_KEY[key]


def groups() -> list[str]:
    """Group names in registry order, de-duplicated."""
    seen: list[str] = []
    for t in REGISTRY:
        if t.group not in seen:
            seen.append(t.group)
    return seen


def in_group(group: str) -> list[Tunable]:
    return [t for t in REGISTRY if t.group == group]
