"""Constants for the Simulation Setup feature: stage kinds, input types, and
the ~60-variable ``GENERAL_*``/FEP schema from the vendored NAMD engine's own
``default_settings()`` (``prothub/resources/namd_engine/02_Simulation_Setup/00_generate_setup.sh``),
organized into the same categories that function's own comments already use.
Defaults below are that function's real defaults, not the ones the
hand-written `sim_example/equi.sh`/`FEP.sh` happen to override.

Deliberately excluded: the polymer-building bash variables (``resnames``,
``polbuild_fromsel_text``, ``polbuild_tosel_text``, ``firstrun``) — these
steer an unrelated VMD polymer-building step, not NAMD-facing simulation
parameters.

Anything not covered here is still reachable through the panel's raw
``KEY=value`` passthrough box: since ~60 of the ~70-variable schema is
curated here, that box is a true edge-case escape hatch rather than where
most settings live.
"""
from __future__ import annotations

# Core stage kinds actually understood by the vendored engine (the value
# stored on StageSpec.kind and emitted into the generated workflow script).
# 00_generate_setup.sh defines more (heating/cooling/breathing/TREX/REST2/
# cpH); those are deferred, but the vendored engine already supports them, so
# adding them later is UI-only.
STAGE_KINDS = ["minimize", "NVT", "NPT", "slowNPT", "FEPmin", "FEP"]

# The stage-kind *combo*'s options — "FEP forward"/"FEP backward" are UI-only
# labels (see jobs_panel.py): both map to the real engine kind "FEP",
# with lambdastart/lambdaend/lambdawindow auto-derived from the direction
# rather than hand-edited, since a full FEP run only ever varies these three
# between its two legs.
UI_STAGE_KINDS = ["minimize", "NVT", "NPT", "slowNPT", "FEPmin", "FEP forward", "FEP backward"]

INPUT_TYPES = ["NONE", "coordsonly", "coordsandpbc"]

# Default magnitude for the auto-derived FEP_lambdawindow (sign comes from
# forward/backward) — matches sim_example/FEP.sh's own choice of 0.01.
FEP_DEFAULT_WINDOW_SIZE = "0.01"

# (var_name, label, default_rhs_text, widget_kind) — widget_kind tells the panel
# which widget to render and how to quote the value when building the RHS text
# ("onoff"/"text" -> quoted; "int"/"float" -> bare number). default_rhs_text
# matches how default_settings() itself writes the default (quoted -> onoff/
# text below; bare numeric -> float), so the curated widget's blank-field
# default reproduces the engine's real behavior if the user touches nothing.
GENERAL_FIELD_GROUPS: list[tuple[str, list[tuple[str, str, str, str]]]] = [
    ("Output & Restart", [
        ("GENERAL_restarttype", "Restart type", "simple", "text"),
        ("GENERAL_restartfreq", "Restart freq (steps)", "2500", "float"),
        ("GENERAL_dcdfreq", "DCD freq (steps)", "5000", "float"),
        ("GENERAL_veldcdfreq", "Velocity DCD freq (steps)", "0", "float"),
        ("GENERAL_xstfreq", "XST freq (steps)", "5000", "float"),
        ("GENERAL_outputenergies", "Output energies freq", "10000", "float"),
        ("GENERAL_outputpressure", "Output pressure freq", "10000", "float"),
    ]),
    ("Integrator & Nonbonded", [
        ("GENERAL_margin", "Margin", "0", "float"),
        ("GENERAL_timestep", "Timestep (fs)", "1", "float"),
        ("GENERAL_rigidbonds", "Rigid bonds", "none", "text"),
        ("GENERAL_nonbondedfreq", "Nonbonded freq", "1", "float"),
        ("GENERAL_fullelectfrequency", "Full elec frequency", "2", "float"),
        ("GENERAL_stepspercycle", "Steps per cycle", "20", "float"),
        ("GENERAL_pairlistspercycle", "Pairlists per cycle", "2", "float"),
        ("GENERAL_exclude", "Exclude", "scaled1-4", "text"),
        ("GENERAL_1_4scaling", "1-4 scaling", "1.0", "float"),
        ("GENERAL_cutoff", "Cutoff (Å)", "12.0", "float"),
        ("GENERAL_switching", "Switching", "on", "onoff"),
        ("GENERAL_switchdist", "Switch dist (Å)", "10.0", "float"),
        ("GENERAL_pairlistdist", "Pairlist dist (Å)", "13.5", "float"),
    ]),
    ("Electrostatics (PME/MSM)", [
        ("GENERAL_pme", "PME", "yes", "onoff"),
        ("GENERAL_pmegridspacing", "PME grid spacing", "1.0", "float"),
        ("GENERAL_msm", "MSM", "no", "onoff"),
        ("GENERAL_msmgridspacing", "MSM grid spacing", "2.5", "float"),
        ("GENERAL_msmquality", "MSM quality", "0", "float"),
        ("GENERAL_msmxmin", "MSM x min", "", "text"),
        ("GENERAL_msmxmax", "MSM x max", "", "text"),
        ("GENERAL_msmymin", "MSM y min", "", "text"),
        ("GENERAL_msmymax", "MSM y max", "", "text"),
        ("GENERAL_msmzmin", "MSM z min", "", "text"),
        ("GENERAL_msmzmax", "MSM z max", "", "text"),
    ]),
    ("Boundary & Implicit Solvent", [
        ("GENERAL_pbc", "Periodic boundary", "on", "onoff"),
        ("xorigin", "X origin", "0", "float"),
        ("yorigin", "Y origin", "0", "float"),
        ("zorigin", "Z origin", "0", "float"),
        ("GENERAL_wrapall", "Wrap all", "on", "onoff"),
        ("GENERAL_sphericalbccenter", "Spherical BC center", "0.0 0.0 0.0", "text"),
        ("GENERAL_sphericalbcr1", "Spherical BC r1", "20.0", "float"),
        ("GENERAL_sphericalbck1", "Spherical BC k1", "5.0", "float"),
        ("GENERAL_sphericalbcexp1", "Spherical BC exp1", "2", "float"),
        ("GENERAL_custompbc", "Custom PBC", "off", "onoff"),
        ("GENERAL_tclbc", "Tcl BC", "off", "onoff"),
        ("GENERAL_tclbcscript", "Tcl BC script",
         "$MAINDIR/02_Simulation_Setup/zWalls_tclBC.tcl", "text"),
        ("GENERAL_tclbcargs", "Tcl BC args", "2.0 -10.0 75.0", "text"),
        ("GENERAL_gbis", "GBIS (implicit solvent)", "off", "onoff"),
        ("GENERAL_solventdielectric", "Solvent dielectric", "78.5", "float"),
        ("GENERAL_ionconcentration", "Ion concentration", "0.15", "float"),
    ]),
    ("Temperature & Pressure", [
        ("GENERAL_temperature", "Temperature (K)", "300", "float"),
        ("GENERAL_langevin", "Langevin thermostat", "yes", "onoff"),
        ("GENERAL_langevindamping", "Langevin damping", "5.0", "float"),
        ("GENERAL_langevinhydrogen", "Langevin on hydrogens", "off", "onoff"),
        ("GENERAL_usegrouppressure", "Use group pressure", "yes", "onoff"),
        ("GENERAL_useflexiblecell", "Use flexible cell", "yes", "onoff"),
        ("GENERAL_langevinpiston", "Langevin piston", "on", "onoff"),
        ("GENERAL_langevinpistontarget", "Piston target (bar)", "1.01325", "float"),
        ("GENERAL_langevinpistonperiod", "Piston period (fs)", "200.0", "float"),
        ("GENERAL_langevinpistondecay", "Piston decay (fs)", "100.0", "float"),
        ("GENERAL_excludefrompressure", "Exclude from pressure", "off", "onoff"),
        ("GENERAL_excludefrompressurefile", "Exclude-from-pressure file", "", "text"),
        ("GENERAL_excludefrompressurecol", "Exclude-from-pressure column", "O", "text"),
    ]),
    ("Constraints & Restraints", [
        ("GENERAL_constraints", "Constraints", "off", "onoff"),
        ("GENERAL_consexp", "Constraint exponent", "2", "float"),
        ("GENERAL_consref", "Constraint ref file", "", "text"),
        ("GENERAL_conskfile", "Constraint k-file", "", "text"),
        ("GENERAL_conskcol", "Constraint k-column", "B", "text"),
        ("GENERAL_constraintscaling", "Constraint scaling", "1.0", "float"),
        ("GENERAL_selectconstraints", "Select constraints", "off", "onoff"),
        ("GENERAL_selectconstrx", "Select constrain x", "off", "onoff"),
        ("GENERAL_selectconstry", "Select constrain y", "off", "onoff"),
        ("GENERAL_selectconstrz", "Select constrain z", "off", "onoff"),
        ("GENERAL_fixedatoms", "Fixed atoms", "off", "onoff"),
        ("GENERAL_fixedatomsforces", "Fixed atoms forces", "off", "onoff"),
        ("GENERAL_fixedatomsfile", "Fixed atoms file", "", "text"),
        ("GENERAL_fixedatomscol", "Fixed atoms column", "B", "text"),
        ("GENERAL_constantforce", "Constant force", "no", "onoff"),
        ("GENERAL_consforcefile", "Constant force file", "", "text"),
    ]),
    ("SMD & Colvars", [
        ("GENERAL_smd", "SMD", "off", "onoff"),
        ("GENERAL_smdfile", "SMD file", "", "text"),
        ("GENERAL_smdk", "SMD k", "10", "float"),
        ("GENERAL_smdk2", "SMD k2", "0", "float"),
        ("GENERAL_smdvel", "SMD velocity", "5e-3", "text"),
        ("GENERAL_smddir", "SMD direction", "1.0 0.0 0.0", "text"),
        ("GENERAL_smdoutputfreq", "SMD output freq", "5000", "float"),
        ("GENERAL_colvars", "Colvars", "off", "onoff"),
        ("GENERAL_colvarsconfig", "Colvars config path", "NONE", "text"),
    ]),
    ("FEP", [
        # Rarely touched in practice (sim_example/FEP.sh relies on
        # default_settings()'s own values for all of these) — the only thing
        # that meaningfully varies between FEP stages, lambda direction, is
        # handled by the stage-kind combo instead (see jobs_panel.py).
        ("FEPmin_minsteps", "FEPmin min steps", "25000", "float"),
        ("FEP_alchequilsteps", "Alch equil steps", "5000", "float"),
        ("FEP_alchoutfreq", "Alch out freq", "250", "float"),
        ("FEP_alchvdwshiftcoeff", "Alch vdW shift coeff", "6.0", "float"),
        ("FEP_alchvdwlambdaend", "Alch vdW λ end", "0.7", "float"),
        ("FEP_alcheleclambdastart", "Alch elec λ start", "0.4", "float"),
        ("FEP_alchdecouple", "Alch decouple", "on", "onoff"),
        ("FEP_pressurecontrol", "Pressure control", "on", "onoff"),
    ]),
]

# Cluster-target exec styles -> how the sbatch script's namdexecution line reads.
EXEC_STYLES = ["single_node", "multi_node_mpi", "gpu"]

# A handful of "text"-kind GENERAL_FIELD_GROUPS entries are actually a fixed
# NAMD/vendored-engine enum rather than free text (file paths, coordinate
# vectors, etc. stay QLineEdit) — the panel renders these as a QComboBox
# instead. GENERAL_restarttype's three choices match
# 00_generate_setup.sh's own three-way branch: "simple"/"errorfree"/"never".
TEXT_FIELD_CHOICES: dict[str, list[str]] = {
    "GENERAL_restarttype": ["simple", "errorfree", "never"],
    "GENERAL_rigidbonds": ["none", "water", "all"],
    "GENERAL_exclude": ["none", "1-2", "1-3", "1-4", "scaled1-4"],
    # PDB-column selectors (NAMD accepts any of the coordinate/occupancy/
    # beta columns here; O/B are the conventional choices in practice).
    "GENERAL_excludefrompressurecol": ["O", "B", "X", "Y", "Z"],
    "GENERAL_conskcol": ["O", "B", "X", "Y", "Z"],
    "GENERAL_fixedatomscol": ["O", "B", "X", "Y", "Z"],
}
