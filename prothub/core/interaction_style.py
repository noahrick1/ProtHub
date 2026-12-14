"""Shared visual vocabulary for protein-ligand interactions.

* :data:`INTERACTION_COLORS` / :data:`INTERACTION_NAMES` -- the 3D interaction
  lines' RGB colours and short names (prothub.ui.controllers.analysis_controller).
* :func:`dash_style` / :func:`line_width` / :func:`display_name` -- connector
  styling for the 2D diagram (prothub.core.interaction_diagram); the 2D diagram
  keeps its own theme-tuned colours, it does not reuse INTERACTION_COLORS.

Qt-free so the diagram builder stays headless-testable.
"""
from __future__ import annotations

from typing import Optional

# 3D interaction-line RGB, loosely following Maestro/PyMOL: yellow H-bonds,
# red/blue ionic, green hydrophobic, purple pi, cyan-blue water bridges.
INTERACTION_COLORS = {
    "HBDonor": (1.0, 1.0, 0.0), "HBAcceptor": (1.0, 1.0, 0.0),
    "Anionic": (1.0, 0.2, 0.2), "Cationic": (0.2, 0.4, 1.0),
    "Hydrophobic": (0.2, 0.8, 0.2),
    "PiStacking": (0.7, 0.3, 0.9), "PiCation": (0.7, 0.3, 0.9), "CationPi": (0.7, 0.3, 0.9),
    "WaterBridge": (0.3, 0.75, 0.95),
}
DEFAULT_INTERACTION_COLOR = (0.8, 0.8, 0.8)

# Short human names. Donor/acceptor and the two salt-bridge directions collapse
# to one term each -- the ligand-side direction is clear from context (the 3D
# line's endpoints, the 2D diagram's connector).
INTERACTION_NAMES = {
    "HBDonor": "H-bond", "HBAcceptor": "H-bond",
    "Hydrophobic": "Hydrophobic", "PiStacking": "Pi-stacking",
    "PiCation": "Pi-cation", "CationPi": "Cation-pi",
    "Anionic": "Salt bridge", "Cationic": "Salt bridge",
    "WaterBridge": "Water bridge",
}

# SVG stroke-dasharray for the 2D diagram's connector lines, per type.
_DASH = {
    "HBDonor": "5,4", "HBAcceptor": "5,4",
    "Anionic": None, "Cationic": None,
    "Hydrophobic": "1,3",
    "PiStacking": "6,4", "PiCation": "6,4", "CationPi": "6,4",
    "WaterBridge": "3,3",
}


def display_name(itype: str) -> str:
    return INTERACTION_NAMES.get(itype, itype)


def dash_style(itype: str) -> Optional[str]:
    return _DASH.get(itype, "5,4")


def line_width(itype: str) -> float:
    return 2.5 if itype in ("Anionic", "Cationic") else 1.5
