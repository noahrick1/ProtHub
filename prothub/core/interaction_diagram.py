"""Native 2D protein-ligand interaction diagram (Maestro / LigPlot style).

:func:`build_interaction_diagram_svg` draws the ligand's 2D structure with RDKit
and lays out its binding site around it -- Schrodinger-Maestro style:

* every protein residue lining the pocket (``result.pocket_residues``, within a
  few Å of the ligand) is a rounded node, coloured by residue class
  (hydrophobic / acidic / basic / polar / glycine); residues without a specific
  ProLIF interaction get a dashed border;
* directional interactions (H-bond, salt bridge, pi-stacking, pi-cation, water
  bridge) are drawn as connector lines, coloured/dashed by type;
* hydrophobic residues feed a soft green "environment" wash laid under the
  ligand, so the hydrophobic pocket reads as one contour.

It returns one self-contained SVG string, ASCII-only (non-ASCII glyphs are XML
numeric character references, so the file survives any mis-set reader encoding).
Pass ``dark=True`` for the on-screen palette (dark ground, light molecule); the
default light palette is what the dialog exports. Qt-free, so the layout stays
headless-testable.

The layout is fully deterministic: RDKit's ``rdCoordGen`` coordinates are stable
within an install, residues are ordered by the direction of their nearest ligand
contact and then spread evenly around an ellipse sized to clear the molecule and
the labels.

Known simplifications (v1):

* The "environment" wash is a union of soft blobs, not a true isocontour over a
  hydrophobicity field; there is no charged-environment shading.
* No solvent-exposure shading -- that needs per-atom SASA (e.g. ``freesasa``).
* Water bridges are one residue<->ligand dashed connector with a ``W`` marker,
  not a two-hop layout through the bridging water.
"""
from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from typing import Optional

from . import interaction_style as STY

try:
    from rdkit import Chem
    from rdkit.Chem import rdCoordGen
    from rdkit.Chem.Draw import rdMolDraw2D
    HAVE_RDKIT = True
except Exception:  # pragma: no cover - optional dependency
    HAVE_RDKIT = False

_SVG_NS = "http://www.w3.org/2000/svg"
_TARGET_BOND_PX = 42.0
_NODE_H = 21.0
_RING_MARGIN = 46.0
_GAP = math.radians(3.5)
_MAX_NODES = 16               # keep every interacting residue; trim the farthest pocket-only ones
_ANGSTROM = "&#197;"           # 'Å' as an XML entity -- keep the SVG ASCII-only
_EMDASH = "&#8212;"
_DIST_LABEL_TYPES = ("HBDonor", "HBAcceptor")   # salt-bridge "distance" is centroid-centroid, skip
# hydrophobic contacts carry no connector line -- shown by the node + the wash
_NO_LINE_TYPES = ("Hydrophobic",)

# residue-class fills (theme-independent: the node is its own filled box). Rough
# Maestro palette -- green hydrophobic, coral acidic, periwinkle basic, cyan
# polar, cream glycine.
_RES_FILL = {
    "hydrophobic": "#aed88f", "acidic": "#f0937a", "basic": "#aab4ea",
    "polar": "#a6d7e8", "glycine": "#efeece", "other": "#d2d2d2",
}
_RES_CLASS_LABEL = {
    "hydrophobic": "Hydrophobic", "acidic": "Acidic (-)", "basic": "Basic (+)",
    "polar": "Polar", "glycine": "Glycine", "other": "Other",
}
_ACIDIC = {"ASP", "GLU", "ASH", "GLH", "ASPP", "GLUP"}
_BASIC = {"ARG", "LYS", "HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "LYN", "ARGN"}
_POLAR = {"SER", "THR", "TYR", "ASN", "GLN", "CYS", "CYX"}
_HYDROPHOBIC = {"ALA", "VAL", "LEU", "ILE", "PRO", "PHE", "MET", "TRP"}

_THEMES = {
    "light": {
        "bg": "#ffffff", "mol_dark": False,
        "title": "#1a1a1a", "legend_head": "#666666", "legend_text": "#333333",
        "dist_text": "#555555", "node_text": "#1a1a1a", "node_stroke": "#8a8a8a",
        "env": "#3f9142", "env_opacity": 0.13,
        "ix": {
            "HBDonor": "#c2185b", "HBAcceptor": "#c2185b",
            "Anionic": "#d32f2f", "Cationic": "#1565c0",
            "PiStacking": "#7b3ea8", "PiCation": "#7b3ea8", "CationPi": "#7b3ea8",
            "WaterBridge": "#0277bd", "Hydrophobic": "#2e7d32", "_": "#777777",
        },
    },
    "dark": {
        "bg": "#1e1e1e", "mol_dark": True,
        "title": "#f0f0f0", "legend_head": "#9a9a9a", "legend_text": "#cccccc",
        "dist_text": "#b3b3b3", "node_text": "#1a1a1a", "node_stroke": "#555555",
        "env": "#5cb860", "env_opacity": 0.12,
        "ix": {
            "HBDonor": "#ff7bb0", "HBAcceptor": "#ff7bb0",
            "Anionic": "#ff6b6b", "Cationic": "#5b9bff",
            "PiStacking": "#c79bff", "PiCation": "#c79bff", "CationPi": "#c79bff",
            "WaterBridge": "#4fc3f7", "Hydrophobic": "#66bb6a", "_": "#999999",
        },
    },
}


def interaction_color(itype: str, *, dark: bool = False) -> str:
    """The 2D diagram's connector colour for ``itype`` (distinct from the 3D
    viewer's :data:`prothub.core.interaction_style.INTERACTION_COLORS`)."""
    ix = _THEMES["dark" if dark else "light"]["ix"]
    return ix.get(itype, ix["_"])


def residue_class(resname: str) -> str:
    r = (resname or "").upper()
    if r == "GLY":
        return "glycine"
    if r in _ACIDIC:
        return "acidic"
    if r in _BASIC:
        return "basic"
    if r in _POLAR:
        return "polar"
    if r in _HYDROPHOBIC:
        return "hydrophobic"
    return "other"


def build_interaction_diagram_svg(result, *, dark: bool = False) -> Optional[str]:
    """The 2D interaction diagram for ``result`` as an SVG string, or ``None``
    when there is nothing to draw (no result, detection failed, no interactions,
    RDKit missing, or the ligand mol can't be depicted)."""
    if not HAVE_RDKIT or result is None or not getattr(result, "ok", False):
        return None
    if not getattr(result, "interactions", None) or result.lig_mol is None:
        return None
    try:
        return _build(result, _THEMES["dark" if dark else "light"])
    except Exception:
        return None


def _esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _map_one(p, mol_full, pos2new):
    """A ``result.lig_mol[0]`` atom position -> its index in the depiction mol
    (post-RemoveHs), redirecting a hydrogen to its heavy neighbour. ``None`` if
    it resolves to nothing drawn."""
    if p in pos2new:
        return pos2new[p]
    nbrs = mol_full.GetAtomWithIdx(p).GetNeighbors()
    if nbrs and nbrs[0].GetIntProp("_srcpos") in pos2new:
        return pos2new[nbrs[0].GetIntProp("_srcpos")]
    return None


def _depiction_atoms(x, mol_full, pos2new) -> list:
    out = []
    for p in x.lig_atom_mol_indices:
        mi = _map_one(p, mol_full, pos2new)
        if mi is not None:
            out.append(mi)
    return out


def _box_exit(cx, cy, w, h, tx, ty):
    """The point on the border of the (cx,cy,w,h) box along the ray to (tx,ty)."""
    dx, dy = tx - cx, ty - cy
    if dx == 0 and dy == 0:
        return cx, cy
    sx = (w / 2) / abs(dx) if dx else math.inf
    sy = (h / 2) / abs(dy) if dy else math.inf
    s = min(sx, sy)
    return cx + dx * s, cy + dy * s


def _node(label: str, conns: list, anchor, cls: str, pocket_only: bool) -> dict:
    w = 7.0 * len(label) + 12.0
    return {"label": label, "conns": conns, "anchor": anchor, "cls": cls,
            "pocket_only": pocket_only, "w": w, "hd": 0.5 * math.hypot(w, _NODE_H)}


def _build(result, pal) -> Optional[str]:
    mol_full = Chem.Mol(result.lig_mol[0])
    for a in mol_full.GetAtoms():
        a.SetIntProp("_srcpos", a.GetIdx())
    mol = Chem.RemoveHs(mol_full)
    pos2new = {a.GetIntProp("_srcpos"): a.GetIdx() for a in mol.GetAtoms()}

    mol.RemoveAllConformers()
    try:
        rdCoordGen.AddCoords(mol)
    except Exception:
        from rdkit.Chem import AllChem
        AllChem.Compute2DCoords(mol)

    drawer = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    drawer.drawOptions().bondLineWidth = 1
    drawer.drawOptions().clearBackground = False
    if pal["mol_dark"]:
        rdMolDraw2D.SetDarkMode(drawer)
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    mol_svg = drawer.GetDrawingText()

    n_atoms = mol.GetNumAtoms()
    apx = {i: (drawer.GetDrawCoords(i).x, drawer.GetDrawCoords(i).y) for i in range(n_atoms)}

    bond_d = [math.hypot(apx[b.GetBeginAtomIdx()][0] - apx[b.GetEndAtomIdx()][0],
                         apx[b.GetBeginAtomIdx()][1] - apx[b.GetEndAtomIdx()][1])
              for b in mol.GetBonds()]
    natural = sorted(bond_d)[len(bond_d) // 2] if bond_d else 0.0
    S = max(1.5, min(6.0, _TARGET_BOND_PX / natural)) if natural > 0 else 3.0
    bond_px = natural * S if natural > 0 else _TARGET_BOND_PX

    def sp(i):
        return apx[i][0] * S, apx[i][1] * S

    pts = [sp(i) for i in range(n_atoms)]
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    hx = (max(p[0] for p in pts) - min(p[0] for p in pts)) / 2
    hy = (max(p[1] for p in pts) - min(p[1] for p in pts)) / 2

    pocket = list(getattr(result, "pocket_residues", []) or [])
    chains = {x.prot_chain for x in result.interactions if x.prot_chain}
    chains |= {pr.chain for pr in pocket if pr.chain}
    multichain = len(chains) > 1

    def node_label(resname, num, chain):
        return f"{resname}{num}" + (f" {chain}" if multichain and chain else "")

    # -- interaction residues --------------------------------------------------
    groups: dict = {}
    for x in result.interactions:
        key = (x.prot_chain or "", x.prot_resname, x.prot_label or str(x.prot_resid))
        groups.setdefault(key, {"resname": x.prot_resname,
                                "num": x.prot_label or str(x.prot_resid),
                                "chain": x.prot_chain or "", "items": []})["items"].append(x)

    placed = []
    seen = set()
    for key in sorted(groups):
        g = groups[key]
        conns = []
        for x in g["items"]:
            da = _depiction_atoms(x, mol_full, pos2new)
            if not da:
                continue
            ep = [sp(i) for i in da]
            centroid = (sum(e[0] for e in ep) / len(ep), sum(e[1] for e in ep) / len(ep))
            hetero = len(da) == 1 and mol.GetAtomWithIdx(da[0]).GetSymbol() != "C"
            conns.append((x, centroid, hetero))
        if not conns:
            continue
        seen.add(key)
        ax = sum(c[1][0] for c in conns) / len(conns)
        ay = sum(c[1][1] for c in conns) / len(conns)
        placed.append(_node(node_label(g["resname"], g["num"], g["chain"]),
                            conns, (ax, ay), residue_class(g["resname"]), False))

    # -- pocket residues with no specific interaction -------------------------
    for pr in pocket:
        key = (pr.chain or "", pr.resname, pr.label or str(pr.resid))
        if key in seen:
            continue
        mi = _map_one(pr.nearest_lig_mol_index, mol_full, pos2new)
        if mi is None:
            continue
        seen.add(key)
        placed.append(_node(node_label(pr.resname, pr.label or str(pr.resid), pr.chain),
                            [], sp(mi), residue_class(pr.resname), True))
    if not placed:
        return None

    # keep the diagram legible: every interacting residue stays, but trim the
    # pocket-only nodes farthest from the ligand once the ring gets crowded
    if len(placed) > _MAX_NODES:
        keep = [pl for pl in placed if not pl["pocket_only"]]
        extra = sorted((pl for pl in placed if pl["pocket_only"]),
                       key=lambda pl: math.hypot(pl["anchor"][0] - cx, pl["anchor"][1] - cy))
        placed = keep + extra[:max(0, _MAX_NODES - len(keep))]

    # -- deterministic radial placement --------------------------------------
    n = len(placed)
    for i, pl in enumerate(placed):
        dx, dy = pl["anchor"][0] - cx, pl["anchor"][1] - cy
        pl["theta"] = math.atan2(dy, dx) if math.hypot(dx, dy) > 1e-6 else 2 * math.pi * i / n
    placed.sort(key=lambda pl: pl["theta"])

    max_hd = max(pl["hd"] for pl in placed)
    Rx, Ry = hx + max_hd + _RING_MARGIN, hy + max_hd + _RING_MARGIN
    step = 2 * math.pi / n
    for _ in range(30):
        phi = math.atan2(max_hd, 0.5 * (Rx + Ry))
        if 2 * phi + _GAP <= step:
            break
        Rx *= 1.07
        Ry *= 1.07

    sc = sum(math.sin(pl["theta"] - i * step) for i, pl in enumerate(placed))
    cc = sum(math.cos(pl["theta"] - i * step) for i, pl in enumerate(placed))
    phase = math.atan2(sc, cc)
    for i, pl in enumerate(placed):
        ang = phase + i * step
        pl["nc"] = (cx + Rx * math.cos(ang), cy + Ry * math.sin(ang))

    # -- hydrophobic environment wash (drawn first, under everything) --------
    # one soft, wide blob per hydrophobic residue, at its nearest-contact point
    # nudged a little toward its node; generous overlapping radii so they read
    # as one merged contour
    env = []
    blob_r = 2.7 * bond_px
    for pl in placed:
        if pl["cls"] != "hydrophobic":
            continue
        ax, ay = pl["anchor"]
        bx = ax + 0.16 * (pl["nc"][0] - ax)
        by = ay + 0.16 * (pl["nc"][1] - ay)
        env.append(f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="{blob_r:.1f}" fill="url(#env-hydro)" />')

    # -- connectors --------------------------------------------------------
    parts = []
    for pl in placed:
        ncx, ncy = pl["nc"]
        # solid connectors first so a dashed one to the same residue (e.g. the
        # H-bond that rides an amidinium salt bridge) stays visible on top
        for x, ep, hetero in sorted(
                pl["conns"], key=lambda c: STY.dash_style(c[0].interaction_type) is not None):
            if x.interaction_type in _NO_LINE_TYPES:
                continue
            col = interaction_color(x.interaction_type, dark=pal["mol_dark"])
            dash = STY.dash_style(x.interaction_type)
            sx0, sy0 = _box_exit(ncx, ncy, pl["w"], _NODE_H, ep[0], ep[1])
            seg = math.hypot(ep[0] - sx0, ep[1] - sy0) or 1.0
            ux, uy = (ep[0] - sx0) / seg, (ep[1] - sy0) / seg
            clear = 9.0 if hetero else 3.5   # keep the dot/line off a drawn atom label
            ex, ey = ep[0] - ux * clear, ep[1] - uy * clear
            da = f' stroke-dasharray="{dash}"' if dash else ""
            parts.append(f'<line x1="{sx0:.1f}" y1="{sy0:.1f}" x2="{ex:.1f}" y2="{ey:.1f}" '
                         f'stroke="{col}" stroke-width="{STY.line_width(x.interaction_type)}"{da} />')
            parts.append(f'<circle cx="{ex:.1f}" cy="{ey:.1f}" r="2.3" fill="{col}" />')
            mx, my = (sx0 + ex) / 2, (sy0 + ey) / 2
            if x.interaction_type == "WaterBridge":
                parts.append(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="6.5" '
                             f'fill="{pal["bg"]}" stroke="{col}" stroke-width="1" />')
                parts.append(f'<text x="{mx:.1f}" y="{my + 3:.1f}" font-size="8" '
                             f'text-anchor="middle" fill="{col}">W</text>')
            elif x.interaction_type in _DIST_LABEL_TYPES and x.distance is not None:
                # beside the line, not on it: offset along the perpendicular
                px, py = -uy, ux
                if py > 0:
                    px, py = -px, -py
                parts.append(f'<text x="{mx + px * 10:.1f}" y="{my + py * 10 + 3:.1f}" '
                             f'font-size="8.5" text-anchor="middle" fill="{pal["dist_text"]}" '
                             f'font-family="sans-serif">{x.distance:.1f} {_ANGSTROM}</text>')

    # -- residue nodes ---------------------------------------------------
    for pl in placed:
        ncx, ncy = pl["nc"]
        bd = ' stroke-dasharray="2,2"' if pl["pocket_only"] else ""
        parts.append(f'<rect x="{ncx - pl["w"] / 2:.1f}" y="{ncy - _NODE_H / 2:.1f}" '
                     f'width="{pl["w"]:.1f}" height="{_NODE_H:.1f}" rx="5" ry="5" '
                     f'fill="{_RES_FILL[pl["cls"]]}" stroke="{pal["node_stroke"]}" '
                     f'stroke-width="1"{bd} />')
        parts.append(f'<text x="{ncx:.1f}" y="{ncy + 4:.1f}" font-size="11" text-anchor="middle" '
                     f'fill="{pal["node_text"]}" font-family="sans-serif">{_esc(pl["label"])}</text>')

    # -- content bbox, then legend below and title above ---------------
    xs = [p[0] for p in pts] + [pl["nc"][0] - pl["w"] / 2 for pl in placed] \
        + [pl["nc"][0] + pl["w"] / 2 for pl in placed]
    ys = [p[1] for p in pts] + [pl["nc"][1] - _NODE_H / 2 for pl in placed] \
        + [pl["nc"][1] + _NODE_H / 2 for pl in placed]
    cmin_x, cmax_x, cmin_y, cmax_y = min(xs), max(xs), min(ys), max(ys)

    classes = [c for c in ("hydrophobic", "acidic", "basic", "polar", "glycine", "other")
               if any(pl["cls"] == c for pl in placed)]
    line_types = sorted({STY.display_name(x.interaction_type) for pl in placed
                         for x, _, _ in pl["conns"] if x.interaction_type not in _NO_LINE_TYPES})
    type_for = {}
    for pl in placed:
        for x, _, _ in pl["conns"]:
            type_for.setdefault(STY.display_name(x.interaction_type), x.interaction_type)

    lrow = []  # (kind, colour/fill, text[, dash])
    for c in classes:
        lrow.append(("swatch", _RES_FILL[c], _RES_CLASS_LABEL[c]))
    for dn in line_types:
        lrow.append(("line", interaction_color(type_for[dn], dark=pal["mol_dark"]),
                     dn, STY.dash_style(type_for[dn])))
    if env:
        lrow.append(("env", pal["env"], "Hydrophobic environment"))
    if any(pl["pocket_only"] for pl in placed):
        lrow.append(("dashrect", None, "Nearby, no direct interaction"))

    lx, ly = cmin_x, cmax_y + 30
    parts.append(f'<text x="{lx:.1f}" y="{ly - 9:.1f}" font-size="10" fill="{pal["legend_head"]}" '
                 f'font-family="sans-serif">Binding site</text>')
    for j, row in enumerate(lrow):
        ry = ly + j * 18
        if row[0] == "swatch":
            parts.append(f'<rect x="{lx:.1f}" y="{ry:.1f}" width="14" height="14" rx="3" '
                         f'fill="{row[1]}" stroke="{pal["node_stroke"]}" stroke-width="1" />')
        elif row[0] == "dashrect":
            parts.append(f'<rect x="{lx:.1f}" y="{ry:.1f}" width="14" height="14" rx="3" '
                         f'fill="none" stroke="{pal["node_stroke"]}" stroke-width="1" '
                         f'stroke-dasharray="2,2" />')
        elif row[0] == "line":
            da = f' stroke-dasharray="{row[3]}"' if row[3] else ""
            parts.append(f'<line x1="{lx:.1f}" y1="{ry + 7:.1f}" x2="{lx + 20:.1f}" y2="{ry + 7:.1f}" '
                         f'stroke="{row[1]}" stroke-width="2.5"{da} />')
        else:
            parts.append(f'<circle cx="{lx + 8:.1f}" cy="{ry + 7:.1f}" r="8" fill="url(#env-hydro)" />')
        parts.append(f'<text x="{lx + 24:.1f}" y="{ry + 11:.1f}" font-size="10" '
                     f'fill="{pal["legend_text"]}" font-family="sans-serif">{_esc(row[2])}</text>')

    n_i, n_r = len(result.interactions), len(placed)
    title = (f"{_esc(str(result.resname))} {_EMDASH} {n_i} interaction{'' if n_i == 1 else 's'}, "
             f"{n_r} binding-site residue{'' if n_r == 1 else 's'}")
    parts.append(f'<text x="{cmin_x:.1f}" y="{cmin_y - 18:.1f}" font-size="13" fill="{pal["title"]}" '
                 f'font-family="sans-serif" font-weight="bold">{title}</text>')

    legend_w = 26 + 7 * max((len(r[2]) for r in lrow), default=0)
    legend_h = len(lrow) * 18 + 8
    pad = 16.0
    min_x = cmin_x - pad
    min_y = cmin_y - 18 - 14 - pad
    max_x = max(cmax_x, cmin_x + legend_w, cmin_x + 7 * len(title)) + pad
    max_y = cmax_y + 30 + legend_h + pad
    W, H = max_x - min_x, max_y - min_y
    tx, ty = -min_x, -min_y

    # lift RDKit's drawing into one <g>, dropping its full-canvas background rect
    # and metadata block; the <g> is scaled up to a readable bond length
    ET.register_namespace("", _SVG_NS)
    root = ET.fromstring(mol_svg.split("?>", 1)[-1])
    for child in list(root):
        if child.tag.split("}")[-1] in ("rect", "metadata"):
            root.remove(child)
    root.tag = f"{{{_SVG_NS}}}g"
    root.attrib.clear()
    root.set("transform", f"scale({S:.4f})")
    mol_group = ET.tostring(root, encoding="unicode")

    ec, eo = pal["env"], pal["env_opacity"]
    defs = (f'<defs><radialGradient id="env-hydro" cx="50%" cy="50%" r="50%">'
            f'<stop offset="0%" stop-color="{ec}" stop-opacity="{eo}"/>'
            f'<stop offset="55%" stop-color="{ec}" stop-opacity="{eo * 0.6:.3f}"/>'
            f'<stop offset="100%" stop-color="{ec}" stop-opacity="0"/></radialGradient></defs>')

    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="{_SVG_NS}" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{W:.0f}" height="{H:.0f}" viewBox="0 0 {W:.1f} {H:.1f}">\n'
        f'{defs}\n'
        f'<rect x="0" y="0" width="{W:.1f}" height="{H:.1f}" fill="{pal["bg"]}" />\n'
        f'<g transform="translate({tx:.1f},{ty:.1f})">\n'
        + ("\n".join(env) + "\n" if env else "")
        + f'{mol_group}\n'
        + "\n".join(parts)
        + '\n</g>\n</svg>\n'
    )
