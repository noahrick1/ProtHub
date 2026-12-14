"""Embeddable NGL viewer widget.

Wraps a ``QWebEngineView`` that hosts ``ngl_host.html``. Python drives the
viewer by pushing small JavaScript calls; the page pushes events back through
:class:`ViewerBridge`. Calls issued before the page signals ``ready`` are
queued and flushed on the ready handshake.
"""
from __future__ import annotations

import base64
import json
from pathlib import Path

import numpy as np
from PySide6.QtCore import QUrl, Signal
from PySide6.QtWebChannel import QWebChannel
from PySide6.QtWebEngineCore import QWebEngineSettings
from PySide6.QtWebEngineWidgets import QWebEngineView

from .bridge import ViewerBridge

_HTML = Path(__file__).with_name("ngl_host.html")

# Å. Past this a frame is no longer a structure -- a diverged minimization or
# a corrupt trajectory frame -- and is refused rather than drawn. The largest
# systems this app builds (solvated boxes) stay a couple of hundred Å across,
# so this leaves three orders of magnitude of headroom.
_MAX_ABS_COORD = 1.0e4


class ViewerWidget(QWebEngineView):
    ready = Signal()
    atomPicked = Signal(dict)
    structureLoaded = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._is_ready = False
        self._pending: list[str] = []

        s = self.settings()
        WA = QWebEngineSettings.WebAttribute
        s.setAttribute(WA.LocalContentCanAccessFileUrls, True)
        s.setAttribute(WA.LocalContentCanAccessRemoteUrls, True)
        s.setAttribute(WA.WebGLEnabled, True)

        self.bridge = ViewerBridge(self)
        self.channel = QWebChannel(self)
        self.channel.registerObject("bridge", self.bridge)
        self.page().setWebChannel(self.channel)

        self.bridge.ready.connect(self._on_ready)
        self.bridge.atomPicked.connect(self.atomPicked)
        self.bridge.structureLoaded.connect(self.structureLoaded)
        self.bridge.jsError.connect(lambda m: print("[NGL error]", m))
        self.bridge.jsLog.connect(lambda m: print("[NGL]", m))

        self.load(QUrl.fromLocalFile(str(_HTML)))

    # -- ready handshake / call queue -------------------------------------
    def _on_ready(self) -> None:
        self._is_ready = True
        self._apply_viewer_prefs()
        for js in self._pending:
            self.page().runJavaScript(js)
        self._pending.clear()
        self.ready.emit()

    def _apply_viewer_prefs(self) -> None:
        """Push the Settings-configured viewer look (background, highlight
        colour, hover delay) to the page. Runs first thing on ready so it
        wins over anything queued."""
        try:
            from prothub.core import tunables as _t
            cfg = {
                "background": str(_t.value("viewer.background")),
                "highlightColor": str(_t.value("viewer.highlight_color")),
                "hoverTimeoutMs": int(_t.value("viewer.hover_delay_ms")),
            }
        except Exception:
            return
        self.page().runJavaScript(f"NGLApp.applyPrefs({json.dumps(cfg)});")

    def _run(self, js: str) -> None:
        if self._is_ready:
            self.page().runJavaScript(js)
        else:
            self._pending.append(js)

    # -- public API -------------------------------------------------------
    def load_structure(self, name: str, text: str, ext: str = "pdb",
                       reps: list[dict] | None = None, auto_view: bool = True) -> None:
        self._run(
            f"NGLApp.loadStructure({json.dumps(name)}, "
            f"{json.dumps(text)}, {json.dumps(ext)}, {json.dumps(reps or [])}, "
            f"{json.dumps(bool(auto_view))});"
        )

    def update_coordinates(self, name: str, positions) -> bool:
        """Push new coordinates (n×3) without reloading — keeps camera/reps.

        Returns False, having pushed nothing, for a frame that is not finite
        or has left any plausible molecular box. NGL sizes internal buffers
        from the structure's extent, so a diverged minimization step makes it
        try to allocate an array of ~1e11 elements and throw a RangeError --
        once per update, which reads as the viewer hanging rather than as the
        physics having blown up. Refusing the frame keeps the last good one on
        screen and lets the caller notice.

        The frame crosses to the page as base64'd little-endian float32
        ``[x0,y0,z0,x1,...]`` rather than a JSON number list: it is ~1.5x
        smaller and, more importantly, arrives as a string literal instead of
        a multi-megabyte JS array literal that V8 would re-tokenize on every
        animation frame. float32 keeps ~7 significant digits, already past
        sub-milliångström coordinate noise, so there is no separate rounding
        step.
        """
        arr = np.asarray(positions, dtype=float)
        if arr.size and (not np.isfinite(arr).all()
                         or float(np.abs(arr).max()) > _MAX_ABS_COORD):
            return False
        payload = base64.b64encode(
            np.ascontiguousarray(arr, dtype="<f4").tobytes()).decode("ascii")
        self._run(f"NGLApp.updateCoordinates({json.dumps(name)}, {json.dumps(payload)});")
        return True

    def set_representations(self, name: str, reps: list[dict]) -> None:
        self._run(f"NGLApp.setRepresentations({json.dumps(name)}, {json.dumps(reps)});")

    def set_visibility(self, name: str, visible: bool) -> None:
        self._run(f"NGLApp.setVisibility({json.dumps(name)}, {json.dumps(bool(visible))});")

    def set_highlight(self, name: str, indices, color: str | None = None) -> None:
        idx = list(indices)
        if not idx:
            self._run(f"NGLApp.clearHighlight({json.dumps(name)});")
            return
        sele = "@" + ",".join(str(int(i)) for i in idx)
        # None -> the page falls back to the Settings-configured highlight colour
        # (applied via applyPrefs); an explicit colour still overrides per call.
        col = json.dumps(color) if color is not None else "null"
        self._run(f"NGLApp.setHighlight({json.dumps(name)}, "
                  f"{json.dumps(sele)}, {col});")

    def clear_highlight(self, name: str) -> None:
        self._run(f"NGLApp.clearHighlight({json.dumps(name)});")

    def clear_all_highlights(self) -> None:
        self._run("NGLApp.clearAllHighlights();")

    def add_custom_rep(self, rep_id: str, name: str, indices, rep_type: str,
                       color: str = "element", opacity: float = 1.0) -> None:
        idx = list(indices)
        if not idx:
            return
        sele = "@" + ",".join(str(int(i)) for i in idx)
        self._run(
            f"NGLApp.addCustomRep({json.dumps(rep_id)}, {json.dumps(name)}, "
            f"{json.dumps(sele)}, {json.dumps(rep_type)}, {json.dumps(color)}, "
            f"{json.dumps(float(opacity))});"
        )

    def clear_custom_rep(self, rep_id: str) -> None:
        self._run(f"NGLApp.clearCustomRep({json.dumps(rep_id)});")

    def clear_all_custom_reps(self) -> None:
        self._run("NGLApp.clearAllCustomReps();")

    def set_axes(self, visible: bool) -> None:
        """Toggle the fixed corner orientation widget."""
        self._run(f"NGLApp.setAxisWidget({json.dumps(bool(visible))});")

    def set_clashes(self, mapping: dict) -> None:
        """Highlight clashing atoms. mapping: {component_name: indices}."""
        js_map = {name: [int(i) for i in idx] for name, idx in mapping.items() if len(idx)}
        self._run(f"NGLApp.setClashes({json.dumps(js_map)});")

    def clear_clashes(self) -> None:
        self._run("NGLApp.clearClashes();")

    def set_markers(self, points, color=(0.9, 0.1, 0.1), radius: float = 1.7) -> None:
        """Draw free-floating spheres at world positions (list of (x,y,z))."""
        col = [float(c) for c in color]
        markers = [{"pos": [round(float(v), 3) for v in p],
                    "color": col, "radius": float(radius)} for p in points]
        self._run(f"NGLApp.setMarkers({json.dumps(markers)});")

    def set_marker_specs(self, specs) -> None:
        """Draw marker spheres from explicit specs (each: pos, color, radius)."""
        out = [{"pos": [round(float(v), 3) for v in s["pos"]],
                "color": [float(c) for c in s.get("color", (0.9, 0.1, 0.1))],
                "radius": float(s.get("radius", 1.7))} for s in specs]
        self._run(f"NGLApp.setMarkers({json.dumps(out)});")

    def clear_markers(self) -> None:
        self._run("NGLApp.clearMarkers();")

    def set_pbc_box(self, center, dims, color=(1.0, 0.85, 0.0)) -> None:
        """Draw a wireframe box (world coords) — visualizes the Simulation
        Setup tab's box dimensions once the user has changed them from the
        unset "0.0" default, to help judge/adjust periodic boundary sizing
        against the actual structure."""
        c = [round(float(v), 3) for v in center]
        d = [round(float(v), 3) for v in dims]
        col = [float(v) for v in color]
        self._run(f"NGLApp.setPbcBox({json.dumps(c)}, {json.dumps(d)}, {json.dumps(col)});")

    def clear_pbc_box(self) -> None:
        self._run("NGLApp.clearPbcBox();")

    def set_pbc_box_visible(self, visible: bool) -> None:
        self._run(f"NGLApp.setPbcBoxVisible({json.dumps(bool(visible))});")

    def set_membrane_slab(self, center, normal, half_thickness: float,
                          extent: float = 45.0, color=(0.35, 0.6, 0.95)) -> None:
        """Draw a wireframe slab (world coords) marking an implicit-membrane
        plane — the two faces at ±``half_thickness`` along ``normal`` from
        ``center`` — so the user can sanity-check the inferred / edited
        membrane against the structure before minimizing. Same 'Python resolves
        geometry, JS only draws' split as :meth:`set_pbc_box`."""
        c = [round(float(v), 3) for v in center]
        n = [round(float(v), 4) for v in normal]
        col = [float(v) for v in color]
        self._run(f"NGLApp.setMembraneSlab({json.dumps(c)}, {json.dumps(n)}, "
                  f"{json.dumps(float(half_thickness))}, {json.dumps(float(extent))}, "
                  f"{json.dumps(col)});")

    def clear_membrane_slab(self) -> None:
        self._run("NGLApp.clearMembraneSlab();")

    def set_membrane_footprint(self, patch_center, normal, patch_half_x: float,
                               patch_half_y: float, half_thickness: float, protein_center,
                               protein_half_x: float, protein_half_y: float,
                               patch_color=(0.35, 0.6, 0.95),
                               protein_color=(0.95, 0.55, 0.15)) -> None:
        """Cheap sanity-check overlay for a membrane-embedding request: two
        wireframe boxes sharing the membrane's own ``half_thickness`` along
        ``normal`` -- the full requested patch footprint and the protein's
        own in-plane footprint (the "gap" it will occupy, through the real
        depth of the membrane, not just a flat outline) -- with no patch
        atoms loaded and no clash computation (see
        core.membrane_embed.estimate_footprint). Same 'Python resolves
        geometry, JS only draws' split as :meth:`set_membrane_slab`."""
        pc = [round(float(v), 3) for v in patch_center]
        n = [round(float(v), 4) for v in normal]
        prc = [round(float(v), 3) for v in protein_center]
        self._run(f"NGLApp.setMembraneFootprint({json.dumps(pc)}, {json.dumps(n)}, "
                  f"{json.dumps(float(patch_half_x))}, {json.dumps(float(patch_half_y))}, "
                  f"{json.dumps(float(half_thickness))}, {json.dumps(prc)}, "
                  f"{json.dumps(float(protein_half_x))}, "
                  f"{json.dumps(float(protein_half_y))}, "
                  f"{json.dumps([float(v) for v in patch_color])}, "
                  f"{json.dumps([float(v) for v in protein_color])});")

    def clear_membrane_footprint(self) -> None:
        self._run("NGLApp.clearMembraneFootprint();")

    def set_interactions(self, specs, dashed: bool = True) -> None:
        """Draw ligand-interaction lines (world coords). specs: list of
        {"start": (x,y,z), "end": (x,y,z), "color": (r,g,b), "label": str}
        -- the caller (main_window) resolves atom indices to positions via
        the live component's universe; this only draws already-resolved
        geometry, same "Python does selection, JS only draws" split as
        set_pbc_box/set_markers. ``label`` is the text shown when the line is
        hovered/picked in the viewer."""
        out = [{"start": [round(float(v), 3) for v in s["start"]],
                "end": [round(float(v), 3) for v in s["end"]],
                "color": [float(c) for c in s.get("color", (1.0, 1.0, 1.0))],
                "label": str(s.get("label", "interaction"))}
               for s in specs]
        self._run(f"NGLApp.setInteractionLines({json.dumps(out)}, {json.dumps(bool(dashed))});")

    def clear_interactions(self) -> None:
        self._run("NGLApp.clearInteractionLines();")

    def remove_structure(self, name: str) -> None:
        self._run(f"NGLApp.removeStructure({json.dumps(name)});")

    def clear(self) -> None:
        self._run("NGLApp.clearAll();")

    def auto_view(self) -> None:
        self._run("NGLApp.autoView();")

    def focus(self, name: str) -> None:
        """Re-center/zoom the camera on one already-loaded component."""
        self._run(f"NGLApp.autoViewComponent({json.dumps(name)});")
