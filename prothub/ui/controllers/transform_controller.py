"""TransformController: rigid-body transforms (translate/rotate/center) and
alignment -- the Transform tab's transform_panel + its nested align_panel
section.
"""
from __future__ import annotations

import numpy as np

from prothub.core import align as AL
from prothub.core import commands as C
from prothub.core import transforms as T


class TransformController:
    def __init__(self, ctx, win, transform_panel, align_panel):
        self.ctx = ctx
        self.win = win
        self.transform_panel = transform_panel
        self.align_panel = align_panel

        self.transform_panel.translateRequested.connect(self._on_translate)
        self.transform_panel.rotateRequested.connect(self._on_rotate)
        self.transform_panel.centerRequested.connect(self._on_center)
        self.transform_panel.orientRequested.connect(self._on_orient)
        self.align_panel.alignRequested.connect(self._on_align)

    def _transform_targets(self):
        """Resolve the transform panel's target to [(component, indices)].

        "Highlighted selection" unions every currently highlighted selection
        (several, with the Selections panel's Ctrl/Shift+click multi-select)
        per component, the same merge _reapply_highlight uses to draw them."""
        if self.transform_panel.target_kind() == "selection":
            if not self.ctx._active_sels:
                self.win.statusBar().showMessage("Highlight a selection to transform.")
                return []
            merged: dict = {}
            for name in self.ctx._active_sels:
                sel = self.ctx.store.get(name)
                if not sel:
                    continue
                for cn, idx in sel.evaluate(self.ctx.asm).items():
                    merged[cn] = idx if cn not in merged else np.union1d(merged[cn], idx)
            targets = [(self.ctx.asm.get(cn), idx)
                       for cn, idx in merged.items()
                       if self.ctx.asm.get(cn) is not None and idx.size]
            if not targets:
                self.win.statusBar().showMessage("Selection is empty.")
            return targets
        # whole current structure
        if not self.ctx._current:
            self.win.statusBar().showMessage("Select a structure to transform.")
            return []
        comp = self.ctx.asm.get(self.ctx._current)
        if comp is None:
            return []
        return [(comp, np.arange(comp.n_atoms))]

    def _on_translate(self, dx: float, dy: float, dz: float) -> None:
        if dx == dy == dz == 0:
            return
        targets = self._transform_targets()
        if not targets:
            return
        m = T.translation_matrix([dx, dy, dz])
        self.win._run(C.TransformCommand(targets, m, f"Translate ({dx:g}, {dy:g}, {dz:g})"))

    def _on_center(self) -> None:
        targets = self._transform_targets()
        if not targets:
            return
        com = T.targets_center_of_mass(targets)
        if not np.any(com):
            return
        m = T.translation_matrix(-com)
        self.win._run(C.TransformCommand(targets, m, "Center at origin (COM)"))

    def _on_rotate(self, axis: str, angle: float, center: str) -> None:
        if angle == 0:
            return
        targets = self._transform_targets()
        if not targets:
            return
        pt = T.targets_centroid(targets) if center == "centroid" else (0.0, 0.0, 0.0)
        m = T.rotation_matrix(T.AXES.get(axis, (0, 0, 1)), angle, pt)
        self.win._run(C.TransformCommand(targets, m, f"Rotate {angle:g}° about {axis.upper()}"))

    def _on_orient(self, long_axis: str) -> None:
        targets = self._transform_targets()
        if not targets:
            return
        m = T.principal_axes_matrix(targets, long_axis=long_axis)
        self.win._run(C.TransformCommand(
            targets, m, f"Orient to principal axes (long axis → {long_axis.upper()})"))

    def _on_align(self, reference: str, mobile: str, scope: str, mode: str) -> None:
        ref, mob = self.ctx.store.get(reference), self.ctx.store.get(mobile)
        if not ref or not mob:
            self.win.statusBar().showMessage("Pick a mobile and a reference selection.")
            return
        try:
            if mode == "sequence":
                cmd, rb, ra, n_used = AL.build_align_command_by_sequence(self.ctx.asm, mob, ref, scope)
                note = f"{n_used} residues matched"
            else:
                cmd, rb, ra = AL.build_align_command(self.ctx.asm, mob, ref, scope)
                note = ""
        except ValueError as exc:
            self.win.statusBar().showMessage(f"Align: {exc}")
            return
        self.win._run(cmd)
        ref_names = ref.component_names()
        if len(ref_names) == 1:
            self.ctx.viewer.focus(ref_names[0])  # camera to the base (reference) structure
        else:
            self.ctx.viewer.auto_view()
        self.align_panel.set_rmsd(rb, ra, note)
        self.win.statusBar().showMessage(
            f"Aligned '{mobile}' → '{reference}': RMSD {rb:.2f} → {ra:.2f} Å"
            + (f" ({note})" if note else ""))
