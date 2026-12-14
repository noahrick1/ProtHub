"""Application preferences.

Opened from the main toolbar's "Settings…" button. Three kinds of setting:

* **Registry tunables** (:mod:`prothub.core.tunables`) -- rendered generically,
  one row per :class:`~prothub.core.tunables.Tunable`, grouped by its ``group``
  into a tab via ``_GROUP_TAB``. Adding a tunable there makes it show up here
  with no change to this file.
* **External tool paths / scratch directory** -- written to the same JSON store
  (:mod:`prothub.settings`) because non-Qt code reads them.
* **Window layout / axis gizmo** -- ``QSettings`` (pure UI state).

The viewer render mode stays in :mod:`prothub.viewer_boot` (a one-word file read
before Qt loads); this dialog just calls its setter.

Tab methods are ``_build_<tab>()``; once a tab grows unwieldy split it, nothing
else changes.
"""
from __future__ import annotations

import tempfile

from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from prothub.core import tunables as T
from prothub import settings, viewer_boot
from prothub.ui.collapsible_section import CollapsibleSection
from prothub.ui.no_scroll_widgets import (
    NoScrollComboBox,
    NoScrollDoubleSpinBox,
    NoScrollSpinBox,
)
from prothub.ui.section import section_box

_GROUP_TAB = {
    "Bond perception": "Structure prep",
    "Clash detection": "Structure prep",
    "Disulfide & metal": "Structure prep",
    "Burial": "Structure prep",
    "Solvation": "Structure prep",
    "Membrane embedding": "Structure prep",
    "Protonation": "Structure prep",
    "Buried hydration": "Analysis & refinement",
    "Implicit membrane": "Analysis & refinement",
    "Minimization": "Analysis & refinement",
    "Conformer burst": "Analysis & refinement",
    "Normal-mode analysis": "Analysis & refinement",
    "Docking": "Analysis & refinement",
    "Interactions": "Analysis & refinement",
    "Default representations": "3D viewer",
    "3D viewer": "3D viewer",
}
_HINT = "color: #9a9ea6; font-style: italic;"


class SettingsDialog(QDialog):
    def __init__(self, win, parent=None):
        super().__init__(parent or win)
        self.win = win
        self.setWindowTitle("Settings")
        self.resize(560, 640)

        self._widgets: dict[str, QWidget] = {}   # tunable key -> control
        self._render_combo: NoScrollComboBox
        self._axes_cb: QCheckBox
        self._restore_layout_cb: QCheckBox
        self._scratch_edit: QLineEdit
        self._tool_edits: dict[str, QLineEdit] = {}

        lay = QVBoxLayout(self)
        self._tabs = QTabWidget()
        lay.addWidget(self._tabs)
        for name, builder in (("General", self._build_general),
                              ("External tools", self._build_tools),
                              ("3D viewer", self._build_viewer),
                              ("Structure prep", lambda: self._build_registry_tab("Structure prep")),
                              ("Analysis & refinement",
                               lambda: self._build_registry_tab("Analysis & refinement"))):
            self._tabs.addTab(self._scroll(builder()), name)

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel
                                | QDialogButtonBox.RestoreDefaults)
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        btns.button(QDialogButtonBox.RestoreDefaults).clicked.connect(self._restore_defaults)
        lay.addWidget(btns)

    # -- scaffolding ------------------------------------------------------
    @staticmethod
    def _scroll(inner: QWidget) -> QScrollArea:
        sa = QScrollArea()
        sa.setWidgetResizable(True)
        sa.setWidget(inner)
        return sa

    def _hint(self, text: str) -> QLabel:
        lbl = QLabel(text)
        lbl.setWordWrap(True)
        lbl.setStyleSheet(_HINT)
        return lbl

    # -- widget factory -------------------------------------------------
    def _make_widget(self, t: T.Tunable) -> QWidget:
        cur = T.value(t.key)
        if t.kind == "float":
            w = NoScrollDoubleSpinBox()
            if t.minimum is not None:
                w.setRange(t.minimum, t.maximum)
            w.setDecimals(t.decimals)
            w.setSingleStep(t.step or 0.1)
            w.setValue(float(cur))
        elif t.kind == "int":
            w = NoScrollSpinBox()
            if t.minimum is not None:
                w.setRange(int(t.minimum), int(t.maximum))
            w.setSingleStep(int(t.step or 1))
            w.setValue(int(cur))
        elif t.kind == "choice":
            w = NoScrollComboBox()
            w.addItems([str(c) for c in t.choices])
            w.setCurrentText(str(cur))
        elif t.kind == "color":
            w = _ColorButton(str(cur))
        else:  # pragma: no cover
            w = QLineEdit(str(cur))
        w.setEnabled(not t.readonly)
        if t.help:
            w.setToolTip(t.help)
        return w

    def _widget_value(self, t: T.Tunable, w: QWidget):
        if t.kind == "float":
            return round(float(w.value()), t.decimals)
        if t.kind == "int":
            return int(w.value())
        if t.kind == "choice":
            return w.currentText()
        if t.kind == "color":
            return w.color()
        return w.text()

    def _add_rows(self, form_owner: QWidget, entries: list[T.Tunable]) -> None:
        by_group: dict[str, list[T.Tunable]] = {}
        for t in entries:
            by_group.setdefault(t.group, []).append(t)
        for group, items in by_group.items():
            box = section_box(group)
            form = QFormLayout()
            form.setContentsMargins(4, 4, 4, 4)
            for t in items:
                w = self._make_widget(t)
                self._widgets[t.key] = w
                label = t.label + ("  (fixed)" if t.readonly else "")
                form.addRow(label, w)
                if t.help:
                    h = self._hint(t.help)
                    form.addRow("", h)
            box.layout().addLayout(form)
            form_owner.layout().addWidget(box)

    # -- tabs ----------------------------------------------------------
    def _build_general(self) -> QWidget:
        page = QWidget()
        v = QVBoxLayout(page)

        wk = section_box("Workspace")
        row = QHBoxLayout()
        self._scratch_edit = QLineEdit(settings.scratch_dir())
        self._scratch_edit.setPlaceholderText("system temp directory")
        browse = QPushButton("Browse…")
        browse.clicked.connect(lambda: self._pick_dir(self._scratch_edit))
        row.addWidget(self._scratch_edit)
        row.addWidget(browse)
        wk.layout().addLayout(row)
        wk.layout().addWidget(self._hint(
            "Where ProtHub writes intermediate PSF / solvate / merge working "
            "directories. Takes effect immediately."))

        row2 = QHBoxLayout()
        self._downloads_edit = QLineEdit(settings.downloads_dir())
        self._downloads_edit.setPlaceholderText("default location per data type")
        browse2 = QPushButton("Browse…")
        browse2.clicked.connect(lambda: self._pick_dir(self._downloads_edit))
        row2.addWidget(self._downloads_edit)
        row2.addWidget(browse2)
        wk.layout().addLayout(row2)
        wk.layout().addWidget(self._hint(
            "Where ProtHub keeps data fetched from the internet on demand -- "
            "RCSB structures, the CHARMM36 toppar pool, membrane-embedding "
            "presets. Applies on the next launch."))
        v.addWidget(wk)

        win_box = section_box("Window")
        s = self.win.ctx._settings
        self._restore_layout_cb = QCheckBox("Restore window size & dock layout on launch")
        self._restore_layout_cb.setChecked(s.value("window/restore_layout", True, type=bool))
        win_box.layout().addWidget(self._restore_layout_cb)
        reset = QPushButton("Reset to default layout")
        reset.clicked.connect(self._reset_layout)
        win_box.layout().addWidget(reset)
        v.addWidget(win_box)

        vw = section_box("Viewer")
        self._axes_cb = QCheckBox("Show orientation axes")
        self._axes_cb.setChecked(bool(getattr(self.win.ctx, "_axes_on", True)))
        vw.layout().addWidget(self._axes_cb)
        v.addWidget(vw)

        self._add_rows(page, T.in_group("Appearance"))

        v.addStretch(1)
        return page

    def _build_tools(self) -> QWidget:
        page = QWidget()
        v = QVBoxLayout(page)
        box = section_box("External tool paths")
        form = QFormLayout()
        from prothub.core import toolfind
        rows = [("vmd", "VMD executable", "vmd"),
                ("obabel", "Open Babel executable", "obabel"),
                ("amberhome", "AmberTools directory", None),
                ("promod3_python", "ProMod3 environment Python", None)]
        for key, label, probe in rows:
            e = QLineEdit(settings.tool_path(key))
            found = toolfind.find_binary(probe) if probe else ""
            e.setPlaceholderText(found or "auto-detect (blank)")
            btn = QPushButton("Browse…")
            if key == "amberhome":
                btn.clicked.connect(lambda _=0, w=e: self._pick_dir(w))
            else:
                btn.clicked.connect(lambda _=0, w=e: self._pick_file(w))
            r = QHBoxLayout()
            r.addWidget(e)
            r.addWidget(btn)
            wrap = QWidget()
            wrap.setLayout(r)
            form.addRow(label, wrap)
            self._tool_edits[key] = e
        box.layout().addLayout(form)
        box.layout().addWidget(self._hint(
            "Leave a field blank to auto-detect (PATH, this environment, then "
            "/usr/local/bin). A path set here is used as-is, wins over PATH, and "
            "takes effect immediately."))
        v.addWidget(box)
        v.addStretch(1)
        return page

    def _build_viewer(self) -> QWidget:
        page = QWidget()
        v = QVBoxLayout(page)

        rb = section_box("3D rendering")
        self._render_combo = NoScrollComboBox()
        self._render_combo.addItems(["Safe (software compositing)", "Fast (GPU compositing)"])
        self._render_combo.setCurrentIndex(1 if viewer_boot.viewer_render_mode() == "fast" else 0)
        rb.layout().addWidget(self._render_combo)
        rb.layout().addWidget(self._hint(
            "Fast composites the 3D view on the GPU (smoother rotation). Leave "
            "on Safe if the 3D pane comes up blank or black — full GPU "
            "compositing fails on some Linux graphics setups. Applies after "
            "restarting ProtHub."))
        v.addWidget(rb)

        self._add_rows(page, T.in_group("Default representations"))
        self._add_rows(page, T.in_group("3D viewer"))
        v.addWidget(self._hint("Representation defaults apply the next time a "
                               "structure is loaded."))
        v.addStretch(1)
        return page

    def _build_registry_tab(self, tab: str) -> QWidget:
        page = QWidget()
        v = QVBoxLayout(page)
        groups = [g for g in T.groups() if _GROUP_TAB.get(g) == tab]
        main = [t for g in groups for t in T.in_group(g) if not t.restart or t.readonly]
        advanced = [t for g in groups for t in T.in_group(g) if t.restart and not t.readonly]
        if main:
            self._add_rows(page, main)
        if advanced:
            adv_inner = QWidget()
            QVBoxLayout(adv_inner)
            self._add_rows(adv_inner, advanced)
            adv_inner.layout().addWidget(self._hint(
                "The defaults are validated. Change these only if you know why — "
                "a wrong value can quietly distort an analysis. Applies on the "
                "next launch."))
            v.addWidget(CollapsibleSection("Advanced parameters (restart to apply)",
                                           adv_inner, expanded=False))
        v.addStretch(1)
        return page

    # -- pickers ----------------------------------------------------------
    def _pick_dir(self, edit: QLineEdit) -> None:
        d = QFileDialog.getExistingDirectory(self, "Choose directory", edit.text() or "")
        if d:
            edit.setText(d)

    def _pick_file(self, edit: QLineEdit) -> None:
        f, _ = QFileDialog.getOpenFileName(self, "Choose executable", edit.text() or "")
        if f:
            edit.setText(f)

    def _reset_layout(self) -> None:
        s = self.win.ctx._settings
        s.remove("window/geometry")
        s.remove("window/state")
        if hasattr(self.win, "_apply_default_layout"):
            self.win._apply_default_layout()
        QMessageBox.information(self, "Window layout",
                               "Default size restored. Dock arrangement resets on the next launch.")

    def _restore_defaults(self) -> None:
        # clear every managed key, then reload the whole dialog's widgets
        payload: dict = {"tools": {k: None for k in self._tool_edits},
                        "scratch_dir": None, "downloads_dir": None}
        for t in T.REGISTRY:
            _set_dotted(payload, t.key, None)
        settings.set_many(payload)
        for key, w in self._widgets.items():
            t = T.spec(key)
            if t.kind in ("float",):
                w.setValue(float(t.default))
            elif t.kind == "int":
                w.setValue(int(t.default))
            elif t.kind == "choice":
                w.setCurrentText(str(t.default))
            elif t.kind == "color":
                w.set_color(str(t.default))
        for e in self._tool_edits.values():
            e.clear()
        self._scratch_edit.clear()
        self._downloads_edit.clear()
        self._render_combo.setCurrentIndex(0)
        self._axes_cb.setChecked(True)
        self._restore_layout_cb.setChecked(True)

    # -- apply ----------------------------------------------------------
    def apply(self) -> None:
        self._apply()

    def accept(self) -> None:  # type: ignore[override]
        self._apply()
        super().accept()

    def _apply(self) -> None:
        payload: dict = {}
        restart_needed = False

        tools = {k: (e.text().strip() or None) for k, e in self._tool_edits.items()}
        payload["tools"] = tools
        payload["scratch_dir"] = self._scratch_edit.text().strip() or None

        new_downloads_dir = self._downloads_edit.text().strip() or None
        if new_downloads_dir != (settings.downloads_dir() or None):
            restart_needed = True
        payload["downloads_dir"] = new_downloads_dir

        for key, w in self._widgets.items():
            t = T.spec(key)
            if t.readonly:
                continue
            new = self._widget_value(t, w)
            if new != T.value(key):
                _set_dotted(payload, key, None if new == t.default else new)
                if t.restart:
                    restart_needed = True

        settings.set_many(payload)
        settings.apply_process_defaults()               # live scratch dir

        # live font size -- re-applying the stylesheet updates every already-
        # built widget immediately, unlike the restart=True tunables above
        from PySide6.QtWidgets import QApplication
        from prothub.ui import theme as THEME
        app = QApplication.instance()
        if app is not None:
            THEME.apply_theme(app)

        # axis gizmo (QSettings + live)
        axes = self._axes_cb.isChecked()
        self.win.ctx._settings.setValue("viewer/show_axes", axes)
        if axes != bool(getattr(self.win.ctx, "_axes_on", True)):
            self.win.ctx._axes_on = axes
            try:
                self.win.session_ctl._update_axes()
            except Exception:
                pass

        self.win.ctx._settings.setValue("window/restore_layout",
                                        self._restore_layout_cb.isChecked())

        # live viewer prefs (background / highlight / hover)
        try:
            self.win.ctx.viewer._apply_viewer_prefs()
        except Exception:
            pass

        # render mode -> viewer_boot one-word file (+ restart prompt)
        new_mode = "fast" if self._render_combo.currentIndex() == 1 else "safe"
        if new_mode != viewer_boot.viewer_render_mode():
            viewer_boot.set_viewer_render_mode(new_mode)
            QMessageBox.information(
                self, "Viewer rendering",
                f"3D viewer set to {new_mode} mode.\n\nRestart ProtHub for this "
                "to take effect. If the 3D pane comes up blank in fast mode, "
                "switch it back.")
        elif restart_needed:
            QMessageBox.information(self, "Settings",
                                   "Some changes apply the next time ProtHub starts.")


def _set_dotted(d: dict, dotted: str, value) -> None:
    parts = dotted.split(".")
    node = d
    for p in parts[:-1]:
        node = node.setdefault(p, {})
    node[parts[-1]] = value


class _ColorButton(QPushButton):
    def __init__(self, hex_color: str):
        super().__init__(hex_color)
        self._color = hex_color
        self._restyle()
        self.clicked.connect(self._pick)

    def _pick(self) -> None:
        from PySide6.QtGui import QColor
        c = QColorDialog.getColor(QColor(self._color), self, "Choose colour")
        if c.isValid():
            self.set_color(c.name())

    def set_color(self, hex_color: str) -> None:
        self._color = hex_color
        self.setText(hex_color)
        self._restyle()

    def _restyle(self) -> None:
        self.setStyleSheet(f"background:{self._color}; padding:3px 8px;")

    def color(self) -> str:
        return self._color
