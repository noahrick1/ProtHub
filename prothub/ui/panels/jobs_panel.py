"""Jobs panel: log into a resource, pick a job kind (core.hpc_jobkind),
configure it, and run it locally or on an HPC cluster. NAMD -- a multi-stage
simulation (structure inputs, parameter files, box, per-stage settings) --
was the only job kind for a long time, so most of this panel is still its
configuration UI; Boltz-2 (a sequence + optional template, see
core.boltz2_jobkind) and a much simpler "Generic container job" (an
Apptainer/Singularity image + command, see core.container_jobkind) are the
other two. All three now run inside a container image (see
core.container_jobkind's module docstring) and are tracked the same way,
through the status.json/output-manifest contract in core.job_status.

Top-to-bottom layout, deliberate rather than incidental:
1. **Resource** (always visible, topmost) -- target selection, connect/
   disconnect, work directory. First on the panel because checking on an
   already-submitted job (next) needs a connection, not a job-kind
   selection -- a user who only wants that should never have to scroll
   past job configuration to reach it.
2. **Runs** (expanded by default) -- the status list of submitted jobs,
   right under the login it belongs to, for the same reason.
3. The job-kind picker, then job-kind-specific configuration sections --
   see _scope_to_job_kinds()/set_visible_for_job_kind().
4. **Run** -- resource setup (account/partition/walltime/CPUs/GPUs/modules)
   sits here, right before the action it actually shapes, not up by the
   login above: logging in and dialing in one run's own compute request
   are different moments for a user, even though both edit the same
   ClusterTarget underneath.

Like every other tool panel, this is mostly a thin view — signals for user
intent, setter/getter methods for state main_window pushes in or reads back.
Deliberate exceptions, all scoped to state that never touches the molecular
model or undo stack:

* ResourceTargetDialog / ResourceSetupDialog call prothub.core.hpc directly
  (SSH discover/spider, or in ResourceTargetDialog's case just local
  ~/.ssh/config inspection — it never itself opens a connection) rather than
  routing through main_window — self-contained modal configuration wizards,
  not main-window-owned dock panels.
* JobsPanel manages ClusterTarget CRUD (load/save/delete) directly via
  prothub.core.hpc_cluster, and owns one persistent SSH connection for the
  session ("Connect to resource" above) that ResourceSetupDialog, the
  "Change work directory…" browser, and main_window's run/scan/pull/delete
  handlers all borrow rather than each opening their own — these are local
  session/config concerns, not part of the app's molecular model, so
  there's nothing for main_window to own here.
"""
from __future__ import annotations

import posixpath
from dataclasses import replace
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QToolBox,
    QVBoxLayout,
    QWidget,
)

from prothub.core import hpc as HPC
from prothub.core import hpc_cluster as HC
from prothub.core.hpc_cluster import ClusterTarget
from prothub.ui.collapsible_section import CollapsibleSection
from prothub.ui.help_button import HelpButton
from prothub.ui.no_scroll_widgets import NoScrollComboBox, NoScrollSpinBox
from prothub.ui.section import section_box
from prothub.core.hpc_defaults import (
    EXEC_STYLES,
    FEP_DEFAULT_WINDOW_SIZE,
    GENERAL_FIELD_GROUPS,
    INPUT_TYPES,
    TEXT_FIELD_CHOICES,
    UI_STAGE_KINDS,
)

_ID = Qt.UserRole

# UI-only stage kinds that don't correspond 1:1 to an engine function name —
# see the "FEP settings" note in jobs_panel's class docstring.
_UI_TO_ENGINE_KIND = {"FEP forward": "FEP", "FEP backward": "FEP"}


def _all_general_fields():
    for _label, fields in GENERAL_FIELD_GROUPS:
        yield from fields


def _quote(widget_kind: str, text: str) -> str:
    text = text.strip()
    if widget_kind in ("onoff", "text"):
        return f'"{text}"'
    return text or "0"


def _unquote(value: str) -> str:
    value = value.strip()
    if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
        return value[1:-1]
    return value


# NAMD accepts either vocabulary for a boolean keyword; the schema's own
# default text picks one per field (e.g. GENERAL_pme="yes", GENERAL_pbc="on"),
# so the dropdown offers whichever pair the field's own default already uses
# rather than normalizing every field to the same two words.
_ONOFF_PAIRS = (("on", "off"), ("yes", "no"))


def _onoff_choices(default: str) -> List[str]:
    low = default.strip().lower()
    for a, b in _ONOFF_PAIRS:
        if low == a:
            return [a, b]
        if low == b:
            return [b, a]
    return ["on", "off"]  # not expected given the curated schema's own defaults


def _field_text(widget) -> str:
    return widget.currentText() if isinstance(widget, QComboBox) else widget.text()


def _set_field_text(widget, text: str) -> None:
    if isinstance(widget, QComboBox):
        # setCurrentText() only reliably works on an *editable* combo box;
        # these are deliberately non-editable (see the construction loop), so
        # select by index instead. A value that isn't one of the listed
        # choices (e.g. from a saved project referencing a value no longer
        # offered) is left as whatever was already selected rather than
        # raising.
        idx = widget.findText(text)
        if idx >= 0:
            widget.setCurrentIndex(idx)
    else:
        widget.setText(text)


def _parse_raw_overrides(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        out[key.strip()] = value.strip()
    return out


def _overrides_to_text(overrides: Dict[str, str]) -> str:
    return "\n".join(f"{k}={v}" for k, v in overrides.items())



class ResourceTargetDialog(QDialog):
    """Build/edit one ClusterTarget's *identity*: name, "Run locally" vs.
    SSH, host, and an optional identity-file override (see module docstring).

    Deliberately holds no live connection of its own — login details are
    only *inferred* from ~/.ssh/config for a preview label, never actually
    dialed here. The work directory isn't set here either, for the same
    reason: picking a *remote* one needs a live connection this dialog
    doesn't hold, so it's set/changed exclusively via the main panel's
    "Change work directory…" button (local or remote) once a target exists.
    Everything about *how a job runs* on this target (account, partition,
    walltime/nodes/tasks/CPUs/GPUs, modules) lives in the separate
    ResourceSetupDialog instead.
    """

    def __init__(self, target: Optional[ClusterTarget] = None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Resource target")
        self._original = target

        lay = QVBoxLayout(self)
        form = QFormLayout()

        self.name_edit = QLineEdit(target.name if target else "")
        form.addRow("Name:", self.name_edit)

        self.local_check = QCheckBox("Run locally (no SLURM/SSH)")
        self.local_check.setToolTip(
            "Run NAMD as a direct subprocess on this machine instead of over "
            "SSH/Slurm. Host and identity file are ignored; the work "
            "directory below becomes a local folder instead of a remote one.")
        if target:
            self.local_check.setChecked(target.is_local)
        form.addRow(self.local_check)

        self.host = NoScrollComboBox()
        self.host.setEditable(True)
        self.host.addItems([h.alias for h in HPC.list_ssh_hosts()])
        if target:
            self.host.setCurrentText(target.host_alias)
        self.host.currentTextChanged.connect(self._update_login_preview)
        form.addRow("SSH host (~/.ssh/config alias, or type one):", self.host)

        self.identity_file_edit = QLineEdit(target.identity_file if target else "")
        self.identity_file_edit.setPlaceholderText("optional — overrides ~/.ssh/config's own key")
        self.identity_file_edit.textChanged.connect(self._update_login_preview)
        id_row = QHBoxLayout()
        id_row.addWidget(self.identity_file_edit, 1)
        self.identity_browse_btn = QPushButton("Browse…")
        self.identity_browse_btn.setToolTip("Pick a private key file from this machine.")
        self.identity_browse_btn.clicked.connect(self._on_browse_identity_file)
        id_row.addWidget(self.identity_browse_btn)
        form.addRow("Identity file:", id_row)

        self.login_preview = QLabel("")
        self.login_preview.setWordWrap(True)
        self.login_preview.setStyleSheet("color: #9aa0a6;")
        form.addRow("", self.login_preview)

        wd_row = QWidget()
        wd_lay = QHBoxLayout(wd_row)
        wd_lay.setContentsMargins(0, 0, 0, 0)
        wd_lay.addWidget(QLabel("Work directory is set afterward"))
        wd_lay.addWidget(HelpButton(
            "Set the work directory afterward with 'Change work "
            "directory…' in the main panel (local folder picker, "
            "or a live-connection browse for a remote target). "
            "Every simulation gets its own subfolder there, named "
            "after the simulation name."))
        wd_lay.addStretch(1)
        form.addRow("", wd_row)

        lay.addLayout(form)

        self.local_check.toggled.connect(self._on_local_toggled)
        self._on_local_toggled(self.local_check.isChecked())
        self._update_login_preview()

        buttons = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)
        self.resize(480, 320)

    def _on_local_toggled(self, checked: bool) -> None:
        self.host.setEnabled(not checked)
        self.identity_file_edit.setEnabled(not checked)
        self.identity_browse_btn.setEnabled(not checked)
        self._update_login_preview()

    def _update_login_preview(self, *_: object) -> None:
        if self.local_check.isChecked():
            self.login_preview.setText("")
            return
        alias = self.host.currentText().strip()
        if not alias:
            self.login_preview.setText("")
            return
        match = next((h for h in HPC.list_ssh_hosts() if h.alias == alias), None)
        key = self.identity_file_edit.text().strip()
        if match:
            who = match.user or "(default user)"
            key_shown = key or match.identity_file or "(ssh-config default / agent)"
            self.login_preview.setText(
                f"Will connect as {who}@{match.hostname}:{match.port} using {key_shown}.")
        else:
            key_shown = key or "the default SSH key"
            self.login_preview.setText(
                f"No matching ~/.ssh/config entry — will try '{alias}' directly "
                f"using {key_shown}.")

    def _on_browse_identity_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Select SSH identity file", str(Path.home() / ".ssh"))
        if path:
            self.identity_file_edit.setText(path)

    def result_target(self) -> ClusterTarget:
        base = self._original if self._original is not None else ClusterTarget(name="", host_alias="")
        return replace(
            base,
            name=self.name_edit.text().strip(),
            is_local=self.local_check.isChecked(),
            host_alias=self.host.currentText().strip(),
            identity_file=self.identity_file_edit.text().strip(),
        )


class ResourceSetupDialog(QDialog):
    """Edit the "how a job runs here" facet of an already-defined
    ClusterTarget: account, partition, walltime/nodes/tasks/CPUs/GPUs, NAMD
    invocation style, and modules (see module docstring).

    `client` is the caller's already-open connection (JobsPanel's
    persistent "Connect to resource"), or None if not connected / the
    target is local — this dialog never calls HPC.connect()/HPC.close()
    itself, it only ever borrows. Partition/module scan results are cached
    on the target itself (scanned_partitions/scanned_modules): reopening
    this dialog shows the cached list immediately with no reconnect, and
    only auto-scans on open if there's no cache yet at all — "Re-scan"
    always re-queries on demand.
    """

    def __init__(self, target: ClusterTarget, client, parent=None):
        super().__init__(parent)
        self._original = target
        self._client = client
        self._scanned_partitions = list(target.scanned_partitions)
        self._scanned_modules = list(target.scanned_modules)
        self.setWindowTitle(f"Resource setup — {target.name}")

        lay = QVBoxLayout(self)
        form = QFormLayout()

        self.account = QLineEdit(target.account)
        form.addRow("Account:", self.account)
        self.partition = NoScrollComboBox()
        self.partition.setEditable(True)
        if target.scanned_partitions:
            self.partition.addItems(target.scanned_partitions)
        self.partition.setCurrentText(target.partition)
        form.addRow("Partition:", self.partition)
        self.walltime = QLineEdit(target.walltime or "1-00:00:00")
        form.addRow("Walltime:", self.walltime)

        self.nodes = NoScrollSpinBox(); self.nodes.setRange(1, 1000)
        self.nodes.setValue(target.nodes)
        form.addRow("Nodes:", self.nodes)
        self.ntasks = NoScrollSpinBox(); self.ntasks.setRange(1, 1000)
        self.ntasks.setValue(target.ntasks_per_node)
        form.addRow("Tasks per node:", self.ntasks)
        self.cpus = NoScrollSpinBox(); self.cpus.setRange(1, 256)
        self.cpus.setValue(target.cpus_per_task)
        form.addRow("CPUs per task:", self.cpus)
        self.gpus = QLineEdit(target.gpus)
        self.gpus.setPlaceholderText("e.g. H100:1 (blank = no GPU)")
        form.addRow("GPUs:", self.gpus)

        self.exec_style = NoScrollComboBox()
        self.exec_style.addItems(EXEC_STYLES)
        self.exec_style.setCurrentText(target.exec_style)
        form.addRow("NAMD invocation style:", self.exec_style)

        lay.addLayout(form)

        lay.addWidget(QLabel("Modules (one per line, in load order):"))
        self.modules = QPlainTextEdit("\n".join(target.modules))
        self.modules.setMaximumHeight(90)
        lay.addWidget(self.modules)

        mrow = QHBoxLayout()
        self.module_pick = NoScrollComboBox()
        self.module_pick.setEditable(True)
        if target.scanned_modules:
            self.module_pick.addItems(target.scanned_modules)
        self.module_pick.setPlaceholderText("NAMD module to resolve…")
        mrow.addWidget(self.module_pick, 1)
        self._scan_btn = QPushButton("Re-scan")
        self._scan_btn.setToolTip(
            "Query the connected host's Slurm partitions and available "
            "environment modules — auto-picks and resolves a NAMD-named "
            "module into the list below when one is found. Falls back to "
            "`module spider namd` if NAMD doesn't show up in plain `module "
            "avail` (common on hierarchical/Lmod systems, where it stays "
            "hidden until its own prerequisites are loaded).")
        self._scan_btn.clicked.connect(lambda: self._on_scan())
        mrow.addWidget(self._scan_btn)
        self._resolve_btn = QPushButton("Resolve dependencies")
        self._resolve_btn.setToolTip(
            "Run `module spider` on whichever module is picked above to "
            "auto-fill its prerequisite load order below. Best-effort "
            "parsing (module systems vary) — review and edit before saving.")
        self._resolve_btn.clicked.connect(self._resolve_dependencies)
        mrow.addWidget(self._resolve_btn)
        lay.addLayout(mrow)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setStyleSheet("color: #9aa0a6;")
        lay.addWidget(self.status)

        is_local = target.is_local
        for w in (self.account, self.partition, self.walltime, self.nodes, self.ntasks, self.gpus):
            w.setEnabled(not is_local)
        connected = (not is_local) and client is not None
        self._scan_btn.setEnabled(connected)
        self._resolve_btn.setEnabled(connected)
        self.module_pick.setEnabled(not is_local)
        has_cache = bool(target.scanned_partitions or target.scanned_modules)
        if not is_local and client is None:
            self.status.setText("Connect to the resource first (from the main panel) to scan partitions/modules.")
        elif has_cache:
            self.status.setText(
                "Showing partitions/modules from a previous scan — click Re-scan to refresh.")

        buttons = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)
        self.resize(480, 560)

        if connected and not has_cache:
            self._on_scan()

    def _on_scan(self, status_prefix: str = "") -> None:
        if self._client is None:
            self.status.setText(status_prefix + "Connect first.")
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            part_res = HPC.list_partitions(self._client)
            modules = HPC.list_available_modules(self._client)
            namd_candidates = [m for m in modules if "namd" in m.lower()]
            hidden = False
            if not namd_candidates:
                # `module avail` only shows what's visible given whatever is
                # currently loaded — on a hierarchical (Lmod) module system,
                # NAMD can be entirely absent from it until its own
                # prerequisites (a compiler/MPI toolchain) are loaded first.
                # `module spider <term>` searches the whole tree regardless,
                # so fall back to it before giving up.
                search = HPC.spider_search(self._client, "namd")
                if search.ok and search.modules:
                    namd_candidates = search.modules
                    hidden = True
        finally:
            QApplication.restoreOverrideCursor()

        msgs = []
        if part_res.ok:
            self._scanned_partitions = list(part_res.partitions)
            self.partition.clear()
            self.partition.addItems(part_res.partitions)
            if part_res.default:
                self.partition.setCurrentText(part_res.default)
            msgs.append(f"{len(part_res.partitions)} partition(s) found" +
                        (f" (default: {part_res.default})" if part_res.default else ""))
        else:
            msgs.append(f"partition scan failed: {part_res.error}")

        self._scanned_modules = sorted(set(modules) | set(namd_candidates))
        self.module_pick.clear()
        self.module_pick.addItems(self._scanned_modules)
        if namd_candidates:
            best = namd_candidates[0]
            self.module_pick.setCurrentText(best)
            spider = HPC.spider_module(self._client, best)
            if spider.ok:
                self.modules.setPlainText("\n".join(spider.load_order))
                note = (" (hidden from plain `module avail` — found via `module "
                         "spider`; load its prerequisites first)") if hidden else ""
                msgs.append(f"NAMD module '{best}' found{note}, dependencies resolved — review before saving.")
            else:
                msgs.append(f"found NAMD module '{best}' but dependency resolve failed: {spider.error}")
        else:
            msgs.append(f"{len(modules)} module(s) found, none look like NAMD "
                        "(checked `module avail` and `module spider namd`) — "
                        "pick one manually and Resolve.")

        self.status.setText(status_prefix + " ".join(msgs))

    def _resolve_dependencies(self) -> None:
        if self._client is None:
            self.status.setText("Connect first.")
            return
        module_name = self.module_pick.currentText().strip()
        if not module_name:
            self.status.setText("Pick a module first.")
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            spider = HPC.spider_module(self._client, module_name)
        finally:
            QApplication.restoreOverrideCursor()
        if not spider.ok:
            self.status.setText(f"spider failed: {spider.error}")
            return
        self.modules.setPlainText("\n".join(spider.load_order))
        self.status.setText(f"Resolved load order for {module_name} — review before saving.")

    def result_target(self) -> ClusterTarget:
        modules = [m.strip() for m in self.modules.toPlainText().splitlines() if m.strip()]
        return replace(
            self._original,
            account=self.account.text().strip(),
            partition=self.partition.currentText().strip(),
            walltime=self.walltime.text().strip() or "1-00:00:00",
            nodes=self.nodes.value(),
            ntasks_per_node=self.ntasks.value(),
            cpus_per_task=self.cpus.value(),
            gpus=self.gpus.text().strip(),
            modules=modules,
            exec_style=self.exec_style.currentText(),
            scanned_partitions=self._scanned_partitions,
            scanned_modules=self._scanned_modules,
        )


class RemoteDirBrowserDialog(QDialog):
    """Browse one SSH host's remote filesystem to pick a directory — same
    "self-contained modal, calls prothub.core.hpc directly" pattern as
    ResourceTargetDialog (see module docstring): browsing doesn't touch
    _job_project/main_window state, it just returns a path string.

    Opens a single SSH connection for the dialog's lifetime (closed on
    accept/reject/close) rather than reconnecting per navigation click —
    unless `client` is passed in already connected (e.g. JobsPanel's
    persistent "Connect to resource"), in which case this dialog borrows it
    and leaves closing it to whoever owns it.
    """

    def __init__(self, host_alias: str, initial_path: str = "", parent=None, client=None):
        super().__init__(parent)
        self.setWindowTitle(f"Browse {host_alias}")
        self._client = client
        self._owns_client = client is None

        lay = QVBoxLayout(self)

        prow = QHBoxLayout()
        self.path_edit = QLineEdit(initial_path)
        self.path_edit.returnPressed.connect(lambda: self._list(self.path_edit.text().strip()))
        prow.addWidget(self.path_edit, 1)
        go_btn = QPushButton("Go")
        go_btn.clicked.connect(lambda: self._list(self.path_edit.text().strip()))
        prow.addWidget(go_btn)
        lay.addWidget(QLabel(f"Host: {host_alias}"))
        lay.addLayout(prow)

        self.entry_list = QListWidget()
        self.entry_list.itemDoubleClicked.connect(self._on_double_click)
        lay.addWidget(self.entry_list, 1)

        nrow = QHBoxLayout()
        self.new_folder_edit = QLineEdit()
        self.new_folder_edit.setPlaceholderText("New folder name…")
        nrow.addWidget(self.new_folder_edit, 1)
        new_folder_btn = QPushButton("Create folder")
        new_folder_btn.clicked.connect(self._on_create_folder)
        nrow.addWidget(new_folder_btn)
        lay.addLayout(nrow)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setStyleSheet("color: #9aa0a6;")
        lay.addWidget(self.status)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)
        self.resize(480, 420)

        if self._client is None:
            self._connect(host_alias)
        self._list(initial_path)

    def _connect(self, host_alias: str) -> None:
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = HPC.connect(host_alias)
        finally:
            QApplication.restoreOverrideCursor()
        if not res.ok:
            self.status.setText(f"Connect failed: {res.error}")
            return
        self._client = res.client

    def _list(self, path: str) -> None:
        if self._client is None:
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = HPC.list_remote_dir(self._client, path)
        finally:
            QApplication.restoreOverrideCursor()
        if not res.ok:
            self.status.setText(f"Listing failed: {res.error}")
            return
        self.path_edit.setText(res.path)
        self.entry_list.clear()
        parent = QListWidgetItem("..")
        parent.setData(Qt.UserRole, "..")
        self.entry_list.addItem(parent)
        for entry in res.entries:
            label = f"{entry.name}/" if entry.is_dir else entry.name
            it = QListWidgetItem(label)
            it.setData(Qt.UserRole, entry.name if entry.is_dir else None)
            self.entry_list.addItem(it)
        self.status.setText(f"{len(res.entries)} entr{'y' if len(res.entries) == 1 else 'ies'}.")

    def _on_double_click(self, item: QListWidgetItem) -> None:
        name = item.data(Qt.UserRole)
        if name is None:
            return  # a file, not a directory — nothing to descend into
        if name == "..":
            self._list(posixpath.dirname(self.path_edit.text().strip().rstrip("/")) or "/")
        else:
            self._list(posixpath.join(self.path_edit.text().strip(), name))

    def _on_create_folder(self) -> None:
        name = self.new_folder_edit.text().strip()
        if not name or self._client is None:
            return
        target = posixpath.join(self.path_edit.text().strip(), name)
        try:
            sftp = self._client.open_sftp()
            try:
                HPC.make_remote_dir(sftp, target)
            finally:
                sftp.close()
        except Exception as exc:
            self.status.setText(f"Create folder failed: {exc}")
            return
        self.new_folder_edit.clear()
        self._list(self.path_edit.text().strip())

    def selected_path(self) -> str:
        return self.path_edit.text().strip()

    def done(self, result: int) -> None:
        if self._owns_client and self._client is not None:
            HPC.close(self._client)
        self._client = None
        super().done(result)


class JobsPanel(QGroupBox):
    """Reflects and edits a JobProject (owned by main_window) plus local
    ClusterTarget presets (owned by this panel — see module docstring).

    The job-kind picker (top, always visible, mirrors system_build_panel.py's
    own build-target picker exactly) decides which configuration section
    below actually applies — see _scope_to_job_kinds()/set_visible_for_job_kind().
    NAMD (the "Input Files"/"MD Settings"/"Simulation stages" sections) was
    the only job kind for a long time, so most of this panel is still about
    it specifically; "Boltz-2 prediction" and "Container job" are the other
    two, both much simpler. The job name field, the resource-connection/
    run/run-history sections are genuinely shared across every job kind, so
    they stay unscoped.

    FEP settings: a full FEP run (sim_example/FEP.sh) is FEPmin -> a forward
    leg (lambda 0 -> 1) -> a backward leg (lambda 1 -> 0) — the only thing
    that meaningfully differs *between* the two legs is that direction, so
    the stage-kind combo offers "FEP forward"/"FEP backward" instead of a
    bare "FEP", and picking one auto-derives that stage's FEP_lambdastart/
    lambdaend/lambdawindow (using the FEP tab's "window size" field for the
    magnitude) rather than exposing them as editable widgets. Both map to the
    same real engine kind "FEP" (StageSpec.kind/StageSpec never sees "FEP
    forward" — see _UI_TO_ENGINE_KIND). Every other FEP_* field is rarely
    touched in practice (the reference example relies on the engine's own
    defaults for all of them) and lives in the FEP tab as an ordinary
    project-wide general_overrides entry, same as any other setting; a
    one-off per-stage FEP tweak still has the stage-specific raw-overrides
    box, same as any other stage.
    """

    jobKindChanged = Signal(str)

    useLastStructureRequested = Signal()
    useSelectedStructureRequested = Signal()
    browseStructureRequested = Signal()
    addParameterFilesRequested = Signal()
    addParameterFolderRequested = Signal()
    removeParameterFileRequested = Signal(int)          # index
    autoBoxRequested = Signal()
    drawBoxRequested = Signal()

    stageAddRequested = Signal(str, str, int, object)          # kind, inputtype, numsteps, overrides
    stageUpdateRequested = Signal(int, str, str, int, object)  # index, kind, inputtype, numsteps, overrides
    stageRemoveRequested = Signal(int)
    stageMoveRequested = Signal(int, bool)                      # index, move_up

    targetChanged = Signal()
    pullContainerRequested = Signal(str)            # job-kind key
    refreshContainerStatusRequested = Signal(str)   # job-kind key
    boltz2UseCurrentStructureRequested = Signal()   # export the selected structure as the Boltz-2 template
    gromacsPrepareRequested = Signal(object)        # list of stage kinds to render .mdp files for
    gromacsDeleteBundleRequested = Signal(str)      # bundle name
    runSimulationRequested = Signal()
    exportNamdFolderRequested = Signal()         # stage the NAMD project to a folder, run nothing
    loadStructureRequested = Signal(str)        # simulation (work_dir subfolder) name
    refreshSimStatusRequested = Signal(str)     # simulation (work_dir subfolder) name
    pullSimRequested = Signal(str)
    deleteSimRequested = Signal(str)
    simSelectionChanged = Signal(str)           # simulation name, or "" if none selected

    def __init__(self, parent=None):
        super().__init__("Jobs", parent)
        self._loading = False
        self._param_names: List[str] = []
        self._boltz2_template_path: Optional[Path] = None
        self._targets: List[ClusterTarget] = HC.load_targets()
        # (widget, {job-kind keys it's shown for}) -- see _scope_to_job_kinds()/
        # set_visible_for_job_kind() below, the exact pattern
        # system_build_panel.py's own build-target picker already
        # established. Anything never registered stays visible for every
        # job kind, the correct default for genuinely shared content (the
        # job name field, the resource/run/runs sections below).
        self._job_kind_scoped_widgets: list = []

        lay = QVBoxLayout(self)

        # ====================================================== Resource
        # First thing on the panel, above even the job-kind picker: checking
        # on an already-submitted job (below, in Runs) needs a connection,
        # not a job-kind selection, so a user who only wants to do that
        # should never have to scroll past job configuration to reach it.
        # Always visible, not inside a CollapsibleSection -- connection
        # state is persistent, important state, the same reasoning the
        # job-kind picker below is already built on.
        res_login_box = section_box("Resource")
        rllay = res_login_box.layout()

        # Two rows, not one -- the combo plus all three buttons side by side
        # needed ~325px, wider than the dock ever comfortably gets.
        self.target_combo = NoScrollComboBox()
        self.target_combo.currentIndexChanged.connect(self._update_local_mode)
        self._refresh_target_combo()
        rllay.addWidget(self.target_combo)
        crow = QHBoxLayout()
        new_target_btn = QPushButton("New…")
        new_target_btn.clicked.connect(self._on_new_target)
        crow.addWidget(new_target_btn)
        edit_target_btn = QPushButton("Edit…")
        edit_target_btn.clicked.connect(self._on_edit_target)
        crow.addWidget(edit_target_btn)
        delete_target_btn = QPushButton("Delete")
        delete_target_btn.clicked.connect(self._on_delete_target)
        crow.addWidget(delete_target_btn)
        crow.addStretch(1)
        rllay.addLayout(crow)

        self.resource_status_label = QLabel("● Not connected")
        self.resource_status_label.setWordWrap(True)
        rllay.addWidget(self.resource_status_label)
        self.connect_toggle_btn = QPushButton("Connect to resource")
        self.connect_toggle_btn.clicked.connect(self._on_connect_toggle)
        rllay.addWidget(self.connect_toggle_btn)

        # Set once per target, not per job -- lives right under the login
        # it belongs to, not down by Run/Resource setup below.
        self.work_dir_label = QLabel("Work directory: (not set)")
        self.work_dir_label.setWordWrap(True)
        self.work_dir_label.setStyleSheet("color: #9aa0a6;")
        rllay.addWidget(self.work_dir_label)
        self.change_work_dir_btn = QPushButton("Change work directory…")
        self.change_work_dir_btn.setToolTip(
            "Pick the base folder this target's simulations live under — a "
            "local folder picker for a 'Run locally' target, or a live-"
            "connection browse for a remote one (needs Connect first).")
        self.change_work_dir_btn.clicked.connect(self._on_change_work_dir)
        rllay.addWidget(self.change_work_dir_btn)

        lay.addWidget(res_login_box)

        # =================================================== Containers
        # Right under the login it belongs to -- pulling is resource-
        # specific (a pull job runs on whatever's connected above), so it
        # has no meaning before a target is picked, same reasoning "Runs"
        # below already sits here rather than down by the job-kind config.
        # Built generically from whatever core.hpc_jobkind's registry
        # reports (see set_container_options(), called once by
        # HpcController at startup) -- this panel has no import of
        # hpc_jobkind itself, same "thin view" convention the job-kind
        # picker's own set_job_kind_options() already establishes, so a
        # third curated container needs no change here at all.
        self._container_cards: Dict[str, dict] = {}
        containers_box = QWidget()
        colay = QVBoxLayout(containers_box)
        colay.setContentsMargins(0, 0, 0, 0)
        colay.addWidget(_hdr(
            "Containers", "Pull a container image onto the connected "
            "resource ahead of time, so running a job below doesn't "
            "silently absorb a first-use download with no visibility into "
            "how long it'll take. Not required either way -- a job pulls "
            "its own image on first use if it isn't already cached."))
        self._containers_cards_layout = QVBoxLayout()
        colay.addLayout(self._containers_cards_layout)
        self.containers_section = CollapsibleSection("Containers", containers_box, expanded=True)
        lay.addWidget(self.containers_section)

        # ========================================================== Runs
        # The status list of submitted jobs -- right under the login it
        # belongs to (checking status needs a connection, not a job-kind
        # selection), expanded by default so it's visible without an extra
        # click for a user who opened this tab just to check on something
        # already running.
        runs_box = QWidget()
        rulay = QVBoxLayout(runs_box)
        rulay.setContentsMargins(0, 0, 0, 0)
        self.sim_run_list = QListWidget()
        self.sim_run_list.setMinimumHeight(90)
        self.sim_run_list.currentItemChanged.connect(
            lambda cur, _prev: self.simSelectionChanged.emit(
                cur.data(Qt.UserRole) if cur else ""))
        rulay.addWidget(self.sim_run_list)
        sim_row1 = QHBoxLayout()
        load_structure_btn = QPushButton("Load Structure")
        load_structure_btn.setToolTip(
            "Load this simulation's input PDB + PSF into the Structures panel.")
        load_structure_btn.clicked.connect(self._on_load_structure_selected)
        sim_row1.addWidget(load_structure_btn)
        rulay.addLayout(sim_row1)
        sim_row2 = QHBoxLayout()
        refresh_status_btn = QPushButton("Refresh status")
        refresh_status_btn.clicked.connect(self._on_refresh_selected_status)
        sim_row2.addWidget(refresh_status_btn)
        pull_sim_btn = QPushButton("Pull results")
        pull_sim_btn.setToolTip("Download the selected simulation's remote folder to a local folder you choose.")
        pull_sim_btn.clicked.connect(self._on_pull_selected)
        sim_row2.addWidget(pull_sim_btn)
        delete_sim_btn = QPushButton("Delete")
        delete_sim_btn.setToolTip("Deletes the selected simulation's files (asks for confirmation first).")
        delete_sim_btn.clicked.connect(self._on_delete_selected)
        sim_row2.addWidget(delete_sim_btn)
        rulay.addLayout(sim_row2)

        self.stage_label = QLabel("Stage: —")
        rulay.addWidget(self.stage_label)
        self.stage_log_view = QPlainTextEdit()
        self.stage_log_view.setReadOnly(True)
        self.stage_log_view.setMaximumHeight(160)
        self.stage_log_view.setPlaceholderText(
            "Select a simulation to see its current stage's last lines here.")
        rulay.addWidget(self.stage_log_view)

        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumHeight(90)
        rulay.addWidget(self.log_view)

        lay.addWidget(CollapsibleSection("Runs", runs_box, expanded=True))

        # Everything from the job-kind picker through the last per-kind
        # config section below is wrapped in one visually distinct group --
        # what's *inside* it changes based on the picker, unlike Resource/
        # Containers/Runs above (always relevant) and Run below (the final
        # action) -- so the picker's effect on the rest of the panel reads
        # as one clear zone at a glance instead of blending into the
        # sections around it. A pure layout change: every widget/signal
        # below is unchanged, only its shared visual parent (cfg_lay,
        # instead of the panel's own top-level lay) is new. A plain QWidget,
        # not a QGroupBox -- CollapsibleSection (every other section in this
        # panel) deliberately sets zero content margins for exactly this
        # reason: this dock is checked against a hard 340px minimum width
        # (test_ui_layout.py's phase_no_panel_overflow), and MD Settings'
        # own fields already need close to all of it -- a QGroupBox's real,
        # nonzero border/margin was enough on its own to push it over.
        job_config_box = QWidget()
        cfg_lay = QVBoxLayout(job_config_box)
        cfg_lay.setContentsMargins(0, 0, 0, 0)
        cfg_lay.addWidget(_hdr(
            "Job configuration",
            "Fields below change based on the job kind picked here -- "
            "NAMD's own structure/parameter/stage config has no meaning "
            "for Boltz-2 or a generic container job, and vice versa."))

        # The job-kind picker is the mode switch deciding what every
        # section below means -- always visible, not inside a
        # CollapsibleSection like the settings groups it governs (mirrors
        # system_build_panel.py's own build-target picker exactly).
        kind_row = QWidget()
        kind_lay = QHBoxLayout(kind_row)
        kind_lay.setContentsMargins(0, 0, 0, 0)
        kind_lay.addWidget(QLabel("Job kind:"))
        self.job_kind_combo = NoScrollComboBox()
        self.job_kind_combo.setToolTip("What kind of job to configure and run.")
        self.job_kind_combo.currentIndexChanged.connect(
            lambda _i: self.jobKindChanged.emit(self.current_job_kind()))
        kind_lay.addWidget(self.job_kind_combo, 1)
        cfg_lay.addWidget(kind_row)

        # -- job name: kept outside every collapsible section, since it's
        # the one thing relevant regardless of which section or job kind is
        # selected (used in the workflow script filename, the staging
        # folder, etc.). -------------------------------------------------
        name_form = QFormLayout()
        self.sim_name = QLineEdit()
        name_form.addRow("Job name:", self.sim_name)
        cfg_lay.addLayout(name_form)

        # ==================================================== Input Files
        input_box = QWidget()
        ilay = QVBoxLayout(input_box)
        ilay.setContentsMargins(0, 0, 0, 0)

        ilay.addWidget(_hdr("Structure"))
        self.structure_label = QLabel("No PSF/PDB set.")
        self.structure_label.setWordWrap(True)
        ilay.addWidget(self.structure_label)
        # Two rows rather than one: a narrow side-dock can't fit three buttons
        # side by side without forcing the whole panel wider.
        srow = QHBoxLayout()
        use_last_btn = QPushButton("Use most recent PSF")
        use_last_btn.clicked.connect(lambda: self.useLastStructureRequested.emit())
        srow.addWidget(use_last_btn)
        browse_btn = QPushButton("Browse…")
        browse_btn.clicked.connect(lambda: self.browseStructureRequested.emit())
        srow.addWidget(browse_btn)
        ilay.addLayout(srow)
        use_selected_btn = QPushButton("Use selected structure")
        use_selected_btn.setToolTip(
            "Load the PSF + PDB attached to whichever structure is currently "
            "selected in the Structures panel (● icon = has one attached — "
            "from Generate PSF/Solvate/Ionize, or 'Attach PSF…').")
        use_selected_btn.clicked.connect(lambda: self.useSelectedStructureRequested.emit())
        ilay.addWidget(use_selected_btn)

        ilay.addWidget(_hdr("Parameter (.prm) files",
            "Auto-selected from the same CHARMM36 pool as the System building "
            "tab whenever a structure is set above — download/import there if "
            "coverage is missing."))
        self.param_coverage = QLabel("No structure set.")
        self.param_coverage.setWordWrap(True)
        ilay.addWidget(self.param_coverage)
        self.param_list = QListWidget()
        self.param_list.setMaximumHeight(80)
        ilay.addWidget(self.param_list)
        prow = QHBoxLayout()
        add_files_btn = QPushButton("Add files…")
        add_files_btn.clicked.connect(lambda: self.addParameterFilesRequested.emit())
        prow.addWidget(add_files_btn)
        add_folder_btn = QPushButton("Add folder (*.prm)…")
        add_folder_btn.clicked.connect(lambda: self.addParameterFolderRequested.emit())
        prow.addWidget(add_folder_btn)
        remove_param_btn = QPushButton("Remove")
        remove_param_btn.clicked.connect(self._on_remove_param)
        prow.addWidget(remove_param_btn)
        ilay.addLayout(prow)

        self.input_files_section = CollapsibleSection("Input Files", input_box)
        cfg_lay.addWidget(self.input_files_section)
        self._scope_to_job_kinds(self.input_files_section, {"namd"})

        # ================================================= MD Settings
        gs_box = QWidget()
        glay = QVBoxLayout(gs_box)
        glay.setContentsMargins(0, 0, 0, 0)

        self._general_fields: Dict[str, QWidget] = {}
        # QToolBox (one category open at a time, stacked vertically) instead
        # of a QTabWidget: a side-dock panel is narrow, and a horizontal tab
        # bar with 8 category labels ("Boundary & Implicit Solvent",
        # "Constraints & Restraints", …) doesn't fit without either eliding
        # labels or forcing the whole dock wider — a vertical accordion has
        # no such width floor.
        self.general_tabs = QToolBox()
        for group_label, fields in GENERAL_FIELD_GROUPS:
            tab = QWidget()
            tform = QFormLayout(tab)
            # Without this, fields stay at their tiny natural size hint
            # (~120px for a QLineEdit) instead of stretching to fill the
            # row's actual available width.
            tform.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
            if group_label == "Boundary & Implicit Solvent":
                # Box dims live in this tab (not Simulation stages/Input
                # Files): it already holds the rest of the PBC configuration
                # (xorigin/yorigin/zorigin, periodic boundary on/off, ...),
                # and the dims themselves are consumed by a stage whose
                # inputtype is "NONE" (the vendored engine's own
                # default_settings comment: "pbc is taken from the values
                # xpbc, ypbc and zpbc"). Placed first, ahead of the rest of
                # this tab's fields — important enough to want at the top.
                brow = QHBoxLayout()
                self.box_x = QLineEdit("0.0")
                self.box_y = QLineEdit("0.0")
                self.box_z = QLineEdit("0.0")
                for w, blabel in ((self.box_x, "x:"), (self.box_y, "y:"), (self.box_z, "z:")):
                    brow.addWidget(QLabel(blabel))
                    brow.addWidget(w)
                tform.addRow("Box dimensions (Å):", brow)

                bbtn_row = QHBoxLayout()
                auto_box_btn = QPushButton("Estimate from structure")
                auto_box_btn.setToolTip(
                    "Bare atom bounding box + padding — a convenience guess, "
                    "not the real box (ProtHub has no solvation step of its "
                    "own). Review before staging.")
                auto_box_btn.clicked.connect(lambda: self.autoBoxRequested.emit())
                bbtn_row.addWidget(auto_box_btn)
                draw_box_btn = QPushButton("Draw box")
                draw_box_btn.setToolTip(
                    "Draw a yellow wireframe box (these dimensions, centered "
                    "on the structure selected in the Structures panel) in "
                    "the 3D viewer — helps judge/adjust periodic boundary "
                    "sizing visually.")
                draw_box_btn.clicked.connect(lambda: self.drawBoxRequested.emit())
                bbtn_row.addWidget(draw_box_btn)
                tform.addRow(bbtn_row)
            for key, label, default_rhs, widget_kind in fields:
                default_val = _unquote(default_rhs)
                # Non-numerical fields with a real fixed vocabulary (on/off
                # toggles, and the handful of "text"-kind NAMD keywords that
                # are actually a small enum — see TEXT_FIELD_CHOICES) become
                # a constrained dropdown instead of free text; anything
                # genuinely freeform (file paths, coordinate vectors) stays a
                # QLineEdit. Numeric fields are untouched either way.
                choices = None
                if widget_kind == "onoff":
                    choices = _onoff_choices(default_val)
                elif widget_kind == "text" and key in TEXT_FIELD_CHOICES:
                    choices = TEXT_FIELD_CHOICES[key]
                if choices is not None:
                    field: QWidget = NoScrollComboBox()
                    field.addItems(choices)
                    field.setCurrentIndex(choices.index(default_val))
                else:
                    field = QLineEdit(default_val)
                    # QLineEdit's own size hint is tiny (~120px) and
                    # QFormLayout only stretches a field to whatever room the
                    # row already has, not to its content — without a floor,
                    # longer values (file paths, coordinate vectors) get
                    # visibly clipped rather than pushing the panel wider.
                    field.setMinimumWidth(170)
                self._general_fields[key] = field
                tform.addRow(f"{label}:", field)
            if group_label == "FEP":
                self.fep_window_size = QLineEdit(FEP_DEFAULT_WINDOW_SIZE)
                self.fep_window_size.setToolTip(
                    "Magnitude used to auto-derive FEP_lambdawindow for "
                    "\"FEP forward\"/\"FEP backward\" stages below (forward: "
                    "+size, backward: -size) — not itself emitted as a "
                    "setting.")
                tform.addRow("λ window size:", self.fep_window_size)
            # QToolBox item text follows Qt's mnemonic convention (a lone "&"
            # is swallowed and underlines the next letter instead), and half
            # these category labels contain a literal "&" ("Output & Restart",
            # "Boundary & Implicit Solvent", ...) -- escape it so it renders
            # as a real ampersand instead of silently vanishing.
            self.general_tabs.addItem(tab, group_label.replace("&", "&&"))
        glay.addWidget(self.general_tabs)
        glay.addWidget(QLabel("Additional raw overrides (KEY=value, one per line):"))
        self.raw_overrides = QPlainTextEdit()
        self.raw_overrides.setMaximumHeight(70)
        glay.addWidget(self.raw_overrides)

        self.md_settings_section = CollapsibleSection("MD Settings", gs_box)
        cfg_lay.addWidget(self.md_settings_section)
        self._scope_to_job_kinds(self.md_settings_section, {"namd"})

        # ================================================ Simulation stages
        stages_box = QWidget()
        slay = QVBoxLayout(stages_box)
        slay.setContentsMargins(0, 0, 0, 0)

        slay.addWidget(_hdr("Stages"))
        self.stage_list = QListWidget()
        self.stage_list.setMinimumHeight(110)
        self.stage_list.currentItemChanged.connect(self._load_stage_editor)
        slay.addWidget(self.stage_list)

        seditor = QFormLayout()
        self.stage_kind = NoScrollComboBox()
        self.stage_kind.addItems(UI_STAGE_KINDS)
        seditor.addRow("Kind:", self.stage_kind)
        self.stage_inputtype = NoScrollComboBox()
        self.stage_inputtype.addItems(INPUT_TYPES)
        seditor.addRow("Input type:", self.stage_inputtype)
        # Live-preview the coordsonly/coordsandpbc auto-pick (see
        # _auto_set_stage_inputtype) as the kind or the PBC box changes, so
        # it's visible -- and still hand-editable -- before "Add stage" is
        # clicked; _on_add_stage recomputes it fresh regardless, so this is
        # a preview, not the only place it's applied.
        self.stage_kind.currentIndexChanged.connect(lambda *_: self._auto_set_stage_inputtype())
        self._general_fields["GENERAL_pbc"].currentIndexChanged.connect(
            lambda *_: self._auto_set_stage_inputtype())
        for box_field in (self.box_x, self.box_y, self.box_z):
            box_field.textChanged.connect(lambda *_: self._auto_set_stage_inputtype())
        self.stage_numsteps = NoScrollSpinBox()
        self.stage_numsteps.setRange(1, 2_000_000_000)
        self.stage_numsteps.setValue(500000)
        seditor.addRow("Num steps:", self.stage_numsteps)
        slay.addLayout(seditor)

        slay.addWidget(QLabel("Stage-specific raw overrides (KEY=value, one per line):"))
        self.stage_raw_overrides = QPlainTextEdit()
        self.stage_raw_overrides.setMaximumHeight(60)
        slay.addWidget(self.stage_raw_overrides)

        # Two rows, not one -- all five buttons side by side needed ~450px,
        # wider than the dock ever comfortably gets.
        stage_btns = QHBoxLayout()
        add_stage_btn = QPushButton("Add stage")
        add_stage_btn.clicked.connect(self._on_add_stage)
        stage_btns.addWidget(add_stage_btn)
        update_stage_btn = QPushButton("Update selected")
        update_stage_btn.clicked.connect(self._on_update_stage)
        stage_btns.addWidget(update_stage_btn)
        remove_stage_btn = QPushButton("Remove")
        remove_stage_btn.clicked.connect(self._on_remove_stage)
        stage_btns.addWidget(remove_stage_btn)
        slay.addLayout(stage_btns)
        stage_move_btns = QHBoxLayout()
        up_btn = QPushButton("Move up")
        up_btn.clicked.connect(lambda: self._on_move_stage(True))
        stage_move_btns.addWidget(up_btn)
        down_btn = QPushButton("Move down")
        down_btn.clicked.connect(lambda: self._on_move_stage(False))
        stage_move_btns.addWidget(down_btn)
        stage_move_btns.addStretch(1)
        slay.addLayout(stage_move_btns)

        self.stages_section = CollapsibleSection("Simulation stages", stages_box)
        cfg_lay.addWidget(self.stages_section)
        self._scope_to_job_kinds(self.stages_section, {"namd"})

        # ==================================================== Container job
        container_box = QWidget()
        clay = QVBoxLayout(container_box)
        clay.setContentsMargins(0, 0, 0, 0)
        clay.addWidget(_hdr(
            "Container image && command", "Runs an arbitrary Apptainer/"
            "Singularity image with the given command on the connected "
            "resource -- for a tool that doesn't have its own dedicated job "
            "kind (yet). No structure/parameter/stage setup needed; the "
            "container itself is responsible for whatever it needs."))
        cform = QFormLayout()
        self.container_image = QLineEdit()
        self.container_image.setPlaceholderText("ghcr.io/org/tool:tag")
        cform.addRow("Image:", self.container_image)
        self.container_command = QLineEdit()
        self.container_command.setPlaceholderText("the command run inside the container")
        cform.addRow("Command:", self.container_command)
        clay.addLayout(cform)
        self.container_section = CollapsibleSection("Container job", container_box)
        cfg_lay.addWidget(self.container_section)
        self._scope_to_job_kinds(self.container_section, {"container"})

        # ==================================================== Boltz-2
        boltz2_box = QWidget()
        blay = QVBoxLayout(boltz2_box)
        blay.setContentsMargins(0, 0, 0, 0)
        blay.addWidget(_hdr(
            "Boltz-2 prediction", "Predicts a single protein chain's structure "
            "with Boltz-2, optionally conditioned on a template structure -- "
            "needs a GPU-capable resource for realistic runtimes."))
        blay.addWidget(QLabel("Sequence (one-letter amino acid codes):"))
        self.boltz2_sequence = QPlainTextEdit()
        self.boltz2_sequence.setMaximumHeight(80)
        self.boltz2_sequence.setPlaceholderText("MKTAYIAKQRQISFVKSHFSRQ...")
        blay.addWidget(self.boltz2_sequence)
        self.boltz2_template_label = QLabel("Template: (none)")
        self.boltz2_template_label.setWordWrap(True)
        blay.addWidget(self.boltz2_template_label)
        # Label on its own line, buttons split across rows — same reasoning as
        # the Structure section above: a narrow side-dock can't fit them all
        # side by side without forcing the whole panel wider.
        brow = QHBoxLayout()
        boltz2_template_btn = QPushButton("Browse…")
        boltz2_template_btn.setToolTip(
            "Optional mmCIF template structure to condition the prediction on "
            "(Boltz-2's own templates: input -- CIF only).")
        boltz2_template_btn.clicked.connect(self._on_boltz2_browse_template)
        brow.addWidget(boltz2_template_btn)
        boltz2_clear_template_btn = QPushButton("Clear")
        boltz2_clear_template_btn.clicked.connect(self._on_boltz2_clear_template)
        brow.addWidget(boltz2_clear_template_btn)
        blay.addLayout(brow)
        boltz2_use_current_btn = QPushButton("Use current structure")
        boltz2_use_current_btn.setToolTip(
            "Write the structure currently selected in the Structures panel "
            "(its protein/nucleic chains) to an mmCIF file and set it as the "
            "template — no need to export it by hand first.")
        boltz2_use_current_btn.clicked.connect(
            lambda: self.boltz2UseCurrentStructureRequested.emit())
        blay.addWidget(boltz2_use_current_btn)
        self.boltz2_section = CollapsibleSection("Boltz-2 prediction", boltz2_box)
        cfg_lay.addWidget(self.boltz2_section)
        self._scope_to_job_kinds(self.boltz2_section, {"boltz2"})

        # ==================================================== GROMACS
        gmx_box = QWidget()
        glay = QVBoxLayout(gmx_box)
        glay.setContentsMargins(0, 0, 0, 0)
        glay.addWidget(_hdr(
            "GROMACS simulation", "Runs a prepared GROMACS input bundle "
            "(.top/.gro plus one .mdp per stage). A bundle is made once from "
            "the selected structure's CHARMM PSF or AMBER prmtop/inpcrd and "
            "reused for any number of runs."))
        glay.addWidget(QLabel("Stages to generate (run in this order):"))
        self.gromacs_stage_checks = {}
        for kind in ("minimize", "nvt", "npt", "production"):
            cb = QCheckBox(kind)
            cb.setChecked(True)
            self.gromacs_stage_checks[kind] = cb
            glay.addWidget(cb)
        gprep_btn = QPushButton("Prepare from selected structure…")
        gprep_btn.setToolTip(
            "Convert the selected structure's attached PSF (or AMBER "
            "prmtop/inpcrd) into GROMACS .top/.gro input and write one .mdp "
            "per checked stage. Saved under the simulation name below.")
        gprep_btn.clicked.connect(
            lambda: self.gromacsPrepareRequested.emit(self.gromacs_stage_kinds()))
        glay.addWidget(gprep_btn)
        glay.addWidget(QLabel("Prepared input:"))
        grow = QHBoxLayout()
        self.gromacs_bundle_combo = NoScrollComboBox()
        grow.addWidget(self.gromacs_bundle_combo, 1)
        gdel_btn = QPushButton("Delete")
        gdel_btn.clicked.connect(
            lambda: self.gromacsDeleteBundleRequested.emit(self.gromacs_bundle_name()))
        grow.addWidget(gdel_btn)
        glay.addLayout(grow)
        self.gromacs_bundle_label = QLabel("")
        self.gromacs_bundle_label.setWordWrap(True)
        glay.addWidget(self.gromacs_bundle_label)
        self.gromacs_bundle_combo.currentIndexChanged.connect(
            lambda _i: self._update_gromacs_bundle_label())
        self._gromacs_bundle_notes: Dict[str, str] = {}
        self.gromacs_section = CollapsibleSection("GROMACS simulation", gmx_box)
        cfg_lay.addWidget(self.gromacs_section)
        self._scope_to_job_kinds(self.gromacs_section, {"gromacs"})

        lay.addWidget(job_config_box)

        # ==================================================== Run
        # Resource setup (account/partition/walltime/nodes/CPUs/GPUs/
        # modules) sits here, right before the action it actually shapes,
        # not up by the login above -- logging in and dialing in this run's
        # own compute request are different moments for a user, even though
        # both edit the same ClusterTarget under the hood.
        run_box = section_box("Run")
        self.resource_setup_btn = QPushButton("Resource setup…")
        self.resource_setup_btn.setToolTip(
            "Account, partition, walltime/nodes/tasks/CPUs/GPUs, NAMD "
            "invocation style, and modules for the selected target.")
        self.resource_setup_btn.clicked.connect(self._on_open_resource_setup)
        run_box.layout().addWidget(self.resource_setup_btn)
        self.run_sim_btn = QPushButton("Run simulation")
        self.run_sim_btn.setToolTip(
            "Builds and runs the job defined above at <work "
            "directory>/<job name> — pushes and submits it for a "
            "remote target, or launches it directly as a subprocess for a "
            "'Run locally' target.")
        self.run_sim_btn.clicked.connect(lambda: self.runSimulationRequested.emit())
        run_box.layout().addWidget(self.run_sim_btn)
        self.export_folder_btn = QPushButton("Export folder…")
        self.export_folder_btn.setToolTip(
            "Write the prepared NAMD simulation folder (input/, parameters/, the stage "
            "scripts and a Slurm script) without running anything -- for use with your "
            "own NAMD installation. No resource connection needed.")
        self.export_folder_btn.clicked.connect(lambda: self.exportNamdFolderRequested.emit())
        run_box.layout().addWidget(self.export_folder_btn)
        self._scope_to_job_kinds(self.export_folder_btn, {"namd"})
        lay.addWidget(run_box)

        # Absorbs leftover vertical space itself so the sections above stay
        # packed at their natural height instead of stretching to fill the
        # panel (belt-and-braces alongside CollapsibleSection's own Maximum
        # vertical size policy).
        lay.addStretch()

        self._ssh_ok = True
        self._resource_client = None
        self._resource_client_target: Optional[str] = None
        self._update_local_mode()

    # -- structure / parameters ---------------------------------------------
    def set_structure(self, psf: str, pdb: str, n_atoms: int) -> None:
        self.structure_label.setText(f"PSF: {psf}\nPDB: {pdb}\n{n_atoms} atoms")

    def set_parameter_files(self, names: List[str]) -> None:
        self._param_names = list(names)
        self.param_list.clear()
        for n in names:
            self.param_list.addItem(QListWidgetItem(n))

    def set_parameter_coverage(self, matched: List[str], unmatched: List[str]) -> None:
        """Mirrors system_build_panel's residue-coverage report — `matched`/`unmatched`
        are resnames, not files (same shape as toppar.select_parameters's
        second return value)."""
        if not matched and not unmatched:
            self.param_coverage.setText("No structure set.")
            return
        txt = f"<span style='color:#7bd88f'>{len(matched)} residue type(s) covered.</span>"
        if unmatched:
            txt += ("<br><span style='color:#ff6b6b'>No parameters for: "
                    + ", ".join(unmatched) + "</span><br>"
                    "<span style='color:#9aa0a6'>Import their CGenFF .str in "
                    "the System building tab, or add a .prm manually below.</span>")
        self.param_coverage.setText(txt)

    def _on_remove_param(self) -> None:
        row = self.param_list.currentRow()
        if row >= 0:
            self.removeParameterFileRequested.emit(row)

    # -- job kind --------------------------------------------------------
    def _scope_to_job_kinds(self, widget, kinds) -> None:
        """Register ``widget`` as visible only when the current job kind is
        one of ``kinds`` -- called once per job-kind-specific widget as each
        section is built. set_visible_for_job_kind() then toggles all of
        them together whenever the job-kind combo changes
        (HpcController._on_job_kind_changed). Adding a new job-kind-specific
        widget later means one call here; adding a whole new job kind needs
        no change here at all, the same "no forced uniformity, no unlabeled
        else" property system_build_panel.py's own build-target picker
        already established."""
        self._job_kind_scoped_widgets.append((widget, frozenset(kinds)))

    def set_visible_for_job_kind(self, kind: str) -> None:
        """Show exactly the widgets registered (via _scope_to_job_kinds) for
        ``kind``; anything never registered stays visible regardless -- the
        correct default for content genuinely shared across every job kind
        (the job name field, resource connection, run, run history)."""
        for widget, kinds in self._job_kind_scoped_widgets:
            widget.setVisible(kind in kinds)

    def set_job_kind_options(self, options: list, current: str = "") -> None:
        """Populate the job-kind picker with ``[(key, label, tooltip), ...]``
        -- same "list it anyway, disabled, with the reason" convention as
        set_build_target_options()."""
        self.job_kind_combo.blockSignals(True)
        self.job_kind_combo.clear()
        for i, (key, label, tooltip) in enumerate(options):
            self.job_kind_combo.addItem(label, key)
            self.job_kind_combo.setItemData(i, tooltip, Qt.ToolTipRole)
            if not tooltip.startswith("unavailable"):
                continue
            item = self.job_kind_combo.model().item(i)
            if item is not None:
                item.setEnabled(False)
        if current:
            idx = self.job_kind_combo.findData(current)
            if idx >= 0:
                self.job_kind_combo.setCurrentIndex(idx)
        self.job_kind_combo.blockSignals(False)

    def current_job_kind(self) -> str:
        """The selected job-kind key, e.g. "namd"."""
        return self.job_kind_combo.currentData() or "namd"

    def set_container_options(self, options: list) -> None:
        """Build one card per curated container -- ``[(key, label,
        description, image_ref), ...]``, sourced from core.hpc_jobkind's
        registry by HpcController (see _container_options()), called once
        at startup since which kinds are registered never changes at
        runtime. Same "this panel has no idea what a JobKind is" boundary
        set_job_kind_options() already keeps -- a plain list in, generic
        card-building here."""
        while self._containers_cards_layout.count():
            item = self._containers_cards_layout.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.deleteLater()
        self._container_cards = {}

        for i, (key, label, description, image_ref) in enumerate(options):
            if i > 0:
                line = QFrame()
                line.setFrameShape(QFrame.HLine)
                self._containers_cards_layout.addWidget(line)
            # A plain QWidget, not a QGroupBox -- see job_config_box's own
            # comment above for why every section in this panel avoids a
            # QGroupBox's real, nonzero border/margin at this dock's hard
            # 340px minimum width.
            box = QWidget()
            blay = QVBoxLayout(box)
            blay.setContentsMargins(0, 0, 0, 0)
            blay.addWidget(_hdr(label, description))
            image_label = QLabel(image_ref)
            image_label.setWordWrap(True)
            image_label.setStyleSheet("color: #9aa0a6;")
            blay.addWidget(image_label)
            status_label = QLabel("not yet checked")
            status_label.setWordWrap(True)
            blay.addWidget(status_label)
            btn_row = QHBoxLayout()
            pull_btn = QPushButton("Pull")
            pull_btn.clicked.connect(lambda _checked=False, k=key: self.pullContainerRequested.emit(k))
            btn_row.addWidget(pull_btn)
            refresh_btn = QPushButton("Refresh")
            refresh_btn.clicked.connect(lambda _checked=False, k=key: self.refreshContainerStatusRequested.emit(k))
            btn_row.addWidget(refresh_btn)
            blay.addLayout(btn_row)
            self._containers_cards_layout.addWidget(box)
            self._container_cards[key] = {"status_label": status_label}

    def set_container_status(self, key: str, text: str) -> None:
        card = self._container_cards.get(key)
        if card is not None:
            card["status_label"].setText(text)

    def set_run_verb(self, verb: str) -> None:
        """Relabel the "Run simulation"/"Run container job"/... button to
        whichever job kind is selected -- same idea as
        system_build_panel.py's set_target_labels(), one field's worth."""
        self.run_sim_btn.setText(verb)

    def container_image_ref(self) -> str:
        return self.container_image.text().strip()

    def container_command_text(self) -> str:
        return self.container_command.text().strip()

    def gromacs_stage_kinds(self) -> List[str]:
        """Checked GROMACS stage kinds, in fixed pipeline order."""
        return [k for k, cb in self.gromacs_stage_checks.items() if cb.isChecked()]

    def gromacs_bundle_name(self) -> str:
        return self.gromacs_bundle_combo.currentData() or ""

    def set_gromacs_bundles(self, bundles: list, select: str = "") -> None:
        """``bundles``: ``[(name, note), ...]`` -- ``note`` is the one-line
        summary shown under the picker (stages, warnings)."""
        keep = select or self.gromacs_bundle_name()
        self.gromacs_bundle_combo.blockSignals(True)
        self.gromacs_bundle_combo.clear()
        self._gromacs_bundle_notes = {}
        for name, note in bundles:
            self.gromacs_bundle_combo.addItem(name, name)
            self._gromacs_bundle_notes[name] = note
        i = self.gromacs_bundle_combo.findData(keep)
        self.gromacs_bundle_combo.setCurrentIndex(i if i >= 0 else (0 if bundles else -1))
        self.gromacs_bundle_combo.blockSignals(False)
        self._update_gromacs_bundle_label()

    def _update_gromacs_bundle_label(self) -> None:
        name = self.gromacs_bundle_name()
        self.gromacs_bundle_label.setText(
            self._gromacs_bundle_notes.get(name, "") if name
            else "No prepared input yet -- prepare one from a structure with a PSF or AMBER build.")

    def _on_boltz2_browse_template(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Select template structure", "", "mmCIF (*.cif);;All files (*)")
        if not path:
            return
        self.set_boltz2_template(Path(path))

    def _on_boltz2_clear_template(self) -> None:
        self.set_boltz2_template(None)

    def set_boltz2_template(self, path: Optional[Path], caption: str = "") -> None:
        """Set (or, with ``path=None``, clear) the Boltz-2 template. ``caption``
        overrides what the label shows — HpcController passes the source
        structure's name when the template was exported from the live model,
        since the on-disk filename is then just an opaque temp path."""
        self._boltz2_template_path = path
        if path is None:
            self.boltz2_template_label.setText("Template: (none)")
        else:
            self.boltz2_template_label.setText(f"Template: {caption or path.name}")

    def boltz2_sequence_text(self) -> str:
        return self.boltz2_sequence.toPlainText().strip()

    def boltz2_template_path(self) -> Optional[Path]:
        return self._boltz2_template_path

    # -- project / box / overrides -------------------------------------------
    def sim_name_text(self) -> str:
        return self.sim_name.text().strip()

    def set_sim_name(self, name: str) -> None:
        self.sim_name.setText(name)

    def box_dims(self) -> Tuple[float, float, float]:
        def _f(w: QLineEdit) -> float:
            try:
                return float(w.text())
            except ValueError:
                return 0.0
        return (_f(self.box_x), _f(self.box_y), _f(self.box_z))

    def set_box_dims(self, x: float, y: float, z: float) -> None:
        self.box_x.setText(f"{x:g}")
        self.box_y.setText(f"{y:g}")
        self.box_z.setText(f"{z:g}")

    def _pbc_box_defined(self) -> bool:
        """Whether the Boundary & Implicit Solvent tab currently describes a
        real periodic box: periodic boundary conditions on, with all three
        dimensions set to a positive size."""
        if _field_text(self._general_fields["GENERAL_pbc"]) != "on":
            return False
        return all(d > 0 for d in self.box_dims())

    def _auto_set_stage_inputtype(self) -> None:
        """Pick coordsonly/coordsandpbc for a minimization stage from
        whether a PBC box is currently defined: coordsonly reads starting
        coordinates from the previous stage but still defines the box
        explicitly from the settings above; coordsandpbc also inherits the
        box itself from the previous stage's restart files (see
        00_generate_setup.sh's PBC handling). Left alone for the very first
        stage in the list (still needs "NONE", which only makes sense there
        since there's no previous stage to read from) and for every other
        stage kind, where input type stays a manual choice."""
        if self._loading:
            return
        if self.stage_kind.currentText() not in ("minimize", "FEPmin"):
            return
        if self.stage_list.count() == 0:
            return
        self.stage_inputtype.setCurrentText(
            "coordsandpbc" if self._pbc_box_defined() else "coordsonly")

    def general_overrides(self) -> Dict[str, str]:
        out: Dict[str, str] = {}
        for key, _label, _default, widget_kind in _all_general_fields():
            out[key] = _quote(widget_kind, _field_text(self._general_fields[key]))
        out.update(_parse_raw_overrides(self.raw_overrides.toPlainText()))
        return out

    def set_general_overrides(self, overrides: Dict[str, str]) -> None:
        remaining = dict(overrides)
        for key, _label, _default, _widget_kind in _all_general_fields():
            if key in remaining:
                _set_field_text(self._general_fields[key], _unquote(remaining.pop(key)))
        self.raw_overrides.setPlainText(_overrides_to_text(remaining))

    # -- stage list -----------------------------------------------------------
    def _engine_kind(self, ui_kind: str) -> str:
        return _UI_TO_ENGINE_KIND.get(ui_kind, ui_kind)

    def _ui_kind_for(self, kind: str, overrides: Dict[str, str]) -> str:
        """Reverse of the forward/backward derivation, for re-opening a saved
        stage in the editor: infer the direction from its own stored
        lambdastart/lambdaend rather than storing it separately anywhere."""
        if kind != "FEP":
            return kind
        try:
            start = float(_unquote(overrides.get("FEP_lambdastart", "0.0")))
            end = float(_unquote(overrides.get("FEP_lambdaend", "1.0")))
        except ValueError:
            start, end = 0.0, 1.0
        return "FEP backward" if start > end else "FEP forward"

    def _stage_overrides_from_editor(self) -> Dict[str, str]:
        out: Dict[str, str] = {}
        ui_kind = self.stage_kind.currentText()
        if ui_kind in ("FEP forward", "FEP backward"):
            try:
                size = abs(float(self.fep_window_size.text()))
            except ValueError:
                size = 0.01
            if ui_kind == "FEP forward":
                out["FEP_lambdastart"], out["FEP_lambdaend"] = "0.0", "1.0"
                out["FEP_lambdawindow"] = f"{size:g}"
            else:
                out["FEP_lambdastart"], out["FEP_lambdaend"] = "1.0", "0.0"
                out["FEP_lambdawindow"] = f"{-size:g}"
        elif ui_kind == "FEPmin":
            # The engine's FEPmin stage runs at a single fixed lambda (its
            # runFEPmin call passes 0.0/0.0/0.0 directly, not these
            # variables), but its .conf template still assigns them, so
            # every FEP_lambda* key needs a real numeric value here rather
            # than the engine's unset placeholder.
            out["FEP_lambdastart"], out["FEP_lambdaend"], out["FEP_lambdawindow"] = "0.0", "0.0", "0.0"
        out.update(_parse_raw_overrides(self.stage_raw_overrides.toPlainText()))
        return out

    def _load_stage_editor(self, *_: object) -> None:
        it = self.stage_list.currentItem()
        if it is None:
            return
        kind, inputtype, numsteps, overrides = it.data(_ID)
        self._loading = True
        self.stage_kind.setCurrentText(self._ui_kind_for(kind, overrides))
        self.stage_inputtype.setCurrentText(inputtype)
        self.stage_numsteps.setValue(int(numsteps))
        remaining = dict(overrides)
        for key in ("FEP_lambdastart", "FEP_lambdaend", "FEP_lambdawindow"):
            remaining.pop(key, None)
        self.stage_raw_overrides.setPlainText(_overrides_to_text(remaining))
        self._loading = False

    def set_stages(self, rows: List[Tuple[int, str, str, int, Dict[str, str]]]) -> None:
        keep = self.stage_list.currentRow()
        self.stage_list.blockSignals(True)
        self.stage_list.clear()
        for index, kind, inputtype, numsteps, overrides in rows:
            it = QListWidgetItem(f"{index + 1:02d} · {kind} · {inputtype} · {numsteps} steps")
            it.setData(_ID, (kind, inputtype, numsteps, overrides))
            self.stage_list.addItem(it)
        self.stage_list.blockSignals(False)
        if rows:
            self.stage_list.setCurrentRow(min(max(keep, 0), len(rows) - 1))

    def _on_add_stage(self) -> None:
        # Recompute fresh regardless of the live-preview hooks above -- e.g.
        # adding a second "minimize" stage in a row never re-fires
        # stage_kind's change signal, since its text doesn't change between
        # the two clicks, but stage_list.count() does.
        self._auto_set_stage_inputtype()
        self.stageAddRequested.emit(
            self._engine_kind(self.stage_kind.currentText()), self.stage_inputtype.currentText(),
            self.stage_numsteps.value(), self._stage_overrides_from_editor())

    def _on_update_stage(self) -> None:
        row = self.stage_list.currentRow()
        if row < 0:
            return
        self.stageUpdateRequested.emit(
            row, self._engine_kind(self.stage_kind.currentText()), self.stage_inputtype.currentText(),
            self.stage_numsteps.value(), self._stage_overrides_from_editor())

    def _on_remove_stage(self) -> None:
        row = self.stage_list.currentRow()
        if row >= 0:
            self.stageRemoveRequested.emit(row)

    def _on_move_stage(self, up: bool) -> None:
        row = self.stage_list.currentRow()
        if row >= 0:
            self.stageMoveRequested.emit(row, up)

    # -- cluster targets (owned entirely by this panel) ------------------------
    def _refresh_target_combo(self) -> None:
        self._targets = HC.load_targets()
        keep = self.target_combo.currentText() if self.target_combo.count() else ""
        self.target_combo.blockSignals(True)
        self.target_combo.clear()
        self.target_combo.addItems(sorted(t.name for t in self._targets))
        if keep:
            idx = self.target_combo.findText(keep)
            if idx >= 0:
                self.target_combo.setCurrentIndex(idx)
        self.target_combo.blockSignals(False)

    def current_cluster_target(self) -> Optional[ClusterTarget]:
        name = self.target_combo.currentText()
        return next((t for t in self._targets if t.name == name), None)

    def select_cluster_target(self, name: str) -> None:
        idx = self.target_combo.findText(name)
        if idx >= 0:
            self.target_combo.setCurrentIndex(idx)

    def _on_new_target(self) -> None:
        dlg = ResourceTargetDialog(None, self)
        if dlg.exec():
            target = dlg.result_target()
            if not target.name:
                QMessageBox.warning(self, "Resource target", "Name is required.")
                return
            HC.upsert_target(target)
            self._refresh_target_combo()
            self.target_combo.setCurrentText(target.name)
            self._update_local_mode()

    def _on_edit_target(self) -> None:
        current = self.current_cluster_target()
        if current is None:
            return
        dlg = ResourceTargetDialog(current, self)
        if dlg.exec():
            target = dlg.result_target()
            HC.upsert_target(target)
            self._refresh_target_combo()
            self.target_combo.setCurrentText(target.name)
            self._update_local_mode()

    def _on_delete_target(self) -> None:
        current = self.current_cluster_target()
        if current is None:
            return
        remaining = [t for t in self._targets if t.name != current.name]
        HC.save_targets(remaining)
        self._refresh_target_combo()
        self._update_local_mode()

    # -- persistent resource connection --------------------------------------
    def resource_client(self):
        """The panel's one session-persistent SSH connection, or None if not
        connected — main_window's run/scan/pull/delete handlers borrow this
        instead of each calling HPC.connect()/HPC.close() themselves."""
        return self._resource_client

    # Same three-state status-color vocabulary ui/readiness_strip.py's own
    # chips already established (unknown/gray, ok/green, attention/amber) --
    # duplicated rather than imported, same call as _PBC_BOX_STYLE elsewhere
    # in this app for a small, stable literal not worth a cross-module
    # dependency for.
    _STATUS_COLORS = {"unknown": "#9a9ea6", "ok": "#7bd88f", "attention": "#ffb74d"}

    def _set_connection_status(self, text: str, state: str = "unknown") -> None:
        color = self._STATUS_COLORS.get(state, self._STATUS_COLORS["unknown"])
        self.resource_status_label.setText(f"● {text}")
        self.resource_status_label.setStyleSheet(f"color: {color};")

    def _on_connect_toggle(self) -> None:
        """The single Connect/Disconnect button dispatches on current state
        -- a local target hides this button entirely (see
        _update_local_mode), so this only ever runs for a real remote one."""
        if self._resource_client is not None:
            self._on_disconnect_resource()
        else:
            self._on_connect_resource()

    def _on_connect_resource(self) -> None:
        target = self.current_cluster_target()
        if target is None or target.is_local:
            self._set_connection_status("Select a (non-local) resource target first.", "attention")
            return
        if self._resource_client is not None:
            HPC.close(self._resource_client)
            self._resource_client = None
            self._resource_client_target = None
        QApplication.setOverrideCursor(Qt.WaitCursor)
        QApplication.processEvents()
        try:
            res = HPC.connect(target.host_alias, identity_file=target.identity_file)
        finally:
            QApplication.restoreOverrideCursor()
        if not res.ok:
            self._set_connection_status(f"Connect failed: {res.error}", "attention")
            self._update_local_mode()
            return
        self._resource_client = res.client
        self._resource_client_target = target.name
        who = res.resolved.user if res.resolved and res.resolved.user else "(default user)"
        host_shown = res.resolved.hostname if res.resolved else target.host_alias
        port = res.resolved.port if res.resolved else 22
        self._set_connection_status(f"Connected as {who}@{host_shown}:{port}.", "ok")
        self._update_local_mode()  # emits targetChanged, which triggers a sim-list refresh

    def _on_disconnect_resource(self) -> None:
        if self._resource_client is not None:
            HPC.close(self._resource_client)
            self._resource_client = None
            self._resource_client_target = None
        self._update_local_mode()  # sets the "Not connected" status itself

    def _on_open_resource_setup(self) -> None:
        target = self.current_cluster_target()
        if target is None:
            return
        client = self._resource_client if self._resource_client_target == target.name else None
        dlg = ResourceSetupDialog(target, client, self)
        if dlg.exec():
            HC.upsert_target(dlg.result_target())
            self._refresh_target_combo()
            self.target_combo.setCurrentText(target.name)

    def _on_change_work_dir(self) -> None:
        target = self.current_cluster_target()
        if target is None:
            return
        if target.is_local:
            d = QFileDialog.getExistingDirectory(self, "Choose local work directory", target.work_dir or "")
            if not d:
                return
            new_work_dir = d
        else:
            if self._resource_client is None or self._resource_client_target != target.name:
                self._set_connection_status("Connect first.", "attention")
                return
            dlg = RemoteDirBrowserDialog(target.host_alias, target.work_dir, self, client=self._resource_client)
            if not dlg.exec():
                return
            new_work_dir = dlg.selected_path()

        HC.upsert_target(replace(target, work_dir=new_work_dir))
        self._refresh_target_combo()
        self.target_combo.setCurrentText(target.name)
        # setCurrentText() above is a same-index no-op (the target being
        # renamed isn't what changed, just its work_dir) so it won't fire
        # currentIndexChanged/_update_local_mode on its own -- call it
        # directly so the work-dir label reflects the change immediately.
        self._update_local_mode()
        self.targetChanged.emit()

    def set_ssh_available(self, ok: bool) -> None:
        self._ssh_ok = ok
        self.connect_toggle_btn.setToolTip("" if ok else "Needs `pip install paramiko`.")
        self._update_local_mode()

    def _update_local_mode(self) -> None:
        """A local (is_local) resource target needs no SSH/Slurm at all --
        hides Connect/Disconnect entirely rather than just disabling it,
        since neither action means anything for it. Also the single place
        that (re-)establishes the correct status text/color whenever
        nothing else has just set a more specific one (a real "Connected
        as ..."/"Connect failed: ..." message from _on_connect_resource
        itself) -- called after every target switch, connect, disconnect,
        and SSH-availability change, so status can never go stale."""
        target = self.current_cluster_target()
        is_local = bool(target and target.is_local)

        # Switching to a different (or no) target invalidates whatever
        # connection is currently open -- it belongs to whichever target it
        # was opened for.
        if self._resource_client is not None and (target is None or target.name != self._resource_client_target):
            HPC.close(self._resource_client)
            self._resource_client = None
            self._resource_client_target = None

        connected = self._resource_client is not None
        self.connect_toggle_btn.setVisible(not is_local)
        self.connect_toggle_btn.setText("Disconnect" if connected else "Connect to resource")
        self.connect_toggle_btn.setEnabled(
            connected or (self._ssh_ok and not is_local and target is not None))

        if is_local:
            self._set_connection_status("Local — no connection needed", "unknown")
        elif not connected:
            self._set_connection_status("Not connected", "unknown")
        # else: connected -- leave whatever real "Connected as ..." status
        # _on_connect_resource already set; this method has no host detail
        # of its own to report.

        self.resource_setup_btn.setEnabled(target is not None)
        # A local target never needs a connection to pick its (local) work
        # dir; a remote one needs to be connected first (browsing a remote
        # path requires a live connection).
        self.change_work_dir_btn.setEnabled(target is not None and (is_local or connected))

        if target is None:
            self.work_dir_label.setText("Work directory: (not set)")
        else:
            self.work_dir_label.setText(f"Work directory: {target.work_dir or '(not set)'}")

        self.targetChanged.emit()

    # -- simulation list ------------------------------------------------------
    def selected_sim_name(self) -> Optional[str]:
        it = self.sim_run_list.currentItem()
        return it.data(Qt.UserRole) if it else None

    def _on_load_structure_selected(self) -> None:
        name = self.selected_sim_name()
        if name:
            self.loadStructureRequested.emit(name)

    def _on_refresh_selected_status(self) -> None:
        name = self.selected_sim_name()
        if name:
            self.refreshSimStatusRequested.emit(name)

    def _on_pull_selected(self) -> None:
        name = self.selected_sim_name()
        if name:
            self.pullSimRequested.emit(name)

    def _on_delete_selected(self) -> None:
        name = self.selected_sim_name()
        if name:
            self.deleteSimRequested.emit(name)

    def set_sim_runs(self, rows: List[Tuple[str, str]]) -> None:
        """rows: [(simulation name, status text)], one per discovered
        work_dir subfolder."""
        keep = self.selected_sim_name()
        self.sim_run_list.clear()
        for name, status in rows:
            it = QListWidgetItem(f"{name} · {status}")
            it.setData(Qt.UserRole, name)
            self.sim_run_list.addItem(it)
            if name == keep:
                self.sim_run_list.setCurrentItem(it)

    def update_sim_status(self, name: str, status: str) -> None:
        """Update one row's status text in place (e.g. after a per-row
        "Refresh status") without rebuilding/reordering the whole list."""
        for i in range(self.sim_run_list.count()):
            it = self.sim_run_list.item(i)
            if it.data(Qt.UserRole) == name:
                it.setText(f"{name} · {status}")
                return

    def set_stage_log(self, state: Optional[str], message: str, error: str = "") -> None:
        """Reflect the selected job's current state + progress message, from
        its own status.json (prothub.core.job_status.JobStatus, unpacked by
        the caller) -- the container's own entrypoint decides both, this
        just displays them."""
        if error:
            self.stage_label.setText("Stage: —")
            self.stage_log_view.setPlainText(error)
        elif state is None:
            self.stage_label.setText("Stage: —")
            self.stage_log_view.setPlainText("No status output yet.")
        else:
            self.stage_label.setText(f"Stage: {state}")
            self.stage_log_view.setPlainText(message)

    def set_status(self, text: str) -> None:
        self.log_view.appendPlainText(text)

    def append_log(self, text: str) -> None:
        self.log_view.appendPlainText(text)


def _hdr(text: str, help_text: str | None = None) -> QLabel:
    """A bold section label; with ``help_text``, a "?" button next to it pops
    up the full explanation on click instead of it sitting permanently as a
    paragraph of italic text."""
    if not help_text:
        lbl = QLabel(text)
        lbl.setStyleSheet("font-weight: bold; margin-top: 6px;")
        return lbl
    row = QWidget()
    rlay = QHBoxLayout(row)
    rlay.setContentsMargins(0, 6, 0, 0)
    rlay.setSpacing(6)
    lbl = QLabel(text)
    lbl.setStyleSheet("font-weight: bold;")
    rlay.addWidget(lbl)
    rlay.addWidget(HelpButton(help_text))
    rlay.addStretch(1)
    return row
