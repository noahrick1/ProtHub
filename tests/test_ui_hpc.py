"""HpcController UI-wiring tests (offscreen): NAMD/HPC staging, local/remote run, status polling.

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_hpc.py
"""
import os, shutil, subprocess, sys, tempfile, time, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
# These phases run NAMD jobs, i.e. a user who built their own NAMD image.
os.environ.setdefault("PROTHUB_NAMD_IMAGE", "ghcr.io/example/namd:test")
os.environ.setdefault(
    "QTWEBENGINE_CHROMIUM_FLAGS",
    "--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu",
)
# The conda-env PyPI PySide6 wheel needs its bundled Qt plugin path set before
# the first PySide6 import (a no-op for a conda-forge PySide6):
from prothub import viewer_boot as _vb; _vb.configure_qt_paths()
import numpy as np
from PySide6.QtCore import QCoreApplication, QSettings, Qt
from PySide6.QtWidgets import QApplication, QComboBox, QLineEdit
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
# Several phases drive the file dialogs, which remember the folder they last
# took a file from -- redirect the whole suite's QSettings into a temp dir so
# none of that lands in the developer's real ~/.config/ProtHub.
_SETTINGS_DIR = tempfile.mkdtemp()
for _fmt in (QSettings.Format.IniFormat, QSettings.Format.NativeFormat):
    QSettings.setPath(_fmt, QSettings.Scope.UserScope, _SETTINGS_DIR)
os.environ["XDG_CONFIG_HOME"] = tempfile.mkdtemp()  # keep the JSON settings store out of ~/.config
from prothub.ui.main_window import MainWindow

app = QApplication(sys.argv)


def phase_sim_setup():
    from pathlib import Path
    from prothub.core import hpc_cluster as HC
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    # Isolate cluster-target persistence from the real ~/.config/prothub/ — this
    # test must never touch the user's actual saved targets.
    orig_targets_path = HC.TARGETS_PATH
    tmp_cfg = Path(tempfile.mkdtemp()) / "cluster_targets.json"
    HC.TARGETS_PATH = tmp_cfg

    # Curated container kinds (NAMD with a user-built image, Boltz-2, GROMACS) are locked until their image
    # is on the resource. Remote phases below run those kinds, so the remote folder scan is stubbed to a
    # state the test can change (default: every image present); local phases use real image files.
    from prothub.core import image_pull as IP_MOD, container_jobkind as CJ_MOD
    from prothub.ui.controllers import hpc_controller as CTL_MOD
    _scan_remote_states = {}
    _orig_scan_remote = IP_MOD.scan_remote
    IP_MOD.scan_remote = lambda client, target, refs: IP_MOD.ScanResult(states={
        k: _scan_remote_states.get(k) or IP_MOD.ContainerState(IP_MOD.READY) for k in refs})
    try:
        win = MainWindow()

        # Fake a "just generated a PSF" state without needing VMD.
        src = Path(tempfile.mkdtemp())
        psf, pdb = src / "system.psf", src / "system.pdb"
        psf.write_text("PSF\n")
        pdb.write_text("CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1\n")
        win.ctx._last_psf, win.ctx._last_pdb = psf, pdb

        win._on_sim_use_last_structure()
        app.processEvents()
        assert win.ctx._job_project.psf_path == psf
        assert win.ctx._job_project.pdb_path == pdb
        assert "system.psf" in win.jobs_panel.structure_label.text()

        # Parameter pool auto-population + coverage, using a real structure
        # (the fake system.pdb above has no atoms, so resnames comes back
        # None and this path is skipped — matches _sim_set_structure's own
        # graceful degradation, exercised separately here with real content).
        from prothub.builds.charmm import toppar as TP
        if TP.parameter_files():
            real_pdb = Path(__file__).resolve().parents[1] / "prothub" / "examples" / "1UBQ.pdb"
            win._sim_set_structure(src / "1UBQ.psf", real_pdb)
            app.processEvents()
            assert win.ctx._job_project.parameter_files, (
                "parameter files should auto-populate from the CHARMM36 pool")
            assert "covered" in win.jobs_panel.param_coverage.text().lower(), (
                win.jobs_panel.param_coverage.text())
            print(f"PARAMETER POOL AUTO-POPULATION OK "
                  f"({len(win.ctx._job_project.parameter_files)} files)")
            # back to the fake structure so the rest of this phase (which
            # expects exactly the one manually-added .prm below) is unaffected
            win._sim_set_structure(psf, pdb)
            win.ctx._job_project.parameter_files = []
            win.jobs_panel.set_parameter_files([])
        else:
            print("SKIP parameter pool auto-population: CHARMM36 .prm not downloaded")

        # "Draw box" button: a yellow wireframe box drawn in the viewer,
        # centered on whichever structure is selected in the Structures
        # panel (same source as "Estimate from structure"), sized to the
        # current box-dims fields. Uses a tiny synthetic 2-atom structure so
        # the centroid is a trivial, exact expectation.
        two_atom_pdb = src / "two_atoms.pdb"
        two_atom_pdb.write_text(
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
            "ATOM      2  CA  ALA A   2      10.000   0.000   0.000  1.00  0.00           C\n"
            "END\n")
        win._load_path(two_atom_pdb)
        app.processEvents()
        win.structure_panel.select("two_atoms")

        pbc_calls = {"set": 0, "clear": 0}
        pbc_args = []
        _set_box, _clear_box = win.ctx.viewer.set_pbc_box, win.ctx.viewer.clear_pbc_box
        win.ctx.viewer.set_pbc_box = lambda *a, **k: (
            pbc_calls.__setitem__("set", pbc_calls["set"] + 1), pbc_args.append(a),
            _set_box(*a, **k))[-1]
        win.ctx.viewer.clear_pbc_box = lambda *a, **k: (
            pbc_calls.__setitem__("clear", pbc_calls["clear"] + 1), _clear_box(*a, **k))[1]
        try:
            # dims still at the unset "0.0" default -> must refuse, not draw.
            win.jobs_panel.drawBoxRequested.emit()
            assert pbc_calls["set"] == 0 and pbc_calls["clear"] >= 1, (
                "must not draw a box before dimensions are set")

            win.jobs_panel.set_box_dims(20.0, 20.0, 20.0)
            win.jobs_panel.drawBoxRequested.emit()
            assert pbc_calls["set"] >= 1, (
                "'Draw box' must draw once dims are set and a structure is selected")
            center, dims = pbc_args[-1]
            assert center == (5.0, 0.0, 0.0), center
            assert dims == (20.0, 20.0, 20.0), dims
        finally:
            win.ctx.viewer.set_pbc_box, win.ctx.viewer.clear_pbc_box = _set_box, _clear_box
        print("DRAW BOX (YELLOW WIREFRAME) BUTTON UI OK")

        # The box must be tracked as a pseudo-representation owned by
        # "two_atoms": listed (checkable) in the Representations panel only
        # while that structure is selected, gone once a different structure
        # is selected, and its removal/visibility must reach the viewer.
        from prothub.ui.controllers.hpc_controller import _PBC_BOX_STYLE

        def _rep_labels():
            return [win.rep_panel.rep_list.item(i).text()
                   for i in range(win.rep_panel.rep_list.count())]

        assert win.ctx._pbc_box_owner == "two_atoms"
        box_entry = next(e for e in win.ctx._reps["two_atoms"] if e.style == _PBC_BOX_STYLE)
        assert any("PBC box" in t for t in _rep_labels()), _rep_labels()

        other_pdb = src / "other.pdb"
        other_pdb.write_text(
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
            "END\n")
        win._load_path(other_pdb)
        app.processEvents()
        win.structure_panel.select("other")
        assert not any("PBC box" in t for t in _rep_labels()), (
            "box must not be listed while a different structure is selected")
        assert win.ctx._pbc_box_owner == "two_atoms", "switching structures must not move box ownership"

        win.structure_panel.select("two_atoms")
        assert any("PBC box" in t for t in _rep_labels()), (
            "box must reappear once its owning structure is selected again")

        vis_calls = []
        _set_vis = win.ctx.viewer.set_pbc_box_visible
        win.ctx.viewer.set_pbc_box_visible = lambda v: (vis_calls.append(v), _set_vis(v))[-1]
        try:
            win._on_rep_visibility(box_entry.id, False)
            assert vis_calls == [False] and box_entry.visible is False
        finally:
            win.ctx.viewer.set_pbc_box_visible = _set_vis

        clear_calls = {"n": 0}
        _clear_box2 = win.ctx.viewer.clear_pbc_box
        win.ctx.viewer.clear_pbc_box = lambda *a, **k: (
            clear_calls.__setitem__("n", clear_calls["n"] + 1), _clear_box2(*a, **k))[-1]
        try:
            win._on_rep_remove(box_entry.id)
            assert clear_calls["n"] >= 1 and win.ctx._pbc_box_owner is None
            assert not any(e.style == _PBC_BOX_STYLE for e in win.ctx._reps["two_atoms"])
        finally:
            win.ctx.viewer.clear_pbc_box = _clear_box2
        print("PBC BOX LINKED TO OWNING STRUCTURE AS A REPRESENTATION OK")

        win.jobs_panel.set_box_dims(0.0, 0.0, 0.0)

        prm = src / "par_test.prm"
        prm.write_text("* test\n")
        orig_getfiles = QFileDialog.getOpenFileNames
        QFileDialog.getOpenFileNames = staticmethod(lambda *a, **kw: ([str(prm)], ""))
        try:
            win._on_sim_add_parameter_files()
        finally:
            QFileDialog.getOpenFileNames = orig_getfiles
        assert len(win.ctx._job_project.parameter_files) == 1, win.ctx._job_project.parameter_files
        assert win.jobs_panel.param_list.count() == 1

        # Stage add / move / remove, driving the panel's own signals directly.
        win.jobs_panel.stageAddRequested.emit("minimize", "NONE", 500000, {})
        win.jobs_panel.stageAddRequested.emit("NPT", "coordsandpbc", 15000000, {})
        assert len(win.ctx._job_project.stages) == 2
        assert win.jobs_panel.stage_list.count() == 2

        win.jobs_panel.stageMoveRequested.emit(1, True)   # move NPT (idx 1) up
        assert win.ctx._job_project.stages[0].kind == "NPT", win.ctx._job_project.stages

        win.jobs_panel.stageRemoveRequested.emit(0)
        assert len(win.ctx._job_project.stages) == 1
        assert win.ctx._job_project.stages[0].kind == "minimize"

        # Re-add NPT so staging has a realistic 2-stage project.
        win.jobs_panel.stageAddRequested.emit("NPT", "coordsandpbc", 15000000, {})

        # FEP forward/backward: driven through the real widget path (not a
        # hand-built overrides dict), since the point is to verify the
        # panel's own derivation from the stage-kind combo + the FEP tab's
        # window-size field.
        win.jobs_panel.stage_kind.setCurrentText("FEP forward")
        win.jobs_panel._on_add_stage()
        fwd = win.ctx._job_project.stages[-1]
        assert fwd.kind == "FEP", "UI label must map to the real engine kind"
        assert fwd.overrides == {"FEP_lambdastart": "0.0", "FEP_lambdaend": "1.0",
                                 "FEP_lambdawindow": "0.01"}, fwd.overrides

        win.jobs_panel.stage_kind.setCurrentText("FEP backward")
        win.jobs_panel._on_add_stage()
        bwd = win.ctx._job_project.stages[-1]
        assert bwd.kind == "FEP"
        assert bwd.overrides == {"FEP_lambdastart": "1.0", "FEP_lambdaend": "0.0",
                                 "FEP_lambdawindow": "-0.01"}, bwd.overrides

        # re-opening the forward stage in the editor must preselect "FEP
        # forward" (inferred from its own stored lambdastart/lambdaend), not
        # a bare "FEP" — and must not leak the derived lambda keys into the
        # stage-specific raw-overrides box.
        win.jobs_panel.stage_list.setCurrentRow(win.jobs_panel.stage_list.count() - 2)
        assert win.jobs_panel.stage_kind.currentText() == "FEP forward"
        assert "lambdastart" not in win.jobs_panel.stage_raw_overrides.toPlainText()

        # FEPmin: the engine's runFEPmin call passes 0.0/0.0/0.0 directly and
        # never reads the FEP_lambda* variables its .conf template still
        # assigns, but they still need to be real single-token values -- the
        # engine's own unset placeholder for FEP_lambdawindow is not valid
        # tcl (multiple words), which crashes NAMD's conf parser if left in.
        win.jobs_panel.stage_kind.setCurrentText("FEPmin")
        win.jobs_panel._on_add_stage()
        fmin = win.ctx._job_project.stages[-1]
        assert fmin.kind == "FEPmin"
        assert fmin.overrides == {"FEP_lambdastart": "0.0", "FEP_lambdaend": "0.0",
                                  "FEP_lambdawindow": "0.0"}, fmin.overrides

        # clean up the three FEP stages so the rest of this phase's staging
        # assertions (below) see the same 2-stage minimize/NPT project as before.
        win.jobs_panel.stageRemoveRequested.emit(len(win.ctx._job_project.stages) - 1)
        win.jobs_panel.stageRemoveRequested.emit(len(win.ctx._job_project.stages) - 1)
        win.jobs_panel.stageRemoveRequested.emit(len(win.ctx._job_project.stages) - 1)
        assert [s.kind for s in win.ctx._job_project.stages] == ["minimize", "NPT"]
        print("FEP FORWARD/BACKWARD/FEPMIN STAGE UI OK")

        # General settings: non-numerical fields with a real fixed vocabulary
        # (on/off toggles, and the handful of "text"-kind NAMD keywords that
        # are actually a small enum, e.g. GENERAL_exclude) render as a
        # constrained QComboBox instead of free text; genuinely freeform
        # fields (file paths, coordinate vectors) stay a QLineEdit.
        pme_field = win.jobs_panel._general_fields["GENERAL_pme"]
        assert isinstance(pme_field, QComboBox)
        assert [pme_field.itemText(i) for i in range(pme_field.count())] == ["yes", "no"]
        assert pme_field.currentText() == "yes", "must preselect the schema's own default"

        exclude_field = win.jobs_panel._general_fields["GENERAL_exclude"]
        assert isinstance(exclude_field, QComboBox)
        assert [exclude_field.itemText(i) for i in range(exclude_field.count())] == (
            ["none", "1-2", "1-3", "1-4", "scaled1-4"])
        assert exclude_field.currentText() == "scaled1-4"

        tclargs_field = win.jobs_panel._general_fields["GENERAL_tclbcargs"]
        assert isinstance(tclargs_field, QLineEdit), (
            "a genuinely freeform field (coordinate/args vector) must stay text entry")

        exclude_field.setCurrentText("1-3")
        pme_field.setCurrentText("no")
        overrides = win.jobs_panel.general_overrides()
        assert overrides["GENERAL_exclude"] == '"1-3"', overrides["GENERAL_exclude"]
        assert overrides["GENERAL_pme"] == '"no"', overrides["GENERAL_pme"]

        # round trip: set_general_overrides must re-select the matching item,
        # not just fall back to whatever QLineEdit.setText would have done.
        win.jobs_panel.set_general_overrides({"GENERAL_exclude": '"none"', "GENERAL_pme": '"yes"'})
        assert exclude_field.currentText() == "none"
        assert pme_field.currentText() == "yes"
        print("GENERAL SETTINGS DROPDOWN FIELDS OK")

        win.jobs_panel.set_sim_name("test_equi")
        win.jobs_panel.set_box_dims(80.0, 80.0, 90.0)
        print("SIMULATION SETUP UI OK")

        from dataclasses import replace as dc_replace
        from prothub.core import hpc as HPC_MOD
        from prothub.core import hpc_engine as HE_MOD
        from prothub.ui.panels.jobs_panel import (
            ResourceTargetDialog, ResourceSetupDialog, RemoteDirBrowserDialog)

        # -- ResourceTargetDialog: identity/connection only (name, "Run
        # locally", host + login preview + identity file). No work directory
        # field here at all any more -- picking one (local or remote) always
        # goes through the main panel's "Change work directory…" instead,
        # since browsing a *remote* path needs a live connection this dialog
        # deliberately never holds. The login preview is built purely from
        # local ~/.ssh/config lookup (HPC.list_ssh_hosts()) -- no live
        # connection is ever attempted here either.
        dlg = ResourceTargetDialog(None, win)
        assert dlg.host.isEnabled()
        dlg.host.setCurrentText("no-such-ssh-alias")
        assert "No matching ~/.ssh/config entry" in dlg.login_preview.text(), dlg.login_preview.text()
        dlg.identity_file_edit.setText("/tmp/my_key")
        assert "/tmp/my_key" in dlg.login_preview.text()

        dlg.local_check.setChecked(True)
        assert not dlg.host.isEnabled()
        assert not dlg.identity_file_edit.isEnabled()
        assert dlg.login_preview.text() == ""

        dlg.name_edit.setText("local-target")
        local_target = dlg.result_target()
        assert local_target.is_local is True
        assert local_target.name == "local-target"
        assert local_target.work_dir == "", "work dir is never set from this dialog"
        dlg.deleteLater()
        print("RESOURCE TARGET DIALOG UI OK")

        # -- ResourceSetupDialog: everything that needs a live connection
        # (partition/module scanning) -- "the stuff Connect used to do" now
        # runs immediately on *open*, using a client passed in from outside
        # rather than connecting itself. No client -> disabled, no scan.
        def _fake_list_partitions(client):
            return HPC_MOD.PartitionsResult(True, partitions=["qblg.p", "rosa.p"], default="rosa.p")

        def _fake_list_available_modules(client):
            return ["gcc/11.5.0", "openmpi/4.1.7", "namd/3.0.1-smp"]

        def _fake_spider_module(client, module_name):
            return HPC_MOD.SpiderResult(True, module=module_name,
                                        load_order=["gcc/11.5.0", "openmpi/4.1.7", module_name])

        def _fake_spider_search_unused(client, term):
            raise AssertionError("spider_search must not be called when avail already found a NAMD module")

        orig_lp = HPC_MOD.list_partitions
        orig_lam = HPC_MOD.list_available_modules
        orig_sm = HPC_MOD.spider_module
        orig_ss = HPC_MOD.spider_search
        HPC_MOD.list_partitions = _fake_list_partitions
        HPC_MOD.list_available_modules = _fake_list_available_modules
        HPC_MOD.spider_module = _fake_spider_module
        HPC_MOD.spider_search = _fake_spider_search_unused
        try:
            stub = HC.ClusterTarget(name="stub", host_alias="stubhost")

            no_conn_dlg = ResourceSetupDialog(stub, None, win)
            assert not no_conn_dlg._scan_btn.isEnabled()
            assert not no_conn_dlg._resolve_btn.isEnabled()
            assert "Connect to the resource first" in no_conn_dlg.status.text()
            no_conn_dlg.deleteLater()

            sdlg = ResourceSetupDialog(stub, object(), win)
            assert [sdlg.partition.itemText(i) for i in range(sdlg.partition.count())] == (
                ["qblg.p", "rosa.p"])
            assert sdlg.partition.currentText() == "rosa.p"
            assert sdlg.module_pick.currentText() == "namd/3.0.1-smp", (
                "opening with a client must auto-scan and auto-pick the NAMD-named module")
            assert sdlg.modules.toPlainText().splitlines() == (
                ["gcc/11.5.0", "openmpi/4.1.7", "namd/3.0.1-smp"])
            sdlg.account.setText("proj123")
            updated = sdlg.result_target()
            assert updated.name == "stub", "result_target must merge onto the original, not replace it"
            assert updated.account == "proj123"
            assert updated.partition == "rosa.p"
            assert updated.scanned_partitions == ["qblg.p", "rosa.p"], (
                "scan results must be cached onto the saved target")
            assert updated.scanned_modules == ["gcc/11.5.0", "namd/3.0.1-smp", "openmpi/4.1.7"]
            sdlg.deleteLater()
        finally:
            HPC_MOD.list_partitions, HPC_MOD.list_available_modules, HPC_MOD.spider_module, HPC_MOD.spider_search = (
                orig_lp, orig_lam, orig_sm, orig_ss)

        # Cached scan results (scanned_partitions/scanned_modules, set just
        # above) let a later open show the same lists immediately without
        # reconnecting/rescanning -- only "Re-scan" hits the network again.
        def _fake_raise(*a, **kw):
            raise AssertionError("must not re-scan when the target already has cached results")

        orig_lp2 = HPC_MOD.list_partitions
        orig_lam2 = HPC_MOD.list_available_modules
        orig_sm2 = HPC_MOD.spider_module
        orig_ss2 = HPC_MOD.spider_search
        HPC_MOD.list_partitions = _fake_raise
        HPC_MOD.list_available_modules = _fake_raise
        HPC_MOD.spider_module = _fake_raise
        HPC_MOD.spider_search = _fake_raise
        try:
            cached_dlg = ResourceSetupDialog(updated, object(), win)
            assert [cached_dlg.partition.itemText(i) for i in range(cached_dlg.partition.count())] == (
                ["qblg.p", "rosa.p"])
            assert [cached_dlg.module_pick.itemText(i) for i in range(cached_dlg.module_pick.count())] == (
                ["gcc/11.5.0", "namd/3.0.1-smp", "openmpi/4.1.7"])
            assert "previous scan" in cached_dlg.status.text(), cached_dlg.status.text()
            cached_dlg.deleteLater()

            # Cache shows up even without a live connection at all.
            no_conn_cached_dlg = ResourceSetupDialog(updated, None, win)
            assert [no_conn_cached_dlg.partition.itemText(i) for i in range(no_conn_cached_dlg.partition.count())] == (
                ["qblg.p", "rosa.p"])
            no_conn_cached_dlg.deleteLater()
        finally:
            HPC_MOD.list_partitions, HPC_MOD.list_available_modules, HPC_MOD.spider_module, HPC_MOD.spider_search = (
                orig_lp2, orig_lam2, orig_sm2, orig_ss2)
        print("RESOURCE SETUP DIALOG SCAN-RESULT CACHING UI OK")

        # NAMD hidden from plain `module avail` (hierarchical/Lmod system)
        # -> must fall back to `module spider namd`.
        def _fake_lam_hidden(client):
            return ["gcc/11.5.0", "openmpi/4.1.7"]  # NAMD not visible yet

        def _fake_ss_hidden(client, term):
            assert term == "namd"
            return HPC_MOD.SpiderSearchResult(True, term=term, modules=["namd/3.0.1-smp"])

        HPC_MOD.list_partitions = _fake_list_partitions
        HPC_MOD.list_available_modules = _fake_lam_hidden
        HPC_MOD.spider_module = _fake_spider_module
        HPC_MOD.spider_search = _fake_ss_hidden
        try:
            hdlg = ResourceSetupDialog(stub, object(), win)
            assert hdlg.module_pick.currentText() == "namd/3.0.1-smp", (
                "must fall back to `module spider namd` when it's hidden from `module avail`")
            assert hdlg.modules.toPlainText().splitlines() == (
                ["gcc/11.5.0", "openmpi/4.1.7", "namd/3.0.1-smp"])
            assert "hidden from plain" in hdlg.status.text(), hdlg.status.text()
            hdlg.deleteLater()
        finally:
            HPC_MOD.list_partitions, HPC_MOD.list_available_modules, HPC_MOD.spider_module, HPC_MOD.spider_search = (
                orig_lp, orig_lam, orig_sm, orig_ss)
        print("RESOURCE SETUP DIALOG (SCAN-ON-OPEN + HIDDEN NAMD FALLBACK) UI OK")

        # -- Panel-level "Connect to resource": self-contained (calls
        # HPC.connect/HPC.close directly, like target CRUD already does),
        # holds one connection for the whole session rather than reconnecting
        # per action.
        remote_target = HC.ClusterTarget(name="test-target", host_alias="testhost",
                                         modules=["namd/3.0.1-smp"], work_dir="/remote/work")
        HC.upsert_target(remote_target)
        win.jobs_panel._refresh_target_combo()
        win.jobs_panel.select_cluster_target("test-target")
        app.processEvents()

        # SSH-backend gating: disabling must actually disable Connect.
        win.jobs_panel.set_ssh_available(False)
        assert not win.jobs_panel.connect_toggle_btn.isEnabled()
        win.jobs_panel.set_ssh_available(True)
        assert win.jobs_panel.connect_toggle_btn.isEnabled()
        assert win.jobs_panel.connect_toggle_btn.text() == "Connect to resource"

        close_calls = {"n": 0}

        def _fake_connect(alias, config_path=None, timeout=15.0, identity_file=""):
            resolved = HPC_MOD.HostAlias(alias=alias, hostname="cluster.example.org", user="me", port=22)
            return HPC_MOD.ConnectResult(True, client=object(), resolved=resolved)

        def _fake_close(client):
            close_calls["n"] += 1

        orig_connect = HPC_MOD.connect
        orig_close = HPC_MOD.close
        HPC_MOD.connect = _fake_connect
        HPC_MOD.close = _fake_close
        try:
            assert win.jobs_panel.resource_client() is None
            win.jobs_panel._on_connect_resource()
            assert win.jobs_panel.resource_client() is not None
            assert "Connected as me@cluster.example.org:22" in win.jobs_panel.resource_status_label.text()
            assert win.jobs_panel.connect_toggle_btn.isEnabled()
            assert win.jobs_panel.connect_toggle_btn.text() == "Disconnect"
            assert win.jobs_panel.change_work_dir_btn.isEnabled()
            assert win.jobs_panel.work_dir_label.text() == "Work directory: /remote/work", (
                "the target's saved work dir must be shown once connected")

            win.jobs_panel._on_disconnect_resource()
            assert win.jobs_panel.resource_client() is None
            assert close_calls["n"] == 1
        finally:
            HPC_MOD.connect, HPC_MOD.close = orig_connect, orig_close
        print("PANEL CONNECT/DISCONNECT UI OK")

        # -- Action-swap based on is_local: Connect/Disconnect hidden
        # entirely for a local target (neither means anything for it), but
        # "Change work directory…" stays enabled for it too (just via a
        # local folder picker instead of a live-connection browse) since a
        # local target needs no connection to pick one.
        HC.upsert_target(local_target)
        win.jobs_panel._refresh_target_combo()
        win.jobs_panel.select_cluster_target("local-target")
        app.processEvents()
        # isVisible() would read False here regardless of this widget's own
        # state -- win is never show()n in this offscreen test, and Qt
        # visibility requires the whole ancestor chain up to a genuinely
        # shown top-level (the same gotcha phase_no_panel_overflow's own
        # detached-show workaround exists for). isHidden() reflects the
        # widget's own explicit hidden flag regardless of that.
        assert win.jobs_panel.connect_toggle_btn.isHidden()
        assert "Local" in win.jobs_panel.resource_status_label.text()
        assert win.jobs_panel.change_work_dir_btn.isEnabled(), (
            "a local target needs no connection to pick its work dir")
        assert win.jobs_panel.resource_setup_btn.isEnabled(), "Resource setup still applies (cpus/exec_style/modules)"
        assert win.jobs_panel.work_dir_label.text() == "Work directory: (not set)"

        # "Change work directory…" for a local target opens a plain local
        # folder picker (no RemoteDirBrowserDialog/SSH involved at all).
        local_work_dir = Path(tempfile.mkdtemp()) / "local_work"
        orig_getdir_local = QFileDialog.getExistingDirectory
        QFileDialog.getExistingDirectory = staticmethod(lambda *a, **kw: str(local_work_dir))
        try:
            win.jobs_panel._on_change_work_dir()
        finally:
            QFileDialog.getExistingDirectory = orig_getdir_local
        app.processEvents()
        assert win.jobs_panel.work_dir_label.text() == f"Work directory: {local_work_dir}", (
            win.jobs_panel.work_dir_label.text())
        local_target = win.jobs_panel.current_cluster_target()
        assert local_target.work_dir == str(local_work_dir)

        win.jobs_panel.select_cluster_target("test-target")
        app.processEvents()
        assert not win.jobs_panel.connect_toggle_btn.isHidden()
        assert win.jobs_panel.connect_toggle_btn.isEnabled()
        print("LOCAL/REMOTE TARGET ACTION-SWAP + WORK-DIR-VIA-BUTTON UI OK")

        # -- "Run simulation", local target: stage_project is faked (writes
        # a trivial echo script instead of the real vendored NAMD engine —
        # this is a UI-wiring test, not an NAMD smoke test; hpc_local.run_local's
        # own subprocess behavior is covered directly in test_hpc.py) so this
        # exercises _on_run_simulation's real orchestration end to end:
        # stage -> launch -> log-tail -> simulation-list discovery.
        def _fake_stage_project(project, target, dest, job_kind=None):
            assert job_kind == "namd", job_kind
            dest.mkdir(parents=True, exist_ok=True)
            common = dest / "00_Common_Setup"
            common.mkdir(exist_ok=True)
            (common / f"{target.name}.sh").write_text("#!/bin/bash\necho local run output for $1\n")
            (dest / f"{project.simname}.sh").write_text("#!/bin/bash\n")
            return HE_MOD.StageResult(True, dest_dir=dest, workflow_path=dest / f"{project.simname}.sh",
                                      cluster_script_path=common / f"{target.name}.sh")

        win.jobs_panel.select_cluster_target("local-target")
        app.processEvents()
        # emulate "the curated containers were already downloaded" for the local target
        _cdir = local_work_dir / "containers"
        _cdir.mkdir(parents=True, exist_ok=True)
        for _ref in CTL_MOD._container_refs().values():
            (_cdir / CJ_MOD.sif_name(_ref)).write_text("sif")
        win.hpc_ctl._refresh_container_states()
        app.processEvents()
        orig_stage = HE_MOD.stage_project
        HE_MOD.stage_project = _fake_stage_project
        try:
            win._on_run_simulation()
            app.processEvents()
            assert win.ctx._job_local_proc is not None
            win.ctx._job_local_proc.wait(timeout=10)
            win._on_sim_local_tick()
            assert "local run output for test_equi.sh" in win.jobs_panel.log_view.toPlainText()
        finally:
            HE_MOD.stage_project = orig_stage

        # Runs live in <work_dir>/<job kind>/<name>. Only the job kinds' own folders are read: the
        # container folder, a dot-prefixed bookkeeping folder and any unrelated folder the user keeps in
        # the work directory must never show up as fake rows in the Runs list, and neither must
        # bookkeeping inside a kind folder.
        (local_work_dir / ".prothub_image_cache").mkdir(parents=True, exist_ok=True)
        (local_work_dir / "notes" / "old_run").mkdir(parents=True, exist_ok=True)
        (local_work_dir / "namd" / ".prothub_scratch").mkdir(parents=True, exist_ok=True)

        win._on_refresh_sim_list()
        local_names = [win.jobs_panel.sim_run_list.item(i).data(Qt.UserRole)
                       for i in range(win.jobs_panel.sim_run_list.count())]
        assert "namd/test_equi" in local_names, local_names
        assert all(n.split("/")[0] in ("namd", "container", "boltz2", "gromacs") for n in local_names), local_names
        assert not any(n.endswith(".prothub_scratch") or "notes" in n or "containers" in n for n in local_names), local_names
        assert (local_work_dir / "namd" / "test_equi").is_dir(), "a run is staged into its kind folder"
        print("LOCAL RUN SIMULATION + LIST DISCOVERY UI OK")

        # -- Job-kind picker: four registered kinds (namd, boltz2, gromacs,
        # container), switching hides/shows the right sections and relabels
        # the Run button -- same "list it, scope widgets to it" mechanism
        # system_build_panel.py's own build-target picker already uses.
        # GROMACS has no dedicated input-fields section yet (UI wiring is a
        # later phase -- see core.gromacs_jobkind's own module docstring),
        # so selecting it shows no configuration section at all, same as
        # any job kind the UI has no scoped section for; this is a known,
        # deliberate intermediate state, not a crash to guard against.
        kl = win.jobs_panel.job_kind_list
        keys = list(kl._rows)
        assert keys == ["namd", "boltz2", "gromacs", "container"], keys
        assert win.jobs_panel.current_job_kind() == "namd"
        assert not win.jobs_panel.input_files_section.isHidden()
        assert win.jobs_panel.container_section.isHidden()
        assert win.jobs_panel.run_sim_btn.text() == "Run simulation"

        # -- Job-kind list: kinds that run in a curated container (NAMD with a user-built image, Boltz-2,
        # GROMACS) have a download state; the generic "container" kind declares no image, so it never does.
        assert set(CTL_MOD._container_refs()) == {"namd", "boltz2", "gromacs"}
        for k in ("namd", "boltz2", "gromacs"):
            assert kl.row_info(k)["selectable"] and not kl.row_info(k)["grey"], (k, kl.row_info(k))
        assert not kl.row_info("container")["button_visible"] and kl.row_info("container")["selectable"]

        assert win.jobs_panel.select_job_kind("container")
        app.processEvents()
        assert win.jobs_panel.current_job_kind() == "container"
        assert win.jobs_panel.input_files_section.isHidden()
        assert win.jobs_panel.md_settings_section.isHidden()
        assert win.jobs_panel.stages_section.isHidden()
        assert not win.jobs_panel.container_section.isHidden()
        assert win.jobs_panel.run_sim_btn.text() == "Run container job"
        print("JOB-KIND PICKER (NAMD/CONTAINER SECTION SWITCHING) UI OK")

        # -- A resource that lacks an image: that kind is grey and cannot be selected, with a Download button.
        _boltz_sif = _cdir / CJ_MOD.sif_name(CTL_MOD._container_refs()["boltz2"])
        _boltz_sif.unlink()
        win.hpc_ctl._refresh_container_states()
        app.processEvents()
        b = kl.row_info("boltz2")
        assert not b["selectable"] and b["grey"] and b["button_visible"] and b["button_enabled"], b
        assert not win.jobs_panel.select_job_kind("boltz2")
        assert win.jobs_panel.current_job_kind() == "container", "an unselectable kind must not become selected"

        # -- The Download button submits the pull for that kind (faked process, no registry access); the row
        # shows it as downloading while the process runs, and unlocks once the image file exists.
        class _FakeProc:
            pid, returncode = 4242, None
            def poll(self): return self.returncode
        fake_proc, submitted = _FakeProc(), []
        orig_local_submit = IP_MOD.local_submit

        def _fake_local_submit(target, image_ref):
            submitted.append(image_ref)
            return IP_MOD.LocalPullResult(True, process=fake_proc, dest=IP_MOD.local_dest_for(target, image_ref))
        IP_MOD.local_submit = _fake_local_submit
        try:
            kl._rows["boltz2"].button.click()
            app.processEvents()
            assert submitted == [CTL_MOD._container_refs()["boltz2"]], submitted
            b = kl.row_info("boltz2")
            assert not b["selectable"] and b["grey"] and b["status"] == "downloading…", b
            assert win.hpc_ctl._container_poll.isActive(), "a running download must be polled"
            # the download finishes: process exits, image file appears -> the kind is free and polling stops
            _boltz_sif.write_text("sif"); fake_proc.returncode = 0
            win.hpc_ctl._refresh_container_states()
            app.processEvents()
            b = kl.row_info("boltz2")
            assert b["selectable"] and not b["grey"] and b["button_text"] == "Delete", b
            assert not win.hpc_ctl._container_poll.isActive()
            assert win.jobs_panel.select_job_kind("boltz2")
            win.jobs_panel.select_job_kind("container")
        finally:
            IP_MOD.local_submit = orig_local_submit
        print("CONTAINER DOWNLOAD (LOCKED ROW -> DOWNLOADING -> FREE) UI OK")

        # -- Running a kind whose image is not on the resource is refused, even if something selected it.
        _boltz_sif.unlink()
        win.hpc_ctl._refresh_container_states()
        _warned = []
        orig_warn_cb = QMessageBox.warning
        QMessageBox.warning = staticmethod(lambda *a, **k: _warned.append(a[2]))
        try:
            win.hpc_ctl._run_staged_job("x", object(), "boltz2", win.jobs_panel.current_cluster_target())
        finally:
            QMessageBox.warning = orig_warn_cb
        assert _warned and "not on" in _warned[0] and "Download" in _warned[0], _warned
        _boltz_sif.write_text("sif")
        win.hpc_ctl._refresh_container_states()
        print("RUN GUARD (IMAGE NOT ON THE RESOURCE) UI OK")

        # Real dispatch (opt-in, a registry pull is a network dependency): downloading "namd" to the local
        # target runs core.image_pull.local_submit for real. Needs PROTHUB_TEST_CONTAINER_PULL=1 and
        # apptainer/singularity on PATH, same convention as test_hpc.py's real-pull smoke test.
        if os.environ.get("PROTHUB_TEST_CONTAINER_PULL") and (
                shutil.which("apptainer") or shutil.which("singularity")):
            (_cdir / CJ_MOD.sif_name(CTL_MOD._container_refs()["namd"])).unlink()
            win.hpc_ctl._on_download_container("namd")
            entry = win.hpc_ctl._container_pulls.get("namd")
            assert entry is not None, "a local download must be tracked under its own job-kind key"
            try:
                entry["proc"].wait(timeout=10)
            except subprocess.TimeoutExpired:
                entry["proc"].kill()
                print("CONTAINER DOWNLOAD: not finished within 10s -- killed, not a hang")
            win.hpc_ctl._refresh_container_states()
            assert win.hpc_ctl._container_states["namd"].state in ("ready", "failed"), win.hpc_ctl._container_states
            print("CONTAINER DOWNLOAD (REAL LOCAL PULL DISPATCH) UI OK")
        else:
            print("SKIP: set PROTHUB_TEST_CONTAINER_PULL=1 (with apptainer/singularity "
                  "on PATH) to also smoke-test a real container download")

        # -- "Run container job", local target: stage_project is faked the
        # same way the NAMD local-run test above fakes it (a UI-wiring
        # test, not a real-apptainer smoke test -- container_jobkind.py's
        # own real staging/invocation-string building is covered directly,
        # against a real cluster, in test_hpc.py) -- exercises
        # _on_run_container_job's own dispatch end to end: validate ->
        # stage -> launch, reading the cluster-script/workflow-file names
        # back from StageResult rather than assuming NAMD's own naming.
        def _fake_container_stage_project(project, target, dest, job_kind=None):
            assert job_kind == "container", job_kind
            dest.mkdir(parents=True, exist_ok=True)
            (dest / f"{project.name}.sh").write_text("#!/bin/bash\necho container run output for $1\n")
            (dest / f"{project.name}.manifest.txt").write_text(
                f"image: {project.spec.image_ref}\ncommand: {project.spec.command}\n")
            return HE_MOD.StageResult(True, dest_dir=dest,
                                      workflow_path=dest / f"{project.name}.manifest.txt",
                                      cluster_script_path=dest / f"{project.name}.sh")

        win.jobs_panel.set_sim_name("container_test")
        win.jobs_panel.container_image.setText("ghcr.io/apptainer/lolcow:latest")
        win.jobs_panel.container_command.setText("cat /etc/os-release")
        orig_stage2 = HE_MOD.stage_project
        HE_MOD.stage_project = _fake_container_stage_project
        try:
            win._on_run_simulation()
            app.processEvents()
        finally:
            HE_MOD.stage_project = orig_stage2
        dest = local_work_dir / "container" / "container_test"
        for _ in range(50):
            if (dest / "local_run.log").exists() and (dest / "local_run.log").read_text():
                break
            time.sleep(0.1)
        log_text = (dest / "local_run.log").read_text()
        assert "container run output for container_test.manifest.txt" in log_text, log_text
        print("LOCAL CONTAINER JOB RUN (DISPATCH + STAGERESULT-DRIVEN NAMES) UI OK")

        # Switch back to NAMD and restore the shared job-name field -- every
        # remaining phase below assumes both (the job name field is shared
        # across job kinds by design, so switching kind alone doesn't reset
        # it).
        assert win.jobs_panel.select_job_kind("namd")
        win.jobs_panel.set_sim_name("test_equi")
        app.processEvents()
        assert win.jobs_panel.current_job_kind() == "namd"

        # -- Boltz-2 section: scoped visibility + field round-trip (a
        # config-only check, not a run -- boltz2_jobkind.py's own real
        # validation/YAML-generation/staging is covered directly in
        # test_hpc.py).
        assert win.jobs_panel.select_job_kind("boltz2")
        app.processEvents()
        assert win.jobs_panel.current_job_kind() == "boltz2"
        assert win.jobs_panel.input_files_section.isHidden()
        assert win.jobs_panel.container_section.isHidden()
        assert not win.jobs_panel.boltz2_section.isHidden()
        assert win.jobs_panel.run_sim_btn.text() == "Run prediction"
        win.jobs_panel.boltz2_sequence.setPlainText("mktayiakqrq")
        assert win.jobs_panel.boltz2_sequence_text() == "mktayiakqrq"
        assert win.jobs_panel.boltz2_template_path() is None

        # -- "Use current structure": export the selected structure's polymer
        # chains to mmCIF and set it as the template, no manual export needed.
        from prothub.ui.main_window import EXAMPLES as _EX
        from prothub.core import boltz2_jobkind as _B2
        win._load_path(_EX / "1UBQ.pdb")            # becomes the active selection
        win.jobs_panel.boltz2UseCurrentStructureRequested.emit()
        app.processEvents()
        tmpl = win.jobs_panel.boltz2_template_path()
        assert tmpl is not None and tmpl.suffix == ".cif" and tmpl.exists(), tmpl
        assert "1UBQ" in win.jobs_panel.boltz2_template_label.text()
        # the file it produced must pass Boltz-2's own template validation
        proj = _B2.Boltz2Project(name="p", sequence="MKT", template_path=tmpl,
                                 cluster_target="rosa")
        assert _B2.validate_project(proj) == [], _B2.validate_project(proj)
        # ...and load back into ProtHub (cif_convert / gemmi) -- the template is
        # the structure's polymer chains only (waters/ligands are filtered out
        # before it's written)
        from prothub.core import cif_convert as _cc
        _poly = win.ctx.asm.get("1UBQ").universe.select_atoms("protein or nucleic").n_atoms
        _r = _cc.convert_cif_to_pdb(tmpl)
        assert _r.ok and _r.n_atoms == _poly, (
            "Boltz-2 template does not round-trip back into ProtHub", _r.n_atoms, _poly, _r.error)
        # and the controller built from the live panel carries it through
        built, _kind = win.hpc_ctl._build_current_project()
        assert built.template_path == tmpl
        win.jobs_panel.set_boltz2_template(None)
        assert win.jobs_panel.boltz2_template_path() is None
        print("BOLTZ-2 SECTION (VISIBILITY + FIELD ROUND-TRIP + USE-CURRENT-STRUCTURE) UI OK")

        assert win.jobs_panel.select_job_kind("namd")
        app.processEvents()
        assert win.jobs_panel.current_job_kind() == "namd"

        # -- "Load Structure": pull a staged simulation's input/ PDB+PSF (the
        # exact pair stage_project() copies, original filenames kept) back
        # into the Structures panel. Local target: input/ is already a
        # stable local path, no pulling needed. load_psf_pdb_universe itself
        # is mocked so this isolates file-discovery/Component-wiring from
        # MDAnalysis's own PSF parsing (already covered by test_psf.py).
        from prothub.ui.controllers import hpc_controller as HPC_CTL_MOD
        from prothub.core import io_pdb as IOPDB_MOD
        import MDAnalysis as mda

        def _fake_loaded_universe():
            # _sync_all -> CL.ensure_bonds needs real names/positions to
            # guess bonds/elements from -- a bare Universe.empty() lacks
            # both and raises NoDataError, so build a minimal-but-complete
            # one (same pattern as test_trajectory.py's synthetic fixtures).
            u = mda.Universe.empty(3, n_residues=3, atom_resindex=[0, 1, 2], trajectory=True)
            u.add_TopologyAttr("names", ["C1", "C2", "C3"])
            u.add_TopologyAttr("resnames", ["ALA", "ALA", "ALA"])
            u.add_TopologyAttr("resids", [1, 2, 3])
            u.add_TopologyAttr("chainIDs", ["A", "A", "A"])
            u.add_TopologyAttr("elements", ["C", "C", "C"])
            u.atoms.positions = np.zeros((3, 3), dtype=float)
            return u

        local_input_dir = local_work_dir / "namd" / "test_equi" / "input"
        local_input_dir.mkdir(parents=True, exist_ok=True)
        (local_input_dir / "sim.psf").write_text("")
        (local_input_dir / "sim.pdb").write_text("")
        fake_u = _fake_loaded_universe()

        orig_load_psf_u = IOPDB_MOD.load_psf_pdb_universe
        IOPDB_MOD.load_psf_pdb_universe = lambda psf, pdb: fake_u
        try:
            n_before = len(win.ctx.asm.names())
            win._on_load_sim_structure("namd/test_equi")
            assert len(win.ctx.asm.names()) == n_before + 1, win.ctx.asm.names()
            new_comp = win.ctx.asm.get(win.ctx.asm.names()[-1])
            assert new_comp is not None and new_comp.universe is fake_u
            assert new_comp.psf_path == local_input_dir / "sim.psf", new_comp.psf_path
            assert new_comp.psf_pdb_path == local_input_dir / "sim.pdb", new_comp.psf_pdb_path
            assert win.structure_panel.current_name() == new_comp.name, (
                "the freshly loaded structure must become the active selection")

            # error case: an unexpected number of PSFs/PDBs in input/ must be
            # rejected with a clear message, not silently pick one.
            (local_input_dir / "extra.psf").write_text("")
            seen = {}
            orig_crit = QMessageBox.critical
            QMessageBox.critical = staticmethod(
                lambda parent, title, msg: seen.update(title=title, msg=msg))
            try:
                n_before2 = len(win.ctx.asm.names())
                win._on_load_sim_structure("namd/test_equi")
                assert len(win.ctx.asm.names()) == n_before2, (
                    "an ambiguous input/ (2 PSFs) must not add a component")
                assert "2 PSF" in seen.get("msg", ""), seen
            finally:
                QMessageBox.critical = orig_crit
                (local_input_dir / "extra.psf").unlink()

            # "Refresh list" is gone (replaced outright, not just hidden) and
            # "Load Structure" no-ops with nothing selected, matching the
            # existing "Refresh status"/"Pull results"/"Delete" guard pattern.
            assert not hasattr(win.jobs_panel, "refreshSimListRequested")
            assert hasattr(win.jobs_panel, "loadStructureRequested")
            emitted = []
            win.jobs_panel.loadStructureRequested.connect(lambda n: emitted.append(n))
            win.jobs_panel.sim_run_list.setCurrentRow(-1)
            win.jobs_panel._on_load_structure_selected()
            assert emitted == [], "nothing selected -> Load Structure must no-op"
        finally:
            IOPDB_MOD.load_psf_pdb_universe = orig_load_psf_u
        print("LOAD STRUCTURE (LOCAL) UI OK")

        # -- Current stage + progress message (prothub.core.job_status),
        # local target: selecting a row must show the job's own status.json
        # content, via simSelectionChanged -> _refresh_stage_log -- the
        # container's own entrypoint writes this throughout the run, no more
        # stage-directory/log-file discovery needed on ProtHub's own side.
        local_status_path = local_input_dir.parent / "status.json"  # .../test_equi/status.json
        local_status_path.write_text('{"state": "running", "message": "Running 01_minimize."}')

        row = next(i for i in range(win.jobs_panel.sim_run_list.count())
                  if win.jobs_panel.sim_run_list.item(i).data(Qt.UserRole) == "namd/test_equi")
        win.jobs_panel.sim_run_list.setCurrentRow(row)
        app.processEvents()
        assert win.jobs_panel.stage_label.text() == "Stage: running", win.jobs_panel.stage_label.text()
        assert win.jobs_panel.stage_log_view.toPlainText() == "Running 01_minimize.", (
            win.jobs_panel.stage_log_view.toPlainText())

        # "Refresh status" must refresh the message too, not just job state.
        local_status_path.write_text('{"state": "completed", "message": "Finished 02_NPT."}')
        win.jobs_panel._on_refresh_selected_status()
        assert win.jobs_panel.stage_log_view.toPlainText() == "Finished 02_NPT.", (
            win.jobs_panel.stage_log_view.toPlainText())

        # deselecting clears the display rather than showing stale content.
        win.jobs_panel.sim_run_list.setCurrentRow(-1)
        app.processEvents()
        assert win.jobs_panel.stage_label.text() == "Stage: —", win.jobs_panel.stage_label.text()
        print("STAGE LOG (LOCAL) UI OK")

        # The local run's timer keeps ticking (every 2 s) after this phase. A tick that lands in
        # a later phase, when a remote target is selected, would rewrite that phase's widgets and
        # make it depend on timing -- so stop it now that the local phases are done.
        if win.ctx._job_local_timer is not None:
            win.ctx._job_local_timer.stop()

        # -- "Run simulation", remote target: push/submit/marker-write over
        # a fully mocked SSH connection (borrowed, not opened by this test —
        # simulates an already-Connect()ed panel, which is tested on its own
        # above). stage_project itself runs for real into a throwaway temp
        # dir (pure file copying, no VMD/NAMD needed — the same thing
        # test_hpc.py's test_stage_project already exercises directly).
        push_calls = []
        write_calls = []

        def _fake_list_remote_dir_empty(client, path=""):
            return HPC_MOD.ListDirResult(True, path=path, entries=[])

        ensured_dirs = []

        def _fake_ensure_remote_dir(client, remote_dir):
            ensured_dirs.append(remote_dir)
            return HPC_MOD.EnsureDirResult(True, created=True)

        def _fake_push_directory(client, local_dir, remote_dir, progress=None):
            push_calls.append((str(local_dir), remote_dir))
            return HPC_MOD.PushResult(True, n_files=3, n_bytes=42, remote_dir=remote_dir)

        def _fake_submit_job(client, remote_dir, cluster_script, workflow_script):
            return HPC_MOD.SubmitResult(True, job_id="999888", stdout="Submitted batch job 999888\n")

        def _fake_write_remote_text(client, remote_path, text):
            write_calls.append((remote_path, text))
            return True

        orig_lrd = HPC_MOD.list_remote_dir
        orig_push = HPC_MOD.push_directory
        orig_submit = HPC_MOD.submit_job
        orig_write = HPC_MOD.write_remote_text
        orig_ensure = HPC_MOD.ensure_remote_dir
        HPC_MOD.ensure_remote_dir = _fake_ensure_remote_dir
        HPC_MOD.list_remote_dir = _fake_list_remote_dir_empty
        HPC_MOD.push_directory = _fake_push_directory
        HPC_MOD.submit_job = _fake_submit_job
        HPC_MOD.write_remote_text = _fake_write_remote_text
        try:
            win.jobs_panel.select_cluster_target("test-target")
            app.processEvents()
            win.jobs_panel._resource_client = object()
            win.jobs_panel._resource_client_target = "test-target"
            # Connecting for real emits targetChanged, which scans the resource's container folder (stubbed
            # here to "every image present"); injecting a client directly skips that, so do the scan.
            win.hpc_ctl._refresh_container_states()

            win._on_run_simulation()
            assert ensured_dirs == ["/remote/work/namd"], ("the job-kind folder is checked for/created first", ensured_dirs)
            assert "Created the namd folder" in win.jobs_panel.log_view.toPlainText()
            assert push_calls and push_calls[0][1] == "/remote/work/namd/test_equi", push_calls
            assert write_calls and write_calls[0] == ("/remote/work/namd/test_equi/.prothub_job_id", "999888"), write_calls
        finally:
            HPC_MOD.list_remote_dir, HPC_MOD.push_directory, HPC_MOD.submit_job, HPC_MOD.write_remote_text = (
                orig_lrd, orig_push, orig_submit, orig_write)
            HPC_MOD.ensure_remote_dir = orig_ensure
        print("REMOTE RUN SIMULATION (PUSH + SUBMIT + JOB-ID MARKER) UI OK")

        # -- Simulation list discovery (scan the remote work dir) + status,
        # both via the marker file rather than a local registry. The list-wide
        # refresh (triggered automatically right after Connect, via
        # targetChanged) must itself resolve each row's real squeue/sacct
        # state up front -- not a "submitted (refresh for status)" placeholder
        # that only a manual per-row click would resolve -- so the list is
        # already accurate the moment the resource connects.
        job_state = {"state": "RUNNING"}

        def _fake_list_remote_dir_one(client, path=""):
            # The work directory holds the job-kind folder, the container folder and an unrelated
            # folder; only the kind folder is read for runs. ".prothub_image_cache" next to a real run
            # must never surface as a fake row either.
            def entry(n):
                return HPC_MOD.RemoteEntry(name=n, is_dir=True)
            names = {"/remote/work": ["namd", "containers", "notes"],
                     "/remote/work/namd": ["test_equi", ".prothub_image_cache"]}.get(path, [])
            return HPC_MOD.ListDirResult(True, path=path, entries=[entry(n) for n in names])

        def _fake_read_remote_text(client, remote_path):
            return "999888" if remote_path.endswith(".prothub_job_id") else None

        def _fake_job_status(client, job_id):
            assert job_id == "999888", job_id
            return HPC_MOD.JobStatusResult(True, job_id=job_id, state=job_state["state"])

        orig_lrd2 = HPC_MOD.list_remote_dir
        orig_read = HPC_MOD.read_remote_text
        orig_js = HPC_MOD.job_status
        HPC_MOD.list_remote_dir = _fake_list_remote_dir_one
        HPC_MOD.read_remote_text = _fake_read_remote_text
        HPC_MOD.job_status = _fake_job_status
        try:
            win._on_refresh_sim_list()
            row = next((i for i in range(win.jobs_panel.sim_run_list.count())
                       if win.jobs_panel.sim_run_list.item(i).data(Qt.UserRole) == "namd/test_equi"), None)
            assert row is not None, "discovered work-dir subfolder must appear in the list"
            listed = [win.jobs_panel.sim_run_list.item(i).data(Qt.UserRole)
                      for i in range(win.jobs_panel.sim_run_list.count())]
            assert listed == ["namd/test_equi"], (
                "only runs inside job-kind folders are listed: not the container folder, an unrelated "
                "folder, or ProtHub's dot-prefixed bookkeeping", listed)
            assert "RUNNING" in win.jobs_panel.sim_run_list.item(row).text(), (
                "the list-wide refresh (as run automatically on Connect) must already show "
                "the real job state, not a placeholder needing a separate manual refresh",
                win.jobs_panel.sim_run_list.item(row).text())

            # per-row "Refresh status" must still pick up a state change too.
            job_state["state"] = "COMPLETED"
            win._on_refresh_sim_status("namd/test_equi")
            assert "COMPLETED" in win.jobs_panel.sim_run_list.item(row).text(), (
                win.jobs_panel.sim_run_list.item(row).text())
        finally:
            HPC_MOD.list_remote_dir, HPC_MOD.read_remote_text, HPC_MOD.job_status = orig_lrd2, orig_read, orig_js
        print("REMOTE SIM LIST DISCOVERY + AUTO STATUS-ON-CONNECT UI OK")

        # -- "Load Structure", remote target: pulls just <work_dir>/<sim>/input/
        # (not the whole simulation folder) into a dedicated app-owned cache
        # dir (PULLED_JOBS_DIR) -- no destination prompt, unlike "Pull
        # results", since this must stay a one-click action and the loaded
        # component's psf_path/psf_pdb_path need a stable path to keep
        # pointing at.
        remote_pull_calls = []

        def _fake_pull_input_dir(client, remote_dir, local_dir, progress=None):
            remote_pull_calls.append(remote_dir)
            local_dir = Path(local_dir)
            local_dir.mkdir(parents=True, exist_ok=True)
            (local_dir / "sim.psf").write_text("")
            (local_dir / "sim.pdb").write_text("")
            return HPC_MOD.PullResult(True, n_files=2, n_bytes=0, local_dir=local_dir)

        orig_pull2 = HPC_MOD.pull_directory
        HPC_MOD.pull_directory = _fake_pull_input_dir
        fake_u2 = _fake_loaded_universe()
        orig_load_psf_u2 = IOPDB_MOD.load_psf_pdb_universe
        IOPDB_MOD.load_psf_pdb_universe = lambda psf, pdb: fake_u2
        try:
            n_before3 = len(win.ctx.asm.names())
            win._on_load_sim_structure("namd/test_equi")
            assert remote_pull_calls == ["/remote/work/namd/test_equi/input"], remote_pull_calls
            assert len(win.ctx.asm.names()) == n_before3 + 1, win.ctx.asm.names()
            new_comp2 = win.ctx.asm.get(win.ctx.asm.names()[-1])
            expected_dir = HPC_CTL_MOD.PULLED_JOBS_DIR / "test-target" / "namd" / "test_equi"
            assert new_comp2.psf_path == expected_dir / "sim.psf", new_comp2.psf_path
            assert new_comp2.psf_pdb_path == expected_dir / "sim.pdb", new_comp2.psf_pdb_path
        finally:
            HPC_MOD.pull_directory = orig_pull2
            IOPDB_MOD.load_psf_pdb_universe = orig_load_psf_u2
        print("LOAD STRUCTURE (REMOTE) UI OK")

        # -- Current stage + progress message, remote target: reads
        # status.json directly (job_status.remote_job_status), the same
        # container-native contract the local case above already exercises
        # -- no more stage-directory/log-file discovery on ProtHub's side.
        def _fake_read_remote_text_status(client, remote_path):
            if remote_path == "/remote/work/namd/test_equi/status.json":
                return '{"state": "running", "message": "Running 01_minimize."}'
            if remote_path.endswith(".prothub_job_id"):
                return "999888"
            return None

        orig_read_stage = HPC_MOD.read_remote_text
        HPC_MOD.read_remote_text = _fake_read_remote_text_status
        try:
            row2 = next(i for i in range(win.jobs_panel.sim_run_list.count())
                       if win.jobs_panel.sim_run_list.item(i).data(Qt.UserRole) == "namd/test_equi")
            win.jobs_panel.sim_run_list.setCurrentRow(-1)  # ensure a real change fires below
            app.processEvents()
            win.jobs_panel.sim_run_list.setCurrentRow(row2)
            app.processEvents()
            assert win.jobs_panel.stage_label.text() == "Stage: running", win.jobs_panel.stage_label.text()
            assert win.jobs_panel.stage_log_view.toPlainText() == "Running 01_minimize.", (
                win.jobs_panel.stage_log_view.toPlainText())
        finally:
            HPC_MOD.read_remote_text = orig_read_stage
        print("STAGE LOG (REMOTE) UI OK")

        # -- Pull results: prompts a destination each time (no persisted
        # "pull-to" location) and downloads via the shared connection.
        pull_dest = Path(tempfile.mkdtemp()) / "pulled"

        def _fake_pull_directory(client, remote_dir, local_dir, progress=None):
            assert remote_dir == "/remote/work/namd/test_equi", remote_dir
            Path(local_dir).mkdir(parents=True, exist_ok=True)
            return HPC_MOD.PullResult(True, n_files=2, n_bytes=10, local_dir=local_dir)

        orig_pull = HPC_MOD.pull_directory
        orig_getdir = QFileDialog.getExistingDirectory
        HPC_MOD.pull_directory = _fake_pull_directory
        QFileDialog.getExistingDirectory = staticmethod(lambda *a, **kw: str(pull_dest))
        try:
            win._on_pull_sim("namd/test_equi")
            assert pull_dest.exists()
        finally:
            HPC_MOD.pull_directory = orig_pull
            QFileDialog.getExistingDirectory = orig_getdir
        print("REMOTE PULL SIMULATION UI OK")

        # -- Pull results that actually contain a staged input + stage .dcd
        # output must offer to load the structure+trajectory into ProtHub (not
        # just download files) -- build a realistic pulled-simulation layout
        # (input/*.psf,*.pdb + <name>/<NN>_<kind>/<NN>_01.dcd, matching
        # hpc_engine.stage_project's own layout) around a real generated PSF.
        from prothub.builds.charmm import psfbuilder as _PB_VMD
        if _PB_VMD.find_vmd() is None:
            print("SKIP: VMD not found -- pulled-simulation structure+trajectory offer unverified")
        else:
            import shutil
            import MDAnalysis as UI_MDA
            from prothub.core.assembly import Assembly
            from prothub.builds.charmm import psfbuilder as UI_PB
            from prothub.ui.main_window import EXAMPLES

            with tempfile.TemporaryDirectory() as psf_td:
                psf_td = Path(psf_td)
                # A throwaway Assembly, not win.ctx.asm -- this is just scratch input
                # for building the fixture PSF/dcd files below, not meant to
                # become a tracked structure in the running window.
                small = Assembly().load(EXAMPLES / "1UBQ.pdb")
                psf_res = UI_PB.generate_psf(small.universe, psf_td / "ubq.psf")
                assert psf_res.ok, psf_res.error
                traj_u = UI_MDA.Universe(str(psf_res.psf_path), str(psf_res.pdb_path))

                traj_dest = Path(tempfile.mkdtemp()) / "pulled_traj"
                sim_name = "traj_run"
                (traj_dest / "input").mkdir(parents=True)
                shutil.copy(psf_res.psf_path, traj_dest / "input" / "ubq.psf")
                shutil.copy(psf_res.pdb_path, traj_dest / "input" / "ubq.pdb")
                # Which JobKind produced this pulled directory -- read back by
                # _offer_load_pulled_sim (see hpc_engine.JOB_KIND_MARKER) to know
                # which outputs to look for; a real stage_project() run writes
                # this automatically, this fixture writes it directly since
                # staging itself is faked above.
                (traj_dest / HE_MOD.JOB_KIND_MARKER).write_text("namd")
                run_dir = traj_dest / sim_name
                for stage in ("01_minimize", "02_NVT"):
                    sd = run_dir / stage
                    sd.mkdir(parents=True)
                    with UI_MDA.Writer(str(sd / f"{stage[:2]}_01.dcd"), traj_u.atoms.n_atoms) as w:
                        for _ in range(3):
                            w.write(traj_u.atoms)

                def _fake_pull_directory_traj(client, remote_dir, local_dir, progress=None):
                    return HPC_MOD.PullResult(True, n_files=8, n_bytes=100, local_dir=local_dir)

                asked = []
                orig_question = QMessageBox.question
                QMessageBox.question = staticmethod(
                    lambda *a, **k: (asked.append(a[2]), QMessageBox.Yes)[-1])
                HPC_MOD.pull_directory = _fake_pull_directory_traj
                QFileDialog.getExistingDirectory = staticmethod(lambda *a, **kw: str(traj_dest))
                n_before = len(win.ctx.asm.components)
                try:
                    win._on_pull_sim(sim_name)
                    app.processEvents()
                finally:
                    HPC_MOD.pull_directory = orig_pull
                    QFileDialog.getExistingDirectory = orig_getdir
                    QMessageBox.question = orig_question

                assert asked and "2 file" in asked[-1], asked
                assert len(win.ctx.asm.components) == n_before + 1, "expected a new loaded structure"
                loaded = win.ctx.asm.components[-1]
                assert loaded.n_atoms == psf_res.n_atoms
                assert loaded.trajectory is not None, "expected a chained trajectory to be attached"
                assert loaded.trajectory.n_frames == 6, (
                    "expected 2 stages x 3 frames chained together", loaded.trajectory.n_frames)
                assert win.ctx._traj_frame.get(loaded.name) == 5, "expected the viewer to jump to the last frame"
            print("PULL RESULTS OFFERS TO LOAD STRUCTURE+TRAJECTORY UI OK")

        # -- Delete: confirmation-gated, deletes on the resource (remote) or
        # on disk (local), then re-scans the list either way.
        def _fake_delete_remote_dir(client, remote_dir):
            assert remote_dir == "/remote/work/namd/test_equi", remote_dir
            return HPC_MOD.DeleteResult(True)

        orig_delete = HPC_MOD.delete_remote_dir
        orig_question = QMessageBox.question
        HPC_MOD.delete_remote_dir = _fake_delete_remote_dir
        QMessageBox.question = staticmethod(lambda *a, **kw: QMessageBox.Yes)
        try:
            win._on_delete_sim("namd/test_equi")
        finally:
            HPC_MOD.delete_remote_dir = orig_delete
            QMessageBox.question = orig_question
        print("REMOTE DELETE SIMULATION UI OK")

        local_sim_dir = local_work_dir / "namd" / "test_equi"
        assert local_sim_dir.exists()
        win.jobs_panel.select_cluster_target("local-target")
        app.processEvents()
        orig_question2 = QMessageBox.question
        QMessageBox.question = staticmethod(lambda *a, **kw: QMessageBox.Yes)
        try:
            win._on_delete_sim("namd/test_equi")
        finally:
            QMessageBox.question = orig_question2
        assert not local_sim_dir.exists()
        print("LOCAL DELETE SIMULATION UI OK")

        # -- Remote directory browser: drive RemoteDirBrowserDialog against a
        # fake in-memory filesystem (monkeypatching prothub.core.hpc's
        # connect/list_remote_dir/close — the same module object
        # jobs_panel imported as HPC, so this reaches the dialog too).
        fake_fs = {"/": ["home"], "/home": ["proj"], "/home/proj": []}

        class _FakeSSHClient:
            pass

        def _fake_connect2(alias, config_path=None, timeout=15.0):
            return HPC_MOD.ConnectResult(True, client=_FakeSSHClient(), resolved=None)

        def _fake_list_remote_dir_fs(client, path=""):
            path = path or "/"
            names = fake_fs.get(path, [])
            entries = [HPC_MOD.RemoteEntry(name=n, is_dir=True) for n in names]
            return HPC_MOD.ListDirResult(True, path=path, entries=entries)

        orig_connect2 = HPC_MOD.connect
        orig_list_remote_dir3 = HPC_MOD.list_remote_dir
        orig_close3 = HPC_MOD.close
        HPC_MOD.connect = _fake_connect2
        HPC_MOD.list_remote_dir = _fake_list_remote_dir_fs
        HPC_MOD.close = _fake_close
        try:
            browse_dlg = RemoteDirBrowserDialog("fake-host", "/", win)
            assert browse_dlg.path_edit.text() == "/"
            names = [browse_dlg.entry_list.item(i).text()
                     for i in range(browse_dlg.entry_list.count())]
            assert names == ["..", "home/"], names

            home_item = browse_dlg.entry_list.item(1)
            browse_dlg._on_double_click(home_item)
            assert browse_dlg.path_edit.text() == "/home"
            names2 = [browse_dlg.entry_list.item(i).text()
                      for i in range(browse_dlg.entry_list.count())]
            assert names2 == ["..", "proj/"], names2

            # ".." navigates back up.
            browse_dlg._on_double_click(browse_dlg.entry_list.item(0))
            assert browse_dlg.path_edit.text() == "/"

            browse_dlg.accept()
            assert browse_dlg.selected_path() == "/"
            browse_dlg.deleteLater()
        finally:
            HPC_MOD.connect = orig_connect2
            HPC_MOD.list_remote_dir = orig_list_remote_dir3
            HPC_MOD.close = orig_close3
        print("REMOTE DIRECTORY BROWSER UI OK")
    finally:
        IP_MOD.scan_remote = _orig_scan_remote
        HC.TARGETS_PATH = orig_targets_path


phase_sim_setup()
print("\nALL UI TESTS PASSED")
app.quit()
