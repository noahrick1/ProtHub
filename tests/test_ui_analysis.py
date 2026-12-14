"""AnalysisController UI-wiring tests (offscreen): interaction detection.

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_analysis.py
"""
import os, sys, tempfile, time, warnings
from pathlib import Path
warnings.simplefilter("ignore")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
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


def phase_analysis_panel():
    # Interaction-detection math itself (ProLIF wiring, atom-index mapping) is
    # covered Qt-free by tests/test_interactions.py, and the 2D diagram by
    # tests/test_interaction_diagram.py; this verifies the Analysis tab's own
    # auto-populated ligand list, the interaction-line viewer plumbing
    # (reusing the highlight-on-select precedent already built for the
    # Docking box/mutation lists), and the diagram-dialog flow. Needs VMD (to build a
    # real protonated structure -- interaction detection genuinely depends
    # on real hydrogen positions, unlike this session's other ligand-centric
    # features which work fine on the raw crystal structure) and ProLIF.
    import MDAnalysis as mda
    from prothub.core import interactions as INT
    from prothub.core.assembly import Component
    from prothub.core import commands as _C
    from prothub.builds.charmm import psfbuilder as PB

    win = MainWindow()

    # Bring the Analysis tab to the front -- its ligand list fills itself
    # from the active structure only while it's the visible tab (there is no
    # manual "Scan for ligands" button any more).
    analysis_idx = next(i for i in range(win.tool_tabbar.count())
                        if win.tool_tabbar.tabText(i) == "Analysis")
    win.tool_tabbar.setCurrentIndex(analysis_idx); app.processEvents()
    assert win.analysis_panel.ligands.count() == 0, "nothing loaded yet"

    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB"); app.processEvents()
    # auto-loaded off the raw structure, no button press
    assert any(win.analysis_panel.ligands.item(i).text().startswith("BEN")
               for i in range(win.analysis_panel.ligands.count())), \
        "3PTB's BEN should auto-populate the Analysis ligand list"

    if PB.find_vmd() is None:
        print("SKIP: VMD not found — Analysis tab interaction detection unverified")
        print("ANALYSIS PANEL OK (skipped)")
        return
    if not INT.HAVE_PROLIF:
        print("SKIP: ProLIF not found — Analysis tab interaction detection unverified")
        print("ANALYSIS PANEL OK (skipped)")
        return

    # build a real, protonated structure the same way Generate PSF would,
    # bring it into the assembly as its own component -- interaction
    # detection needs real hydrogens.
    orig = win.ctx.asm.get("3PTB")
    td = Path(tempfile.mkdtemp())
    psf_res = PB.generate_psf(orig.universe, td / "trp.psf")
    assert psf_res.ok, psf_res.error
    u = mda.Universe(str(psf_res.psf_path), str(psf_res.pdb_path))
    prot_comp = Component(win.ctx.asm._unique_name("3PTB_protonated"), u)
    win._run(_C.AddComponent(win.ctx.asm, prot_comp))
    win.structure_panel.select(prot_comp.name)
    app.processEvents()

    # selecting the protonated component re-fires the auto-load for it
    assert win.analysis_panel.ligands.count() >= 1, "protonated 3PTB should have at least BEN"
    ben_item = next(win.analysis_panel.ligands.item(i)
                    for i in range(win.analysis_panel.ligands.count())
                    if win.analysis_panel.ligands.item(i).text().startswith("BEN"))
    assert not win.analysis_panel.detect_btn.isEnabled(), "no ligand picked yet"

    # picking a ligand row must highlight its atoms in the viewer -- same
    # mechanism as the Docking box / Ligands->CGenFF lists.
    highlight_calls = []
    orig_set_hl = win.ctx.viewer.set_highlight
    win.ctx.viewer.set_highlight = lambda name, idx, *a, **k: highlight_calls.append((name, list(idx)))
    try:
        win.analysis_panel.ligands.setCurrentItem(ben_item)
        app.processEvents()
    finally:
        win.ctx.viewer.set_highlight = orig_set_hl
    assert win.analysis_panel.detect_btn.isEnabled()
    assert win.analysis_panel.selected_ligand_resname() == "BEN"
    ben_indices = prot_comp.universe.select_atoms("resname BEN").indices.tolist()
    assert highlight_calls == [(prot_comp.name, ben_indices)], (highlight_calls, ben_indices)
    print("ANALYSIS LIGAND LIST SELECTION HIGHLIGHTS IT IN THE VIEWER OK")

    # detect interactions -- must draw lines in 3D and populate the results list
    interaction_calls = []
    orig_set_int = win.ctx.viewer.set_interactions
    win.ctx.viewer.set_interactions = lambda specs, *a, **k: interaction_calls.append(list(specs))
    try:
        win.analysis_panel.detectInteractionsRequested.emit(
            "BEN", win.analysis_panel.checked_interaction_types())
        app.processEvents()
    finally:
        win.ctx.viewer.set_interactions = orig_set_int
    assert win.ctx._last_interaction_result is not None and win.ctx._last_interaction_result.ok, (
        win.ctx._last_interaction_result.error if win.ctx._last_interaction_result else None)
    assert win.ctx._last_interaction_result.interactions
    assert win.analysis_panel.results.count() == len(win.ctx._last_interaction_result.interactions)
    assert interaction_calls and interaction_calls[-1], "expected interaction lines drawn in 3D"
    assert win.analysis_panel.diagram_btn.isEnabled()
    # every line carries a human label (shown on hover/pick in the viewer),
    # not just geometry -- naming the interaction and the residue it hits
    for s in interaction_calls[-1]:
        assert s.get("label") and " – " in s["label"], s
    assert any(s["label"].startswith(("Salt bridge", "H-bond"))
               for s in interaction_calls[-1]), [s["label"] for s in interaction_calls[-1]]
    print(f"DETECT INTERACTIONS UI OK ({win.analysis_panel.results.count()} found, "
          f"{len(interaction_calls[-1])} lines drawn, labelled)")

    # the "Interactions" row also draws the participating protein residues as
    # an ordinary (element-coloured licorice) atom rep -- so they ride the
    # same checkbox and get removed with the lines
    def _contact_licorice(reps):
        return [r for r in reps
                if r.get("type") == "licorice"
                and r.get("params", {}).get("interactions")]
    contact = _contact_licorice(win._viewer_reps(prot_comp))
    assert len(contact) == 1, ("detection should add one contact-residue rep", contact)
    assert contact[0]["color"] == "element", contact[0]["color"]
    contact_atoms = [int(i) for i in contact[0]["sele"].lstrip("@").split(",")]
    n_contact_res = len(prot_comp.universe.atoms[contact_atoms].residues)
    assert n_contact_res >= 2, f"expected several contact residues, got {n_contact_res}"
    # whole residues, not just the contacting atoms
    seed = win.ctx._last_interaction_result.protein_atom_indices()
    assert len(contact_atoms) > len(seed)
    print(f"INTERACTIONS REP DRAWS {n_contact_res} CONTACT RESIDUES AS LICORICE OK")

    # selecting a single result row narrows the 3D lines down to just that one
    win.ctx.viewer.set_interactions = lambda specs, *a, **k: interaction_calls.append(list(specs))
    try:
        win.analysis_panel.results.setCurrentRow(0)
        app.processEvents()
    finally:
        win.ctx.viewer.set_interactions = orig_set_int
    assert len(interaction_calls[-1]) == 1, (
        "selecting one row should draw exactly one line", interaction_calls[-1])
    print("SELECTING A SINGLE INTERACTION NARROWS THE 3D LINES OK")

    # clear the row selection so the "show all" overlay is what's on screen
    # again before checking the Representations-panel toggle below
    win.analysis_panel.results.setCurrentRow(-1); app.processEvents()

    # detected interactions must also show up as a togglable row in the
    # Representations panel (same pseudo-representation trick as the PBC box)
    assert win.ctx._current == prot_comp.name
    int_row = next((i for i in range(win.rep_panel.rep_list.count())
                    if win.rep_panel.rep_list.item(i).text().startswith("Interactions")), None)
    assert int_row is not None, "expected an Interactions row in the Representations panel"
    n_before = len(win.ctx._last_interaction_result.interactions)
    assert f"{n_before} interaction" in win.rep_panel.rep_list.item(int_row).text()

    clear_calls = []
    setrep_calls = []
    orig_clear_int = win.ctx.viewer.clear_interactions
    orig_setrep = win.ctx.viewer.set_representations
    win.ctx.viewer.clear_interactions = lambda *a, **k: clear_calls.append(True)
    win.ctx.viewer.set_interactions = lambda specs, *a, **k: interaction_calls.append(list(specs))
    win.ctx.viewer.set_representations = lambda name, reps, *a, **k: setrep_calls.append(list(reps))
    try:
        win.rep_panel.rep_list.item(int_row).setCheckState(Qt.Unchecked)
        app.processEvents()
        assert clear_calls, "unchecking the Interactions row should clear the 3D lines"
        assert not _contact_licorice(setrep_calls[-1]), (
            "unchecking should also drop the contact-residue rep")
        win.rep_panel.rep_list.item(int_row).setCheckState(Qt.Checked)
        app.processEvents()
        assert len(interaction_calls[-1]) == n_before, (
            "re-checking should redraw every detected interaction line again")
        assert len(_contact_licorice(setrep_calls[-1])) == 1, (
            "re-checking should redraw the contact-residue rep too")
    finally:
        win.ctx.viewer.clear_interactions = orig_clear_int
        win.ctx.viewer.set_interactions = orig_set_int
        win.ctx.viewer.set_representations = orig_setrep
    print("INTERACTIONS REPRESENTATION-PANEL TOGGLE OK (lines + contact residues)")

    # the diagram dialog builds without raising and holds a real SVG
    win._on_show_interaction_diagram(); app.processEvents()
    assert win.ctx._diagram_dialogs, "expected a diagram dialog to have been created"
    dlg = win.ctx._diagram_dialogs[-1]
    assert dlg.windowTitle().startswith("Interaction diagram")
    assert dlg._display_svg.lstrip().startswith("<?xml") and "<svg" in dlg._display_svg
    assert "ASP" in dlg._display_svg, "expected the salt-bridge residue as a node"
    # dark on screen, white for export
    assert 'fill="#1e1e1e"' in dlg._display_svg
    assert 'fill="#ffffff"' in dlg._export_svg and 'fill="#1e1e1e"' not in dlg._export_svg

    # both exports round-trip to a file, and write the light (export) SVG
    from PySide6.QtWidgets import QFileDialog as _QFD, QMessageBox as _QMB
    _dd = Path(tempfile.mkdtemp())
    _o_save, _o_info = _QFD.getSaveFileName, _QMB.information
    _QMB.information = staticmethod(lambda *a, **k: None)
    try:
        _QFD.getSaveFileName = staticmethod(lambda *a, **k: (str(_dd / "d.svg"), ""))
        dlg._save_svg()
        _QFD.getSaveFileName = staticmethod(lambda *a, **k: (str(_dd / "d.png"), ""))
        dlg._save_png()
    finally:
        _QFD.getSaveFileName, _QMB.information = _o_save, _o_info
    assert (_dd / "d.svg").read_text() == dlg._export_svg
    assert (_dd / "d.png").stat().st_size > 0
    print("SHOW INTERACTION DIAGRAM UI OK (dark display, light svg + png export)")

    # -- ligand/metal-ion checkboxes must actually end up in the generated
    # receptor PDBQT, and water is included unconditionally now (no more
    # separate pocket-water opt-in scan -- see
    # SystemBuildController._on_generate_pdbqt's own docstring: curate
    # water beforehand via "Waters & ions…" if you want to be selective,
    # whatever's currently in the structure is what the receptor gets). --
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    from prothub.builds.amberff import ligand as ALIG
    from prothub.builds.amberff import pool as APOOL

    def _count_pdbqt_atoms(path):
        text = Path(path).read_text()
        return sum(1 for l in text.splitlines() if l.startswith(("ATOM", "HETATM"))), text

    def _uncheck_ligands_and_metals(panel) -> None:
        for i in range(panel.ligands.count()):
            it = panel.ligands.item(i)
            if it.flags() & Qt.ItemIsUserCheckable:
                it.setCheckState(Qt.Unchecked)
        for i in range(panel.tree.topLevelItemCount()):
            site_item = panel.tree.topLevelItem(i)
            if site_item.flags() & Qt.ItemIsUserCheckable:
                site_item.setCheckState(3, Qt.Unchecked)

    # BEN's real LigandGroup, for the now-checkable Ligands list -- same
    # population path main_window uses after Check loaded structure. Its
    # checkbox defaults to Checked (set_ligands' own default).
    win._refresh_coverage_displays(prot_comp)
    ben_idx = next(i for i in range(win.system_build_panel.ligands.count())
                  if win.system_build_panel.ligands.item(i).data(Qt.UserRole) == "BEN")
    assert win.system_build_panel.ligands.item(ben_idx).checkState() == Qt.Checked, \
        "ligands default to checked (opted in) for receptor PDBQT prep"

    td2 = Path(tempfile.mkdtemp())
    out_bare, out_lig = td2 / "bare_receptor.pdbqt", td2 / "lig_receptor.pdbqt"
    seen = {}
    orig_save, orig_info, orig_warn, orig_crit = (
        QFileDialog.getSaveFileName, QMessageBox.information,
        QMessageBox.warning, QMessageBox.critical)
    QMessageBox.information = staticmethod(
        lambda *a, **k: seen.setdefault("msg", a[2] if len(a) > 2 else ""))
    QMessageBox.warning = staticmethod(
        lambda *a, **k: seen.setdefault("warn", a[2] if len(a) > 2 else ""))
    QMessageBox.critical = staticmethod(
        lambda *a, **k: seen.setdefault("crit", a[2] if len(a) > 2 else ""))
    try:
        # ligand/metal unchecked -> protein + whatever water is already in
        # prot_comp (3PTB carries real crystallographic water near BEN) --
        # no separate opt-in step needed to include it any more.
        _uncheck_ligands_and_metals(win.system_build_panel)
        QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out_bare), ""))
        win._on_generate_pdbqt()
        assert "crit" not in seen, seen.get("crit")
        assert "Protein + water" in seen.get("msg", ""), seen.get("msg")
        n_bare, bare_text = _count_pdbqt_atoms(out_bare)
        assert "HOH" in bare_text, (
            "real crystallographic water should be in the receptor unconditionally now")

        # Re-check BEN -- unchecked above, and unlike the old per-click
        # dialog (a fresh instance every time), this panel's checkboxes are
        # persistent state, so nothing resets it on its own.
        win.system_build_panel.ligands.item(ben_idx).setCheckState(Qt.Checked)

        # Blocked path first, deterministically -- mocked rather than
        # relying on "AmberTools unreachable" to imply "not cached": BEN's
        # cache is a real, persistent-on-disk directory that can easily
        # carry entries left over from an earlier test run regardless of
        # whether AmberTools happens to be reachable in *this* run, so
        # only an explicit mock can guarantee this branch is actually
        # exercised.
        seen.clear()
        QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out_lig), ""))
        orig_cached_variants = ALIG.cached_variants
        ALIG.cached_variants = lambda resname: []
        try:
            win._on_generate_pdbqt()
        finally:
            ALIG.cached_variants = orig_cached_variants
        assert "crit" not in seen, seen.get("crit")
        assert "BEN" in seen.get("warn", ""), (
            "an unparameterized checked ligand should block generation "
            "with a clear message, not silently drop it", seen.get("warn"))
        assert not out_lig.exists()
        print("GENERATE PDBQT BLOCKS AN UNPARAMETERIZED CHECKED LIGAND OK")

        # Included path: needs a real antechamber run to produce a real
        # cached mol2 (unlike the blocked case above, this can't be faked
        # with a mock -- residue_template_from_mol2 needs an actual file).
        if APOOL.ambertools_available()[0]:
            param = ALIG.parameterize_ligand(prot_comp.universe, "BEN")
            assert param.ok, param.error
            seen.clear()
            win._on_generate_pdbqt()
            assert "crit" not in seen, seen.get("crit")
            assert "warn" not in seen, seen.get("warn")
            assert "1 ligand(s) (BEN)" in seen.get("msg", ""), seen.get("msg")
            n_lig, lig_text = _count_pdbqt_atoms(out_lig)
            assert "BEN" in lig_text, (
                "a parameterized, checked ligand should survive into the "
                "written receptor PDBQT via the injected local template")
            print(f"GENERATE PDBQT SELECTS CHECKED, PARAMETERIZED LIGANDS FOR MEEKO OK "
                 f"({n_bare} -> {n_lig} atoms, offline-capable via injected template)")
        else:
            print("SKIP: AmberTools not found — positive ligand-inclusion path unverified")
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.warning = orig_warn
        QMessageBox.critical = orig_crit

    print(f"GENERATE PDBQT INCLUDES STRUCTURAL WATER UNCONDITIONALLY OK ({n_bare} atoms)")


def phase_flexibility():
    """Analysis > Flexibility sub-tab: ANM modes, live mode animation, the
    perturbation ensemble, colour-by-mobility, and the two-structure
    conformational-transition analysis. Pure numpy/scipy -- no VMD/OpenMM/ProLIF,
    so this runs for real in CI unlike the interaction phase above."""
    import tempfile
    from pathlib import Path
    from PySide6.QtWidgets import QMessageBox, QFileDialog
    from prothub.core import normal_modes as NM
    import MDAnalysis as mda

    D = Path(__file__).resolve().parents[1] / "prothub" / "examples"
    win = MainWindow()
    orig_info, orig_warn = QMessageBox.information, QMessageBox.warning
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    try:
        win.load_example("1UBQ"); app.processEvents()
        win.structure_panel.select("1UBQ"); app.processEvents()
        tb = win.tool_tabbar
        for i in range(tb.count()):
            if tb.tabText(i) == "Analysis":
                tb.setCurrentIndex(i)
        app.processEvents()
        p = win.analysis_panel

        assert p.compute_btn.isEnabled(), "1UBQ is big enough for ANM"
        p.computeModesRequested.emit(p.flex_options()); app.processEvents()
        assert p.mode_table.rowCount() == 12, p.mode_table.rowCount()
        assert win.ctx._nm_result is not None and win.ctx._nm_result.ok

        # selecting a mode starts the live animation; leaving the tab stops it
        # and restores the real coordinates
        base = win.ctx.asm.get("1UBQ").universe.atoms.positions.copy()
        p.mode_table.selectRow(0); app.processEvents()
        assert win.ctx._nm_anim_timer is not None, "mode animation should start"
        win.normal_modes_ctl._nm_anim_tick(); app.processEvents()
        tb.setCurrentIndex(0); app.processEvents()          # leave Analysis
        assert win.ctx._nm_anim_timer is None, "animation must stop off-tab"
        assert np.allclose(win.ctx.asm.get("1UBQ").universe.atoms.positions, base), \
            "the animation must not mutate the structure"
        for i in range(tb.count()):
            if tb.tabText(i) == "Analysis":
                tb.setCurrentIndex(i)
        app.processEvents()

        # colour-by-mobility writes and restores tempfactors
        p.color_mobility.setChecked(True); app.processEvents()
        assert float(win.ctx.asm.get("1UBQ").universe.atoms.tempfactors.max()) > 1.0
        p.color_mobility.setChecked(False); app.processEvents()

        # perturbation ensemble -> a scrubbable trajectory. The exact frame
        # count (2*n_modes+1) is core.normal_modes.generate_ensemble's own
        # math, already pinned Qt-free by test_normal_modes.py -- just check
        # a plausible multi-frame trajectory got attached here; the exact
        # count is still verified end to end below, via the written PDB's
        # own MODEL record count, a genuinely different code path.
        p.generateEnsembleRequested.emit(1.5, 3); app.processEvents()
        comp = win.ctx.asm.get("1UBQ")
        assert comp.trajectory is not None and comp.trajectory.n_frames > 1

        # save as a multi-model PDB
        fd, out = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
        QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (out, ""))
        p.saveEnsembleRequested.emit(); app.processEvents()
        models = Path(out).read_text().count("\nMODEL ") + Path(out).read_text().startswith("MODEL")
        assert models == 7, f"expected 7 MODEL records, got {models}"
        os.unlink(out)

        # analysis dialogs build without raising
        p.showMobilityRequested.emit(); app.processEvents()
        p.showCrossCorrelationRequested.emit(); app.processEvents()
        assert len(win.ctx._nm_dialogs) == 2

        # conformational transition against a genuinely different second state
        r0 = NM.compute_modes(comp.universe, nodes="ca", n_modes=6)
        moved = NM.perturb(comp.universe, r0, 0, rmsd=4.0)
        fd, ref_pdb = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
        snap = comp.universe.copy(); snap.atoms.positions = moved; snap.atoms.write(ref_pdb)
        win._load_path(Path(ref_pdb)); app.processEvents()
        win.structure_panel.select("1UBQ"); app.processEvents()
        for i in range(tb.count()):
            if tb.tabText(i) == "Analysis":
                tb.setCurrentIndex(i)
        app.processEvents()
        p.computeModesRequested.emit(p.flex_options()); app.processEvents()
        others = [n for n in win.ctx.asm.names() if n != "1UBQ"]
        p.set_reference_states(others)
        p.analyzeTransitionRequested.emit(others[0]); app.processEvents()
        assert p.trans_table.rowCount() == 12, p.trans_table.rowCount()
        assert win.ctx._nm_transition is not None and win.ctx._nm_transition.ok
        # mode 1 must carry the transition (we displaced exactly along it)
        assert p.trans_table.item(0, 0).text() == "1"
        p.generateTransitionEnsembleRequested.emit(5); app.processEvents()
        assert win.ctx.asm.get("1UBQ").trajectory.n_frames == 5
        os.unlink(ref_pdb)
        print("FLEXIBILITY TAB OK (ANM modes, animation start/stop, colour-by-mobility, "
              "ensemble + multi-model save, mobility/cross-corr dialogs, "
              "conformational-transition analysis + interpolation)")
    finally:
        QMessageBox.information = orig_info
        QMessageBox.warning = orig_warn


phase_analysis_panel()
phase_flexibility()
print("\nALL UI TESTS PASSED")
app.quit()
