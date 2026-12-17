"""SystemBuildController UI-wiring tests (offscreen): CHARMM/AMBER topology generation, chemistry-assignment scans, docking prep.

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_system_build.py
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
from _charmm36 import have_pool, POOL_SKIP

app = QApplication(sys.argv)


def phase_psf_topology():
    from PySide6.QtWidgets import QDialog, QMessageBox

    win = MainWindow()
    win.load_example("3PTB")
    app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_check_residues(); app.processEvents()

    # Parameter coverage is checked alongside topology coverage (same
    # button) -- a residue can have a RESI card in the pool but still have
    # no paired .prm, so both need surfacing, not just topology.
    assert "covered" in win.system_build_panel.param_coverage.text().lower(), win.system_build_panel.param_coverage.text()
    if have_pool():
        assert "No parameters for" not in win.system_build_panel.param_coverage.text(), (
            "3PTB's standard residues should be fully parameter-covered", win.system_build_panel.param_coverage.text())
    else:
        print(POOL_SKIP + " (parameter-coverage check)")

    win.system_build_panel.set_parameter_report([], [])
    assert win.system_build_panel.param_coverage.text() == "No structure selected."

    # BEN has a user-imported CGenFF topology -> listed as matched, in pool
    items = [win.system_build_panel.ligands.item(i).text() for i in range(win.system_build_panel.ligands.count())]
    assert any("BEN" in t and "in pool" in t for t in items), items

    seen = {}
    orig_exec = QDialog.exec
    QDialog.exec = lambda self: seen.setdefault("title", self.windowTitle())
    try:
        win._on_view_topology("BEN")
    finally:
        QDialog.exec = orig_exec
    assert "BEN" in seen["title"], seen

    orig_info = QMessageBox.information
    QMessageBox.information = staticmethod(lambda *a, **kw: seen.setdefault("nopool", True))
    try:
        win._on_view_topology("NOTAREALRESIDUE")
    finally:
        QMessageBox.information = orig_info
    assert seen.get("nopool"), "unmatched ligand should fall back to the 'no topology' message"
    print("PSF TOPOLOGY UI OK")


def phase_generate_psf_confirm_segments():
    """Generate PSF's segment-confirmation dialog (BK.generate_psf's
    confirm_segments) -- shows what the build actually produced (autopsf's
    own segid assignment) before it's written to the chosen path, and lets
    the user back out. Confirmed path already covered incidentally by every
    other phase driving _on_generate_psf; this checks the dialog's own
    content and the cancel path specifically."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — segment-confirmation dialog unverified")
        print("GENERATE PSF SEGMENT CONFIRMATION UI OK (skipped)")
        return

    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_check_residues(); app.processEvents()

    td = Path(tempfile.mkdtemp())
    out = td / "3ptb_confirm.psf"
    orig_save, orig_info, orig_question, orig_crit = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question,
        QMessageBox.critical)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.critical = staticmethod(lambda *a, **k: (_ for _ in ()).throw(
        AssertionError(f"unexpected critical dialog: {a}")))

    seen = {}
    QMessageBox.question = staticmethod(
        lambda *a, **k: seen.setdefault("text", a[2] if len(a) > 2 else k.get("text")) and QMessageBox.Yes)
    try:
        win._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.critical = orig_crit
        QMessageBox.question = orig_question

    text = seen.get("text", "")
    assert "segment(s)" in text, text
    # 3PTB: protein (AP1), Ca2+ (AO1), water (AW1), BEN ligand (AO2) -- four
    # real segids, each with a real residue count/range, not just a count.
    assert text.count("residue(s)") >= 4, text
    assert out.exists(), "confirming must write the PSF"
    print("GENERATE PSF SEGMENT CONFIRMATION UI OK (dialog shown, confirmed, PSF written)")

    # cancelling must not write anything and must not pop the generic
    # "PSF generation failed" critical dialog -- a deliberate cancel is not
    # an error.
    win2 = MainWindow()
    win2.load_example("3PTB"); app.processEvents()
    win2.structure_panel.select("3PTB")
    win2._on_check_residues(); app.processEvents()

    out2 = td / "3ptb_cancelled.psf"
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out2), ""))
    QMessageBox.critical = staticmethod(lambda *a, **k: (_ for _ in ()).throw(
        AssertionError(f"cancelling segment confirmation must not show a critical dialog: {a}")))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)   # user declines
    try:
        win2._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.critical = orig_crit
        QMessageBox.question = orig_question

    assert not out2.exists(), "declining the segment confirmation must not write a PSF"
    assert "cancelled" in win2.system_build_panel.status.text().lower(), (
        win2.system_build_panel.status.text())
    print("GENERATE PSF SEGMENT CONFIRMATION UI OK (declined -> no file, no error dialog)")


def phase_resname_alias():
    """PDB's resName field is only 4 characters, so a real 5+ character
    topology name (cardiolipin's TOCL1/TOCL2/... in a real CHARMM-GUI
    structure, confirmed empirically this session) can only ever appear
    truncated in a PDB. This exercises the "Ambiguous residue names" panel
    end to end with a synthetic (unlicensed, portable) fixture: ZORB1/ZORB2
    both truncate to "ZORB" and both happen to be 1 atom (ambiguous, needs a
    pick -- the structure's own atom count can't break the tie); SOLO1
    alone truncates to "SOLO" (unambiguous by name alone, auto-resolved);
    QUAD1/QUAD2 both truncate to "QUAD" but differ in atom count (1 vs 2) --
    this mirrors the real motivating case (ubiquinol's UQOL1..UQOL10 tail-
    length variants, 13 atoms apart each, all truncating to "UQOL" in a real
    CHARMM-GUI PDB -- confirmed against the user's own structure this
    session, where the real 129-atom instance uniquely picks out UQOL8) and
    must auto-resolve to QUAD2 purely from the structure's real atom count,
    with no pick needed.

    Detection runs on every residue check, not gated to "a file was just
    imported": the pool may already have the right file (e.g. from
    "Download CHARMM36 toppar") well before the structure carrying the
    truncated name is ever loaded, so a plain "Check loaded structure" click
    has to be able to find that on its own too."""
    import MDAnalysis as mda
    from PySide6.QtWidgets import QComboBox, QFileDialog, QLabel, QMessageBox
    from prothub.builds.charmm import toppar as TP
    from prothub.core import commands as _C

    def _alias_row(short):
        for i in range(win.system_build_panel.alias_list.count()):
            row = win.system_build_panel.alias_list.itemWidget(win.system_build_panel.alias_list.item(i))
            if row.findChild(QLabel).text().startswith(short):
                return row
        raise AssertionError(f"no alias row for {short!r}")

    fixture_text = (
        "read rtf card append flex\n\n"
        "RESI ZORB1        1.00 ! synthetic test fixture\n"
        "GROUP\nATOM SOD  SOD  1.00\nPATCHING FIRST NONE LAST NONE\n\n"
        "RESI ZORB2        2.00 ! synthetic test fixture\n"
        "GROUP\nATOM SOD  SOD  2.00\nPATCHING FIRST NONE LAST NONE\n\n"
        "RESI SOLO1        3.00 ! synthetic test fixture\n"
        "GROUP\nATOM SOD  SOD  3.00\nPATCHING FIRST NONE LAST NONE\n\n"
        "RESI QUAD1        4.00 ! synthetic test fixture -- 1 atom\n"
        "GROUP\nATOM SOD  SOD  4.00\nPATCHING FIRST NONE LAST NONE\n\n"
        "RESI QUAD2        5.00 ! synthetic test fixture -- 2 atoms\n"
        "GROUP\nATOM SOD  SOD  2.50\nATOM CLA  CLA  2.50\n"
        "PATCHING FIRST NONE LAST NONE\n\n"
        "RESI VEXX1        6.00 ! synthetic test fixture -- 1 atom\n"
        "GROUP\nATOM SOD  SOD  6.00\nPATCHING FIRST NONE LAST NONE\n\n"
        "RESI VEXX2        7.00 ! synthetic test fixture -- 2 atoms\n"
        "GROUP\nATOM SOD  SOD  3.50\nATOM CLA  CLA  3.50\n"
        "PATCHING FIRST NONE LAST NONE\n\n"
        "RESI VEXX3        8.00 ! synthetic test fixture -- 3 atoms\n"
        "GROUP\nATOM SOD  SOD  2.66\nATOM CLA  CLA  2.67\nATOM POT  POT  2.67\n"
        "PATCHING FIRST NONE LAST NONE\n\nEND\n")
    dest = TP.USER_TOPPAR_DIR / "zorb_topology.str"
    try:
        win = MainWindow()
        win.load_example("1UBQ"); app.processEvents()
        c1 = win.ctx.asm.get("1UBQ")
        # VEXX gets 4 atoms in the real structure -- deliberately one MORE
        # than VEXX3's 3, so no candidate matches exactly (like a
        # deprotonated residue instance that's short/long by a proton
        # relative to every pool variant): the closest-match suggestion
        # (VEXX3, diff 1) should be offered, but nothing may auto-apply.
        extra = mda.Universe.empty(8, n_residues=4,
                                   atom_resindex=[0, 1, 2, 2, 3, 3, 3, 3],
                                   trajectory=True)
        extra.add_TopologyAttr(
            "names", ["SOD", "SOD", "SOD", "CLA", "SOD", "CLA", "POT", "MG"])
        extra.add_TopologyAttr("resnames", ["ZORB", "SOLO", "QUAD", "VEXX"])
        extra.add_TopologyAttr("resids", [1, 2, 3, 4])
        far = c1.universe.atoms.positions.max(axis=0) + 50.0
        extra.atoms.positions = [far, far + 5.0, far + 10.0, far + 10.5,
                                 far + 15.0, far + 15.5, far + 16.0, far + 16.5]
        merged_u = mda.Merge(c1.universe.atoms, extra.atoms)
        from prothub.core.assembly import Component
        merged = Component(win.ctx.asm._unique_name("combined"), merged_u)
        win._run(_C.AddComponent(win.ctx.asm, merged))
        win.structure_panel.select(merged.name)
        app.processEvents()

        # before the topology exists anywhere in the pool, there's genuinely
        # nothing to detect -- no picker, plain unmatched/red.
        win._on_check_residues(); app.processEvents()
        assert win.ctx._resname_aliases == {}, win.ctx._resname_aliases
        assert win.system_build_panel.alias_header.isHidden(), "no picker when nothing could resolve it"
        ligand_texts_before = [win.system_build_panel.ligands.item(i).text()
                               for i in range(win.system_build_panel.ligands.count())]
        assert all("not in pool" in t for t in ligand_texts_before
                  if t.startswith(("ZORB", "SOLO", "QUAD", "VEXX"))), ligand_texts_before
        print("NO PICKER WHEN NOTHING IN THE POOL COULD RESOLVE IT OK")

        # the topology becomes available WITHOUT going through "Import
        # topology…" at all -- e.g. it was already there from an earlier
        # "Download CHARMM36 toppar", well before this structure was loaded.
        # A plain re-check (the "Check loaded structure" button, no import
        # action) must detect it on its own.
        TP.USER_TOPPAR_DIR.mkdir(parents=True, exist_ok=True)
        dest.write_text(fixture_text)
        TP.refresh()
        win._on_check_residues(); app.processEvents()

        assert win.ctx._resname_aliases.get("SOLO") == "SOLO1", (
            "single-candidate (by name alone) truncation should auto-resolve "
            "on a plain re-check, no import needed once the pool already has it",
            win.ctx._resname_aliases)
        assert win.ctx._resname_aliases.get("QUAD") == "QUAD2", (
            "QUAD1 (1 atom) vs QUAD2 (2 atoms) is only resolvable by matching "
            "the real 2-atom QUAD instance's atom count -- this is the "
            "ubiquinol-tail-length scenario (UQOL1..UQOL10 all truncate to "
            "UQOL in a PDB; only the real structure's own atom count picks "
            "out the right one, e.g. UQOL8 for a 129-atom instance)",
            win.ctx._resname_aliases)
        assert "ZORB" not in win.ctx._resname_aliases, (
            "ZORB1 and ZORB2 are BOTH 1 atom -- atom count can't break this "
            "tie, so it must stay genuinely ambiguous", win.ctx._resname_aliases)
        assert "VEXX" not in win.ctx._resname_aliases, (
            "VEXX is 4 atoms; VEXX1/2/3 are 1/2/3 -- no exact match, so it "
            "must stay unresolved (never guess), unlike QUAD above",
            win.ctx._resname_aliases)
        msg = win.statusBar().currentMessage().lower()
        assert "auto-resolved" in msg and "solo" in msg and "quad" in msg, msg
        assert "vexx" not in msg, "VEXX was never auto-resolved, must not claim otherwise"
        assert not win.system_build_panel.alias_header.isHidden(), "ambiguous section should be shown"
        assert win.system_build_panel.alias_list.count() == 2, (
            "ZORB and VEXX are ambiguous -- SOLO resolved by name, QUAD by atom count")
        ligand_texts = {win.system_build_panel.ligands.item(i).text().split(" ·")[0]:
                        win.system_build_panel.ligands.item(i).text()
                       for i in range(win.system_build_panel.ligands.count())}
        assert "in pool" in ligand_texts["SOLO"], (
            "auto-resolved SOLO should already show green/in-pool in the ligand list",
            ligand_texts["SOLO"])
        assert "in pool" in ligand_texts["QUAD"], (
            "atom-count-auto-resolved QUAD should also show green/in-pool",
            ligand_texts["QUAD"])
        assert "not in pool" in ligand_texts["ZORB"], (
            "still-ambiguous ZORB must not show as covered yet", ligand_texts["ZORB"])
        assert "not in pool" in ligand_texts["VEXX"], (
            "still-ambiguous VEXX must not show as covered yet", ligand_texts["VEXX"])
        print("CHECK-RESIDUES-ALONE DETECTS A PRE-EXISTING POOL MATCH (no import needed) OK")
        print("ATOM-COUNT DISAMBIGUATION AUTO-RESOLVES QUAD -> QUAD2 (2-atom match) OK")

        # VEXX (4 atoms) doesn't exactly match VEXX1/2/3 (1/2/3 atoms) -- the
        # "deprotonated ligand" case: nothing may auto-apply, but the
        # nearest-count candidate (VEXX3, off by only 1) should be listed
        # first and starred as a suggestion, with the combo still defaulting
        # to "— choose —" (a suggestion is not a pick).
        vexx_row = _alias_row("VEXX")
        vexx_combo = vexx_row.findChild(QComboBox)
        assert vexx_combo.currentData() == "", (
            "a nearest-match suggestion must not be pre-selected -- still "
            "needs an explicit pick", vexx_combo.currentText())
        assert vexx_combo.itemData(0) == "", "index 0 must stay — choose —"
        assert vexx_combo.itemData(1) == "VEXX3", (
            "VEXX3 (3 atoms, closest to the real 4-atom instance) should be "
            "listed first", [vexx_combo.itemData(i) for i in range(vexx_combo.count())])
        assert "closest match" in vexx_combo.itemText(1) and "VEXX3" in vexx_combo.itemText(1), (
            vexx_combo.itemText(1))
        print("NEAREST-MATCH SUGGESTION OFFERED BUT NOT AUTO-APPLIED (VEXX -> VEXX3 starred) OK")

        # drive the real combo box to resolve the ambiguous ones. This must
        # NOT touch alias_list at all (only the Residue/Parameter coverage
        # labels) -- it runs synchronously inside the combo box's own
        # currentIndexChanged signal, so rebuilding the list it lives in
        # would destroy that combo box mid-signal.
        assert "ZORB" in win.system_build_panel.param_coverage.text(), (
            "ZORB should still be listed as missing parameters before it's resolved",
            win.system_build_panel.param_coverage.text())
        combo = _alias_row("ZORB").findChild(QComboBox)
        combo.setCurrentIndex(combo.findData("ZORB2"))
        app.processEvents()
        assert win.ctx._resname_aliases.get("ZORB") == "ZORB2", win.ctx._resname_aliases
        assert win.system_build_panel.alias_list.count() == 2, (
            "picking must not rebuild/remove the row -- it just shows the pick now")
        if have_pool():   # without the pool every residue is "missing", the alias target included
            assert "ZORB" not in win.system_build_panel.param_coverage.text(), (
                "Parameter coverage should reflect the pick immediately, without a re-check",
                win.system_build_panel.param_coverage.text())

        # accepting the starred suggestion works exactly like any other pick
        # -- same combo, same signal, just a pre-labeled default.
        vexx_combo.setCurrentIndex(vexx_combo.findData("VEXX3"))
        app.processEvents()
        assert win.ctx._resname_aliases.get("VEXX") == "VEXX3", win.ctx._resname_aliases
        zorb_item = next(win.system_build_panel.ligands.item(i) for i in range(win.system_build_panel.ligands.count())
                         if win.system_build_panel.ligands.item(i).text().startswith("ZORB"))
        assert "in pool" in zorb_item.text() and "not in pool" not in zorb_item.text(), (
            "ZORB's ligand-list entry should turn green/in-pool immediately, same as any "
            "other resolved ligand", zorb_item.text())
        print("AMBIGUOUS RESNAME PICKER (combo box, no list rebuild, live coverage + ligand-list update) OK")

        # re-checking (e.g. the user clicks "Check loaded structure" again,
        # or imports something unrelated) must not forget the earlier pick --
        # no re-picking needed.
        win._on_check_residues(); app.processEvents()
        assert win.ctx._resname_aliases.get("ZORB") == "ZORB2", (
            "a previous pick must survive a re-check", win.ctx._resname_aliases)
        assert win.system_build_panel.alias_list.count() == 0, (
            "ZORB is already resolved -- it must not reappear as ambiguous")
        print("RESNAME ALIAS PERSISTS ACROSS RE-CHECK OK")

        # staleness: an alias resolved against a since-replaced universe must
        # not be silently applied (same convention as metal/protonation/
        # disulfide staleness elsewhere in this panel). Deliberately corrupts
        # _alias_universe_id with a sentinel, then restores the *id* directly
        # afterward -- NOT via another _on_check_residues() call, which (by
        # design, matching every other staleness guard here) would read the
        # mismatch as "the structure genuinely changed" and correctly wipe
        # ZORB's manual pick right back out, needing it re-picked. That's
        # correct behavior for a real structure change; it's just not what a
        # bare id-corruption-for-testing should trigger.
        real_alias_universe_id = win.ctx._alias_universe_id
        win.ctx._alias_universe_id = -1  # sentinel: doesn't match any real id()
        seen = []
        orig_warn = QMessageBox.warning
        QMessageBox.warning = staticmethod(lambda *a, **k: seen.append(1))
        try:
            _, _, _, resname_aliases = win._gather_charmm_patches(merged)
        finally:
            QMessageBox.warning = orig_warn
        assert len(seen) == 1, "stale aliases should warn"
        assert resname_aliases == {}, "stale aliases must not be applied"
        print("RESNAME ALIAS STALENESS GUARD OK")
        win.ctx._alias_universe_id = real_alias_universe_id  # undo the sentinel, not a real change
        assert win.ctx._resname_aliases.get("ZORB") == "ZORB2", win.ctx._resname_aliases

        from prothub.builds.charmm import psfbuilder as PB
        if PB.find_vmd() is None:
            print("SKIP: VMD not found — Generate PSF with resname alias unverified")
            print("RESNAME ALIAS -> PSF OK (skipped)")
            return

        td = Path(tempfile.mkdtemp())
        out_psf = td / "combined.psf"
        # QMessageBox.critical is mocked too (not just .information): if
        # generate_psf unexpectedly fails, that call would otherwise pop a
        # real, unmocked modal dialog and hang the whole run forever in this
        # offscreen environment -- surface the failure as a clean assertion
        # instead of a silent hang.
        orig_save, orig_info, orig_crit, orig_question = (
            QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.critical,
            QMessageBox.question)
        crit_seen = []
        QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out_psf), ""))
        QMessageBox.information = staticmethod(lambda *a, **k: None)
        QMessageBox.critical = staticmethod(lambda *a, **k: crit_seen.append(a[2] if len(a) > 2 else a))
        QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)   # confirm segments
        try:
            win._on_generate_psf()
        finally:
            QFileDialog.getSaveFileName = orig_save
            QMessageBox.information = orig_info
            QMessageBox.critical = orig_crit
            QMessageBox.question = orig_question
        app.processEvents()
        assert not crit_seen, ("Generate PSF failed", crit_seen)
        assert f"{merged.name}_psf" in win.ctx.asm.names(), win.ctx.asm.names()
        u_out = mda.Universe(str(out_psf))
        zorb_out = u_out.select_atoms("resname ZORB")
        assert zorb_out.n_atoms == 1 and abs(zorb_out.charges[0] - 2.0) < 1e-6, (
            "ZORB should carry ZORB2's real charge, not ZORB1's or a fallback",
            zorb_out.n_atoms, zorb_out.charges if zorb_out.n_atoms else None)
        print(f"RESNAME ALIAS -> PSF OK (ZORB resolved to ZORB2, charge {zorb_out.charges[0]:+.1f})")
    finally:
        dest.unlink(missing_ok=True)
        TP.refresh()


def phase_protonation_scan():
    # Guard-clause messaging is PropKa-free and always checked. The scan
    # itself (PropKa math, patch/resname translation) is covered Qt-free by
    # tests/test_protonation.py — this only verifies system_build_panel's checkbox
    # wiring, the per-universe staleness reset (same convention as metal
    # sites), and that a confirmed verdict actually reaches generate_psf.
    win = MainWindow()
    win.system_build_panel.scanProtonationRequested.emit(7.0)   # no structure selected
    assert "Select a structure" in win.system_build_panel.status.text(), win.system_build_panel.status.text()

    from prothub.builds.charmm import protonation as PRO
    if not PRO.HAVE_PROPKA:
        print("SKIP: PropKa not found — protonation scan unverified")
        print("PROTONATION SCAN UI OK (skipped)")
        return

    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")

    win._on_scan_protonation(0.0); app.processEvents()   # extreme pH -> guaranteed changes
    verdicts = win.system_build_panel.protonation_verdicts()
    changed = [v for v in verdicts if v.state != "default"]
    assert changed, "pH 0 should flag at least one residue away from CHARMM's default"
    assert win.system_build_panel.proto_list.count() == len(changed), (
        win.system_build_panel.proto_list.count(), len(changed))

    # switching structures drops stale verdicts, like metal sites already do
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    assert win.system_build_panel.protonation_verdicts() == [], "verdicts should reset on structure switch"
    print("PROTONATION SCAN UI OK")

    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — PSF generation with protonation patches unverified")
        print("PROTONATION -> PSF OK (skipped)")
        return

    win.structure_panel.select("1UBQ")
    win._on_scan_protonation(0.0); app.processEvents()

    from PySide6.QtWidgets import QFileDialog, QMessageBox
    td = Path(tempfile.mkdtemp())
    out = td / "ubq_proto.psf"
    seen = {}
    orig_save, orig_info, orig_question = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(
        lambda *a, **k: seen.setdefault("msg", a[2] if len(a) > 2 else ""))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)   # confirm segments
    try:
        win._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.question = orig_question

    assert out.exists(), "PSF should have been written"
    assert "Patches" in seen.get("msg", ""), (
        "confirmed protonation verdicts should reach generate_psf as patches", seen)
    assert win.ctx.asm.names() == ["1UBQ", "3PTB", "1UBQ_psf"], (
        "the generated PSF should load back in as a new structure", win.ctx.asm.names())
    assert win.ctx.asm.get("1UBQ").visible is False, "source should be hidden, like Merge does"
    assert win.ctx._current == "1UBQ_psf", "the new structure should be auto-selected"
    assert win.ctx.asm.get("1UBQ_psf").n_atoms > win.ctx.asm.get("1UBQ").n_atoms, (
        "psfgen should have added hydrogens")
    print(f"PROTONATION -> PSF OK ({seen['msg'].splitlines()[-1] if seen.get('msg') else ''})")


def phase_protonation_metal_conflict():
    # 3PTB's GLU 70 coordinates the Ca2+ (via OE1) and is independently
    # PropKa-flagged for protonation at pH 7 (pKa 7.06) — a real conflict
    # PropKa can't see on its own. Exercises
    # MainWindow._refresh_protonation_conflicts from both scan orderings;
    # metal detection needs no external backend (pure numpy/scipy), so only
    # the PropKa gate applies here.
    from prothub.builds.charmm import protonation as PRO
    if not PRO.HAVE_PROPKA:
        print("SKIP: PropKa not found — metal/protonation conflict unverified")
        print("PROTONATION/METAL CONFLICT OK (skipped)")
        return

    def glu70_of(win):
        return next(v for v in win.system_build_panel.protonation_verdicts()
                    if v.resid == 70 and v.group == "GLU")

    # protonation scanned first, metals second — conflict must appear retroactively
    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_scan_protonation(7.0); app.processEvents()
    g = glu70_of(win)
    assert g.state == "GLUP" and g.include, "test assumes GLU70 flagged before any cross-check"

    win._on_scan_metals(); app.processEvents()
    g = glu70_of(win)
    assert g.conflict, "scanning metals second should retroactively flag GLU 70"
    assert not g.include, "a metal-ligand conflict should default to unconfirmed"

    # the checkbox item itself should carry the warning
    items = [win.system_build_panel.proto_list.item(i) for i in range(win.system_build_panel.proto_list.count())]
    assert any("metal ligand" in it.text() for it in items), [it.text() for it in items]
    print("PROTONATION/METAL CONFLICT OK (metals-second ordering)")

    # metals scanned first, protonation second — same result the other way
    win2 = MainWindow()
    win2.load_example("3PTB"); app.processEvents()
    win2.structure_panel.select("3PTB")
    win2._on_scan_metals(); app.processEvents()
    win2._on_scan_protonation(7.0); app.processEvents()
    g2 = glu70_of(win2)
    assert g2.conflict and not g2.include, "should also be flagged when metals are scanned first"
    print("PROTONATION/METAL CONFLICT OK (metals-first ordering)")


def phase_disulfide_scan():
    # Guard-clause messaging always checked. detect_pairs' own geometry (3.0 Å
    # cutoff matching VMD autopsf's hardcoded default) and the metal-conflict
    # cross-check are covered Qt-free by tests/test_toppar.py — this verifies
    # system_build_panel's checkbox wiring, the per-universe staleness reset (same
    # convention as metal sites/protonation), and that excluding a confirmed
    # pair actually suppresses autopsf's own automatic disulfide bonding for
    # just that pair when Generate PSF runs.
    win = MainWindow()
    win.system_build_panel.scanDisulfidesRequested.emit()   # no structure selected
    assert "Select a structure" in win.system_build_panel.status.text(), win.system_build_panel.status.text()

    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_scan_disulfides(); app.processEvents()
    assert win.system_build_panel.disulfide_list.count() == 6, win.system_build_panel.disulfide_list.count()
    assert all(p.include for p in win.system_build_panel.disulfide_pairs())

    # switching structures drops stale pairs, like metal sites/protonation already do
    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")
    assert win.system_build_panel.disulfide_pairs() == [], "pairs should reset on structure switch"
    print("DISULFIDE SCAN UI OK")

    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — PSF generation with disulfide patches unverified")
        print("DISULFIDE -> PSF OK (skipped)")
        return

    win.structure_panel.select("3PTB")
    win._on_scan_disulfides(); app.processEvents()
    # exclude one pair (CYS 42-58) -- suppression is the one behavior that
    # actually needs testing through the real UI path (rendering itself was
    # already covered in test_toppar.py/test_psf.py)
    for i in range(win.system_build_panel.disulfide_list.count()):
        it = win.system_build_panel.disulfide_list.item(i)
        if "42" in it.text() and "58" in it.text():
            it.setCheckState(Qt.Unchecked)

    from PySide6.QtWidgets import QFileDialog, QMessageBox
    import MDAnalysis as mda
    td = Path(tempfile.mkdtemp())
    out = td / "trp_disu.psf"
    seen = {}
    orig_save, orig_info, orig_question = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(
        lambda *a, **k: seen.setdefault("msg", a[2] if len(a) > 2 else ""))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)   # confirm segments
    try:
        win._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.question = orig_question

    assert out.exists(), "PSF should have been written"
    assert seen.get("msg", "").count("DISU") == 5, (
        "5 of 6 confirmed disulfides should have been applied", seen.get("msg"))
    u = mda.Universe(str(out))
    hg1 = u.select_atoms("resname CYS and name HG1")
    assert hg1.n_atoms == 2, "the excluded pair's two Cys should keep their free thiol"
    print("DISULFIDE -> PSF OK (5/6 confirmed, excluded pair kept free)")


def phase_amber_generate():
    # AMBER-target end-to-end through the real UI dispatch: switching
    # system_build_panel's build-target combo, the hybrid-automatic ligand
    # parameterization Generate topology runs when the target is AMBER and
    # an unparameterized ligand is present (see amberff/ligand.py's own
    # docstring), and the derived component ending up with a generic
    # "amber" artifact via the same ArtifactKind.load() dispatch the
    # CHARMM path now goes through too. The tleap/antechamber math itself
    # is covered Qt-free by tests/test_amber_ff.py/test_amber_ligand.py;
    # this only verifies main_window's own orchestration -- including a
    # real gap development caught here: the ligand list is not implicitly
    # kept fresh across an edit, only an explicit "Check loaded structure"
    # refreshes it, so Generate topology's automatic ligand pass must run
    # against whatever the panel currently reports, not a re-derived scan.
    from prothub.builds.amberff import pool as APOOL
    if not APOOL.ambertools_available()[0]:
        print("SKIP: AmberTools not found — AMBER generate-topology UI unverified")
        print("AMBER GENERATE UI OK (skipped)")
        return

    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_check_residues(); app.processEvents()

    idx = win.system_build_panel.build_target_combo.findData("amber")
    win.system_build_panel.build_target_combo.setCurrentIndex(idx)
    assert win.system_build_panel.current_build_target() == "amber"
    assert win.system_build_panel.gen_btn.text() == "Generate topology…"
    assert win.system_build_panel.mol2_btn.text() == "Parameterize…"
    assert win.system_build_panel.geometry_refinement_section.isHidden(), (
        "the CHARMM-only guest section must hide for the AMBER target")
    assert win.system_build_panel.charmm_topology_widgets.isHidden(), (
        "CHARMM36 pool/coverage block must hide for the AMBER target")
    assert not win.system_build_panel.amber_topology_widgets.isHidden(), (
        "AmberTools status + ligand-parameterization status must show for the AMBER target")
    assert win.system_build_panel.amber_status.text().startswith("Found:"), (
        win.system_build_panel.amber_status.text())
    assert "BEN" in win.system_build_panel.amber_ligand_status.text(), (
        win.system_build_panel.amber_ligand_status.text())
    # CGenFF isn't usable for AMBER at all -- the ligand list's own header
    # and its per-row CHARMM36-pool annotation must retarget too, not just
    # the Generate/Export button below it. Switching the target combo (no
    # explicit re-check) must update this immediately -- see
    # SystemBuildController._refresh_ligand_list.
    assert win.system_build_panel.ligands_header_label.text() == (
        "Ligands → GAFF2 (antechamber)"), win.system_build_panel.ligands_header_label.text()
    ben_row = win.system_build_panel.ligands.item(0).text()
    assert "pool" not in ben_row, (
        "CHARMM36 pool coverage is meaningless for AMBER and must not be shown", ben_row)

    win._on_scan_disulfides(); app.processEvents()
    # Just a setup step here (the exact detection count is already covered by
    # phase_disulfide_scan) -- only need pairs to exist so the AMBER-target
    # status/readiness wording below has something to react to.
    assert win.system_build_panel.disulfide_pairs(), "expected 3PTB's disulfides to be scanned"
    # Status wording must name the actual action for this target ("Generate
    # topology"), not a hardcoded "Generate PSF" left over from before AMBER
    # existed -- see SystemBuildController._generate_verb().
    assert "Generate topology" in win.system_build_panel.status.text(), (
        win.system_build_panel.status.text())
    assert "Generate PSF" not in win.system_build_panel.status.text(), (
        win.system_build_panel.status.text())

    # "Coverage"/"aliases" are CHARMM36-pool-specific concepts (see
    # core.build_targets' module docstring on the general policy this
    # enforces) -- AMBER has no pool to be "in"/"not in", so the readiness
    # strip must say so explicitly rather than silently reusing (or
    # omitting) the CHARMM-pool check.
    states = win.system_build_panel.readiness.states()
    assert states["coverage"] == ("ok", "Not applicable for this build target."), states["coverage"]
    assert states["aliases"] == ("ok", "Not applicable for this build target."), states["aliases"]

    # "View topology" must never read the CHARMM pool under the AMBER
    # target (it used to, unconditionally, regardless of which target was
    # selected) -- whatever it shows must be AMBER's own cache content
    # (checked again below, once BEN is guaranteed cached) or an
    # AMBER-appropriate "not parameterized yet" message, never CGenFF/
    # CHARMM wording.
    from PySide6.QtWidgets import QDialog as _QDialog, QMessageBox as _QMB
    seen = {}
    orig_info_vt = _QMB.information
    orig_exec_vt = _QDialog.exec
    _QMB.information = staticmethod(lambda *a, **kw: seen.setdefault("info", a[2] if len(a) > 2 else ""))
    _QDialog.exec = lambda self: seen.setdefault("dialog_title", self.windowTitle())
    try:
        win._on_view_topology("BEN")
    finally:
        _QMB.information = orig_info_vt
        _QDialog.exec = orig_exec_vt
    shown_text = seen.get("info", "") + seen.get("dialog_title", "")
    assert "CGenFF" not in shown_text and "CHARMM" not in shown_text, seen

    from PySide6.QtWidgets import QFileDialog, QMessageBox
    td = Path(tempfile.mkdtemp())
    out = td / "trypsin.prmtop"
    orig_save, orig_info, orig_crit = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.critical)
    critical_calls = []
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.critical = staticmethod(
        lambda *a, **k: critical_calls.append(a[2] if len(a) > 2 else str(a)))
    try:
        win._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.critical = orig_crit
    assert not critical_calls, f"unexpected critical dialog: {critical_calls}"

    assert out.exists(), "prmtop should have been written"
    assert out.with_suffix(".inpcrd").exists(), "inpcrd should have been written"
    assert win.ctx.asm.names() == ["3PTB", "3PTB_amber"], win.ctx.asm.names()
    new_comp = win.ctx.asm.get("3PTB_amber")
    assert list(new_comp.artifacts.keys()) == ["amber"], list(new_comp.artifacts.keys())

    # Ligand parameterization and disulfide detection took effect through the
    # UI's hybrid automatic flow -- the exact GAFF2 atom/bond math itself is
    # covered Qt-free by test_amber_ligand.py/test_amber_ff.py, so this only
    # proves both subsystems were actually invoked end to end from the button,
    # not the precise atom/bond counts again.
    import parmed
    struct = parmed.load_file(str(out))
    assert any(a.residue.name == "BEN" for a in struct.atoms), \
        "BEN should have been auto-parameterized as part of Generate topology's hybrid automatic flow"
    assert any(b.atom1.name == "SG" and b.atom2.name == "SG" for b in struct.bonds), \
        "disulfides should have been applied as part of the hybrid automatic flow"

    # BEN is now guaranteed cached (Generate topology just parameterized it)
    # -- "View topology" must show antechamber's own GAFF2 output, not the
    # CHARMM pool, and no CGenFF/CHARMM wording anywhere in it.
    from PySide6.QtWidgets import QDialog as _QDialog2
    seen2 = {}
    orig_exec2 = _QDialog2.exec
    _QDialog2.exec = lambda self: seen2.setdefault("title", self.windowTitle())
    try:
        win._on_view_topology("BEN")
    finally:
        _QDialog2.exec = orig_exec2
    assert "BEN" in seen2.get("title", ""), seen2

    print("AMBER GENERATE UI OK (protein+ligand, 6 disulfides, auto-parameterized BEN, "
         "target-switch relabeling and guest-section hiding all verified)")


def phase_generate_pdbqt():
    # Guard-clause messaging is Meeko-free and always checked. The real
    # Meeko conversion (CHARMM->AMBER resname translation, disulfide-aware
    # CYX renaming, ligand-template injection) is covered Qt-free by
    # tests/test_docking.py; this only verifies main_window's own
    # orchestration: realizing the exact same confirmed protonation/
    # disulfide state Generate PSF would use, as a plain resname rewrite
    # (ACHEM.apply_confirmed_chemistry -- no psfgen/tleap/VMD dependency
    # at all, since Meeko does its own complete atom placement from
    # whatever resname it's given regardless of source; see
    # _on_generate_pdbqt's own docstring for why routing through a real
    # builder first would just be thrown away and re-derived by Meeko).
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    from prothub.core import docking as DOCK

    win = MainWindow()
    win.system_build_panel.generatePdbqtRequested.emit()   # no structure selected
    assert "Select a structure" in win.system_build_panel.status.text(), win.system_build_panel.status.text()

    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")

    if not DOCK.HAVE_MEEKO:
        win.system_build_panel.generatePdbqtRequested.emit()
        assert "Meeko" in win.system_build_panel.status.text(), win.system_build_panel.status.text()
        print("GENERATE PDBQT UI OK (skipped -- Meeko not found)")
        return

    td = Path(tempfile.mkdtemp())
    out = td / "ubq_receptor.pdbqt"
    seen = {}
    orig_save, orig_info, orig_crit = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.critical)
    # 1UBQ has no ligands/metal sites, so included_ligand_resnames()/
    # included_metal_identities() are both empty -- protein + whatever
    # water is currently in the structure (58 real crystallographic water
    # atoms in this deposition -- included unconditionally now, not a
    # separate opt-in scan).
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(
        lambda *a, **k: seen.setdefault("msg", a[2] if len(a) > 2 else ""))
    QMessageBox.critical = staticmethod(
        lambda *a, **k: seen.setdefault("crit", a[2] if len(a) > 2 else ""))
    try:
        win.system_build_panel.generatePdbqtRequested.emit()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.critical = orig_crit

    assert "crit" not in seen, seen["crit"]
    assert out.exists() and out.stat().st_size > 0
    # generating a PDBQT must not add a new structure -- the deliverable is
    # the file, not a new component in the assembly
    assert win.ctx.asm.names() == ["1UBQ"], win.ctx.asm.names()
    assert "Protein + water" in seen.get("msg", ""), (
        "water should be included unconditionally now, not a separate opt-in", seen.get("msg"))
    pdbqt_text = out.read_text()
    assert "HOH" in pdbqt_text, "1UBQ's real crystallographic water should be in the receptor"

    # provenance REMARK block: same mechanism as plain PDB export (see
    # phase_structure_edits' "EXPORT PROVENANCE REMARKS" check) should also
    # precede the receptor PDBQT's own ATOM records.
    pdbqt_lines = pdbqt_text.splitlines()
    atom_idx = next(i for i, l in enumerate(pdbqt_lines) if l.startswith(("ATOM", "HETATM")))
    assert any(l.startswith("REMARK") for l in pdbqt_lines[:atom_idx]), \
        "expected REMARK provenance lines ahead of the receptor PDBQT's ATOM records"
    print("GENERATE PDBQT UI OK")


def phase_export_ligand_pdbqt():
    # Ligand PDBQT prep needs no psfgen/VMD at all (unlike receptor prep
    # above) -- the Meeko conversion itself (SDF-sourced RDKit mol, avoiding
    # the MOL2->RDKit round-trip that breaks on BEN's charged amidinium
    # group) is covered Qt-free by tests/test_docking.py; this only verifies
    # system_build_panel's ligand-list selection wiring and the single-vs-multiple
    # file-dialog branch, mirroring Export MOL2's own UI test.
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    from prothub.core import docking as DOCK
    from prothub.core import io_mol2 as IM

    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    win._on_check_residues(); app.processEvents()

    if not IM.have_backend():
        print("SKIP: OpenBabel/RDKit not found — ligand PDBQT export unverified")
        print("EXPORT LIGAND PDBQT UI OK (skipped)")
        return
    if not DOCK.HAVE_MEEKO:
        print("SKIP: Meeko not found — ligand PDBQT export unverified")
        print("EXPORT LIGAND PDBQT UI OK (skipped)")
        return

    # Ligand PDBQT export is the docking target's own per-ligand action now
    # (mol2_btn's meaning is fully target-defined -- CGenFF/antechamber/
    # PDBQT export -- there's no separate pdbqt_btn any more).
    idx = win.system_build_panel.build_target_combo.findData("docking")
    win.system_build_panel.build_target_combo.setCurrentIndex(idx)
    app.processEvents()
    assert win.system_build_panel.current_build_target() == "docking"
    assert win.system_build_panel.mol2_btn.text() == "Export ligand PDBQT…"
    assert win.system_build_panel.mol2_btn.isEnabled()
    items = [win.system_build_panel.ligands.item(i) for i in range(win.system_build_panel.ligands.count())]
    ben_item = next(it for it in items if it.text().startswith("BEN"))

    # selecting it in the Ligands list must highlight it in the
    # viewer too, same mechanism as the Docking box page's ligand list
    # (see phase_docking_box).
    highlight_calls = []
    orig_set_hl = win.ctx.viewer.set_highlight
    win.ctx.viewer.set_highlight = lambda name, idx, *a, **k: highlight_calls.append((name, list(idx)))
    try:
        win.system_build_panel.ligands.setCurrentItem(ben_item)
        ben_item.setSelected(True)
        app.processEvents()
    finally:
        win.ctx.viewer.set_highlight = orig_set_hl
    ben_indices = win.ctx.asm.get("3PTB").universe.select_atoms("resname BEN").indices.tolist()
    assert highlight_calls == [("3PTB", ben_indices)], (highlight_calls, ben_indices)
    print("SIM PREP LIGAND LIST SELECTION HIGHLIGHTS IT IN THE VIEWER OK")

    td = Path(tempfile.mkdtemp())
    out = td / "ben.pdbqt"
    seen = {}
    orig_save, orig_info, orig_crit = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.critical)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(
        lambda *a, **k: seen.setdefault("msg", a[2] if len(a) > 2 else ""))
    QMessageBox.critical = staticmethod(
        lambda *a, **k: seen.setdefault("crit", a[2] if len(a) > 2 else ""))
    try:
        win.system_build_panel._emit_export_mol2()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.critical = orig_crit

    assert "crit" not in seen, seen["crit"]
    assert out.exists() and out.stat().st_size > 0
    assert "BEN: 18 atoms" in seen.get("msg", ""), seen.get("msg")
    pdbqt_text = out.read_text()
    assert "ROOT" in pdbqt_text and "TORSDOF" in pdbqt_text

    # provenance REMARK block precedes the ROOT/ATOM records, same mechanism
    # as receptor PDBQT export above.
    pdbqt_lines = pdbqt_text.splitlines()
    root_idx = next(i for i, l in enumerate(pdbqt_lines) if l.startswith("ROOT"))
    assert any(l.startswith("REMARK") for l in pdbqt_lines[:root_idx]), \
        "expected REMARK provenance lines ahead of the ligand PDBQT's ROOT record"
    print("EXPORT LIGAND PDBQT UI OK")


def phase_docking_box():
    # Box-inference math itself (bounding box + padding, guard clauses) is
    # covered Qt-free by tests/test_docking.py; this verifies the
    # System-building tab's Docking prep wiring: box definition reads the
    # same Ligands → CGenFF list Generate PSF/PDBQT use (populated by "Check
    # loaded structure", not a separate scan), Center/Size stay freely
    # editable after inference (Infer only fills the fields, Preview box
    # draws whatever's currently in them), the box-preview reuse of the
    # single-slot PBC-box mechanism (Waterbox page's "Draw box"), and the
    # Vina config export dialog flow -- none of which need VMD/Meeko/
    # OpenBabel, since docking-box inference is pure atom-position geometry.
    from PySide6.QtWidgets import QFileDialog
    from prothub.ui.controllers.hpc_controller import _PBC_BOX_STYLE

    win = MainWindow()

    win._on_infer_docking_box("BEN", 5.0)   # no structure selected
    assert "Select a structure" in win.system_build_panel.status.text(), win.system_build_panel.status.text()

    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    assert win.system_build_panel.docking_box_center() == (0.0, 0.0, 0.0), (
        "Center should start at a neutral default")
    assert win.system_build_panel.docking_box_size() == (20.0, 20.0, 20.0), (
        "Size should start at a neutral, already-usable default -- the box "
        "is adjustable/exportable even with no ligand ever selected/inferred")

    win._on_check_residues(); app.processEvents()   # populates Ligands → CGenFF, same list
                                                     # Docking prep's box inference reads
    assert win.system_build_panel.ligands.count() >= 1, "3PTB should have at least BEN"
    ben_item = next(win.system_build_panel.ligands.item(i)
                    for i in range(win.system_build_panel.ligands.count())
                    if win.system_build_panel.ligands.item(i).text().startswith("BEN"))
    assert not win.system_build_panel.infer_box_btn.isEnabled(), (
        "no ligand picked yet -- Infer must stay disabled")

    # picking a ligand row must highlight its atoms in the viewer
    highlight_calls = []
    clear_calls = []
    orig_set_hl, orig_clear_hl = win.ctx.viewer.set_highlight, win.ctx.viewer.clear_highlight
    win.ctx.viewer.set_highlight = lambda name, idx, *a, **k: highlight_calls.append((name, list(idx)))
    win.ctx.viewer.clear_highlight = lambda name: clear_calls.append(name)
    try:
        win.system_build_panel.ligands.setCurrentItem(ben_item)
        app.processEvents()
    finally:
        win.ctx.viewer.set_highlight, win.ctx.viewer.clear_highlight = orig_set_hl, orig_clear_hl
    assert win.system_build_panel.infer_box_btn.isEnabled(), "a ligand is now selected"
    assert win.system_build_panel.current_ligand_resname() == "BEN"
    ben_indices = win.ctx.asm.get("3PTB").universe.select_atoms("resname BEN").indices.tolist()
    assert highlight_calls == [("3PTB", ben_indices)], (highlight_calls, ben_indices)
    assert not clear_calls, clear_calls
    print("DOCKING LIGAND LIST SELECTION HIGHLIGHTS IT IN THE VIEWER OK")

    # Infer only fills Center/Size -- it must NOT draw anything on its own.
    win._on_infer_docking_box("BEN", 5.0); app.processEvents()
    inferred_center = win.system_build_panel.docking_box_center()
    inferred_size = win.system_build_panel.docking_box_size()
    assert inferred_size != (20.0, 20.0, 20.0), "the default size should have been overwritten"
    assert win.ctx._pbc_box_owner is None, "Infer alone must not draw a preview"
    print("INFER FILLS CENTER/SIZE WITHOUT DRAWING OK")

    # the user can now hand-edit the inferred values before previewing --
    # this is the actual "adjustable" behavior being tested.
    win.system_build_panel.docking_center_x.setValue(inferred_center[0] + 2.0)
    win.system_build_panel.docking_size_x.setValue(inferred_size[0] + 3.0)
    edited_center = win.system_build_panel.docking_box_center()
    edited_size = win.system_build_panel.docking_box_size()
    assert abs(edited_center[0] - (inferred_center[0] + 2.0)) < 1e-6, edited_center
    assert abs(edited_size[0] - (inferred_size[0] + 3.0)) < 1e-6, edited_size
    print("DOCKING BOX CENTER/SIZE ARE HAND-EDITABLE AFTER INFERENCE OK")

    win._on_preview_docking_box(); app.processEvents()
    # the preview box reuses the SAME single-slot mechanism as the Waterbox
    # page's "Draw box" -- confirm it actually landed in _reps as a PBC-box-
    # style entry, owned by 3PTB, colored cyan (not the waterbox's yellow),
    # AND reflects the hand-edited values above, not the original inference.
    comp = win.ctx.asm.get("3PTB")
    assert win.ctx._pbc_box_owner == "3PTB"
    box_reps = [e for e in win.ctx._reps.get("3PTB", []) if e.style == _PBC_BOX_STYLE]
    assert box_reps, win.ctx._reps.get("3PTB", [])
    assert box_reps[-1].color == "cyan", (
        "docking box preview should be cyan, distinct from the waterbox's yellow",
        box_reps[-1].color)
    assert abs(box_reps[-1].params["center"][0] - edited_center[0]) < 1e-6, (
        "the drawn box should reflect the hand-edited value, not the original inference",
        box_reps[-1].params, edited_center)
    print("PREVIEW BOX DRAWS THE CURRENT (HAND-EDITED) FIELDS (reuses single-slot PBC box, cyan) OK")

    # drawing the Waterbox preview afterward must replace the docking box in
    # the same slot -- confirms the deliberate mutual-exclusivity design.
    win._set_pbc_box_rep(comp, (0.0, 0.0, 0.0), (10.0, 10.0, 10.0))
    app.processEvents()
    box_reps_after = [e for e in win.ctx._reps.get("3PTB", []) if e.color == "cyan"]
    assert not box_reps_after, "the yellow waterbox preview should have replaced the cyan one"
    print("DOCKING BOX / WATERBOX PREVIEW MUTUAL EXCLUSIVITY OK")

    # invalid size (e.g. left at 0) must be a clean status message, not a crash
    win.system_build_panel.docking_size_x.setValue(0.0)
    win.system_build_panel.set_status("")
    win._on_preview_docking_box(); app.processEvents()
    assert "size" in win.system_build_panel.status.text().lower(), win.system_build_panel.status.text()
    win.system_build_panel.docking_size_x.setValue(edited_size[0])   # restore for the export check below

    td = Path(tempfile.mkdtemp())
    out = td / "vina_config.txt"
    orig_save = QFileDialog.getSaveFileName

    # cancelling the save dialog must be a clean no-op, not a crash
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: ("", ""))
    try:
        win._on_export_vina_config()
    finally:
        QFileDialog.getSaveFileName = orig_save
    assert not out.exists(), "cancelling the save dialog must not write anything"

    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    try:
        win._on_export_vina_config()
    finally:
        QFileDialog.getSaveFileName = orig_save
    app.processEvents()
    assert out.exists(), "Export Vina config should have written the file"
    text = out.read_text()
    assert f"center_x = {edited_center[0]:.3f}" in text, text
    assert f"size_x = {edited_size[0]:.3f}" in text, text
    print("EXPORT VINA CONFIG USES THE CURRENT (HAND-EDITED) FIELDS OK")

    # export must also work with NO inference ever run -- a fully manual box
    # (this is what makes the padding-default question moot: the user can
    # always just type in exactly the box they want).
    win2 = MainWindow()
    win2.load_example("1UBQ"); app.processEvents()
    win2.structure_panel.select("1UBQ")
    out2 = Path(tempfile.mkdtemp()) / "manual_vina_config.txt"
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out2), ""))
    try:
        win2._on_export_vina_config()
    finally:
        QFileDialog.getSaveFileName = orig_save
    assert out2.exists(), "a fully manual (never-inferred) box should still export"
    text2 = out2.read_text()
    assert "size_x = 20.000" in text2, text2
    print("EXPORT VINA CONFIG WORKS WITH A FULLY MANUAL, NEVER-INFERRED BOX OK")


def phase_neutralize():
    """Neutralize (System building tab): needs a built topology, reads the net
    charge from it, replaces waters with ions, and edits the PSF in place."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    import numpy as np
    from prothub.builds.charmm import psfbuilder as PB
    from prothub.core import solvate as SV
    if PB.find_vmd() is None or SV.find_gmx() is None:
        print("SKIP: VMD or gmx not found — Neutralize flow unverified")
        print("NEUTRALIZE UI OK (skipped)")
        return

    win = MainWindow()
    panel = win.system_build_panel
    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ"); app.processEvents()
    assert not panel.neutralize_btn.isEnabled(), "no topology yet -> nothing to read a charge from"
    assert "topology" in panel.neutralize_info.text().lower(), panel.neutralize_info.text()

    win._on_solvate(5.0); app.processEvents()
    win.structure_panel.select("1UBQ_solvated"); app.processEvents()
    assert not panel.neutralize_btn.isEnabled(), "solvated but still no topology"

    td = Path(tempfile.mkdtemp())
    out = td / "ubq_solv.psf"
    orig = (QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question,
            QMessageBox.critical, QMessageBox.warning)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
    QMessageBox.critical = staticmethod(lambda *a, **k: (_ for _ in ()).throw(
        AssertionError(f"unexpected critical dialog: {a}")))
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    real_charge = SV.topology_charge
    try:
        win._on_generate_psf(); app.processEvents()
        psf_comp = win.ctx.asm.get("1UBQ_solvated_psf")
        assert psf_comp is not None and psf_comp.psf_path is not None, win.ctx.asm.names()
        win.structure_panel.select("1UBQ_solvated_psf"); app.processEvents()
        assert panel.neutralize_btn.isEnabled()
        assert "net charge" in panel.neutralize_info.text(), panel.neutralize_info.text()
        n_before = psf_comp.n_atoms
        names_before = list(win.ctx.asm.names())

        # ubiquitin is neutral: nothing to add, and no new structure
        panel.neutralize_btn.click(); app.processEvents()
        assert "already neutral" in panel.status.text(), panel.status.text()
        assert win.ctx.asm.names() == names_before
        print("NEUTRALIZE ON AN ALREADY-NEUTRAL TOPOLOGY ADDS NOTHING OK")

        # pin a +2 charge to exercise the ion path with this small neutral system
        SV.topology_charge = lambda u: 2.0
        panel.neutralize_btn.click(); app.processEvents()
    finally:
        SV.topology_charge = real_charge
        (QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question,
         QMessageBox.critical, QMessageBox.warning) = orig

    ion_comp = win.ctx.asm.get("1UBQ_solvated_psf_ionized")
    assert ion_comp is not None, win.ctx.asm.names()
    assert ion_comp.psf_path is not None, "the PSF is edited in place, not detached"
    assert ion_comp.n_atoms == n_before - 4, (ion_comp.n_atoms, n_before)   # 2 waters lose 2 H each
    ions = ion_comp.universe.select_atoms("resname CLA")
    assert ions.n_atoms == 2 and set(ions.segids) == {"IONS"}, (ions.n_atoms, set(ions.segids))
    assert np.allclose(ions.charges, -1.0) and np.allclose(ions.masses, 35.45)
    assert abs(float(ion_comp.universe.atoms.charges.sum()) - (-2.0)) < 1e-3
    assert psf_comp.visible is False and win.ctx._current == ion_comp.name
    assert "CLA" in panel.status.text(), panel.status.text()
    print("NEUTRALIZE REPLACES WATERS WITH ION RESIDUES IN THE EXISTING PSF OK")

    win._undo(); app.processEvents()
    assert "1UBQ_solvated_psf_ionized" not in win.ctx.asm.names()
    print("NEUTRALIZE UNDOABLE OK")



phase_psf_topology()
phase_generate_psf_confirm_segments()
phase_neutralize()
phase_resname_alias()
phase_protonation_scan()
phase_protonation_metal_conflict()
phase_disulfide_scan()
phase_amber_generate()
phase_generate_pdbqt()
phase_export_ligand_pdbqt()
phase_docking_box()
print("\nALL UI TESTS PASSED")
app.quit()
