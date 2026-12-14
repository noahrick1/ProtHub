"""StructureRepairController UI-wiring tests (offscreen): structure report, gap-fill, engineered mutations, cleanup dialogs, hydration -- the "Modeling" tab's five collapsible sections.

Split out of the former monolithic tests/test_ui.py (2026-08-24) so a change
scoped to one controller only needs to rerun this file, not every UI phase, and
so tests/run_tests.sh's parallel runner can actually spread these phases across
cores instead of serializing them in one process. Every phase is fully self-
contained (its own MainWindow(), its own local imports) -- confirmed by the
split itself needing no shared helpers extracted.

WebGL is unavailable offscreen, so rendering isn't verified here -- only that
the model/selection/representation logic and Qt wiring behave. Run:
    QT_QPA_PLATFORM=offscreen .venv/bin/python tests/test_ui_structure_repair.py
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


def phase_gapfill_ui():
    # ProMod3 is the only gap-fill backend the app has (see
    # docs/DEVELOPMENT_NOTES.md) -- no more picker to drive, so this only checks
    # the scan/select/fill wiring itself: the real ProMod3 build is already
    # covered Qt-free by tests/test_rebuild.py. Whether ProMod3's own
    # separate conda env is actually installed varies by machine, so both
    # outcomes are checked dynamically rather than assuming one.
    #
    # An unavailable backend makes _fill_target show a real QMessageBox.warning
    # (structure_repair_controller.py) -- offscreen or not, that's still a
    # real modal event loop with nobody to click it, so it must be mocked
    # before triggering the failure path or the whole suite hangs (same
    # failure mode as the segment-confirmation dialog earlier this session).
    import tempfile
    import MDAnalysis as mda
    from PySide6.QtWidgets import QMessageBox
    from prothub.core import gapfill_promod3 as GP3

    win = MainWindow()
    panel = win.modeling_panel

    # A small synthetic gap: 1UBQ residues 2..11 with resid 6 dropped from
    # the ATOM records but kept in a full SEQRES -- same technique as
    # tests/test_rebuild.py's own _make_gapped, inlined here since test
    # files in this suite don't cross-import fixtures from one another.
    ubq = Path(__file__).resolve().parents[1] / "prothub" / "examples" / "1UBQ.pdb"
    u = mda.Universe(str(ubq))
    ag = u.select_atoms("protein and resid 2:11")
    resids = list(dict.fromkeys(int(r) for r in ag.resids))
    resnames = [ag.select_atoms(f"resid {r}").residues[0].resname for r in resids]
    td = Path(tempfile.mkdtemp())
    full = td / "ubq_full.pdb"
    ag.write(str(full))
    lines = full.read_text().splitlines()
    chain = next((l[21] for l in lines if l.startswith("ATOM")), "A") or "A"
    seqres = f"SEQRES   1 {chain} {len(resnames):>4}  " + " ".join(resnames)
    kept = [l for l in lines if l.startswith("ATOM") and int(l[22:26]) != 6]
    gap_pdb = td / "ubq_gap.pdb"
    gap_pdb.write_text(seqres + "\n" + "\n".join(kept) + "\nEND\n")

    win._load_path(gap_pdb)
    app.processEvents()
    win.structure_panel.select("ubq_gap")
    win._on_scan_gaps()
    assert panel.gaps.count() >= 1, "expected the resid-6 gap to be scanned"
    panel.gaps.setCurrentRow(0)

    promod3_available, _ = GP3.available()
    orig_warning = QMessageBox.warning
    QMessageBox.warning = staticmethod(lambda *a, **k: None)
    try:
        win._on_fill_selected()
    finally:
        QMessageBox.warning = orig_warning
    built = win.ctx.asm.get("ubq_gap").universe.select_atoms("resid 6").n_atoms
    if promod3_available:
        assert built > 0, panel.status.text()
        print("GAP-FILL UI OK (ProMod3 installed -- scan/select/fill wiring "
              "built the real missing residue)")
    else:
        assert "unavailable" in panel.status.text(), panel.status.text()
        assert built == 0, "an unavailable backend must not build anything"
        print("GAP-FILL UI OK (ProMod3 not installed -- scan/select/fill "
              "wiring reported it cleanly, built nothing)")


def phase_fusion_hole_gapfill():
    # Native-gap ("fusion-excised loop", Phase 6a/6b) UI wiring: a native gap
    # is listed in the *same* gap list as ordinary crystallographic gaps
    # (one Scan, one Fill selected), disabled until its fusion sequence is
    # actually gone and a reference sequence is resolved, and -- critically
    # -- the regular-gap side of that same list never shows the fusion
    # partner's own leftover SEQRES-derived "gap" at the same anchors the
    # real native gap occupies (a real bug found on 3QAK: pruning the
    # fusion partner from the live structure while its source file's SEQRES
    # still lists it makes rebuild.scan_gaps report the partner's OWN
    # sequence as "missing" there, which would silently graft the wrong
    # identity in if offered). The real ProMod3 build itself is already
    # covered end to end, Qt-free, by tests/test_rebuild.py's own
    # fill_fusion_hole test; this only checks the wiring around it, so most
    # of this phase needs no backend installed at all.
    import tempfile
    import MDAnalysis as mda
    from prothub.core import rcsb_fetch as RCSB
    from prothub.ui.panels.modeling_panel import _BLOCKED, _KIND

    # Real 1UBQ atoms throughout, same technique as phase_gapfill_ui's own
    # synthetic gap above: residues 2-4 and 9-11 (the DBREF
    # "target" either side of the fusion), plus residue 8's own atoms
    # relabelled to 1001 as a stand-in single-residue "fusion partner" --
    # same file position, disjoint numbering, mirroring a real engineered
    # construct. SEQRES lists exactly this deposited (fusion-included)
    # sequence, so rebuild.scan_gaps sees nothing missing until the fusion
    # residue is later pruned from the live universe.
    ubq = Path(__file__).resolve().parents[1] / "prothub" / "examples" / "1UBQ.pdb"
    u = mda.Universe(str(ubq))
    combined = (u.select_atoms("protein and resid 2:4")
                + u.select_atoms("protein and resid 8")
                + u.select_atoms("protein and resid 9:11"))
    fd, tmp = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    combined.write(tmp)
    lines = [l for l in Path(tmp).read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    os.unlink(tmp)
    out = [f"{l[:22]}{(1001 if int(l[22:26]) == 8 else int(l[22:26])):>4}{l[26:]}" for l in lines]
    seen, resnames = set(), []
    for l in out:
        rid = int(l[22:26])
        if rid not in seen:
            seen.add(rid); resnames.append(l[17:20])
    chain = next((l[21] for l in out if l[21].strip()), "A")
    seqres = f"SEQRES   1 {chain} {len(resnames):>4}  " + " ".join(resnames)

    def dbref(seq_begin, seq_end, accession, db_begin, db_end):
        # Same fixed-width DBREF construction as tests/test_pdb_header.py's
        # _dbref_line / tests/test_rebuild.py's _dbref_line -- not cross-
        # imported (this suite's own convention: every phase/file is self-
        # contained), so a third small local copy.
        line = [" "] * 80
        def put(text, start):
            for i, ch in enumerate(str(text)):
                line[start + i] = ch
        put("DBREF ", 0); put("TEST", 7); put(chain, 12)
        put(str(seq_begin).rjust(4), 14); put(str(seq_end).rjust(4), 20)
        put("UNP".ljust(6), 26); put(accession.ljust(8), 33); put("TEST".ljust(12), 42)
        put(str(db_begin).rjust(5), 55); put(str(db_end).rjust(5), 62)
        return "".join(line).rstrip() + "\n"

    # P1 (target) db-covers 2-4 then 8-10, leaving db 5-7 uncovered -- a
    # real 3-residue hole. P2 (the fusion partner) has only one range, so
    # correctly produces no hole of its own.
    header_lines = (dbref(2, 4, "P1", 2, 4) + dbref(1001, 1001, "P2", 1, 1)
                    + dbref(9, 11, "P1", 8, 10))
    fd, path = tempfile.mkstemp(suffix=".pdb"); os.close(fd)
    Path(path).write_text(header_lines + seqres + "\n" + "\n".join(out) + "\nEND\n")

    win = MainWindow()
    win._load_path(Path(path))
    app.processEvents()
    panel = win.modeling_panel

    # No RCSB cache for this synthetic file -- monkeypatched, not real, so
    # this phase stays fully offline regardless of what's actually cached
    # on the machine running it.
    def _item(kind):
        for i in range(panel.gaps.count()):
            it = panel.gaps.item(i)
            if it.data(_KIND) == kind:
                return it
        return None

    orig_lookup = RCSB.cached_entry_for_source
    RCSB.cached_entry_for_source = lambda p: None
    try:
        # Before pruning: nothing missing yet (the fusion residue is still
        # physically present) except the native gap itself, which is
        # detected from DBREF alone regardless of what's currently modeled
        # -- so the merged list has exactly one entry, and it's the hole,
        # disabled ("no reference sequence" yet).
        win._on_scan_gaps()
        assert panel.gaps.count() == 1, panel.gaps.count()
        hole_item = _item("hole")
        assert hole_item is not None, "expected the native gap in the merged list"
        assert "native loop:" in hole_item.text() and "no reference sequence" in hole_item.text(), \
            hole_item.text()
        assert hole_item.data(_BLOCKED) is True, "an unresolved native gap must be blocked"

        # Prune the fusion residue via the real controller path (_run_prune,
        # the same one every cleanup/structure-report flow uses) -- this
        # also re-scans the merged list automatically.
        comp = win._current_component()
        keep = comp.universe.atoms.indices[comp.universe.atoms.resids != 1001]
        win.structure_repair_ctl._run_prune(comp, keep, "drop fusion (test)")
        app.processEvents()

        # The fusion partner's own leftover SEQRES entry (LEU, at the same
        # anchors) would show up as a second, *ordinary* gap list entry if
        # nothing filtered it -- confirm the real bug exists in the raw
        # scan, and that the merged list still shows only the one (native)
        # entry, still unresolved so still blocked.
        from prothub.core import rebuild as RB
        raw = RB.scan_gaps(comp.universe, comp.source, include_termini=False)
        assert any(g.identity == (chain, 4, 9) for g in raw.gaps), \
            "fixture no longer reproduces the leftover-SEQRES bug this phase exists to guard"
        assert panel.gaps.count() == 1, \
            "the fusion partner's own SEQRES entry leaked into the merged gap list"
        hole_item = _item("hole")
        assert hole_item is not None and "no reference sequence" in hole_item.text()

        # A resolved reference sequence (still monkeypatched, not real RCSB)
        # both fills in resnames and un-blocks the entry -- readiness alone
        # (partner gone) isn't enough without a resolved identity too.
        class _FakeRef:
            def __init__(self, seq): self.sequence = seq
        class _FakeCached:
            reference_sequences = {"P1": _FakeRef("AAALYSAA")}  # positions 5,6,7 = L,Y,S
            entities = []  # no accession-alignment data -- exercises the DBREF path only
        RCSB.cached_entry_for_source = lambda p: _FakeCached()
        win._on_scan_gaps()
        hole_item = _item("hole")
        assert "no reference sequence" not in hole_item.text(), hole_item.text()
        assert hole_item.data(_BLOCKED) is False, "a resolved+ready native gap must not be blocked"
        row = panel.gaps.row(hole_item)
        panel.gaps.setCurrentRow(row)
        assert panel.fill_sel_btn.isEnabled()
        print("FUSION-HOLE GAPFILL UI OK (native gap listed in the same list as "
              "ordinary gaps, blocked until resolved+ready, the leftover-SEQRES "
              "bug reproduced in the raw scan and confirmed filtered from the "
              "merged list)")
    finally:
        RCSB.cached_entry_for_source = orig_lookup


def phase_mutation_scan():
    # 4MDD has real SEQADV records: 9 ENGINEERED MUTATION lines per chain (A,
    # B) -- 7 revertible, 2 in an unmodelled N-terminal loop. There is no
    # dedicated Qt-free test for core.mutations -- this phase is its only
    # coverage (detection counts, revert, undo/redo below), not just
    # modeling_panel's checkbox wiring and the EditComponent path through the
    # real UI. Don't trim this assuming it's redundant with another file.
    from prothub.core import mutations as MU

    win = MainWindow()
    win.modeling_panel.scanMutationsRequested.emit()   # no structure selected -- no crash
    assert win.modeling_panel.mutations.count() == 0

    win.load_example("4MDD"); app.processEvents()
    win.structure_panel.select("4MDD")
    win._on_scan_mutations(); app.processEvents()
    assert win.modeling_panel.mutations.count() == 18, win.modeling_panel.mutations.count()
    targets = win.modeling_panel.checked_mutation_targets()
    assert len(targets) == 14, len(targets)   # revertible ones default checked
    assert ("A", 535) in targets and ("A", 525) not in targets

    # selecting a row in the list must highlight that residue in the viewer
    a535_item = next(win.modeling_panel.mutations.item(i)
                     for i in range(win.modeling_panel.mutations.count())
                     if win.modeling_panel.mutations.item(i).text().startswith("A/535 "))
    comp0 = win.ctx.asm.get("4MDD")
    expected_idx = comp0.universe.select_atoms("chainID A and resid 535").indices.tolist()
    highlight_calls = []
    clear_calls = []
    orig_set_hl, orig_clear_hl = win.ctx.viewer.set_highlight, win.ctx.viewer.clear_highlight
    win.ctx.viewer.set_highlight = lambda name, idx, *a, **k: highlight_calls.append((name, list(idx)))
    win.ctx.viewer.clear_highlight = lambda name: clear_calls.append(name)
    try:
        win.modeling_panel.mutations.setCurrentItem(a535_item)
        app.processEvents()
    finally:
        win.ctx.viewer.set_highlight, win.ctx.viewer.clear_highlight = orig_set_hl, orig_clear_hl
    assert highlight_calls == [("4MDD", expected_idx)], (highlight_calls, expected_idx)
    assert not clear_calls, clear_calls
    print("MUTATION LIST SELECTION HIGHLIGHTS IT IN THE VIEWER OK")

    if not MU.HAVE_PDBFIXER:
        print("MUTATION SCAN UI OK (revert skipped -- pdbfixer/openmm not installed)")
        return

    # uncheck all but one, so the revert is small/fast and easy to verify
    keep_text = None
    for i in range(win.modeling_panel.mutations.count()):
        it = win.modeling_panel.mutations.item(i)
        if it.text().startswith("A/535 "):
            keep_text = it.text()
            continue
        if it.flags() & Qt.ItemIsUserCheckable:
            it.setCheckState(Qt.Unchecked)
    assert keep_text is not None
    assert win.modeling_panel.checked_mutation_targets() == [("A", 535)]

    comp = win.ctx.asm.get("4MDD")
    before = comp.universe.select_atoms("chainID A and resid 535").residues[0].resname
    assert before == "ALA", before

    win._on_revert_mutations(); app.processEvents()
    comp = win.ctx.asm.get("4MDD")
    after = comp.universe.select_atoms("chainID A and resid 535").residues[0].resname
    assert after == "LEU", after

    # the list auto-refreshes after a revert; the just-reverted residue drops
    # out of the checked/revertible set, the other 13 stay revertible
    remaining = win.modeling_panel.checked_mutation_targets()
    assert ("A", 535) not in remaining and len(remaining) == 13, remaining

    win._undo(); app.processEvents()
    comp = win.ctx.asm.get("4MDD")
    reverted_back = comp.universe.select_atoms("chainID A and resid 535").residues[0].resname
    assert reverted_back == "ALA", "undo should restore the mutant residue"
    print("MUTATION SCAN/REVERT UI OK (14 revertible, undo restores mutant)")


def phase_altloc_dialog():
    """The Modeling panel's altloc chooser: one row per multi-conformer
    residue, defaulting to the highest occupancy (ties -> the deposition's
    first), and applying the choice drops exactly the other conformers."""
    import MDAnalysis as mda
    from prothub.core import altlocs as ALT
    from prothub.ui.altloc_dialog import AltlocDialog

    n = 4
    u = mda.Universe.empty(n, n_residues=2, atom_resindex=[0, 0, 1, 1], trajectory=True)
    u.add_TopologyAttr("names", ["OG", "OG", "SD", "SD"])
    u.add_TopologyAttr("resnames", ["SER", "MET"])
    u.add_TopologyAttr("resids", [6, 9])
    u.add_TopologyAttr("chainIDs", ["A"] * n)
    u.add_TopologyAttr("altLocs", ["A", "B", "A", "B"])
    u.add_TopologyAttr("occupancies", [0.5, 0.5, 0.3, 0.7])
    u.atoms.positions = [[i, 0, 0] for i in range(n)]

    dlg = AltlocDialog(ALT.scan(u))
    assert dlg.table.rowCount() == 2
    assert dlg.choices() == {("A", 6, "SER"): "A", ("A", 9, "MET"): "B"}, dlg.choices()

    dlg._set_all("A")
    assert dlg.choices() == {("A", 6, "SER"): "A", ("A", 9, "MET"): "A"}
    assert list(ALT.indices_to_drop(u, dlg.choices())) == [1, 3]

    dlg._reset_defaults()
    assert dlg.choices() == {("A", 6, "SER"): "A", ("A", 9, "MET"): "B"}
    print("ALTLOC DIALOG OK")


def phase_solvent_dialog():
    """The Modeling panel's water/ion review: classes offered per category,
    the docking profile keeping metal-shell water, and applying it through
    MainWindow as one reversible prune whose history entry records what
    survived (that text becomes a REMARK in every PDB written afterwards)."""
    from PySide6.QtWidgets import QDialog
    from prothub.core import solvent as SOL
    from prothub.ui.solvent_dialog import SolventDialog

    win = MainWindow()
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    comp = win._current_component()
    before = comp.n_atoms

    survey = SOL.scan(comp.universe)
    counts = survey.counts()
    assert counts["metal_shell"] and counts["ligand"], counts

    dlg = SolventDialog(survey)
    assert dlg.drop_categories() == {"ligand", "buried", "surface"}, dlg.drop_categories()
    dlg._apply_profile("md")
    assert dlg.drop_categories() == set(), "the MD profile keeps every water"
    dlg._apply_profile("docking")

    orig_exec = SolventDialog.exec
    SolventDialog.exec = lambda self: QDialog.Accepted
    try:
        win._on_review_solvent(); app.processEvents()
    finally:
        SolventDialog.exec = orig_exec

    after = win._current_component()
    # Read the count now, not after the undo below: Component.n_atoms tracks
    # the live universe, so reporting it later would show the restored size.
    stripped = before - after.n_atoms
    assert stripped > 0, "the docking profile should have removed waters"
    entry = win.ctx.stack.history_for(after.name)[-1]
    assert "metal shell" in entry, ("the history must record what was kept", entry)

    win._undo(); app.processEvents()
    assert win._current_component().n_atoms == before, "undo should restore the waters"
    print(f"SOLVENT DIALOG OK ({stripped} atoms stripped, "
          f"{counts['metal_shell']} metal-shell kept, undo restores)")


def phase_structure_report():
    """The "Structure report…" button's own window (StructureReportWindow):
    findings from the header, the construct-sequence trim applying as one
    reversible prune, and the pre-PSF gate that warns on error-severity
    findings without blocking. Non-modal (.show(), never .exec()) since M48
    -- opened once via structure_repair_ctl._on_structure_report_open(),
    then driven directly via its scan/trim methods and the window's own
    table/checkbox state for the rest of the phase (matching real usage: the
    window stays open across structure switches), no dialog-exec mocking
    needed."""
    import os
    import tempfile
    from pathlib import Path
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    import MDAnalysis as mda
    from prothub.core.assembly import Component
    from prothub.core import commands as _C
    from prothub.core import structure_report as SR

    win = MainWindow()
    ctl = win.structure_repair_ctl

    # A structure with a real header (3PTB's genuine SSBOND records) and no
    # source at all, to exercise both the populated and unavailable paths.
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    findings, unavailable = SR.build(win._current_component().universe,
                                     win._current_component().source)
    assert unavailable is None, unavailable
    ctl._on_structure_report_open(); app.processEvents()   # creates+shows the window
    assert ctl._structure_report_win.table.rowCount() == len(findings)
    # New (M48) finding categories: altloc/insertion_code read the live
    # structure directly (so they still apply even with no header at all --
    # see the source-less "unavailable" case below), while experiment/
    # deposition/ligand come from header fields pdb_header.py already parsed
    # but structure_report.py never turned into a finding until now.
    categories = {f.category for f in findings}
    assert {"insertion_code", "experiment", "deposition", "ligand"} <= categories, categories
    print(f"STRUCTURE REPORT (populated header) OK ({len(findings)} finding(s), 3PTB, "
          f"categories include {sorted({'insertion_code', 'experiment', 'deposition', 'ligand'})})")

    # A component with no source file at all -- must report unavailable
    # rather than a silent "nothing found".
    bare_u = mda.Universe.empty(1, n_residues=1, atom_resindex=[0], trajectory=True)
    bare_u.add_TopologyAttr("names", ["CA"])
    bare_u.add_TopologyAttr("resnames", ["ALA"])
    bare_u.add_TopologyAttr("resids", [1])
    bare_u.atoms.positions = [[0, 0, 0]]
    bare = Component(win.ctx.asm._unique_name("bare"), bare_u, source=None)
    win._run(_C.AddComponent(win.ctx.asm, bare))
    win.structure_panel.select(bare.name)
    app.processEvents()
    ctl._on_structure_report_scan(); app.processEvents()
    assert "unavailable" in win.statusBar().currentMessage().lower()
    print("STRUCTURE REPORT (no source) OK (reports unavailable, not a clean bill)")

    # altloc + entry_status: neither fires on any bundled example, so a small
    # synthetic universe/header exercises both together. altloc is read
    # straight off the live structure (like insertion_code above), so a
    # source-less component would still report it; entry_status needs a
    # header, so this one gets a minimal real one (OBSLTE, plus a CAVEAT line
    # so the "no header records at all" gate doesn't short-circuit it).
    alt_u = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1], trajectory=True)
    alt_u.add_TopologyAttr("names", ["OG", "OG", "SD", "SD"])
    alt_u.add_TopologyAttr("resnames", ["SER", "MET"])
    alt_u.add_TopologyAttr("resids", [6, 9])
    alt_u.add_TopologyAttr("chainIDs", ["A"] * 4)
    alt_u.add_TopologyAttr("altLocs", ["A", "B", "A", "B"])
    alt_u.add_TopologyAttr("occupancies", [0.5, 0.5, 0.3, 0.7])
    alt_u.atoms.positions = [[i, 0, 0] for i in range(4)]
    alt_header = ("OBSLTE     01-JAN-99      9OLD     1NEW\n"
                  "CAVEAT     TEST    GLY A -1 SYNTHETIC TEST FIXTURE ERROR\n")
    fd, alt_path = tempfile.mkstemp(suffix=".pdb")
    os.write(fd, alt_header.encode()); os.close(fd)
    alt_comp = Component(win.ctx.asm._unique_name("altloc_test"), alt_u, source=Path(alt_path))
    win._run(_C.AddComponent(win.ctx.asm, alt_comp))
    win.structure_panel.select(alt_comp.name)
    app.processEvents()
    ctl._on_structure_report_scan(); app.processEvents()
    categories2 = {f.category for f in ctl._structure_report_findings}
    assert "altloc" in categories2, categories2
    assert "entry_status" in categories2, categories2
    os.unlink(alt_path)
    print("STRUCTURE REPORT (altloc/entry_status findings) OK")

    # A component with a real header naming a terminal expression tag, so the
    # trim path (scan -> dialog -> reversible prune) can be exercised end to
    # end -- same pattern as phase_solvent_dialog.
    n = 4
    tag_u = mda.Universe.empty(n, n_residues=n, atom_resindex=list(range(n)), trajectory=True)
    tag_u.add_TopologyAttr("names", ["CA"] * n)
    tag_u.add_TopologyAttr("resnames", ["GLY", "ALA", "PRO", "SER"])
    tag_u.add_TopologyAttr("resids", [-1, 0, 1, 2])
    tag_u.add_TopologyAttr("chainIDs", ["A"] * n)
    tag_u.atoms.positions = [[i, 0, 0] for i in range(n)]

    header_text = (
        "CAVEAT     TEST    GLY A -1 SYNTHETIC TEST FIXTURE ERROR\n"
        "SEQADV TEST GLY A   -1  UNP  P1                  EXPRESSION TAG\n"
        "SEQADV TEST ALA A    0  UNP  P1                  EXPRESSION TAG\n"
        "SEQADV TEST PRO A    1  UNP  P1                  EXPRESSION TAG\n")
    fd, source_path = tempfile.mkstemp(suffix=".pdb")
    os.write(fd, header_text.encode()); os.close(fd)

    tagged = Component(win.ctx.asm._unique_name("tagged"), tag_u, source=Path(source_path))
    win._run(_C.AddComponent(win.ctx.asm, tagged))
    win.structure_panel.select(tagged.name)
    app.processEvents()
    before = win._current_component().n_atoms

    ctl._on_structure_report_scan(); app.processEvents()
    ctl._on_structure_report_trim(); app.processEvents()

    after = win._current_component()
    stripped = before - after.n_atoms
    assert stripped == 3, ("the 3-residue terminal tag should default to selected", stripped)
    entry = win.ctx.stack.history_for(after.name)[-1]
    assert "construct" in entry.lower() and "tag" in entry.lower(), entry

    win._undo(); app.processEvents()
    assert win._current_component().n_atoms == before, "undo should restore the tag"

    # The pre-PSF gate: an error-severity finding must ask, and a "No" answer
    # must not proceed to build. It warns, never blocks outright.
    orig_question = QMessageBox.question
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)
    try:
        proceed = win._confirm_report_errors(win._current_component())
    finally:
        QMessageBox.question = orig_question
    assert proceed is False, "declining the gate must not report proceed=True"
    print(f"STRUCTURE REPORT (construct trim) OK ({stripped} atoms trimmed, "
          "undo restores, pre-PSF gate honours No)")

    os.unlink(source_path)

    # SIFTS coverage-gap path: construct sequence the header never names,
    # surfaced only because it doesn't align to the entity's reference
    # sequence (the 6S0L / A2A-receptor-plus-BRIL case). Fake the RCSB cache
    # (no network) with a synthetic alignment that leaves 1UBQ residues 71-76
    # unaligned at the C-terminus -- a tag, selected by default, trimmed
    # through the same reversible prune.
    from prothub.core import rcsb_fetch as RCSB
    from prothub.core.rcsb_fetch import AlignedRegion, EntityAlignment, EntityInfo

    win.load_example("1UBQ"); app.processEvents()
    win.structure_panel.select("1UBQ")
    ubq_before = win._current_component().n_atoms

    class _FakeSiftsCache:
        reference_sequences: dict = {}
        entities = [EntityInfo(
            entity_id="1", auth_chains=["A"],
            alignments=[EntityAlignment("UniProt", "P99999", [AlignedRegion(1, 1, 70)])],
            auth_seq_map={"A": [str(i) for i in range(1, 77)]})]

    orig_cache = RCSB.cached_entry_for_source
    RCSB.cached_entry_for_source = lambda p: _FakeSiftsCache()
    try:
        ctl._on_structure_report_scan(); app.processEvents()
        ctl._on_structure_report_trim(); app.processEvents()
    finally:
        RCSB.cached_entry_for_source = orig_cache

    sifts_stripped = ubq_before - win._current_component().n_atoms
    assert sifts_stripped > 0, \
        "the SIFTS-detected C-terminal tag should default to selected and trim"
    entry = win.ctx.stack.history_for(win._current_component().name)[-1]
    assert "construct" in entry.lower(), entry
    win._undo(); app.processEvents()
    assert win._current_component().n_atoms == ubq_before, "undo should restore the SIFTS-trimmed run"
    print(f"STRUCTURE REPORT (SIFTS coverage-gap) OK ({sifts_stripped} atoms trimmed "
          "for an unaligned C-terminal run the header never named, undo restores)")

    # Regression: a PSF's own coordinate file carries no chainID (real
    # segmentation moves to segid -- see prothub.core.labels.build_resid_map),
    # so the disulfide/metal cross-check against the header's declared chain
    # letter must not turn every correctly-rebuilt disulfide into a false
    # "declared but not found" + "found but not declared" pair once Generate
    # PSF has run. 3PTB has 6 real, fully-resolved disulfides.
    from prothub.builds.charmm import psfbuilder as PB
    if PB.find_vmd() is None:
        print("SKIP: VMD not found — post-PSF disulfide cross-check unverified")
        print("STRUCTURE REPORT (post-PSF disulfide cross-check) OK (skipped)")
        return
    win2 = MainWindow()
    win2.load_example("3PTB"); app.processEvents()
    win2.structure_panel.select("3PTB")
    td = tempfile.mkdtemp()
    out = Path(td) / "3ptb.psf"
    orig_save, orig_info, orig_question = (
        QFileDialog.getSaveFileName, QMessageBox.information, QMessageBox.question)
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (str(out), ""))
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)   # confirm segments
    try:
        win2._on_generate_psf()
    finally:
        QFileDialog.getSaveFileName = orig_save
        QMessageBox.information = orig_info
        QMessageBox.question = orig_question
    psf_comp = win2.ctx.asm.get("3PTB_psf")
    assert psf_comp is not None, win2.ctx.asm.names()
    findings2, unavailable2 = SR.build(psf_comp.universe, psf_comp.source)
    assert unavailable2 is None, unavailable2
    mismatches = [f for f in findings2 if f.category == "disulfide_mismatch"]
    assert mismatches == [], (
        "post-PSF disulfide cross-check must match by residue number when "
        "the live universe's chainID is unavailable, not report every real "
        "disulfide as a mismatch", [f.message for f in mismatches])
    print("STRUCTURE REPORT (post-PSF disulfide cross-check) OK "
          "(0 false mismatches with chainID unavailable)")

    # Regression: insertion-code renumbering happens silently inside
    # generate_psf() (prothub.builds.charmm.psfbuilder._renumber_insertion_codes) --
    # nothing about it should be missing from the structure's own processing
    # history just because it wasn't a separate, user-driven step. 3PTB has
    # 3 insertion-code residues (184A, 188A, 221A), so its own Generate PSF
    # run above must have triggered it.
    history = win2._full_history_for(psf_comp)
    assert any("renumbered for insertion codes" in h for h in history), (
        "insertion-code renumbering must be noted in the processing "
        "history, not just in the exported REMARK block", history)
    print("STRUCTURE REPORT (renumbering noted in processing history) OK")


def phase_hydrate_buried():
    """The Modeling panel's Hydration section: scan proposes buried
    unsatisfied-polar water sites (marked in the viewer), ticking a subset
    and adding it commits oxygen-only HOH residues as one reversible edit
    that detaches any attached PSF. Non-modal since M48 (a CollapsibleSection,
    not a dialog) -- specifically so the 3D viewer keeps accepting mouse-drag
    rotation while candidates are reviewed; driven here via
    structure_repair_ctl's scan/add methods and the panel's table state
    directly, with the viewer's marker calls monkeypatched (same style as
    phase_mutation_scan's set_highlight/clear_highlight check) to confirm
    candidates are marked on scan and cleared afterward, without needing
    real WebGL."""
    win = MainWindow()
    ctl = win.structure_repair_ctl
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    comp = win._current_component()
    before = comp.n_atoms
    before_hoh = comp.universe.select_atoms("resname HOH").n_residues

    marker_calls = []
    clear_calls = []
    orig_set_markers = win.ctx.viewer.set_marker_specs
    orig_clear_markers = win.ctx.viewer.clear_markers
    win.ctx.viewer.set_marker_specs = lambda specs: marker_calls.append(len(specs))
    win.ctx.viewer.clear_markers = lambda: clear_calls.append(True)
    try:
        ctl._on_hydrate_scan(); app.processEvents()
        n_candidates = win.modeling_panel.hydration_table.rowCount()
        assert n_candidates >= 1, "expected at least one buried-hydration candidate for 3PTB"
        assert marker_calls == [n_candidates], marker_calls
        assert not clear_calls, "markers must stay up while the section is showing candidates"

        # Default-ticked (bridging, >=2 H-bonds) rows are exactly what
        # HydrationPanel.set_hydration_sites pre-checks -- add whatever that is.
        chosen = win.modeling_panel.checked_hydration_indices()
        assert chosen, "expected at least one bridging candidate ticked by default"
        ctl._on_hydrate_add(); app.processEvents()
        assert clear_calls, "markers must clear once the candidates are committed"
    finally:
        win.ctx.viewer.set_marker_specs = orig_set_markers
        win.ctx.viewer.clear_markers = orig_clear_markers

    after = win._current_component()
    added = after.n_atoms - before
    assert added == len(chosen), (added, len(chosen))
    assert after.universe.select_atoms("resname HOH").n_residues == before_hoh + added
    assert set(after.universe.select_atoms(f"index {before}:{after.n_atoms - 1}").names) == {"O"}
    entry = win.ctx.stack.history_for(after.name)[-1]
    assert "buried water" in entry, entry
    assert win.modeling_panel.hydration_table.rowCount() == 0, \
        "the table must clear once its candidates are committed"

    win._undo(); app.processEvents()
    assert win._current_component().n_atoms == before, "undo should remove the waters"
    print(f"HYDRATE BURIED SITES OK ({added} oxygen-only HOH added, undo restores, "
          f"{n_candidates} candidate(s) marked/cleared in the viewer)")

    # Lifecycle: collapsing the Hydration section mid-review clears stale
    # markers/table (structure_repair_ctl._on_hydration_section_toggled,
    # hooked to CollapsibleSection.toggled) -- the actual guard against a candidate
    # list surviving past the structure it was computed for. Sections are
    # independently collapsible (see CollapsibleSection), so expanding a
    # different section without collapsing Hydration must NOT clear it.
    win.ctx.viewer.set_marker_specs = lambda specs: marker_calls.append(len(specs))
    win.ctx.viewer.clear_markers = lambda: clear_calls.append(True)
    marker_calls.clear(); clear_calls.clear()
    try:
        tb = win.tool_tabbar
        tb.setCurrentIndex(next(i for i in range(tb.count()) if tb.tabText(i) == "Modeling"))
        win.modeling_panel.hydration_section.set_expanded(True)
        app.processEvents()
        ctl._on_hydrate_scan(); app.processEvents()
        assert win.modeling_panel.hydration_table.rowCount() >= 1

        # expanding a sibling section leaves Hydration (still expanded) alone
        win.modeling_panel.gaps_section.set_expanded(True)
        app.processEvents()
        assert win.modeling_panel.hydration_table.rowCount() >= 1, \
            "expanding another section must not clear an independently-open Hydration"
        assert not clear_calls, "Hydration is still expanded -- nothing should have cleared"

        win.modeling_panel.hydration_section.set_expanded(False)   # collapse it
        app.processEvents()
        assert win.modeling_panel.hydration_table.rowCount() == 0, \
            "collapsing Hydration mid-review must clear its stale table"
        assert clear_calls, "collapsing Hydration mid-review must clear its markers"
    finally:
        win.ctx.viewer.set_marker_specs = orig_set_markers
        win.ctx.viewer.clear_markers = orig_clear_markers
    print("HYDRATE BURIED SITES (stale markers/table cleared on section-collapse, "
          "not on an unrelated section opening) OK")


def phase_membrane():
    """The Modeling panel's Membrane section: Infer plane / inline plane
    fields / live footprint preview / Embed wiring. core.membrane_embed's
    own math (patch orientation, clash-trim, footprint estimation) is
    covered Qt-free by tests/test_membrane_embed.py; MembraneDialog itself
    (System building → Refinement's implicit-membrane feature) is untouched
    by this feature now -- the plane is edited inline in this panel instead
    of through that popup. This only checks the panel/controller/viewer
    plumbing specific to *this* feature: does Infer plane seed the inline
    fields with a sensible plane, does that immediately draw a live
    patch/protein footprint preview (3D wireframe boxes, no dedicated
    Preview button) and enable Embed, does changing patch size redraw the
    preview automatically, does Embed tile the real patch and commit a
    merged, undoable component and select it, clearing the now-stale plane
    behind it. Needs a real bundled patch on disk (gitignored, see
    .gitignore -- prothub/resources/membranes/); no longer needs VMD at all
    (neither the live preview nor Embed touch it, now that
    core.membrane_embed.embed() is mda.Merge-based) -- skips cleanly without
    one, same convention as test_membrane_embed.py's own real-data phase."""
    from prothub.core import membrane_embed as ME
    if not ME.available_presets():
        print("SKIP: no bundled membrane patch on disk -- run "
              "scripts/trim_membrane_patch.py to build one")
        print("MEMBRANE UI OK (skipped)")
        return

    win = MainWindow()
    ctl = win.structure_repair_ctl
    win.load_example("3PTB"); app.processEvents()
    win.structure_panel.select("3PTB")
    comp = win._current_component()
    before_n = comp.n_atoms

    tb = win.tool_tabbar
    tb.setCurrentIndex(next(i for i in range(tb.count()) if tb.tabText(i) == "Modeling"))
    win.modeling_panel.membrane_section.set_expanded(True)
    app.processEvents()

    # Download preset… wiring: mocked, not a real network call (the real
    # fetch/strip/recenter pipeline is covered Qt-free by
    # test_membrane_download.py) -- this only checks that selecting an
    # unavailable, download_url-having preset shows the button/label, and
    # that a successful download refreshes the panel back to "available".
    # Any real local copy on this machine is stashed and restored, not
    # overwritten, so running tests never displaces a real downloaded
    # preset with the test's stand-in payload.
    dl_key = next((k for k, p in ME.MEMBRANE_PRESETS.items() if p.download_url), None)
    if dl_key is None:
        print("SKIP: no preset with a download_url configured")
    else:
        dl_preset = ME.MEMBRANE_PRESETS[dl_key]
        idx = win.modeling_panel.membrane_preset.findData(dl_key)
        win.modeling_panel.membrane_preset.setCurrentIndex(idx)
        app.processEvents()

        import shutil, tempfile as _tf
        stash = None
        if dl_preset.available():
            stash = Path(_tf.mkdtemp()) / "stash"
            shutil.move(str(dl_preset.patch_dir), str(stash))
        try:
            win.modeling_panel.refresh_membrane_preset_state()
            app.processEvents()
            # isHidden(), not isVisible(): the latter also depends on the
            # whole ancestor chain actually being on-screen (this MainWindow
            # is never .show()n in this headless test), so it reads False
            # regardless of setVisible() here; isHidden() tracks only
            # whether setVisible(False)/hide() was called on this widget
            # itself, which is what refresh_membrane_preset_state() sets.
            assert not win.modeling_panel.membrane_download_btn.isHidden(), \
                "Download button should show for an unavailable preset with a download_url"
            assert not win.modeling_panel.membrane_size_x.isEnabled()
            assert not win.modeling_panel.membrane_size_y.isEnabled()
            tip = win.modeling_panel.membrane_download_btn.toolTip()
            assert dl_preset.download_url in tip, tip

            from prothub.core import membrane_download as MDL
            orig_dl = MDL.download_limonada_patch
            called = []

            def fake_download(preset):
                called.append(preset.key)
                preset.patch_dir.mkdir(parents=True, exist_ok=True)
                pope = ME.MEMBRANE_PRESETS["pope_bilayer"]
                shutil.copy2(pope.psf_path, preset.psf_path)
                shutil.copy2(pope.pdb_path, preset.pdb_path)
                return MDL.MembraneDownloadResult(True, n_atoms=1, resname_counts={"POPE": 1})

            MDL.download_limonada_patch = fake_download
            try:
                ctl._on_membrane_download()
                app.processEvents()
            finally:
                MDL.download_limonada_patch = orig_dl
            assert called == [dl_key], called
            assert dl_preset.available()
            assert win.modeling_panel.membrane_download_btn.isHidden()
            assert win.modeling_panel.membrane_size_x.isEnabled()
            assert win.modeling_panel.membrane_size_y.isEnabled()
            print(f"Download preset… wiring OK ('{dl_key}' fetched via mocked "
                  "membrane_download, panel state refreshed)")
        finally:
            if stash is not None:
                shutil.rmtree(str(dl_preset.patch_dir), ignore_errors=True)
                shutil.move(str(stash), str(dl_preset.patch_dir))
            else:
                shutil.rmtree(str(dl_preset.patch_dir), ignore_errors=True)

        # back to the default preset for the rest of this phase
        pope_idx = win.modeling_panel.membrane_preset.findData("pope_bilayer")
        win.modeling_panel.membrane_preset.setCurrentIndex(pope_idx)
        app.processEvents()

    # "Infer plane" seeds the panel's own inline normal/offset/half-thickness
    # fields (replacing the old MembraneDialog popup) with infer_membrane's
    # guess, or the "no automatic guess" fallback if that returns None --
    # either way this checks that the plane lands on the controller/panel,
    # and that seeding it immediately triggers the live footprint preview
    # (there's no separate Preview button to click any more).
    footprint_calls = []
    orig_footprint = win.ctx.viewer.set_membrane_footprint
    win.ctx.viewer.set_membrane_footprint = lambda *a, **k: footprint_calls.append(a)
    try:
        ctl._on_membrane_infer_plane(); app.processEvents()
    finally:
        win.ctx.viewer.set_membrane_footprint = orig_footprint
    plane = ctl._membrane_plane
    assert plane is not None, "expected a plane even with no confident auto-inference"
    assert win.modeling_panel.membrane_plane_label.text() == plane.summary()
    assert win.modeling_panel.membrane_embed_btn.isEnabled(), \
        "Embed should be enabled once a plane and a downloaded preset are both set"

    # The live preview is a cheap, geometry-only sanity check -- no patch
    # atoms loaded, no tiling, no clash detection -- just the requested
    # patch footprint and the protein's own in-plane footprint, both drawn
    # as 3D wireframe boxes sharing the plane's own half_thickness (so the
    # membrane's depth shows too, not just a flat outline). The real
    # tile+clash computation only happens at Embed time (checked further
    # down).
    assert len(footprint_calls) == 1, footprint_calls
    (_center, _normal, patch_hx, patch_hy, half_thickness,
     _prot_c, prot_hx, prot_hy) = footprint_calls[0]
    full_x0, full_y0 = win.modeling_panel.current_membrane_size()
    assert abs(patch_hx - full_x0 / 2.0) < 1e-6 and abs(patch_hy - full_y0 / 2.0) < 1e-6, \
        (patch_hx, patch_hy, full_x0, full_y0)
    assert abs(half_thickness - plane.half_thickness) < 1e-6
    assert prot_hx > 0 and prot_hy > 0, "expected a real, positive protein footprint"

    # Patch size: defaults to one whole (untiled) patch unit in each
    # dimension, but the maximum now goes well past it -- the whole point of
    # tiling is to let a request exceed one unit's own extent, so the old
    # "value defaults to maximum" cap no longer holds. Dialing a dimension
    # down re-triggers the live preview automatically (membraneSizeChanged is
    # wired straight to the size spinboxes' valueChanged -- no explicit
    # Preview call needed) and redraws the patch box at the new, smaller
    # half-extents (the protein's own footprint doesn't depend on patch
    # size, only the patch box does).
    size_box_x, size_box_y = win.modeling_panel.membrane_size_x, win.modeling_panel.membrane_size_y
    assert size_box_x.maximum() > size_box_x.value(), \
        "patch size's maximum should exceed one unit -- tiling can go past it"
    footprint_calls = []
    win.ctx.viewer.set_membrane_footprint = lambda *a, **k: footprint_calls.append(a)
    try:
        size_box_x.setValue(size_box_x.value() / 2)
        size_box_y.setValue(size_box_y.value() / 2)
        app.processEvents()
    finally:
        win.ctx.viewer.set_membrane_footprint = orig_footprint
    assert win.modeling_panel.membrane_embed_btn.isEnabled(), \
        "Embed should stay enabled -- the live preview redraws itself rather than gating on a stale flag"
    full_x1, full_y1 = win.modeling_panel.current_membrane_size()
    assert full_x1 < full_x0 and full_y1 < full_y0, (full_x1, full_y1, full_x0, full_y0)
    assert footprint_calls, footprint_calls
    _center, _normal, patch_hx1, patch_hy1, *_rest = footprint_calls[-1]
    assert abs(patch_hx1 - full_x1 / 2.0) < 1e-6 and abs(patch_hy1 - full_y1 / 2.0) < 1e-6
    print(f"live footprint preview: patch box resized {full_x0:.0f}x{full_y0:.0f} -> "
          f"{full_x1:.0f}x{full_y1:.0f} A on size change, no dedicated Preview button needed OK")

    ctl._on_membrane_embed(); app.processEvents()
    assert not win.modeling_panel.membrane_embed_btn.isEnabled(), \
        "Embed should disable again once its plane is cleared post-embed"
    assert ctl._membrane_plane is None, \
        "the plane was relative to the bare protein -- it must not carry over onto the merged component"
    assert comp.visible is False, "the bare protein should be hidden after embedding, like Merge"
    merged = win._current_component()
    assert merged is not None and merged is not comp and merged.n_atoms > before_n, \
        "expected a new, larger current component after embedding"
    assert "POPE" in set(merged.universe.residues.resnames), \
        "expected lipid residues in the embedded system"

    win._undo(); app.processEvents()
    assert merged not in win.ctx.asm.components, "undo should remove the merged component"
    # comp.visible was set False directly (a side effect, not part of the undo
    # command) -- same convention session_controller._merge already uses for
    # its own merge inputs, so undo not restoring it is inherited, not new.
    print(f"MEMBRANE UI OK (Infer plane seeded the inline fields (confidence "
          f"{plane.confidence:.2f}), live preview showed patch/protein footprint boxes, "
          f"embed tiled+merged to {merged.n_atoms} atoms and selected it, undo restores)")


phase_gapfill_ui()
phase_fusion_hole_gapfill()
phase_mutation_scan()
phase_altloc_dialog()
phase_solvent_dialog()
phase_hydrate_buried()
phase_structure_report()
phase_membrane()
print("\nALL UI TESTS PASSED")
app.quit()
