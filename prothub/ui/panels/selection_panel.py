"""Selections panel: create named selections and act on the highlighted one.

The Representations of a structure live in their own panel
(:mod:`prothub.ui.panels.representation_panel`).
"""
from __future__ import annotations

from typing import List, Optional, Tuple

from PySide6.QtCore import QItemSelectionModel, Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QPushButton,
    QTextBrowser,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from prothub.ui.no_scroll_widgets import (
    NoScrollComboBox,
    NoScrollDoubleSpinBox,
    NoScrollSpinBox,
)

_SELECTION_HELP_HTML = """
<h3>Selection syntax</h3>
<p>Selections use <b>MDAnalysis'</b> selection language — close to VMD/PyMOL,
but not identical. The most common trip-up: the chain keyword is
<code>chainID</code>, not <code>chain</code>.</p>

<p><b>After running Generate PSF</b>, structures lose <code>chainID</code>
entirely — psfgen only assigns <code>segid</code> (e.g. <code>AP1</code> for
protein, <code>AW1</code> for water). On a post-PSF structure, use
<code>segid AP1</code> instead of <code>chainID A</code>; on the originally
loaded structure, it's the reverse.</p>

<h4>Boolean operators</h4>
<p><code>and</code> &nbsp; <code>or</code> &nbsp; <code>not</code> &nbsp;
parentheses <code>( )</code> for grouping</p>

<h4>Common keywords</h4>
<ul>
<li><code>protein</code> — standard amino acid residues</li>
<li><code>nucleic</code> — DNA/RNA residues</li>
<li><code>water</code> — water residues (recognised names)</li>
<li><code>backbone</code> — protein backbone atoms (N, CA, C, O)</li>
<li><code>name &lt;name&gt;</code> — atom name, e.g. <code>name CA</code></li>
<li><code>resname &lt;name&gt;</code> — residue name, e.g. <code>resname ALA</code></li>
<li><code>resid &lt;n&gt;</code> or <code>resid &lt;n1&gt;-&lt;n2&gt;</code> — residue number (or range)</li>
<li><code>chainID &lt;id&gt;</code> — chain identifier, e.g. <code>chainID A</code></li>
<li><code>segid &lt;id&gt;</code> — segment identifier (psfgen output uses this instead)</li>
<li><code>altLoc &lt;id&gt;</code> — alternate location code</li>
<li><code>index &lt;n&gt;</code> / <code>bynum &lt;n&gt;</code> — 0-based / 1-based atom index</li>
</ul>

<h4>Geometric / relational</h4>
<ul>
<li><code>around &lt;dist&gt; (&lt;expr&gt;)</code> — atoms within a distance of another selection</li>
<li><code>byres (&lt;expr&gt;)</code> — expand a selection to whole residues</li>
<li><code>same &lt;property&gt; as (&lt;expr&gt;)</code> — e.g. <code>same residue as ...</code></li>
</ul>

<h4>ProtHub's own keywords</h4>
<ul>
<li><code>ligands</code> (or <code>ligand</code>) — bound small molecules/cofactors:
anything that isn't protein, nucleic, water, an ion, or a lipid</li>
<li><code>ions</code> (or <code>ion</code>) — monatomic ions (Na+, Cl-, Ca2+, Zn2+, ...)</li>
<li><code>lipids</code> (or <code>lipid</code>) — common phospholipids/sterols (CHARMM36 naming)</li>
</ul>

<h4>Examples</h4>
<pre>protein and chainID A
resid 20-40 and chainID A
not (water or ions)
ligands or (protein and resid 57)
byres (around 5 (resname BEN))</pre>

<p>Full reference: <a href="https://docs.mdanalysis.org/stable/documentation_pages/selections.html">MDAnalysis selection language docs</a></p>
"""

_SET_VALUE_TOOLTIP = (
    "Set a topology attribute for every atom in the selected row(s): beta / "
    "occupancy (NAMD flag columns for the FEP alchemical region, "
    "restraints, fixed atoms or pressure-control exclusion -- only "
    "meaningful after Generate PSF, which resets them), or residue name / "
    "number, chain / segment ID, atom name, element.")


class SelectionHelpDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Selection syntax help")
        self.resize(480, 560)
        lay = QVBoxLayout(self)
        browser = QTextBrowser()
        browser.setOpenExternalLinks(True)
        browser.setHtml(_SELECTION_HELP_HTML)
        lay.addWidget(browser)
        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.accept)
        lay.addWidget(close_btn)


class SetAttributeValueDialog(QDialog):
    """Pick a topology attribute and a value to set it to for every atom in
    the highlighted selection.

    ``beta``/``occupancy`` are the original use — the NAMD engine reuses that
    per-atom flag column for FEP (alchCol), harmonic constraints (conskcol),
    fixed atoms (fixedatomscol) and pressure-control exclusion
    (excludefrompressurecol). The same mechanism generalises to any topology
    attribute, so it also writes residue names/numbers, chain/segment IDs,
    atom names and elements (e.g. relabelling a chain, or fixing an element
    guessed wrong on load). ``resname``/``resid``/``segid`` are set through
    whole residues/segments in MDAnalysis — see :func:`selections.build_set_attribute`.
    """

    # (label, key, value-widget kind). Order shown in the combo.
    _ATTRS = [
        ("Beta (B-factor)", "beta", "float"),
        ("Occupancy", "occupancy", "float"),
        ("Residue name", "resname", "text"),
        ("Residue number", "resid", "int"),
        ("Atom name", "name", "text"),
        ("Chain ID", "chainID", "text"),
        ("Segment ID", "segid", "text"),
        ("Element", "element", "text"),
    ]
    _HINTS = {
        "beta": "Convention: 0 = unaffected. For FEP, tag the alchemical region "
                "with a single nonzero beta (e.g. ±1) — the one file serves both "
                "the forward and backward stage.",
        "occupancy": "Convention: 0 = unaffected (e.g. pressure-control exclusion).",
        "resname": "Applies to whole residues touched by the selection.",
        "resid": "Applies to whole residues touched by the selection.",
        "segid": "Applies to whole segments touched by the selection.",
    }

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Set value")
        lay = QVBoxLayout(self)

        row = QHBoxLayout()
        row.addWidget(QLabel("Attribute:"))
        self.attr = NoScrollComboBox()
        for label, key, _kind in self._ATTRS:
            self.attr.addItem(label, key)
        row.addWidget(self.attr, 1)
        lay.addLayout(row)

        vrow = QHBoxLayout()
        vrow.addWidget(QLabel("Value:"))
        self.text_value = QLineEdit()
        self.float_value = NoScrollDoubleSpinBox()
        self.float_value.setRange(-99.99, 99.99)
        self.float_value.setDecimals(2)
        self.int_value = NoScrollSpinBox()
        self.int_value.setRange(-99999, 999999)
        for w in (self.text_value, self.float_value, self.int_value):
            vrow.addWidget(w, 1)
        lay.addLayout(vrow)

        self.hint = QLabel("")
        self.hint.setWordWrap(True)
        self.hint.setStyleSheet("color: #9aa0a6; font-style: italic;")
        lay.addWidget(self.hint)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)

        self.attr.currentIndexChanged.connect(self._sync_value_widget)
        self._sync_value_widget()

    def _sync_value_widget(self, *_) -> None:
        kind = self._ATTRS[self.attr.currentIndex()][2]
        self.text_value.setVisible(kind == "text")
        self.float_value.setVisible(kind == "float")
        self.int_value.setVisible(kind == "int")
        self.hint.setText(self._HINTS.get(self.attr_key(), ""))
        self.hint.setVisible(bool(self.hint.text()))

    def attr_key(self) -> str:
        return self.attr.currentData()

    def value(self):
        kind = self._ATTRS[self.attr.currentIndex()][2]
        if kind == "float":
            return self.float_value.value()
        if kind == "int":
            return self.int_value.value()
        return self.text_value.text().strip()


class SelectionPanel(QWidget):
    createRequested = Signal(str, str, str)     # expr, scope_kind ("current"/"all"), name
    activated = Signal(list)                     # selected names (possibly empty) -> highlight
    deleteAtomsRequested = Signal(list)
    removeRequested = Signal(list)
    setValueRequested = Signal(list, str, object)   # selection names, attribute key, value
    mergeRequested = Signal(list)                 # >= 2 selection names -> a new merged structure

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        hint = QLabel("Tip: Ctrl+click = add atom · Shift+click = add residue — named "
                      "after the residue while it's the only one, “picked” once more "
                      "than one is included")
        hint.setWordWrap(True)
        hint.setStyleSheet("color: #9aa0a6; font-style: italic;")
        lay.addWidget(hint)

        # -- create --
        hrow = QHBoxLayout()
        hrow.addWidget(QLabel("New selection (MDAnalysis language):"))
        hrow.addStretch(1)
        help_btn = QToolButton()
        help_btn.setText("?")
        help_btn.setObjectName("helpButton")
        help_btn.setToolTip("Selection syntax help (opens a window)")
        help_btn.clicked.connect(lambda: SelectionHelpDialog(self).exec())
        hrow.addWidget(help_btn)
        lay.addLayout(hrow)
        self.expr = QLineEdit()
        self.expr.setPlaceholderText("e.g.  protein  |  ligands  |  ions  |  lipids  |  resid 20-40 and chainID A")
        lay.addWidget(self.expr)

        row = QHBoxLayout()
        self.scope = NoScrollComboBox()
        self.scope.addItems(["Current structure", "All structures"])
        self.name = QLineEdit()
        self.name.setPlaceholderText("name (optional)")
        row.addWidget(self.scope)
        row.addWidget(self.name)
        lay.addLayout(row)

        create_btn = QPushButton("Create selection")
        create_btn.clicked.connect(self._on_create)
        self.expr.returnPressed.connect(self._on_create)
        lay.addWidget(create_btn)

        # -- tree (the only scrolling part; the panel itself stays fixed) --
        # One top-level, non-selectable entry per loaded structure (new ones
        # start expanded, pre-loaded with its per-chain selections -- see
        # core.selections.auto_chain_selections); a selection scoped to
        # several structures (scope "all") appears nested under each.
        lay.addWidget(QLabel("Selections (grouped by structure; click to highlight, "
                             "right-click to act on it):"))
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setToolTip(
            "Ctrl+click to add/remove one row; Shift+click to select a range "
            "-- like a file explorer. The viewer highlights every selected "
            "row's union; right-click for Delete atoms/Set value/Remove, "
            "which act on every selected row the same way. Deselecting all "
            "rows clears the highlight.")
        self.tree.itemSelectionChanged.connect(self._on_selection_changed)
        self.tree.itemCollapsed.connect(self._on_collapsed)
        self.tree.itemExpanded.connect(self._on_expanded)
        self.tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._context_menu)
        self.tree.setMinimumHeight(130)
        lay.addWidget(self.tree, 1)
        self._collapsed_groups: set = set()   # component names the user closed

    # -- population --------------------------------------------------------
    def set_selections(self, groups: List[Tuple[str, List[Tuple[str, int]]]]) -> None:
        """``groups``: ``[(component_name, [(selection_name, atom_count), ...])]``
        in assembly order. Rebuilds while preserving which selection is
        current and which ones are selected (possibly several -- see
        :meth:`selected_names`), and which structures' groups the user
        collapsed (a structure not seen before starts expanded)."""
        keep_current = self.current_name()
        keep_selected = set(self.selected_names())
        self.tree.blockSignals(True)
        self.tree.clear()
        for comp_name, sels in groups:
            group = QTreeWidgetItem([comp_name])
            group.setFlags(group.flags() & ~Qt.ItemIsSelectable)
            self.tree.addTopLevelItem(group)
            for name, count in sels:
                leaf = QTreeWidgetItem([f"{name}   ({count} atoms)"])
                leaf.setData(0, Qt.UserRole, name)
                group.addChild(leaf)
                if name in keep_selected:
                    leaf.setSelected(True)
                if name == keep_current:
                    # NoUpdate: restores which item has keyboard focus
                    # without perturbing the multi-selection just restored
                    # above (plain setCurrentItem would clear it first).
                    self.tree.setCurrentItem(leaf, 0, QItemSelectionModel.NoUpdate)
            group.setExpanded(comp_name not in self._collapsed_groups)
        self.tree.blockSignals(False)

    def current_name(self) -> Optional[str]:
        it = self.tree.currentItem()
        if it is None or it.parent() is None:   # nothing current, or a group header
            return None
        return it.data(0, Qt.UserRole)

    def selected_names(self) -> List[str]:
        """Names of every currently selected selection, in tree order --
        several with Ctrl/Shift+click, like a file explorer (group headers
        can't be selected)."""
        out = []
        for i in range(self.tree.topLevelItemCount()):
            group = self.tree.topLevelItem(i)
            for j in range(group.childCount()):
                leaf = group.child(j)
                if leaf.isSelected():
                    out.append(leaf.data(0, Qt.UserRole))
        return out

    def select(self, name: str) -> None:
        for i in range(self.tree.topLevelItemCount()):
            group = self.tree.topLevelItem(i)
            for j in range(group.childCount()):
                leaf = group.child(j)
                if leaf.data(0, Qt.UserRole) == name:
                    # Explicit ClearAndSelect, not plain setCurrentItem(leaf):
                    # its own default command is sensitive to the *ambient*
                    # keyboard modifiers at call time (Qt's normal click
                    # behavior), not necessarily empty just because this call
                    # didn't come from a click -- callers here always want
                    # exactly this one row selected, unconditionally.
                    self.tree.setCurrentItem(
                        leaf, 0,
                        QItemSelectionModel.SelectionFlag.ClearAndSelect
                        | QItemSelectionModel.SelectionFlag.Rows)
                    return

    def _on_collapsed(self, item: QTreeWidgetItem) -> None:
        if item.parent() is None:   # a group header, not a selection leaf
            self._collapsed_groups.add(item.text(0))

    def _on_expanded(self, item: QTreeWidgetItem) -> None:
        if item.parent() is None:
            self._collapsed_groups.discard(item.text(0))

    def _context_menu(self, pos) -> None:
        menu = self._build_context_menu(pos)
        if menu is not None:
            menu.exec(self.tree.viewport().mapToGlobal(pos))

    def _build_context_menu(self, pos) -> Optional[QMenu]:
        """The row-selection side effect and the menu itself, split out from
        showing it (``_context_menu``) so a test can trigger an action
        without going through a real, blocking popup."""
        item = self.tree.itemAt(pos)
        if item is None or item.parent() is None:   # empty space or a group header
            return None
        if not item.isSelected():
            self.tree.setCurrentItem(item)   # right-clicking an unselected row picks just it...
        # ...but right-clicking a row that's already part of a multi-selection
        # leaves the whole selection alone, so the menu acts on all of it --
        # the same convention a file explorer uses.
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        menu.addAction("Delete atoms", self._on_delete_atoms)
        setval_act = menu.addAction("Set value…", self._on_set_value)
        setval_act.setToolTip(_SET_VALUE_TOOLTIP)
        menu.addAction("Remove selection", self._on_remove_selection)
        menu.addSeparator()
        merge_act = menu.addAction("Merge selection", self._on_merge)
        n = len(self.selected_names())
        merge_act.setEnabled(n >= 2)
        merge_act.setToolTip(
            "Create a new structure combining every selected row's atoms "
            "(even across different structures) -- the same way the "
            "toolbar's Merge all/Merge selected does, just scoped to a "
            "selection. The originals are left exactly as they are."
            if n >= 2 else
            "Select 2 or more rows (Ctrl/Shift+click) to merge them into one new structure.")
        return menu

    # -- internal ----------------------------------------------------------
    def _on_create(self):
        expr = self.expr.text().strip()
        if not expr:
            return
        scope_kind = "current" if self.scope.currentIndex() == 0 else "all"
        self.createRequested.emit(expr, scope_kind, self.name.text().strip())

    def _on_selection_changed(self) -> None:
        self.activated.emit(self.selected_names())

    def _emit_for_selected(self, signal):
        names = self.selected_names()
        if names:
            signal.emit(names)

    def _on_delete_atoms(self):
        self._emit_for_selected(self.deleteAtomsRequested)
        self.name.clear()

    def _on_remove_selection(self):
        self._emit_for_selected(self.removeRequested)
        self.name.clear()

    def _on_merge(self):
        names = self.selected_names()
        if len(names) >= 2:
            self.mergeRequested.emit(names)

    def _on_set_value(self):
        names = self.selected_names()
        if not names:
            return
        dlg = SetAttributeValueDialog(self)
        if dlg.exec() == QDialog.Accepted:
            self.setValueRequested.emit(names, dlg.attr_key(), dlg.value())
