# The Methods Comparison workspace's one page (ADR-021).
#
# Laid out as the DE and Meta-Analysis pages are: the results in tabs on
# the left; on the right a settings panel with the counts source (shown
# when the project has more than one), the cell type shown, the saved
# run's state and what it left out, and, pinned at its foot, Run
# Comparison.
#
# A run reads the saved DE and meta-analysis results of every cell type on
# the counts, makes every table and saves them in the counts folder
# (kosmic.comparison.run, kosmic.comparison.saving); nothing is fitted,
# pooled or corrected. The page shows one cell type at a time: the Cell
# type list only chooses whose rows of the saved tables are shown. A
# merged run whose design differs from the studies' is used, and its
# differences are shown on the Inputs tab (ADR-021 §4).

from __future__ import annotations

from typing import Optional

from PyQt6.QtCore import Qt
from PyQt6.QtWidgets import (
    QAbstractItemView, QComboBox, QFrame, QHBoxLayout, QHeaderView, QLabel, QScrollArea,
    QSizePolicy, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget,
)

from kosmic.comparison.tables import GENE_SET, RULE_TEXT
from kosmic.gui.de_analysis.panel import form_rows, group_title, section
from kosmic.gui.shared import run_worker
from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.widgets import (
    CopyableTableWidget, HintLabel, PrimaryButton, SidebarPage, StatusLabel,
)
from kosmic.gui.shared.widgets.step_bar import (
    STAGE_PAGE_MARGINS, settings_panel, stage_screen,
)

#: Shown in place of the tables while nothing is saved on the counts.
NO_RUN_TEXT = ("No comparison is saved on these counts. Run Comparison compares every "
               "cell type that has a saved meta-analysis run and saves the tables.")


class _FitTable(CopyableTableWidget):
    """A results table as wide as its tab and as tall as its rows: each
    column fits its contents, and the width left over is shared among the
    number columns. Wider contents than the tab scroll sideways."""

    def __init__(self):
        super().__init__(0, 0)
        self.first_number = 1
        self.verticalHeader().setVisible(False)
        self.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        # As tall as its rows (and no taller), so it ends after the last one.
        self.setSizeAdjustPolicy(QAbstractItemView.SizeAdjustPolicy.AdjustToContents)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Maximum)

    def fit(self) -> None:
        self.resizeColumnsToContents()
        n = self.columnCount()
        numbers = list(range(min(self.first_number, n), n))
        spare = self.viewport().width() - sum(self.columnWidth(c) for c in range(n))
        if numbers and spare > 0:
            for c in numbers:
                self.setColumnWidth(c, self.columnWidth(c) + spare // len(numbers))

    def resizeEvent(self, event):       # noqa: N802 (Qt's name)
        super().resizeEvent(event)
        self.fit()


def _table() -> _FitTable:
    return _FitTable()


def _fill(table, headers, rows, first_number: int = 1) -> None:
    """Fill ``table``; columns from ``first_number`` on are right-aligned numbers."""
    table.setColumnCount(len(headers))
    table.setHorizontalHeaderLabels(headers)
    table.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            item = QTableWidgetItem(value)
            if c >= first_number:
                item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            table.setItem(r, c, item)
    table.first_number = first_number
    table.fit()


def _num(value, fmt='{:,}') -> str:
    try:
        if value != value:   # NaN
            return '–'
        return fmt.format(value)
    except (TypeError, ValueError):
        return '–'


def _text(value) -> str:
    """A CSV cell as text: '' for an empty (NaN) cell."""
    return '' if value is None or value != value else str(value).strip()


def _selectable(label: QLabel) -> QLabel:
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    return label


def _tab(hint: QLabel, body: QWidget) -> QWidget:
    """A results tab: a line on what it shows, then its table."""
    w = QWidget()
    lay = QVBoxLayout(w)
    lay.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
    lay.setSpacing(T.SPACE_SM)
    lay.addWidget(hint)
    if isinstance(body, _FitTable):
        # The table ends after its last row; the space below it stays empty.
        lay.addWidget(body)
        lay.addStretch(1)
    else:
        lay.addWidget(body, 1)
    return w


class ComparePage(SidebarPage):
    """Merged pseudobulk and the meta-analysis methods, compared from their
    saved results; one cell type shown at a time."""

    help_id = "comparison/index"

    def __init__(self, workspace):
        super().__init__()
        self.workspace = workspace
        self.project = None
        self.counts_list: list = []
        self.cell_types: list = []   # folders a run would compare or list as left out
        self._every = None           # the saved comparison of every cell type on the counts shown
        self._run_worker = None
        # Every worker started, until it finishes: a QThread destroyed while
        # running aborts the process.
        self._workers: list = []
        self._build()
        self._refresh_enabled()

    # -- layout ----------------------------------------------------------------

    def _build(self):
        # No side panel of the page's own: the settings go in an outlined
        # panel to the right of the results, as on the DE and Meta pages.
        self.splitter.widget(0).hide()
        self.content_layout.setContentsMargins(*STAGE_PAGE_MARGINS)

        self.tabs = QTabWidget()
        self.rule_label = _selectable(HintLabel(""))
        self.summary_table = _table()
        self.tabs.addTab(self._genes_called_tab(), "Genes Called")
        self.pairwise_hint = HintLabel(
            "A in B: the percentage of the genes method A calls that method B also calls. "
            "Same direction: the share of the genes both call that they change in the "
            "same direction. Rank correlation: Spearman's correlation of the two "
            "methods' ranks over the genes compared.")
        self.pairwise_hint.setWordWrap(True)
        self.pairwise_table = _table()
        self.tabs.addTab(_tab(self.pairwise_hint, self.pairwise_table), "Agreement")
        self.groups_hint = HintLabel(
            "Each row counts the genes called by these methods and by no other method.")
        self.groups_hint.setWordWrap(True)
        self.groups_table = _table()
        self.tabs.addTab(_tab(self.groups_hint, self.groups_table), "Method Groups")
        inputs = QWidget()
        in_lay = QVBoxLayout(inputs)
        in_lay.setContentsMargins(0, 0, 0, 0)
        in_lay.setSpacing(T.SPACE_MD)
        self.sources_label = _selectable(QLabel(""))
        in_lay.addWidget(self.sources_label)
        self.missing_label = _selectable(StatusLabel("", state='warning'))
        in_lay.addWidget(self.missing_label)
        in_lay.addStretch()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(inputs)
        inputs_hint = HintLabel("The saved results each method was read from, and anything "
                                "left out of this cell type's comparison.")
        inputs_hint.setWordWrap(True)
        self.tabs.addTab(_tab(inputs_hint, scroll), "Inputs")

        self._panel = QWidget()
        panel_lay = QVBoxLayout(self._panel)
        panel_lay.setContentsMargins(T.SPACE_SM, 0, T.SPACE_SM, 0)
        panel_lay.setSpacing(0)
        self.counts_combo = QComboBox()
        self.counts_combo.setToolTip("The counts the DE and meta-analysis results were made on.")
        self.counts_combo.currentIndexChanged.connect(self._on_counts_changed)
        self._counts_row = QWidget()
        self._counts_row.setLayout(form_rows([("Counts", self.counts_combo)], label_width=64))
        self.cell_type_combo = QComboBox()
        self.cell_type_combo.setToolTip(
            "The cell type whose saved comparison is shown.\n"
            "Run Comparison compares every cell type at once.")
        self.cell_type_combo.currentIndexChanged.connect(self._on_cell_type_changed)
        cell_row = QWidget()
        cell_row.setLayout(form_rows([("Cell type", self.cell_type_combo)], label_width=64))
        panel_lay.addWidget(section("Show", None, [self._counts_row, cell_row]))
        self.intro = _selectable(HintLabel(""))
        self.run_state = _selectable(QLabel(""))
        self.left_out_label = _selectable(HintLabel(""))
        panel_lay.addWidget(section("Comparison", None,
                                    [self.intro, self.run_state, self.left_out_label]))
        panel_lay.addStretch()
        self.status = _selectable(StatusLabel(""))
        self.run_btn = PrimaryButton("Run Comparison")
        self.run_btn.setToolTip("Compares every cell type on these counts and saves the "
                                "tables.")
        self.run_btn.clicked.connect(self._on_run)
        panel = settings_panel(self._panel, width=340)
        panel.actions.add(self.status, primary=True)
        panel.actions.add(self.run_btn, primary=True)
        self.content_layout.addWidget(stage_screen(self.tabs, panel), 1)
        self._show(None)

    def _genes_called_tab(self) -> QWidget:
        """The genes each method calls; under it, two methods chosen,
        compared: the genes both call and the genes only one calls."""
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
        lay.setSpacing(T.SPACE_SM)
        lay.addWidget(self.rule_label)
        lay.addWidget(self.summary_table)
        lay.addSpacing(T.SPACE_LG)
        lay.addWidget(group_title("Compare two methods"))
        row = QHBoxLayout()
        row.setSpacing(T.SPACE_SM)
        self.method_a_combo, self.method_b_combo = QComboBox(), QComboBox()
        for text, combo in (("Method A", self.method_a_combo), ("Method B", self.method_b_combo)):
            combo.currentIndexChanged.connect(self._show_two_methods)
            row.addWidget(QLabel(text))
            row.addWidget(combo)
            row.addSpacing(T.SPACE_MD)
        row.addStretch()
        lay.addLayout(row)
        self.two_methods_table = _table()
        lay.addWidget(self.two_methods_table)
        lay.addStretch(1)
        return w

    # -- state -----------------------------------------------------------------

    def counts(self) -> Optional[str]:
        return self.counts_combo.currentData()

    def cell_type_folder(self) -> Optional[str]:
        """The cell type shown (its folder name), or None."""
        return self.cell_type_combo.currentData()

    def _busy(self) -> bool:
        return self._run_worker is not None and self._run_worker.isRunning()

    def _start(self, worker, **callbacks):
        self._workers.append(worker)
        worker.finished.connect(lambda w=worker: self._workers.remove(w)
                                if w in self._workers else None)
        return run_worker(worker, **callbacks)

    def _refresh_enabled(self):
        self.run_btn.setEnabled(self.project is not None and self.counts() is not None
                                and bool(self.cell_types) and not self._busy())

    def _counts_path(self):
        from kosmic.comparison.saving import counts_folder
        if self.project is None or self.counts() is None:
            return None
        return counts_folder(self.project, self.counts())

    def _folder_path(self, folder: Optional[str]):
        from kosmic.comparison.saving import cell_type_folder
        if self.project is None or self.counts() is None or not folder:
            return None
        return cell_type_folder(self.project, self.counts(), folder)

    def _header_status(self, status: Optional[str], text: Optional[str] = None):
        if self.page_header is not None:
            self.page_header.set_status(status, text)

    # -- project and choices -----------------------------------------------------

    def set_project(self, project):
        """Show ``project``'s counts sources and saved cell types, keeping
        the choice when it is still offered."""
        from kosmic.comparison.run import counts_sources
        self.project = project
        sources = counts_sources(project) if project is not None else []
        current = self.counts()
        self.counts_list = sources
        self.counts_combo.blockSignals(True)
        self.counts_combo.clear()
        for c in sources:
            self.counts_combo.addItem(c.replace('_', ' '), c)
        if current in sources:
            self.counts_combo.setCurrentIndex(sources.index(current))
        self.counts_combo.blockSignals(False)
        # A choice that changes nothing is hidden, not greyed out.
        self._counts_row.setVisible(len(sources) > 1)
        if project is None:
            self.intro.setText("Open a project to compare merged pseudobulk with the "
                               "meta-analysis methods.")
        elif not sources:
            self.intro.setText("No cell type has a saved meta-analysis run. Run Gene "
                               "Meta-Analysis per cell type first.")
        else:
            self.intro.setText("Run Comparison reads the saved merged pseudobulk and "
                               "meta-analysis results of every cell type and saves the "
                               "tables in the project's methods_comparison folder.")
        self._on_counts_changed()

    def _on_counts_changed(self, *_):
        from kosmic.comparison.saving import load_tables, saved_tables
        from kosmic.comparison.tables import cell_type_folders
        current = self.cell_type_folder()
        has_counts = self.project is not None and self.counts() is not None
        self.cell_types = cell_type_folders(self.project, self.counts()) if has_counts else []
        every = self._counts_path()
        self._every = load_tables(every) if every is not None else None
        # Only cell types with tables of this version are offered; the ones
        # a run left out are named under the run's state.
        saved = ([name for _c, name in saved_tables(self.project, self.counts())]
                 if has_counts else [])
        self.cell_type_combo.blockSignals(True)
        self.cell_type_combo.clear()
        for f in saved:
            self.cell_type_combo.addItem(f.replace('_', ' '), f)
        self.cell_type_combo.setCurrentIndex(max(self.cell_type_combo.findData(current), 0))
        self.cell_type_combo.blockSignals(False)
        self.cell_type_combo.setEnabled(bool(saved))
        self._show_run_state()
        self._on_cell_type_changed()

    def _show_run_state(self):
        """When the comparison on these counts was saved, and what it left out."""
        every = self._every
        if every is None:
            self.run_state.setText("Not run on these counts." if self.cell_types else "")
            self.left_out_label.setText("")
            self._header_status('not_run' if self.cell_types else None)
            return
        n = len(every.params.get('cell_types') or [])
        saved = str(every.params.get('saved', '')).replace('T', ' ')[:16]
        self.run_state.setText(f"{n} cell types compared. Saved {saved}.")
        lines = []
        for r in (every.skipped.itertuples() if every.skipped is not None else []):
            method = _text(r.method)
            what = f"{r.cell_type}, {method}" if method else r.cell_type
            lines.append(f"{what}: {_text(r.reason).split('. ')[0].rstrip('.')}.")
        self.left_out_label.setText(("Left out:\n" + '\n'.join(lines)) if lines else "")
        self._header_status('completed', f"{n} cell types")

    def _on_cell_type_changed(self, *_):
        self.status.setText("")
        self._load_saved()
        self._refresh_enabled()

    def _load_saved(self):
        from kosmic.comparison.saving import earlier_comparison, load_tables
        folder = self._folder_path(self.cell_type_folder())
        tables = load_tables(folder) if folder is not None else None
        self.workspace.set_tables(tables)
        root = self._counts_path()
        earlier = tables is None and root is not None and earlier_comparison(root)
        self._show(tables, earlier=earlier)

    # -- running ---------------------------------------------------------------

    def _on_run(self):
        if self.project is None or self.counts() is None:
            return
        self.status.set_state('info')
        self.status.setText("Running...")
        self._header_status('running')
        self.workspace.status_message.emit("Running the methods comparison...")
        self._run_worker = self._start(
            _comparison_worker(self.project, self.counts()),
            on_finished=self._on_run_finished, on_failed=self._on_failed,
            on_progress=self.workspace.log_message.emit)
        self._refresh_enabled()

    def _on_run_finished(self, _folder):
        self._on_counts_changed()
        self.status.set_state('success')
        self.status.setText("Comparison saved.")
        self.workspace.status_message.emit("Methods comparison saved.")
        self._refresh_enabled()

    def _on_failed(self, message):
        first = message.splitlines()[0] if message else "Failed."
        self.status.set_state('error')
        self.status.setText(first)
        self.workspace.log_message.emit(message)
        self._show_run_state()
        self._refresh_enabled()

    # -- display -----------------------------------------------------------------

    def _show(self, tables, earlier: bool = False):
        if tables is None:
            text = NO_RUN_TEXT if self.cell_types else ""
            if earlier:
                text = ("The comparisons saved here were made by an earlier KOSMIC and have "
                        "no tables of this version. Run the comparison again.")
            self.rule_label.setText(text)
            self.sources_label.setText("")
            self.missing_label.setVisible(False)
            self._fill_method_choices(None)
            for t in (self.summary_table, self.pairwise_table, self.groups_table,
                      self.two_methods_table):
                _fill(t, [], [])
            return
        self.rule_label.setText(
            f"{tables.params.get('n_genes_compared', 0):,} genes compared: {GENE_SET}. "
            f"A call: {RULE_TEXT}.")
        _fill(self.summary_table,
              ['Method', 'Genes compared', 'Tested', 'Called', 'Called (%)',
               'Up', 'Down', 'Same direction in\nall studies (%)', 'Median |log2FC|\n(REML)'],
              [[r['label'], _num(r['genes compared']), _num(r['n tested']),
                _num(r['n called']), _num(r['% of genes compared'], '{:.1f}'),
                _num(r['n up']), _num(r['n down']),
                _num(r.get('% same direction'), '{:.1f}'),
                _num(r.get('median abs reml log2fc'), '{:.2f}')]
               for _i, r in tables.summary.iterrows()])
        self._fill_method_choices(tables)
        _fill(self.pairwise_table,
              ['Method A', 'Method B', 'A calls', 'B calls', 'Both call',
               'A in B (%)', 'B in A (%)', 'Jaccard', 'Same\ndirection', 'Rank\ncorrelation'],
              [[r['label_a'], r['label_b'], _num(r['n_a']), _num(r['n_b']),
                _num(r['n_both']), _num(r['pct_a_in_b'], '{:.1f}'),
                _num(r['pct_b_in_a'], '{:.1f}'), _num(r['jaccard'], '{:.2f}'),
                _num(r['direction_concordance'], '{:.0%}'), _num(r['spearman'], '{:.2f}')]
               for _i, r in tables.pairwise.iterrows()], first_number=2)
        groups = tables.method_groups
        if groups is not None:
            labels = tables.labels
            _fill(self.groups_table,
                  ['Called by exactly these methods', 'Genes', 'Same\ndirection',
                   'Median |log2FC|\n(REML)', 'Median I²', 'No single\nstudy'],
                  [[' + '.join(labels.get(m, m) for m in str(r.methods).split(' + ')),
                    _num(r.genes), _num(r.same_direction, '{:.0%}'),
                    _num(r.median_abs_reml_effect, '{:.2f}'), _num(r.median_i2, '{:.2f}'),
                    _num(r.no_single_study, '{:.0%}')]
                   for r in groups.itertuples()])
        else:
            _fill(self.groups_table, [], [])
        self._show_sources(tables)

    def _fill_method_choices(self, tables):
        """The two method lists: every method of the cell type, keeping the
        methods chosen when they are still offered; REML and SumRank, else
        the first two, otherwise."""
        methods = list(tables.methods) if tables is not None else []
        labels = tables.labels if tables is not None else {}
        defaults = ['ma_reml', 'ma_sumrank'] if {'ma_reml', 'ma_sumrank'} <= set(methods) \
            else methods[:2]
        for i, combo in enumerate((self.method_a_combo, self.method_b_combo)):
            current = combo.currentData()
            combo.blockSignals(True)
            combo.clear()
            for m in methods:
                combo.addItem(labels.get(m, m), m)
            pick = current if current in methods else (defaults[i] if i < len(defaults)
                                                       else None)
            combo.setCurrentIndex(max(combo.findData(pick), 0))
            combo.blockSignals(False)
        self._show_two_methods()

    def _show_two_methods(self, *_):
        from kosmic.comparison.saving import two_method_rows
        tables = self.workspace.tables
        a, b = self.method_a_combo.currentData(), self.method_b_combo.currentData()
        rows = (two_method_rows(tables, a, b)
                if tables is not None and a is not None and b is not None and a != b
                else None)
        if rows is None:
            _fill(self.two_methods_table, [], [])
            return
        _fill(self.two_methods_table,
              ['Genes called by', 'Called', 'Called (%)', 'Up', 'Down',
               'Same direction in\nall studies (%)', 'Median |log2FC|\n(REML)'],
              [[r['label'], _num(r['n called']), _num(r['% of genes compared'], '{:.1f}'),
                _num(r['n up']), _num(r['n down']), _num(r['% same direction'], '{:.1f}'),
                _num(r['median abs reml log2fc'], '{:.2f}')]
               for _i, r in rows.iterrows()])

    def _show_sources(self, tables):
        """Where each result was read from, and what was left out and why."""
        params = tables.params
        lines = [f"{m['label']}: {m['note']}" for m in params.get('methods') or []]
        merged = params.get('merged') or {}
        lines.append(f"Merged pseudobulk design: {merged.get('design_formula', '–')}")
        if params.get('studies'):
            lines.append(f"Studies: {', '.join(params['studies'])}")
        problems = [f"- {m['method']} left out: {m['reason']}"
                    for m in params.get('missing') or []]
        diffs = merged.get('design_differences') or []
        if diffs:
            problems.append("- Merged pseudobulk was read although its design differs "
                            "from the studies': " + ' '.join(diffs))
        problems += [f"- {w}" for w in merged.get('design_warnings') or []]
        self.sources_label.setText('\n\n'.join(lines))
        self.missing_label.setText('\n'.join(problems))
        self.missing_label.setVisible(bool(problems))


def _comparison_worker(*args):
    from kosmic.gui.comparison.workers import ComparisonWorker
    return ComparisonWorker(*args)
