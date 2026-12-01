# Meta-analysis workspace: 5-step workflow embedded in AppWindow's stack.

from pathlib import Path
from kosmic import DEFAULT_FDR, MIN_STUDIES
from kosmic.gui.shared import dialogs
from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.widgets import CaptionLabel, SecondaryButton
from kosmic.gui.shared.widgets.dataset_overview import DatasetOverview
from kosmic.gui.shared.widgets.page_frame import PageActionBar, PageHeader

from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QAbstractItemView, QHeaderView,
    QLabel, QPushButton, QComboBox, QFileDialog,
    QFrame, QScrollArea, QStackedWidget, QTableWidget, QTableWidgetItem,
)
from PyQt6.QtCore import QSettings, Qt, pyqtSignal
from PyQt6.QtGui import QColor

from kosmic.gui.shared.theme import get_color

from kosmic.paths import meta_output_dir
from kosmic.meta_analysis.io import (
    load_de_results,
    load_study_de,
    require_se,
    discover_de_results,
    meta_selection_folder,
    meta_selection_path,
    MixedCountsError,
    selection_counts,
    split_cell_types,
)

# Choices in the Load Data cell-type box that are not cell types: the
# prompt shown until one is chosen, and the studies' whole-study results.
_CHOOSE = '__choose__'
_WHOLE_STUDY = '__whole__'

# The studies table on Load Data.
_COL_STUDY, _COL_RESULTS, _COL_CHOSEN, _COL_INCLUDE, _COL_REMOVE = range(5)


class MetaAnalysisWorkspace(QWidget):
    """
    Embeddable workspace for meta-analysis visualization.

    Contains all UI, state, and analysis logic.  Can be embedded directly
    in any parent layout (e.g. AppWindow's QStackedWidget) without creating
    a hidden QMainWindow.
    """

    status_message = pyqtSignal(str)
    log_message = pyqtSignal(str)  # routed to OutputPanel
    step_completed = pyqtSignal(int)
    data_status = pyqtSignal(str, str)  # (text, color) for sidebar status panel
    tab_changed = pyqtSignal(int)   # sidebar index of the newly active sub-page

    def __init__(self, parent=None):
        super().__init__(parent)

        self.settings = QSettings("KOSMIC", "KOSMIC")

        # Sidebar progress bar (wired externally by main.py)
        self.progress_bar = None
        self._step_completed = {}

        # Dataset state (populated by the Load Data page)
        self.datasets = []
        self.dataset_labels = []

        # Project folder (set by AppWindow.project_changed)
        self._project_folder = ""

        # The DE results _rescan_project loads: DESeq2's, the only method.
        self.de_method = 'DESeq2'

        self._setup_ui()
        self._load_settings()

    # Stack page constants -- index into self._master_stack.
    PAGE_SELECT           = 0
    PAGE_GENE_MA          = 1
    PAGE_ENRICHMENT       = 2
    PAGE_VALIDATION       = 3
    PAGE_METHODS          = 4

    # Sidebar step -> stack page: step i shows stack page _PAGE_MAP[i].
    _PAGE_MAP = (PAGE_SELECT, PAGE_GENE_MA, PAGE_ENRICHMENT, PAGE_VALIDATION,
                 PAGE_METHODS)

    # The sidebar steps.
    STEPS = (
        ("Load Data", "Picks the DE results to combine: one counts source and one cell type."),
        ("Gene Meta-Analysis", "Combines each gene's result across the studies."),
        ("Enrichment", "Finds the pathways most changed in the combined gene results (GSEA)."),
        ("Validation", "Checks how stable the combined result is, and whether other data agree with it."),
        ("Methods", "Lists the settings and references behind this meta-analysis, ready to copy into a methods section."),
    )
    # Headings in the workflow sidebar, by the index of their first step.
    WORKFLOW_GROUPS = {0: "Data", 1: "Analysis", 4: "Report"}

    def figure_inputs(self) -> dict:
        """The results the Figures workspace draws from (ADR-010).

        Keys: 'gene_results' (the pooled table of the latest run, or None),
        'gene_studies' (a list of (study name, DE table) for the current
        selection, as loaded from each study's DE file), 'selection' (the
        selection's folder name, e.g. the cell type) and 'project_folder'.

        The Enrichment step's last runs on the pooled gene list, None until
        one has run: 'gsea_library_results', 'gsea_library_details' and
        'gsea_library_name' (preranked GSEA), and
        'enrichment_ranking' (the pooled table the genes were taken from).
        """
        gene_page = getattr(self, '_gene_ma_page', None)
        enr_page = getattr(self, '_enrichment_page', None)
        ctx = enr_page.context if enr_page is not None else None
        return {
            'gsea_library_results': getattr(ctx, 'gsea_library_results', None),
            'gsea_library_details': getattr(ctx, 'gsea_library_details', None),
            'gsea_library_name': getattr(ctx, 'gsea_library_name', None),
            'enrichment_ranking': getattr(ctx, 'de_results', None),
            'gene_results': getattr(gene_page, '_meta_df', None),
            'gene_studies': [(d['name'], d['df']) for d in self.datasets],
            'selection': getattr(gene_page, '_run_output_selection', None)
            or getattr(gene_page, '_output_selection', None),
            'project_folder': self._project_folder or None,
        }

    def _setup_ui(self):
        """Setup the user interface. See PAGE_* constants for stack indices."""
        outer_layout = QVBoxLayout(self)
        outer_layout.setContentsMargins(0, 0, 0, 0)

        self._master_stack = QStackedWidget()
        outer_layout.addWidget(self._master_stack)

        # Page 0: Import Studies
        self._master_stack.addWidget(self._build_import_studies_page())

        # Page 1: Gene Meta-Analysis
        from kosmic.gui.meta_analysis.pages.gene_ma_page import GeneMAPage
        self._gene_ma_page = GeneMAPage()
        self._gene_ma_page.log_message.connect(self._log)
        # Live progress -> sidebar status panel during long runs.
        # On completion analysis_complete fires _update_data_status, which
        # restores the data-driven "Done: N/M significant" text.
        self._gene_ma_page.sidebar_status.connect(self.data_status.emit)
        self._gene_ma_page.analysis_complete.connect(
            self._on_gene_ma_analysis_complete)
        self._master_stack.addWidget(self._gene_ma_page)

        # Page 2: Enrichment. Hosts the DE
        # workspace's EnrichmentPage so both arms run the same code.
        from kosmic.gui.meta_analysis.pages.enrichment_step import (
            MetaEnrichmentPage)
        self._enrichment_page = MetaEnrichmentPage()
        self._enrichment_page.log_message.connect(self._log)
        self._master_stack.addWidget(self._enrichment_page)

        # Page 3: Validation.
        from kosmic.gui.meta_analysis.pages.validation_page import (
            ValidationPage)
        self._validation_page = ValidationPage()
        self._validation_page.log_message.connect(self._log)
        self._validation_page.loo_complete.connect(
            self._on_loo_complete)
        self._master_stack.addWidget(self._validation_page)

        # Page 4: Methods (last step, as in the DE workspace). Renders
        # the provenance every stage writes as it runs.
        from kosmic.gui.meta_analysis.pages.methods_page import (
            MetaMethodsPage)
        self._methods_page = MetaMethodsPage()
        self._master_stack.addWidget(self._methods_page)

        # ADR-020 stage 2: header and Previous / Continue.
        from kosmic.gui.shared.widgets import frame_workflow_page
        self._framed_pages = {}
        for step, page in ((self.PAGE_GENE_MA, self._gene_ma_page),
                           (self.PAGE_ENRICHMENT, self._enrichment_page),
                           (self.PAGE_VALIDATION, self._validation_page),
                           (self.PAGE_METHODS, self._methods_page)):
            frame_workflow_page(page, self.STEPS, step, self.switch_page)
            self._framed_pages[step] = page
        self.step_completed.connect(self._sync_continue)
        self._sync_continue()

        # Initial status
        self.status_message.emit("Ready — set a project directory to begin")

    # ------------------------------------------------------------------
    # Gene-level pages
    # ------------------------------------------------------------------

    def _build_import_studies_page(self) -> QWidget:
        """Page 1, Load Data: the DE results that feed the meta-analysis.

        ADR-001: studies with DE results are discovered from the project;
        external CSVs are the escape hatch. The studies are listed at once,
        one row each; choosing a cell type includes its result from every
        study that has one."""
        self._all_gene_datasets = []
        self._excluded_studies = set()
        #: The user has chosen or ticked something: a rescan keeps it.
        self._selection_touched = False

        # The page frame, as on the Load Data pages: header, a top-left
        # column at a width set by the window, the action bar at the foot.
        page = QWidget()
        outer = QVBoxLayout(page)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        header = PageHeader()
        header.set_text(
            "Load Data",
            "Picks the DE results to combine: one counts source and one cell type.")
        outer.addWidget(header)
        self._select_header = header

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)

        content = QWidget()
        lay = QVBoxLayout(content)
        lay.setContentsMargins(T.SPACE_LG, T.SPACE_LG, T.SPACE_LG, T.SPACE_LG)
        lay.setSpacing(T.SPACE_MD)

        # === Eligible studies card ===
        data_frame = QFrame()
        data_frame.setProperty("role", "dataset_card")
        data_frame.setMaximumWidth(DatasetOverview.COLUMN_MAX_WIDTH)
        data_layout = QVBoxLayout(data_frame)
        data_layout.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
        data_layout.setSpacing(T.SPACE_SM)

        data_title = QLabel("Studies with DE results")
        data_title.setProperty("role", "card_subtitle")
        data_layout.addWidget(data_title)
        self._rescan_btn = SecondaryButton("Rescan")
        self._rescan_btn.setToolTip(
            "Look for DE results again, e.g. after running DE on a study.")
        self._rescan_btn.clicked.connect(
            lambda: self._rescan_project(verbose=True))
        self.add_btn = SecondaryButton("Import external result...")
        self.add_btn.setToolTip("Add a DE results CSV from outside this project.")
        self.add_btn.clicked.connect(self._add_datasets)

        # One counts source (ADR-015: original and DecontX counts are
        # separate analyses) and one cell type at a time: pooling
        # fibroblasts with endothelium is not a meta-analysis. Choosing a
        # cell type includes it from every study that has it.
        choose_row = QHBoxLayout()
        choose_row.setSpacing(T.SPACE_SM)
        choose_row.addWidget(QLabel("Counts"))
        self._counts_combo = QComboBox()
        self._counts_combo.setToolTip(
            "The counts the study results were made on. Only results on\n"
            "the chosen counts are listed and pooled, and they are saved\n"
            "under meta_analysis/<counts>/.")
        self._counts_combo.currentIndexChanged.connect(self._on_counts_chosen)
        choose_row.addWidget(self._counts_combo, 1)
        choose_row.addSpacing(T.SPACE_MD)
        choose_row.addWidget(QLabel("Cell type"))
        self._cell_type_combo = QComboBox()
        self._cell_type_combo.setToolTip(
            "Choose a cell type to include it from every study that has it.\n"
            "Pooling is only meaningful within one cell type. Types found\n"
            f"in fewer than {MIN_STUDIES} studies cannot be pooled and are "
            "greyed out.")
        self._cell_type_combo.currentIndexChanged.connect(
            self._on_cell_type_chosen)
        choose_row.addWidget(self._cell_type_combo, 1)
        data_layout.addLayout(choose_row)

        # The studies, one row each, listed before anything is chosen.
        table = self._study_table = QTableWidget(0, 5)
        table.setHorizontalHeaderLabels(
            ["Study", "DE results", "Chosen cell type", "Include", ""])
        table.verticalHeader().setVisible(False)
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        table.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        table.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        head = table.horizontalHeader()
        head.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        for col in (_COL_STUDY, _COL_RESULTS, _COL_CHOSEN):
            head.setSectionResizeMode(col, QHeaderView.ResizeMode.Stretch)
        for col in (_COL_INCLUDE, _COL_REMOVE):
            head.setSectionResizeMode(col, QHeaderView.ResizeMode.ResizeToContents)
        table.itemChanged.connect(self._on_include_changed)
        data_layout.addWidget(table)

        self._select_summary = CaptionLabel(
            "Studies with differential-expression results are discovered "
            "from the project automatically.")
        self._select_summary.setWordWrap(True)
        data_layout.addWidget(self._select_summary)
        self._no_eligible_label = CaptionLabel(
            "No DE results found in this project yet. Run Differential "
            "Expression on a study first, or import an external result.")
        self._no_eligible_label.setWordWrap(True)
        data_layout.addWidget(self._no_eligible_label)

        data_row = QHBoxLayout()
        data_row.addWidget(data_frame, 1)
        data_row.addStretch(0)
        lay.addLayout(data_row)
        lay.addStretch(1)

        scroll.setWidget(content)
        outer.addWidget(scroll)

        bar = PageActionBar()
        bar.add_secondary(self._rescan_btn)
        bar.add_secondary(self.add_btn)

        def _confirm_and_continue():
            if self.datasets:
                self.mark_step_complete(0)  # Load Data
            self.switch_page(1)  # advance to Gene Meta-Analysis
        bar.set_continue("Gene Meta-Analysis", _confirm_and_continue,
                         "Go to the next step: pool gene effects across the studies.")
        bar.set_continue_enabled(False, "Include at least one study first.")
        outer.addWidget(bar)
        self._select_bar = bar
        return page

    def _log(self, message: str):
        """Add message to log."""
        self.log_message.emit(message)

    # ------------------------------------------------------------------
    # Project directory
    # ------------------------------------------------------------------

    def _rescan_project(self, verbose: bool = False):
        """Rescan the project directory for DE results and auto-load them.

        Changing project in any workspace triggers this scan in the
        background, so by default it logs one summary line. With
        *verbose* (the Rescan button) each loaded result is listed too.
        """
        if not self._project_folder:
            return

        discovered = discover_de_results(Path(self._project_folder))
        self._scan_signature = self._results_signature(discovered)
        if not discovered:
            self._log(f"No DE results found in {self._project_folder}")
            self.status_message.emit("No DE results found")
            return

        # Every DE result on the chosen counts (ADR-015).
        de_files = [e for e in discovered if e['file_type'] == 'de_results']
        to_load = self._results_on_chosen_counts(de_files)

        if not to_load:
            self._log(f"No loadable files found in {self._project_folder}")
            return

        # Group by accession — pick method matching user selection
        by_accession: dict[str, list] = {}
        for entry in to_load:
            acc = entry['accession']
            by_accession.setdefault(acc, []).append(entry)

        # The meta-analysis pools DESeq2 results only; a study without
        # one is not listed (no other DE method's result in its place).
        selected = []
        for acc, entries in by_accession.items():
            match = next((e for e in entries if e.get('de_method') == 'deseq2'), None)
            if match:
                selected.append(match)
            else:
                self._log(f"  {acc}: no DESeq2 result, not listed "
                          f"(has {entries[0].get('de_method', '?')})")

        # Rebuild the discovered pool; keep externally imported results
        externals = [d for d in getattr(self, '_all_gene_datasets', [])
                     if d.get('external')]
        self._all_gene_datasets = []

        for entry in selected:
            filepath = str(entry["path"])
            try:
                # For Welch EB files, the moderated SE where available.
                df = load_study_de(filepath, entry.get('de_method'))
                name = entry["accession"]
                self._all_gene_datasets.append({
                    'path': filepath, 'name': name, 'df': df,
                    'study': entry['analysis_folder'],
                    'counts': entry.get('counts')})
                if verbose:
                    self._log(f"Loaded: {name} ({len(df)} genes)")
            except Exception as e:
                self._log(f"Failed to load {filepath}: {e}")
        by_folder: dict[str, list] = {}
        for entry in to_load:
            by_folder.setdefault(entry['analysis_folder'], []).append(
                entry['accession'])
        cell_types = split_cell_types(by_folder)
        for d in self._all_gene_datasets:
            d['cell_type'] = cell_types.get(d['name'])
        self._all_gene_datasets.extend(externals)

        # Drop exclusions for studies that no longer exist
        names = {d['name'] for d in self._all_gene_datasets}
        self._excluded_studies &= names

        # Until the user chooses, the pool is the chosen cell type's
        # results and nothing else: with per-cell-type DE, ticking every
        # result would pool fibroblasts with endothelium. A project with
        # one kind of result (whole studies only) has it chosen for it.
        self._populate_cell_type_combo()
        if not self._selection_touched:
            self._select_group(self._cell_type_combo.currentData())
        self._render_study_table()
        self._apply_study_selection()
        self._log(f"Meta-analysis: found {len(by_accession)} DE result(s) "
                  f"from {len(by_folder)} studies")

    def _results_on_chosen_counts(self, de_files: list) -> list:
        """The DE results made on the counts chosen in the Counts box.

        Refills the box with the counts the project's results were made
        on, keeping the previous choice for this project when it is still
        there, else the counts most results were made on (the original
        counts on a tie). Studies with no result on the chosen counts are
        named in the output panel.
        """
        from kosmic.meta_analysis.io import counts_text
        from kosmic.paths import ORIGINAL_COUNTS_FOLDER

        combo = self._counts_combo
        # Keep the choice across rescans of one project, not into another.
        same_project = getattr(self, '_counts_project', None) == self._project_folder
        previous = combo.currentData() if combo.count() and same_project else None
        self._counts_project = self._project_folder
        found = {e.get('counts') for e in de_files}
        order = sorted((c for c in found if c),
                       key=lambda c: (c != ORIGINAL_COUNTS_FOLDER, c.lower()))
        if None in found:
            order.append(None)

        combo.blockSignals(True)
        combo.clear()
        for counts in order:
            n = len({e['analysis_folder'] for e in de_files
                     if e.get('counts') == counts})
            text = ("Original counts" if counts == ORIGINAL_COUNTS_FOLDER
                    else counts_text(counts))
            text = text[0].upper() + text[1:]
            combo.addItem(f"{text}  ({n} {'study' if n == 1 else 'studies'})",
                          counts or '')
        idx = combo.findData(previous) if previous is not None else -1
        if idx < 0 and order:
            # Most results first; 'order' puts the original counts first,
            # and max() keeps the first of equals.
            n = {c: sum(e.get('counts') == c for e in de_files) for c in order}
            idx = order.index(max(order, key=lambda c: n[c]))
        combo.setCurrentIndex(max(idx, 0))
        combo.blockSignals(False)
        combo.setEnabled(len(order) > 1)
        if not order:
            return de_files

        chosen = combo.currentData() or None
        kept = [e for e in de_files if e.get('counts') == chosen]
        without = sorted({e['analysis_folder'] for e in de_files}
                         - {e['analysis_folder'] for e in kept})
        if without:
            self._log(f"No DE results on {counts_text(chosen)} in: "
                      + ", ".join(without))
        return kept

    def _on_counts_chosen(self, _index=None):
        """Rebuild the pool from the results on the chosen counts."""
        self._rescan_project()

    @staticmethod
    def _results_signature(discovered) -> frozenset:
        """Which result files exist and when each last changed."""
        sig = set()
        for e in discovered:
            try:
                sig.add((str(e['path']), e['path'].stat().st_mtime_ns))
            except OSError:
                continue
        return frozenset(sig)

    def on_activated(self):
        """Rescan when DE results were added or rewritten since the last scan.

        DE run in this session writes its results while the Meta workspace
        is off screen; without this, Load Data still says it found
        none. A rescan reloads every result table, so it runs only when the
        set of files or their modification times changed.
        """
        if not self._project_folder:
            return
        discovered = discover_de_results(Path(self._project_folder))
        if self._results_signature(discovered) != getattr(
                self, '_scan_signature', None):
            self._rescan_project()

    def set_project_directory_external(self, folder: str):
        """Set project directory from AppWindow.project_changed."""
        if not folder or not Path(folder).is_dir():
            return
        self._project_folder = folder
        self.settings.setValue("meta/project_dir", folder)
        Path(folder, "meta_analysis").mkdir(exist_ok=True)
        self._log(f"Project directory set: {folder}")
        self.status_message.emit(f"Project: {Path(folder).name}")
        self._rescan_project()

    def _get_output_dir(self) -> Path | None:
        """Return the meta-analysis output directory, or None if not set."""
        if not self._project_folder:
            return None
        out = meta_output_dir(self._project_folder)
        out.mkdir(exist_ok=True)
        return out

    # ------------------------------------------------------------------
    # Dataset management
    # ------------------------------------------------------------------

    def _add_datasets(self):
        """Import an external DE results CSV (escape hatch; project
        studies are discovered automatically)."""
        files, _ = QFileDialog.getOpenFileNames(
            self,
            "Import External DE Results",
            "",
            "CSV Files (*.csv);;All Files (*)"
        )

        for filepath in files:
            try:
                df = load_de_results(filepath)
                require_se(df, filepath)
                name = Path(filepath).stem
                existing = next(
                    (d for d in self._all_gene_datasets if d['path'] == filepath),
                    None)
                if existing is not None:
                    existing['df'] = df
                    self._log(f"Reloaded: {name} ({len(df)} genes)")
                else:
                    self._all_gene_datasets.append(
                        {'path': filepath, 'name': name, 'df': df,
                         'external': True})
                    self._log(f"Imported external result: {name} ({len(df)} genes)")
            except Exception as e:
                dialogs.warning(self, "Error", f"Failed to load {filepath}:\n{str(e)}")

        self._render_study_table()
        self._apply_study_selection()

    def _remove_external(self, name: str):
        """Remove an externally imported result from the pool."""
        self._all_gene_datasets = [
            d for d in self._all_gene_datasets
            if not (d.get('external') and d['name'] == name)]
        self._excluded_studies.discard(name)
        self._render_study_table()
        self._apply_study_selection()

    def _on_include_changed(self, item) -> None:
        """A tick in the Include column."""
        name = item.data(Qt.ItemDataRole.UserRole)
        if item.column() != _COL_INCLUDE or not name:
            return
        self._selection_touched = True
        if item.checkState() == Qt.CheckState.Checked:
            self._excluded_studies.discard(name)
        else:
            self._excluded_studies.add(name)
        self._apply_study_selection()

    def _study_rows(self):
        """(study, {group: result}) per study folder in name order, then the
        imported results."""
        studies: dict[str, dict] = {}
        externals = []
        for d in self._all_gene_datasets:
            if d.get('external'):
                externals.append(d)
            else:
                studies.setdefault(d.get('study') or d['name'], {})[self._group_of(d)] = d
        return sorted(studies.items()), externals

    def _render_study_table(self):
        """One row per study: what DE results it has, its result for the
        chosen cell type, and whether that is included; then one row per
        imported result."""
        table = self._study_table
        group = self._cell_type_combo.currentData()
        chosen = group not in (None, _CHOOSE)
        table.setHorizontalHeaderLabels(
            ["Study", "DE results",
             self._group_label(group) if chosen else "Chosen cell type",
             "Include", ""])
        studies, externals = self._study_rows()
        table.blockSignals(True)
        table.setRowCount(len(studies) + len(externals))
        for r, (study, by_group) in enumerate(studies):
            n_types = sum(1 for g in by_group if g != _WHOLE_STUDY)
            has = (["Whole study"] if _WHOLE_STUDY in by_group else []) + (
                [f"{n_types} cell type{'s' if n_types != 1 else ''}"] if n_types else [])
            entry = by_group.get(group) if chosen else None
            if not chosen:
                result = "—"
            elif entry is None:
                result = "No result for this cell type"
            else:
                result = f"{len(entry['df']):,} genes"
            self._set_study_row(r, study, ", ".join(has), result, entry,
                                warn=chosen and entry is None)
        for i, d in enumerate(externals, start=len(studies)):
            self._set_study_row(i, d['name'], "Imported file",
                                f"{len(d['df']):,} genes", d, removable=True)
        table.blockSignals(False)
        rows = table.rowCount()
        table.setFixedHeight(table.horizontalHeader().sizeHint().height()
                             + rows * table.verticalHeader().defaultSectionSize() + 2)
        table.setVisible(rows > 0)
        self._no_eligible_label.setVisible(rows == 0)

    def _set_study_row(self, r, name, results, result, entry, *,
                       warn=False, removable=False):
        table = self._study_table
        cells = (QTableWidgetItem(name), QTableWidgetItem(results),
                 QTableWidgetItem(result))
        if warn:
            cells[2].setForeground(QColor(get_color('warning')))
        for col, item in zip((_COL_STUDY, _COL_RESULTS, _COL_CHOSEN), cells):
            table.setItem(r, col, item)
        include = QTableWidgetItem()
        if entry is None:
            include.setFlags(Qt.ItemFlag.NoItemFlags)
        else:
            include.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
            include.setCheckState(
                Qt.CheckState.Unchecked if entry['name'] in self._excluded_studies
                else Qt.CheckState.Checked)
            include.setData(Qt.ItemDataRole.UserRole, entry['name'])
        table.setItem(r, _COL_INCLUDE, include)
        table.removeCellWidget(r, _COL_REMOVE)
        table.setItem(r, _COL_REMOVE, QTableWidgetItem(""))
        if removable:
            btn = QPushButton("Remove")
            btn.setProperty("role", "row_action")
            btn.setToolTip("Take this imported result out of the list.")
            btn.clicked.connect(lambda _c=False, n=name: self._remove_external(n))
            table.setCellWidget(r, _COL_REMOVE, btn)

    def included(self) -> list[str]:
        """The names ticked in the Include column, top to bottom."""
        table = self._study_table
        out = []
        for r in range(table.rowCount()):
            item = table.item(r, _COL_INCLUDE)
            if item is not None and item.checkState() == Qt.CheckState.Checked:
                out.append(item.data(Qt.ItemDataRole.UserRole))
        return out

    @staticmethod
    def _group_of(d) -> str:
        """The cell-type box choice a project result belongs to."""
        return d.get('cell_type') or _WHOLE_STUDY

    @staticmethod
    def _group_label(group) -> str:
        return "Whole study" if group == _WHOLE_STUDY else str(group)

    def _populate_cell_type_combo(self):
        """Offer each cell type once, with the number of studies that have it.

        "Choose a cell type..." comes first unless the project has one kind
        of result. Keeps the current choice across a rescan when it still
        exists. Choices found in fewer than MIN_STUDIES studies are shown
        but disabled, since the pooling step would refuse them.
        """
        combo = self._cell_type_combo
        previous = combo.currentData()
        counts: dict[str, int] = {}
        for d in self._all_gene_datasets:
            if not d.get('external'):
                g = self._group_of(d)
                counts[g] = counts.get(g, 0) + 1

        combo.blockSignals(True)
        combo.clear()
        if len(counts) != 1:
            combo.addItem("Choose a cell type...", _CHOOSE)
        order = ([_WHOLE_STUDY] if _WHOLE_STUDY in counts else []) + sorted(
            g for g in counts if g != _WHOLE_STUDY)
        model = combo.model()
        for g in order:
            n = counts[g]
            combo.addItem(f"{self._group_label(g)}  ({n} {'study' if n == 1 else 'studies'})", g)
            if n < MIN_STUDIES:
                model.item(combo.count() - 1).setEnabled(False)
        idx = combo.findData(previous) if previous is not None else -1
        combo.setCurrentIndex(idx if idx >= 0 else 0)
        combo.blockSignals(False)

    def _select_group(self, group) -> None:
        """Include the chosen group's result from every study, and no
        other project result; imported results keep their ticks."""
        externals = {d['name'] for d in self._all_gene_datasets if d.get('external')}
        self._excluded_studies = {
            d['name'] for d in self._all_gene_datasets
            if not d.get('external') and (group in (None, _CHOOSE)
                                          or self._group_of(d) != group)
        } | (self._excluded_studies & externals)

    def _on_cell_type_chosen(self, _index=None):
        """Include the chosen cell type from every study that has it."""
        group = self._cell_type_combo.currentData()
        if group not in (None, _CHOOSE):
            self._selection_touched = True
            self._select_group(group)
            self._apply_study_selection()
        self._render_study_table()

    def _apply_study_selection(self):
        """Rebuild the working dataset lists from the pool minus exclusions."""
        excluded = self._excluded_studies
        self.datasets = [d for d in self._all_gene_datasets
                         if d['name'] not in excluded]
        self.dataset_labels = [d['name'] for d in self.datasets]

        n_all = len(self._all_gene_datasets)
        n_sel = len(self.datasets)
        if n_all == 0:
            self._select_summary.setText(
                "Studies with differential-expression results are "
                "discovered from the project automatically.")
        elif n_sel == 0:
            self._select_summary.setText(
                "Nothing included yet. Pooling is only meaningful within one "
                "cell type: choose one in the Cell type box to include it from "
                "every study that has it.")
        else:
            head = f"{n_sel} {'study' if n_sel == 1 else 'studies'} included"
            try:
                where = f"results go to meta_analysis/{self.output_selection}/"
            except MixedCountsError as e:
                where = str(e)
            self._select_summary.setText(f"{head} · {where}")
        self.status_message.emit(f"{n_sel} of {n_all} dataset(s) selected")
        self._select_bar.set_continue_enabled(n_sel > 0, "Include at least one study first.")
        if n_sel:
            self._select_header.set_status('completed', f"{n_sel} included")
        else:
            self._select_header.set_status('not_run', "None included")














    # ------------------------------------------------------------------
    # Page switching (driven by sidebar workflow steps)
    # ------------------------------------------------------------------
    def current_stack_page(self) -> int:
        """Index of the currently visible page in the master stack."""
        return self._master_stack.currentIndex()

    @property
    def project_folder(self) -> str:
        """Currently selected parent folder containing study subfolders."""
        return self._project_folder

    @property
    def output_selection(self) -> str:
        """Folder under meta_analysis/ for the current selection:
        '<counts>/<cell type>' (ADR-007, ADR-015).

        The cell type is the selected project results'; external imports
        have none and do not count. The counts are those the results were
        made on, 'unspecified_counts' when an external import or a result
        whose counts are not known is selected. Raises MixedCountsError for
        results on different counts, which the Counts box prevents.
        """
        cell = meta_selection_folder(
            [d.get('cell_type') for d in self.datasets if not d.get('external')])
        return meta_selection_path(selection_counts(self.datasets), cell)

    @property
    def selected_study_folders(self) -> list:
        """Study folders of the selected project results, for the Methods step."""
        return sorted({d['study'] for d in self.datasets
                       if not d.get('external') and d.get('study')})

    def iter_completed_steps(self):
        """Yield '(step_index, done)' for every workflow step."""
        return self._step_completed.items()

    @property
    def gene_ma_page(self):
        """The consensus meta-analysis page (used by the MA plot dialog)."""
        return self._gene_ma_page

    def _sync_continue(self, *_):
        from kosmic.gui.shared.widgets import sync_continue_emphasis
        sync_continue_emphasis(self._framed_pages, self._step_completed)
        self._select_bar.set_continue_emphasis(
            bool(self._step_completed.get(self.PAGE_SELECT)))

    def mark_step_complete(self, step_index: int):
        """Mark a workflow step as complete (shows tick in sidebar)."""
        self._step_completed[step_index] = True
        self.step_completed.emit(step_index)
        # Refresh status text for current page
        self._update_data_status(self.current_stack_page())

    def _update_data_status(self, stack_page: int):
        """
        Emit contextual guidance for the sidebar status panel.

        Parameter is a STACK page index (not sidebar step index); see
        the PAGE_* constants.
        """
        n_ds = len(self.datasets)

        if stack_page == self.PAGE_SELECT:
            if n_ds > 0:
                self.data_status.emit(
                    f"{n_ds} studies. Click Continue.", '#4CAF50')
            elif not self._project_folder:
                self.data_status.emit("Open a project first.", '#FF9800')
            elif self._all_gene_datasets:
                self.data_status.emit(
                    "Choose a cell type to select its studies.", '#FF9800')
            else:
                self.data_status.emit(
                    "No DE results in this project yet.", '#FF9800')

        elif stack_page == self.PAGE_GENE_MA:
            meta_df = getattr(self._gene_ma_page, '_meta_df', None)
            if meta_df is not None and len(meta_df) > 0:
                fdr = meta_df['fdr'].values.astype(float)
                n_sig = int((fdr < DEFAULT_FDR).sum())
                keys = getattr(self._gene_ma_page, '_method_keys', None) or []
                word = 'pass' if keys == ['vote_count'] else 'significant'
                self.data_status.emit(
                    f"Done: {n_sig}/{len(meta_df)} {word}.",
                    '#4CAF50')
            else:
                self.data_status.emit(
                    "Configure and run.", '#2196F3')

    def get_page_map(self):
        """Return the sidebar-step -> stack-page map."""
        return self._PAGE_MAP

    def _on_gene_ma_analysis_complete(self):
        """
        Refresh sidebar status + tick the matching workflow step.

        The sidebar step that maps to 'GeneMAPage' differs per mode.
        """
        self._update_data_status(self.PAGE_GENE_MA)
        page_map = self.get_page_map()
        if self.PAGE_GENE_MA in page_map:
            self.mark_step_complete(page_map.index(self.PAGE_GENE_MA))

        # Enrichment and Validation are downstream steps now, so they
        # are told the run finished rather than reading this page.
        context = self._gene_ma_page.get_run_context()
        self._enrichment_page.set_meta_results(
            context.get('meta_df'), run_stem=context.get('run_stem'),
            method_dfs=context.get('method_dfs'),
            method_keys=context.get('run_method_keys'))
        self._validation_page.set_run_context(context)

    def _on_loo_complete(self, result):
        """GeneMAPage keeps the run's results, so hand it back."""
        self._gene_ma_page.cache_loo_result(result)

    def _stack_page_name(self, stack_page: int) -> str:
        names = {
            self.PAGE_SELECT: "Import Studies",
            self.PAGE_GENE_MA: "Gene Meta-Analysis",
            self.PAGE_ENRICHMENT: "Enrichment",
            self.PAGE_VALIDATION: "Validation",
            self.PAGE_METHODS: "Methods",
        }
        return names.get(stack_page, "")

    def switch_page(self, sidebar_index: int):
        """
        Switch to the workflow step at the given sidebar index.

        The sidebar index is translated through the page map to a stack
        page index.
        """
        page_map = self.get_page_map()
        if not (0 <= sidebar_index < len(page_map)):
            return
        stack_page = page_map[sidebar_index]
        self._master_stack.setCurrentIndex(stack_page)

        self.status_message.emit(self._stack_page_name(stack_page))
        self._update_data_status(stack_page)
        self.tab_changed.emit(sidebar_index)

        # Page-specific activation
        if stack_page == self.PAGE_METHODS:
            # Re-read on every visit: stages are written as they run, and
            # a study may have been reprocessed in another workspace.
            self._methods_page.set_project(
                self._project_folder, self.selected_study_folders,
                selection=self.output_selection)
        elif stack_page == self.PAGE_ENRICHMENT:
            self._enrichment_page.progress_bar = self.progress_bar
            self._enrichment_page.set_project_folder(
                self._project_folder, selection=self._run_selection())
        elif stack_page == self.PAGE_VALIDATION:
            self._validation_page.progress_bar = self.progress_bar
            self._validation_page.set_project_folder(
                self._project_folder, selection=self._run_selection())
            self._validation_page.set_studies(self.datasets)
        elif stack_page == self.PAGE_GENE_MA:
            self._gene_ma_page.progress_bar = self.progress_bar
            self._gene_ma_page.set_datasets(
                self.datasets, self.dataset_labels, self._project_folder,
                output_selection=self.output_selection)

    def _run_selection(self):
        """Output folder of the last pooling run, else the current selection."""
        return self._gene_ma_page.run_output_selection or self.output_selection

    def refresh_theme(self):
        """Nothing here needs restyling beyond the global stylesheet."""

    def _load_settings(self):
        """Load saved settings and auto-scan if a directory was saved."""
        saved_dir = self.settings.value("meta/project_dir", "")
        if saved_dir and Path(saved_dir).is_dir():
            self._project_folder = saved_dir
            self._rescan_project()

