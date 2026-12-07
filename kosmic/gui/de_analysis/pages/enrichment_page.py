# Enrichment Page: preranked GSEA of every tested gene against a gene-set
# library (the bundled MSigDB Hallmark sets, or one downloaded from Enrichr,
# which includes KEGG, Reactome and the GO libraries).
#
# In the DE workspace the page works on the gene DE run chosen in the run
# bar (ADR-016): genes are ranked by the run's DESeq2 Wald statistic, the
# results are saved in that run's folder and, when another run is chosen,
# the page clears what it shows and shows that run's saved results. The
# Meta-Analysis workspace hosts the same page on the pooled gene list,
# ranked by the pooled z-statistic, and has no run bar.
#
# One screen, as Gene DE and Pathway DE: the bar plot (and the table) on
# the left, the settings on the right as label-and-value rows, with Run at
# the foot. In the DE workspace the library list starts with the gene sets
# chosen on Gene DE, when there are some.

from PyQt6.QtWidgets import (
    QHBoxLayout, QLabel, QPushButton, QWidget, QVBoxLayout, QTableWidget, QFileDialog,
)
from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QCursor, QColor, QBrush

from kosmic.gui.shared.theme import (
    get_color, NoScrollComboBox, NoScrollDoubleSpinBox, NoScrollSpinBox,
)
from kosmic.gui.de_analysis.panel import form_rows, section, with_unit
from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.widgets import (
    Column, ResultsTable, SidebarTabbedPage, SecondaryLabel, PrimaryButton,
)
from kosmic.gui.shared.widgets.step_bar import (
    STAGE_PAGE_MARGINS, emphasise, settings_panel, stage_screen,
)
from kosmic.gui.shared.plots.interactive_enrichment_bar import InteractiveEnrichmentBar
from kosmic.gui.shared import run_worker
from kosmic import DEFAULT_FDR

# Published libraries bundled with KOSMIC, used exactly as released
# (kosmic.reference.pathways.libraries). Listed before the Enrichr ones.
_BUNDLED_LIBRARIES = [
    ("Hallmark 2026.2 (human)", "MSigDB_Hallmark_2026.2_Hs"),
    ("Hallmark 2026.2 (mouse)", "MSigDB_Hallmark_2026.2_Mm"),
]

_ENRICHR_LIBRARIES = [
    ("KEGG 2026", "KEGG_2026"),
    ("Reactome 2024", "Reactome_Pathways_2024"),
    ("MSigDB Hallmark 2020", "MSigDB_Hallmark_2020"),
    ("WikiPathways 2024 Human", "WikiPathways_2024_Human"),
    ("BioPlanet 2019", "BioPlanet_2019"),
    ("GO Biological Process 2025", "GO_Biological_Process_2025"),
    ("GO Cellular Component 2025", "GO_Cellular_Component_2025"),
    ("GO Molecular Function 2025", "GO_Molecular_Function_2025"),
]

#: The method this page runs, as recorded with each run.
METHOD = 'gsea'

#: The library entry for the gene sets chosen on Gene DE.
CHOSEN = '__chosen_gene_sets__'


def _same_library(listed: str, saved: str) -> bool:
    """Whether a library in the list is the one a saved run names. Runs
    saved before the list named the source ('MSigDB: ', 'Enrichr: ') name
    the library alone."""
    return bool(saved) and (listed == saved or listed.split(": ", 1)[-1] == saved)


class EnrichmentPage(SidebarTabbedPage):
    """Preranked GSEA of the DE result shown, against a chosen library."""

    help_id = "de/enrichment"

    # The DE table column the genes are ranked by: DESeq2's Wald statistic
    # (log2FC / SE), the usual ranking for preranked GSEA of DESeq2 results,
    # so a noisy fold change of a lowly expressed gene does not reach the
    # ends of the ranking. The meta-analysis host ranks by the pooled z.
    rank_column = 'statistic'
    rank_description = "the DESeq2 Wald statistic (log2 fold change / its SE)"
    nothing_to_rank = "No DE result yet: run Gene DE first."

    enrichment_complete = pyqtSignal()

    def __init__(self, workspace):
        super().__init__()
        self.ws = workspace
        self._worker = None
        self._results_df = None
        self._gsea_library_id = None
        self._setup_ui()
        run_changed = getattr(self.ws, 'run_changed', None)
        if run_changed is not None:
            run_changed.connect(self._on_run_changed)

    def _setup_ui(self):
        # No side panel of the page's own: the settings go in an outlined
        # panel to the right of the results, as on Gene DE.
        self.splitter.widget(0).hide()
        self.content_layout.setContentsMargins(*STAGE_PAGE_MARGINS)
        self.content_layout.removeWidget(self.tabs)
        self._panel = QWidget()
        panel_lay = QVBoxLayout(self._panel)
        panel_lay.setContentsMargins(T.SPACE_SM, 0, T.SPACE_SM, 0)
        panel_lay.setSpacing(0)
        self._panel_layout = panel_lay

        # What the test does, on hover over the Test rows.
        self._about = SecondaryLabel(
            "Every tested gene is ranked by " + self.rank_description + ". "
            "For each gene set, GSEA asks whether its genes gather towards the "
            "top (up in disease) or the bottom (down) of the ranking. No "
            "significance cut-off is needed.")

        # -- Library ---------------------------------------------------------
        self._library_combo = NoScrollComboBox()
        # Its width comes from the panel, not from the longest name.
        self._library_combo.setSizeAdjustPolicy(
            NoScrollComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self._library_combo.setMinimumContentsLength(12)
        self._library_combo.setToolTip(
            "The gene sets to test: your own (chosen on Gene DE), MSigDB's\n"
            "Hallmark sets bundled with KOSMIC, or a library downloaded from\n"
            "Enrichr.")
        self._results_by_choice = {}
        self._shown_choice = None
        self._populate_libraries()
        panel_lay.addWidget(section(None, [("Library", self._library_combo)]))
        # Rows a host adds (the meta-analysis's 'Rank genes by').
        self._extra_rows = QVBoxLayout()
        self._extra_rows.setContentsMargins(0, 0, 0, 0)
        panel_lay.addLayout(self._extra_rows)

        # -- Gene sets tested ---------------------------------------------------
        from kosmic.de.fgsea import GSEA_MIN_SIZE, GSEA_MAX_SIZE
        size_tip = (
            "A gene set is tested only when this many of its genes are in the\n"
            f"ranking. {GSEA_MIN_SIZE} and {GSEA_MAX_SIZE} are the defaults of the "
            "Broad Institute's GSEA\nand of GSEApy: smaller sets give unstable "
            "scores, larger ones are\ntoo broad to interpret.")
        self._gsea_min_size = NoScrollSpinBox()
        self._gsea_min_size.setRange(1, 10000)
        self._gsea_min_size.setValue(GSEA_MIN_SIZE)
        self._gsea_min_size.setToolTip(size_tip)
        self._gsea_max_size = NoScrollSpinBox()
        self._gsea_max_size.setRange(1, 100000)
        self._gsea_max_size.setValue(GSEA_MAX_SIZE)
        self._gsea_max_size.setToolTip(size_tip)
        for spin in (self._gsea_min_size, self._gsea_max_size):
            spin.setFixedWidth(84)
        panel_lay.addWidget(section(
            "Gene sets tested",
            [("At least", with_unit(self._gsea_min_size, "genes")),
             ("At most", with_unit(self._gsea_max_size, "genes"))],
            [SecondaryLabel("Counting the set's genes in the ranking.")]))

        # -- Significant when ------------------------------------------------
        self._p_thresh = NoScrollDoubleSpinBox()
        self._p_thresh.setRange(0.001, 1.0)
        self._p_thresh.setDecimals(3)
        self._p_thresh.setValue(DEFAULT_FDR)
        self._p_thresh.setSingleStep(0.01)
        self._p_thresh.setToolTip("FDR below which a gene set is called significant.")
        panel_lay.addWidget(section("Significant when", [("FDR below", self._p_thresh)]))

        # -- Test --------------------------------------------------------------
        method = QLabel("Preranked GSEA")
        method.setToolTip(self._about.text())
        self._ranking_label = SecondaryLabel("")
        self._ranking_label.setWordWrap(True)
        self._ranking_label.setToolTip(self._about.text())
        panel_lay.addWidget(section("Test", [("Method", method)], [self._ranking_label]))

        # -- Results: shown once there are some --------------------------------
        self._tested_value = QLabel("")
        self._sig_value = QLabel("")
        self._sig_caption = QLabel("")
        self._results_section = QWidget()
        rs = QVBoxLayout(self._results_section)
        rs.setContentsMargins(0, 0, 0, T.SPACE_LG)
        rs.setSpacing(T.SPACE_SM)
        from kosmic.gui.de_analysis.panel import group_title
        rs.addWidget(group_title("Results"))
        grid = form_rows([("Tested", self._tested_value), ("", self._sig_value)])
        # The second row's label follows the FDR threshold.
        grid.itemAtPosition(1, 0).widget().deleteLater()
        grid.addWidget(self._sig_caption, 1, 0)
        rs.addLayout(grid)
        self._results_section.hide()
        panel_lay.addWidget(self._results_section)
        panel_lay.addStretch()

        # -- The panel's foot ----------------------------------------------------
        self._run_btn = PrimaryButton("Run GSEA")
        self._run_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self._run_btn.clicked.connect(self._run_enrichment)
        self._export_btn = QPushButton("Export CSV...")
        self._export_btn.setEnabled(False)
        self._export_btn.setToolTip(
            "Save a copy of the results table wherever you like. Each run is "
            "already written into the project for Figure Export; this is for "
            "taking a copy elsewhere.")
        self._export_btn.clicked.connect(self._export_csv)
        # The last message, kept for the tests but not shown: progress is in
        # the progress bar and the Output log, so nothing appears or changes
        # under Run while it runs.
        self._status_label = SecondaryLabel("")

        self._library_combo.currentIndexChanged.connect(self._on_library_changed)
        self._p_thresh.valueChanged.connect(self._refresh_results_rows)

        # -- The results: the bar plot first, the table second ------------------
        self._tabs = self.tabs
        corner = QWidget()
        self.run_bar_slot = QHBoxLayout(corner)
        self.run_bar_slot.setContentsMargins(T.SPACE_MD, 0, 0, T.SPACE_XS)
        self._tabs.setCornerWidget(corner, Qt.Corner.TopRightCorner)
        self._plot_widget = InteractiveEnrichmentBar()
        self._tabs.addTab(self._plot_widget, "Bar plot")
        self._table = ResultsTable()
        self._table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self._table.setSortingEnabled(True)
        self._tabs.addTab(self._table, "Table")

        panel = settings_panel(self._panel, width=340)
        panel.actions.add(self._export_btn, primary=False)
        panel.actions.add(self._run_btn, primary=True)
        self.content_layout.addWidget(stage_screen(self._tabs, panel), 1)
        changed = getattr(self.ws, 'gene_sets_changed', None)
        if changed is not None:
            changed.connect(self._populate_libraries)

    def _populate_libraries(self):
        """The bundled and Enrichr libraries; first, in the DE workspace, the
        gene sets chosen on Gene DE. Keeps the choice when it is still there."""
        current = self._library_combo.currentData()
        self._library_combo.blockSignals(True)
        self._library_combo.clear()
        chosen = getattr(self.ws, 'pathway_gene_sets', None) or {}
        if chosen:
            label = getattr(self.ws, 'geneset_label', '') or f"{len(chosen)} pathways"
            self._library_combo.addItem(f"Your gene sets: {label}", CHOSEN)
        for display, lib_id in _BUNDLED_LIBRARIES:
            self._library_combo.addItem(f"MSigDB: {display}", lib_id)
        for display, lib_id in _ENRICHR_LIBRARIES:
            self._library_combo.addItem(f"Enrichr: {display}", lib_id)
        at = self._library_combo.findData(current) if current else -1
        # A library chosen before stays chosen; otherwise the bundled
        # Hallmark sets, the usual first look.
        if at < 0:
            at = self._library_combo.findData(_BUNDLED_LIBRARIES[0][1])
        self._library_combo.setCurrentIndex(max(at, 0))
        self._library_combo.blockSignals(False)
        if hasattr(self, '_results_section') and self._library_combo.currentData() != current:
            self._on_library_changed()

    def _on_library_changed(self, *_):
        """Show the results of the library chosen, when it has been run
        (this session, or saved with the run); otherwise nothing, rather
        than another library's results under this one's name."""
        choice = self._library_combo.currentData()
        if choice == self._shown_choice:
            return
        res = self._results_by_choice.get(choice)
        if res is None:
            res = self._saved_results(choice)
        if res is not None:
            self._show_gsea_results(res, save=False)
        else:
            self._clear_results()

    def _saved_results(self, choice):
        """The chosen run's saved GSEA of 'choice', or None (DE workspace)."""
        saved_folder = getattr(self.ws, 'run_saved_folder', None)
        folder = saved_folder() if saved_folder is not None else None
        if folder is None or not choice:
            return None
        from kosmic.de import saved
        from kosmic.de.fgsea import (
            FGSEA_RESULTS_FILE, GSEA_LIBRARY_RESULTS_FILE, load_fgsea_results)
        if choice == CHOSEN:
            return load_fgsea_results(folder / FGSEA_RESULTS_FILE)
        path = folder / GSEA_LIBRARY_RESULTS_FILE
        res = load_fgsea_results(path)
        if res is None:
            return None
        details, library = saved.read_gsea_details(path)
        if library and not _same_library(self._library_combo.currentText(), library):
            return None             # saved, but of another library
        self.ws.gsea_library_details = details or {}
        return res

    def _choose_saved_library(self):
        """Choose the library the run's saved GSEA is of, so it is shown;
        unless the chosen gene sets are chosen and were run."""
        saved_folder = getattr(self.ws, 'run_saved_folder', None)
        folder = saved_folder() if saved_folder is not None else None
        if folder is None:
            return
        from kosmic.de import saved
        from kosmic.de.fgsea import FGSEA_RESULTS_FILE, GSEA_LIBRARY_RESULTS_FILE
        if (self._library_combo.currentData() == CHOSEN
                and (folder / FGSEA_RESULTS_FILE).exists()):
            return
        path = folder / GSEA_LIBRARY_RESULTS_FILE
        if not path.exists():
            return
        _details, library = saved.read_gsea_details(path)
        at = next((i for i in range(self._library_combo.count())
                   if _same_library(self._library_combo.itemText(i), library)), -1)
        if at >= 0:
            self._library_combo.blockSignals(True)
            self._library_combo.setCurrentIndex(at)
            self._library_combo.blockSignals(False)

    def _clear_results(self):
        self._results_df = None
        self._shown_choice = None
        self._table.setRowCount(0)
        self._export_btn.setEnabled(False)
        self._plot_widget.clear_plot_items()
        self._plot_widget.show_unavailable_message()
        self._refresh_results_rows()

    def _refresh_results_rows(self, *_):
        """The panel's Results rows, and which button is blue."""
        df = self._results_df
        has = df is not None and not df.empty
        self._results_section.setVisible(has)
        if has:
            alpha = self._p_thresh.value()
            n_sig = int((df['pvals_adj'] < alpha).sum()) if 'pvals_adj' in df.columns else 0
            self._tested_value.setText(f"{len(df):,} gene sets")
            self._sig_caption.setText(f"FDR < {alpha:g}")
            self._sig_value.setText(f"{n_sig:,} gene set{'s' if n_sig != 1 else ''}")
        # One blue button: Run until there are results, then Continue.
        emphasise(self._run_btn, not has)

    def _rank_by(self) -> str:
        """The DE table column the genes are ranked by."""
        return self.rank_column

    # ------------------------------------------------------------------
    # The ranking
    # ------------------------------------------------------------------

    def _ranking_table(self):
        """The gene table GSEA ranks: the genome-wide ranking the DE run
        kept (present even in hypothesis mode, so the null is the whole
        transcriptome), else the DE table shown. None when there is none."""
        gene_de = getattr(self.ws, 'gene_de_genome_wide', None)
        if gene_de is None:
            gene_de = getattr(self.ws, 'de_results', None)
        if gene_de is None or len(gene_de) == 0 or 'names' not in gene_de.columns:
            return None
        return gene_de

    def _refresh_ranking_note(self):
        """'n genes will be ranked', or why nothing can be."""
        gene_de = self._ranking_table()
        if gene_de is None:
            text = self.nothing_to_rank
        elif self.rank_column not in gene_de.columns:
            text = (f"This DE result has no '{self.rank_column}' column to rank by "
                    "(it was saved by an earlier version). Run the DE again.")
        else:
            n = int(gene_de[self.rank_column].notna().sum())
            text = f"{n:,} genes will be ranked."
        self._ranking_label.setText(text)
        # Run greys out, with the reason, when there is nothing to rank.
        self._run_btn.setEnabled(gene_de is not None)
        self._run_btn.setToolTip("" if gene_de is not None else text)

    def on_activated(self):
        """Called when page becomes visible."""
        self._populate_libraries()
        self._refresh_ranking_note()
        if self._results_df is None:
            self._on_library_changed()

    # ------------------------------------------------------------------
    # Run
    # ------------------------------------------------------------------

    def _run_enrichment(self):
        if self._worker is not None and self._worker.isRunning():
            return
        self._run_gsea()

    def _run_gsea(self):
        gene_de = self._ranking_table()
        if gene_de is None:
            self._status_label.setText("No DE result to rank. Run Gene DE first.")
            return
        rank_col = self._rank_by()
        if rank_col not in gene_de.columns:
            self._status_label.setText(
                f"This DE result has no '{rank_col}' column to rank by "
                "(it was saved by an earlier version). Run the DE again.")
            return
        lib_id = self._library_combo.currentData()
        if not lib_id:
            return
        lo, hi = self._gsea_min_size.value(), self._gsea_max_size.value()
        if lo > hi:
            self._status_label.setText(
                f"The minimum set size ({lo}) is above the maximum ({hi}).")
            return

        gene_sets = None
        if lib_id == CHOSEN:
            gene_sets = dict(getattr(self.ws, 'pathway_gene_sets', None) or {})
            if not gene_sets:
                return
        self._gsea_library_id = lib_id
        self._running_choice = lib_id
        self.ws.gsea_library_name = self._library_combo.currentText()
        self._run_btn.setEnabled(False)
        self._status_label.setText(
            f"Running preranked GSEA ({self._library_combo.currentText()})...")
        self.ws.log_message.emit(self._status_label.text())

        # The worker ranks by the column it is given under the name
        # 'logfoldchanges'.
        rank_df = gene_de[['names', rank_col]].copy()
        rank_df.columns = ['names', 'logfoldchanges']
        self._n_ranked = int(rank_df['logfoldchanges'].notna().sum())

        from kosmic.gui.de_analysis.workers import LibraryGseaWorker
        name = self._library_combo.currentText() if gene_sets is not None else lib_id
        self._worker = LibraryGseaWorker(rank_df, name, min_size=lo, max_size=hi,
                                         gene_sets=gene_sets)
        if self.ws.progress_bar:
            self.ws.progress_bar.setRange(0, 0)  # indeterminate
        run_worker(
            self._worker,
            on_finished=self._on_gsea_finished,
            on_failed=self._on_enrichment_failed,
            on_progress=self._on_worker_progress,
        )

    def _on_worker_progress(self, message):
        self._status_label.setText(message)
        self.ws.log_message.emit(message)

    def _on_enrichment_failed(self, message: str):
        self._run_btn.setEnabled(True)
        if self.ws.progress_bar:
            self.ws.progress_bar.setRange(0, 100)
            self.ws.progress_bar.setValue(0)
        self._status_label.setText(f"Failed: {message}")
        self.ws.log_message.emit(f"Enrichment failed: {message}")

    def _on_gsea_finished(self, payload):
        res, details, message = payload
        self.ws.gsea_library_details = details or {}
        self._run_btn.setEnabled(True)
        if self.ws.progress_bar:
            self.ws.progress_bar.setRange(0, 100)
            self.ws.progress_bar.setValue(0)
        self._status_label.setText(message)
        self.ws.log_message.emit(message)
        self.ws.status_message.emit(message)
        self._show_gsea_results(res)
        self._library_source = getattr(self._worker, 'library_source', None)
        self._record_study_enrichment(METHOD)

    # ------------------------------------------------------------------
    # Provenance
    # ------------------------------------------------------------------

    def _enrichment_params(self, method=METHOD) -> dict:
        """What one GSEA run used and found, for the provenance."""
        df = self._results_df
        n_terms = 0 if df is None else len(df)
        n_sig = 0
        if df is not None and 'pvals_adj' in getattr(df, 'columns', []):
            n_sig = int((df['pvals_adj'] < self._p_thresh.value()).sum())
        return {
            'method':      METHOD,
            'library':     self._library_combo.currentText(),
            # Where the library came from: bundled file or Enrichr download,
            # its version or address, a SHA-1 of its content, set and gene
            # counts and the time it was loaded.
            'library_source': getattr(self, '_library_source', None),
            'rank_by':     self._rank_by(),
            'fdr':         self._p_thresh.value(),
            'gsea_min_size': self._gsea_min_size.value(),
            'gsea_max_size': self._gsea_max_size.value(),
            'n_genes_ranked': getattr(self, '_n_ranked', None),
            'n_terms':     n_terms,
            'n_terms_sig': n_sig,
            # The gene DE run it was made on (ADR-016); the DE workspace only.
            **(self.ws.run_identity() if hasattr(self.ws, 'run_identity') else {}),
        }

    def _record_study_enrichment(self, method=METHOD):
        """Record a DE-workspace GSEA run in the study's provenance.

        One entry per library: rerunning a library replaces its entry,
        running another library adds one. The meta-analysis host has no
        study file and records into its own sidecar instead.
        """
        h5ad = getattr(self.ws, 'h5ad_path', None)
        if not h5ad:
            return
        try:
            from pathlib import Path

            from kosmic import provenance
            study_dir = Path(h5ad).parent
            params = self._enrichment_params()
            de_stage = provenance.last_stage(study_dir, 'gene_de')
            provenance.record_stage(
                study_dir, Path(h5ad).stem, 'enrichment', params,
                consumed_token=(de_stage or {}).get('consumed_token'),
                replace_matching={'method': METHOD, 'library': params['library'],
                                  'cell_type': params.get('cell_type'),
                                  'counts': params.get('counts')})
        except Exception as e:  # provenance is best-effort
            self.ws.log_message.emit(f"Could not record enrichment provenance: {e}")

    def _results_folder(self):
        """The folder of the gene DE run chosen in the run bar (ADR-016), or
        None to not save. The meta-analysis host overrides this."""
        if not getattr(self.ws, 'project_dir', None):
            return None
        run_folder = getattr(self.ws, 'run_folder', None)
        if run_folder is not None:
            return run_folder()     # the chosen run's folder (ADR-016)
        from kosmic.paths import de_pathway_scoring_dir
        return de_pathway_scoring_dir(self.ws.project_dir)

    def _gsea_results_path(self):
        """Where a GSEA run is saved, or None to not save it: the chosen
        run's folder (ADR-016), under the one file name the Figure Export
        library GSEA page reloads; each run replaces the last. The
        meta-analysis host overrides this."""
        folder = self._results_folder()
        if folder is None:
            return None
        from kosmic.de.fgsea import FGSEA_RESULTS_FILE, GSEA_LIBRARY_RESULTS_FILE
        # The chosen gene sets keep their own file (Figure Export's GSEA of
        # the chosen pathways), so a library run does not replace them.
        if self._gsea_library_id == CHOSEN:
            return folder / FGSEA_RESULTS_FILE
        return folder / GSEA_LIBRARY_RESULTS_FILE

    def _on_run_changed(self):
        """Another gene DE run was chosen (ADR-016): clear what the page
        shows, then show that run's saved GSEA of the library chosen, if it
        has one."""
        self._results_by_choice = {}
        self._clear_results()
        self._refresh_ranking_note()
        name = self.ws.run_label() or "this run"
        self._choose_saved_library()
        self._on_library_changed()
        self._status_label.setText(
            f"Saved GSEA of {name} shown." if self._results_df is not None
            else f"No saved GSEA for {name}.")

    # ------------------------------------------------------------------
    # Display
    # ------------------------------------------------------------------

    def _show_gsea_results(self, res, save=True):
        """Populate the table + bar plot with the GSEA (NES) results; with
        'save', also save them for Figure Export."""
        import pandas as pd

        choice = (getattr(self, '_running_choice', None) if save
                  else self._library_combo.currentData())
        self._running_choice = None
        if res is None or res.empty:
            self._status_label.setText("GSEA returned no results.")
            self._results_df = pd.DataFrame()
            self._refresh_results_rows()
            return

        self._results_df = res
        self._shown_choice = choice
        self._results_by_choice[choice] = res
        if choice == CHOSEN:
            self.ws.fgsea_results = res     # Figure Export's GSEA of the chosen sets
        else:
            self.ws.gsea_library_results = res

        # Persist so Figure Export reloads the exact run instead of recomputing.
        path = self._gsea_results_path() if save else None
        if path is not None:
            from kosmic.de.fgsea import save_fgsea_results
            from kosmic.de.saved import save_gsea_details
            save_fgsea_results(res, path)
            # The running-enrichment curves the mountain figure draws.
            save_gsea_details(path, self.ws.gsea_library_details or {},
                              self.ws.gsea_library_name or '')

        alpha = self._p_thresh.value()
        down = QBrush(QColor(get_color('plot_downregulated')))
        up = QBrush(QColor(get_color('plot_upregulated')))

        display = res.copy()
        display['_le'] = (display['leading_edge'].astype(str)
                          if 'leading_edge' in display.columns else "")
        from kosmic.reference.pathways.libraries import term_label
        display['_label'] = display['names'].map(term_label)

        from kosmic.de.fgsea import PERMUTATIONS, format_permutation_value
        floor = (f"Estimated from {PERMUTATIONS:,} gene-set permutations; 0 means "
                 f"none reached the observed score, so the value is below "
                 f"{1 / PERMUTATIONS:g} and is shown as < {1 / PERMUTATIONS:g}.")
        # The leading-edge genes are in the exported table and on hover,
        # not in columns of their own.
        cols = [
            Column('Gene set', '_label',    's'),
            Column('NES',      'nes',       '.2f',
                   tooltip="Normalised enrichment score: above 0, the set's genes "
                           "gather at the up-in-disease end of the ranking; below "
                           "0, at the down end."),
            Column('P-value',  'pvals',     '.2e', tooltip=floor),
            Column('FDR',      'pvals_adj', '.2e', tooltip=floor),
        ]

        def _decorate(item, row, col_i):
            key = cols[col_i].key
            if key in ('pvals', 'pvals_adj') and row[key] == 0:
                # Sorting still uses the stored 0.
                item.setText(format_permutation_value(0))
            if key == 'pvals_adj' and pd.notna(row['pvals_adj']) and row['pvals_adj'] < alpha:
                f = item.font()
                f.setBold(True)
                item.setFont(f)
            elif key == 'nes' and pd.notna(row['nes']):
                item.setForeground(down if row['nes'] < 0 else up)
            elif key == '_label':
                genes = [g for g in str(row['_le']).split(';') if g.strip()]
                tip = str(row['names'])                 # the library's own name
                if genes:
                    tip += (f"\nLeading edge ({len(genes)} genes): "
                            + ", ".join(genes[:30]) + (" ..." if len(genes) > 30 else ""))
                item.setToolTip(tip)

        self._table.set_schema(cols)
        self._table.set_data(display, decorate=_decorate)
        self._export_btn.setEnabled(True)
        self._refresh_results_rows()
        self.enrichment_complete.emit()
        try:
            self._plot_widget.set_gsea(res, alpha)
        except Exception as e:
            self._plot_widget.show_unavailable_message(f"Plot rendering failed: {e}")

    def _export_csv(self):
        if self._results_df is None or self._results_df.empty:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Enrichment Results", "", "CSV files (*.csv)"
        )
        if path:
            self._results_df.to_csv(path, index=False)
            self.ws.log_message.emit(f"Enrichment results exported to {path}")
