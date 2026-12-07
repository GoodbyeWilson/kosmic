# Meta-Analysis Enrichment step: pathway enrichment of the pooled gene list.
#
# This IS the DE workspace's EnrichmentPage (preranked GSEA), subclassed
# rather than reimplemented, so the two cannot drift apart. It ranks the
# pooled genes by a pooling method's z-statistic; after a run with several
# methods, 'Rank genes by' picks which.
#
# EnrichmentPage reads four things off its "workspace": the DE table, a
# progress bar, log/status signals, and a writable gsea_library_name.
# '_MetaEnrichmentContext' supplies those from the pooled table.
from __future__ import annotations

from pathlib import Path
from typing import Optional

from PyQt6.QtCore import QObject, pyqtSignal
from PyQt6.QtWidgets import QWidget

from kosmic.gui.de_analysis.pages.enrichment_page import EnrichmentPage


class _MetaEnrichmentContext(QObject):
    """Presents the pooled meta-analysis table as a DE result.

    The column names differ by history, not by meaning: pooling calls
    the adjusted p-value 'fdr' and the per-gene p-value 'pvals_pooled',
    where DE calls them 'pvals_adj' and 'pvals'.
    """

    log_message = pyqtSignal(str)
    status_message = pyqtSignal(str)

    def __init__(self):
        super().__init__()
        self.de_results = None
        self.gene_de_genome_wide = None
        self.progress_bar = None
        self.gsea_library_name = None

    def set_meta_results(self, meta_df):
        """Take the pooled table, or None to clear."""
        if meta_df is None or meta_df.empty:
            self.de_results = None
            self.gene_de_genome_wide = None
            return

        df = meta_df.copy()
        if 'fdr' in df.columns:
            df['pvals_adj'] = df['fdr']
        if 'pvals' not in df.columns and 'pvals_pooled' in df.columns:
            df['pvals'] = df['pvals_pooled']
        self.de_results = df
        # Pooling is genome-wide by construction, so the same table is
        # the unbiased ranking GSEA wants.
        self.gene_de_genome_wide = df


#: What each pooling method's 'z_stat' is, as the ranking GSEA uses.
_RANK_TEXT = {
    'reml': "REML's pooled z (the pooled log2 fold change / its SE)",
    'stouffer': "Stouffer's combined Z",
    'sumrank': "SumRank's z (its p-value as a z, signed by direction)",
}


def rank_text(key: str) -> str:
    """'REML's pooled z (...)' for a method key; SumRank's best-N% keys
    ('sumrank_top50') name their share of studies."""
    if key.startswith('sumrank_top'):
        from kosmic.meta_analysis.pooling_dispatch import sumrank_proportion
        pct = round(sumrank_proportion(key) * 100)
        return (f"SumRank's z over the best {pct}% of studies "
                "(its p-value as a z, signed by direction)")
    return _RANK_TEXT.get(key, f"{key}'s z")


def rankable(key: str) -> bool:
    """Whether a method's 'z_stat' can rank genes for GSEA. Vote counting's
    is a whole-number vote count, so most genes would tie."""
    return key != 'vote_count'


class MetaEnrichmentPage(EnrichmentPage):
    """The DE enrichment page, fed by the pooled meta-analysis table."""

    # The DE page's help covers both hosts, and says what differs here.
    help_id = "de/enrichment"

    # Rank preranked GSEA by a pooling method's z-statistic rather than
    # the pooled log2FC: REML's z divides the effect by its pooled SE, so
    # a large effect resting on one noisy study does not outrank a
    # well-estimated smaller one. A run with several methods has one z
    # per method; the user picks which ('Rank genes by').
    rank_column = 'z_stat'
    rank_description = ("the z-statistic of the pooling method chosen under "
                        "'Rank genes by'")
    nothing_to_rank = "No combined result yet: run Gene Meta-Analysis first."

    def __init__(self, parent: Optional[QWidget] = None):
        self._ctx = _MetaEnrichmentContext()
        self._project_folder = None
        self._selection = None
        self._run_stem = None
        self._rank_tables = {}       # method key -> its pooled table
        self._run_keys = None        # the run's methods, when known
        super().__init__(self._ctx)
        self._add_rank_choice()
        self._refresh_ranking_note()

    def _add_rank_choice(self):
        """'Rank genes by', a row of the panel under Library: one entry per
        method of the run that gives a ranking."""
        from kosmic.gui.de_analysis.panel import section
        from kosmic.gui.shared.theme import NoScrollComboBox
        self._rank_combo = NoScrollComboBox()
        self._rank_combo.setToolTip(
            "Which pooling method's z-statistic orders the genes. Each gives "
            "its own GSEA; the results file is named after it.")
        self._rank_row = section(None, [("Rank genes by", self._rank_combo)])
        self._extra_rows.addWidget(self._rank_row)
        self._rank_combo.currentIndexChanged.connect(self._on_rank_changed)
        self._show_rank_choice()

    def _show_rank_choice(self):
        """The choice is shown only when there is more than one method."""
        many = self._rank_combo.count() > 1
        self._rank_row.setVisible(many)
        self._rank_combo.setVisible(many)

    def rank_method(self) -> Optional[str]:
        """The method whose z ranks the genes, or None when not known."""
        return self._rank_combo.currentData()

    def set_project_folder(self, folder, selection=None):
        """Where the run's provenance sidecar and outputs live.

        'selection' is the output folder of the pooling run the gene list
        came from (ADR-007).
        """
        self._project_folder = folder
        self._selection = selection

    @property
    def context(self):
        """The stand-in workspace, for signal wiring and progress bar."""
        return self._ctx

    @property
    def log_message(self):
        return self._ctx.log_message

    @property
    def progress_bar(self):
        return self._ctx.progress_bar

    @progress_bar.setter
    def progress_bar(self, bar):
        self._ctx.progress_bar = bar

    def set_meta_results(self, meta_df, run_stem=None, method_dfs=None,
                         method_keys=None):
        """Hand over the pooled table after a discovery run, with the file
        stem of the saved run it is ('consensus_reml_analytical'), when known.

        *method_keys* are the run's methods and *method_dfs* each one's
        pooled table: each method that gives a ranking is offered under
        'Rank genes by', REML first when the run has it. The merged table
        *meta_df* carries the effect columns of its base method (REML when
        present, else the first), so it stands in for that method's table
        when *method_dfs* lacks it. Without *method_keys*, the merged
        table's z is used and the method is not named.
        """
        self._run_stem = run_stem
        self._run_keys = list(method_keys) if method_keys else None
        tables = {}
        if self._run_keys and meta_df is not None and not meta_df.empty:
            base = 'reml' if 'reml' in self._run_keys else self._run_keys[0]
            for key in self._run_keys:
                if not rankable(key):
                    continue
                df = (method_dfs or {}).get(key)
                if df is None and key == base:
                    df = meta_df
                if df is not None and not df.empty:
                    tables[key] = df
        self._rank_tables = tables

        self._rank_combo.blockSignals(True)
        self._rank_combo.clear()
        for key in sorted(tables, key=lambda k: (k != 'reml', self._run_keys.index(k))):
            self._rank_combo.addItem(rank_text(key).split(' (')[0], key)
        self._rank_combo.blockSignals(False)
        self._show_rank_choice()

        if self._run_keys is None:
            self._ctx.set_meta_results(meta_df)
        else:
            self._ctx.set_meta_results(tables.get(self.rank_method()))
        self._refresh_ranking_note()

    def _on_rank_changed(self, *_):
        self._ctx.set_meta_results(self._rank_tables.get(self.rank_method()))
        self._refresh_ranking_note()

    def _refresh_ranking_note(self):
        """Which method's z ranks the genes, and how many; or why nothing
        can be ranked."""
        if self._run_keys is not None and not self._rank_tables:
            self._ranking_label.setText(
                "Vote counting gives each gene a whole-number vote count, not a "
                "ranking, so GSEA cannot run on it. Run the pooling with REML, "
                "Stouffer or SumRank ticked.")
            self._run_btn.setEnabled(False)
            self._run_btn.setToolTip(self._ranking_label.text())
            return
        super()._refresh_ranking_note()
        key = self.rank_method()
        if key is not None and self._ranking_table() is not None:
            self._ranking_label.setText(
                f"Ranked by {rank_text(key)}. {self._ranking_label.text()}")

    def _run_gsea(self):
        if self._run_keys is not None and not self._rank_tables:
            self._refresh_ranking_note()
            self._status_label.setText("No ranking to run GSEA on.")
            return
        super()._run_gsea()

    def _enrichment_params(self, method='gsea') -> dict:
        """The DE page's record, plus the pooling method whose z ranked the
        genes (None when not known)."""
        params = super()._enrichment_params(method)
        params['rank_method'] = self.rank_method()
        return params

    # -- provenance ----------------------------------------------------
    #
    # Recorded here rather than in the DE page so that page keeps its
    # own behaviour: the meta run writes into the project-level sidecar
    # that the Methods step renders, which the DE workspace has no part
    # in. The finish handler funnels through _record_enrichment.

    def _on_gsea_finished(self, payload):
        super()._on_gsea_finished(payload)
        self._record_enrichment('gsea')

    def _results_folder(self):
        """The selection's meta-analysis folder."""
        if not self._project_folder:
            return None
        from kosmic.paths import meta_output_dir
        return meta_output_dir(self._project_folder, self._selection)

    def _gsea_results_path(self):
        """The selection's meta-analysis folder, one file per pooling run
        and library: '<run>_gsea_<library>.csv', where <run> is the saved
        run's stem ('consensus_reml_analytical'), so a GSEA of REML's ranking
        and one of Stouffer's are kept apart and each is read with its own
        run (kosmic.meta_analysis.saved). A run with more than one method to
        rank by adds the one chosen: '<run>_gsea_<method>_<library>.csv'.
        Without a known run, the name of earlier versions, one file per
        library.

        The DE page's location is a study folder; the project root is not
        one, and a single file name let each library's run replace the
        last while the record named the newest.
        """
        if not self._project_folder:
            return None
        from kosmic.paths import meta_output_dir
        from kosmic.de.fgsea import GSEA_LIBRARY_RESULTS_FILE
        folder = meta_output_dir(self._project_folder, self._selection)
        run_stem = getattr(self, '_run_stem', None)
        if run_stem:
            ranked = (f"{self.rank_method()}_" if len(self._rank_tables) > 1
                      else "")
            return folder / f"{run_stem}_gsea_{ranked}{self._gsea_library_id}.csv"
        stem = Path(GSEA_LIBRARY_RESULTS_FILE).stem
        return folder / f"{stem}_{self._gsea_library_id}.csv"

    def _record_enrichment(self, method):
        """One entry per method and library in the selection's record:
        rerunning a library replaces its entry, another library adds one."""
        from kosmic.meta_analysis.io import record_meta_stage
        params = self._enrichment_params(method)
        if method == 'gsea':
            params['library'] = self.ws.gsea_library_name
        results_file = None
        if method == 'gsea' and params['n_terms']:
            path = self._gsea_results_path()
            if path is not None:
                results_file = path.relative_to(self._project_folder).as_posix()
        params['results_file'] = results_file
        record_meta_stage(
            self._project_folder, 'meta_enrichment', params,
            selection=self._selection,
            replace_matching={'method': method, 'library': params['library'],
                              'rank_method': params.get('rank_method')})
