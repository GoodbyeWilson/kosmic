# Meta-Analysis Validation step: how much should the pooled gene list be believed?
#
# Three questions, three tabs, deliberately under one heading because in
# practice they are asked together:
#
#   - Study agreement: do the studies agree gene by gene? Needs only the
#     loaded per-study DE, so it runs before any pooling.
#   - Leave one study out: hold each study out, pool again, does the call
#     survive? Reuses the last pooling run's exact settings so the
#     held-out test is like for like, and so needs a pooling run first.
#   - Olink panels: can these proteins be measured on a routine assay?
#     A clinical-measurability flag, NOT evidence the protein changed.
#
# One screen, as the DE pages: the tabs on the left; on the right a panel
# of rows (the studies, the pooled result, what each check does), with
# the two Run buttons at its foot, the next one due in blue.
from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd
from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtWidgets import (
    QAbstractItemView, QDialog, QLabel, QPushButton, QTabWidget,
    QVBoxLayout, QWidget,
)

from kosmic import DEFAULT_FDR
from kosmic.gui.shared import dialogs, run_worker
from kosmic.gui.de_analysis.panel import section
from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.widgets import (
    Column, PrimaryButton, ResultsTable, SecondaryLabel, SidebarTabbedPage,
)
from kosmic.gui.shared.widgets.step_bar import (
    STAGE_PAGE_MARGINS, emphasise, settings_panel, stage_screen,
)
from kosmic.gui.meta_analysis.pages.gene_ma.workers import (
    ConsensusLOOWorker,
    ReproducibilityWorker,
)


class ValidationPage(SidebarTabbedPage):
    """Validation step: internal stability plus external evidence."""

    help_id = "meta/validation"

    log_message = pyqtSignal(str)
    # GeneMAPage keeps the run's results, so the LOO result goes back to
    # it rather than this page reaching into its state.
    loo_complete = pyqtSignal(dict)

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._datasets = []
        self._meta_df = None
        self._run_context = {}
        self._pw_worker = None
        self._loo_worker = None
        self._loo_result = None
        self._project_folder = None
        self._selection = None
        # Assigned by the workspace, as on the other pages.
        self.progress_bar = None
        self._setup_ui()

    # -- UI ------------------------------------------------------------

    def _setup_ui(self):
        # No side panel of the page's own: the settings go in an outlined
        # panel to the right of the results, as on the DE pages.
        self.splitter.widget(0).hide()
        self.content_layout.setContentsMargins(*STAGE_PAGE_MARGINS)
        self.content_layout.removeWidget(self.tabs)
        self._panel = QWidget()
        panel_lay = QVBoxLayout(self._panel)
        panel_lay.setContentsMargins(T.SPACE_SM, 0, T.SPACE_SM, 0)
        panel_lay.setSpacing(0)
        self._repro_done = False
        self._loo_done = False

        self._studies_value = QLabel("None loaded")
        self._studies_value.setWordWrap(True)
        self._pooled_value = QLabel("No pooling run yet")
        self._pooled_value.setWordWrap(True)
        self._methods_value = QLabel("—")
        self._methods_value.setWordWrap(True)
        panel_lay.addWidget(section(None, [("Studies", self._studies_value),
                                           ("Pooled", self._pooled_value),
                                           ("Methods", self._methods_value)]))

        self._repro_note = SecondaryLabel("")
        self._repro_note.setWordWrap(True)
        about_repro = SecondaryLabel(
            "Do the studies agree gene by gene? Needs no pooling run: it "
            "reads each study's own DE.")
        about_repro.setWordWrap(True)
        panel_lay.addWidget(section("Study agreement", None,
                                    [about_repro, self._repro_note]))

        self._loo_note = SecondaryLabel("")
        self._loo_note.setWordWrap(True)
        about_loo = SecondaryLabel(
            "Pools again without each study in turn, with the last run's "
            "methods and genes, and checks each call holds.")
        about_loo.setWordWrap(True)
        panel_lay.addWidget(section("Leave one study out", None,
                                    [about_loo, self._loo_note]))
        panel_lay.addStretch()

        # The panel's foot: both checks; the next one due is blue.
        self._repro_btn = PrimaryButton("Run study agreement")
        self._repro_btn.setToolTip(
            "Gene-by-gene agreement between the loaded studies. Needs no "
            "pooling run -- it reads the per-study DE directly.")
        self._repro_btn.clicked.connect(self._run_repro_analysis)
        self._loo_btn = PrimaryButton("Run leave one out")
        self._loo_btn.setToolTip(
            "Hold each study out in turn, refit, and check the call "
            "survives. Reuses the last pooling run's methods and gene "
            "set, with analytical p-values.")
        self._loo_btn.clicked.connect(self._run_loo_validation)
        # The notes above, joined; kept for the tests but not shown.
        self._status_label = SecondaryLabel("")

        # -- Tabs --
        from kosmic.gui.meta_analysis.pages.gene_ma.reproducibility import (
            ReproducibilityTab)
        self._repro_tab = ReproducibilityTab()
        self.add_tab(self._repro_tab, "Study agreement")

        from kosmic.gui.meta_analysis.pages.gene_ma.loo import LOOTab
        self._loo_tab = LOOTab(
            n_methods_getter=lambda: len(self._ctx('method_keys') or []),
        )
        self._loo_tab.characterise_clicked.connect(
            self._show_replicator_characterisation)
        self.add_tab(self._loo_tab, "Leave one study out")

        self._olink_tab = _OlinkTab()
        self.add_tab(self._olink_tab, "Olink panels")

        panel = settings_panel(self._panel, width=340)
        panel.actions.add(self._repro_btn, primary=True)
        panel.actions.add(self._loo_btn, primary=True)
        self.content_layout.addWidget(stage_screen(self.tabs, panel), 1)

        self._sync_buttons()

    def set_project_folder(self, folder, selection=None):
        """Where the run's provenance sidecar lives.

        'selection' is the output folder of the pooling run being
        validated (ADR-007).
        """
        self._project_folder = folder
        self._selection = selection

    def _ctx(self, key):
        """One read point for the pooling run's captured settings."""
        return self._run_context.get(key)

    # -- Inputs from the workspace -------------------------------------

    def set_studies(self, datasets):
        """Per-study DE, available as soon as studies are imported."""
        from kosmic.gui.meta_analysis.pages.gene_ma_page import _short_study_names
        self._datasets = list(datasets or [])
        n = len(self._datasets)
        names = _short_study_names([str(d['name']) for d in self._datasets])
        self._studies_value.setText(
            f"{n}: " + ", ".join(names) if n else "None loaded")
        self._sync_buttons()

    def set_run_context(self, context):
        """Take the last pooling run's results and exact settings."""
        self._run_context = dict(context or {})
        self._meta_df = self._run_context.get('meta_df')
        n_genes = 0 if self._meta_df is None else len(self._meta_df)
        methods = self._run_context.get('method_keys') or []
        names = {'reml': 'REML', 'stouffer': 'Stouffer', 'vote_count': 'Vote count'}
        self._pooled_value.setText(f"{n_genes:,} genes" if n_genes else "No pooling run yet")
        self._methods_value.setText(", ".join(
            names.get(k, 'SumRank' if str(k).startswith('sumrank') else str(k))
            for k in methods) if n_genes else "—")
        self._loo_done = False
        self._olink_tab.populate(self._meta_df)
        self._sync_buttons()

    def _sync_buttons(self):
        """Say why a button is off rather than just grey it out."""
        n = len(self._datasets)
        self._repro_btn.setEnabled(n >= 2)

        # LOO folds over the studies the pooling run actually used, not
        # over everything loaded, so its guard reads the run context --
        # matching the check inside _run_loo_validation.
        has_run = bool(self._run_context.get('params'))
        n_folds = len(self._run_context.get('de_dfs') or [])
        self._loo_btn.setEnabled(has_run and n_folds >= 3)

        repro_why = "" if n >= 2 else "Needs at least 2 studies."
        if not has_run:
            loo_why = "Needs a pooling run first."
        elif n_folds < 3:
            loo_why = (f"Needs at least 3 pooled studies; the last run "
                       f"used {n_folds}.")
        else:
            loo_why = ""
        self._repro_note.setText(repro_why)
        self._repro_note.setVisible(bool(repro_why))
        self._loo_note.setText(loo_why)
        self._loo_note.setVisible(bool(loo_why))
        self._status_label.setText("  ".join(
            t for t in (repro_why and "Study agreement " + repro_why[0].lower() + repro_why[1:],
                        loo_why and "Leave one out " + loo_why[0].lower() + loo_why[1:]) if t))
        # One blue button: the next check to run, of those that can.
        repro_due = self._repro_btn.isEnabled() and not self._repro_done
        emphasise(self._repro_btn, repro_due)
        emphasise(self._loo_btn, not repro_due and self._loo_btn.isEnabled()
                  and not self._loo_done)


    def _run_repro_analysis(self):
        """Run reproducibility analysis on a worker thread (no consensus needed)."""
        if not self._datasets or len(self._datasets) < 2:
            dialogs.warning(
                self, "Too Few Studies",
                f"Reproducibility analysis needs at least 2 studies; "
                f"have {len(self._datasets) if self._datasets else 0}. "
                "Load datasets on the Import page first.")
            return

        de_dfs = [d['df'] for d in self._datasets]
        labels = [d['name'] for d in self._datasets]
        K = len(de_dfs)

        self._repro_btn.setEnabled(False)
        self._repro_tab.set_status(f"Computing reproducibility (K={K})...")
        self.log_message.emit(f"Reproducibility: K={K} studies")

        self._pw_worker = ReproducibilityWorker(de_dfs, labels)
        run_worker(
            self._pw_worker,
            on_finished=self._on_repro_finished,
            on_failed=self._on_repro_failed,
            on_progress=self._on_repro_progress,
        )

    def _on_repro_progress(self, msg):
        self._repro_tab.set_status(msg)
        self.log_message.emit(f"  repro: {msg}")

    def _on_repro_finished(self, result):
        self._repro_done = True
        self._sync_buttons()
        K = result['n_studies']
        summary = result['summary']
        self._repro_tab.populate(result)
        self._repro_tab.set_status(
            f"Reproducibility complete (K={K}, "
            f"{summary['modes']['strict']['n_unique_DEGs']} "
            f"unique strict DEGs).")
        self.log_message.emit(
            f"Reproducibility done: strict mean orphan rate "
            f"{summary['modes']['strict']['mean_orphan_pct']:.1f}%")

        from kosmic.meta_analysis.io import record_meta_stage
        strict = summary['modes']['strict']
        record_meta_stage(self._project_folder, 'meta_reproducibility', {
            'n_studies': K,
            'studies': [d.get('name', '?') for d in (self._datasets or [])],
            'n_unique_strict_degs': strict['n_unique_DEGs'],
            'mean_orphan_pct': round(float(strict['mean_orphan_pct']), 2),
        }, selection=self._selection)

    def _on_repro_failed(self, msg):
        self._repro_btn.setEnabled(True)
        self._repro_tab.set_status(f"Reproducibility failed: {msg}")
        self.log_message.emit(f"Reproducibility failed: {msg}")
        dialogs.warning(self, "Reproducibility Failed", msg)

    # --- LOO Validation tab ---

    def _run_loo_validation(self):
        """Kick off the LOO worker, reusing the most recent consensus settings."""
        if self._ctx('params') is None:
            dialogs.warning(
                self, "No Consensus Run Yet",
                "Run a normal consensus analysis first. LOO validation "
                "reuses its methods and min studies, with analytical "
                "p-values.")
            return

        de_dfs = self._ctx('de_dfs')
        labels = self._ctx('labels')
        if not de_dfs or len(de_dfs) < 3:
            dialogs.warning(
                self, "Too Few Studies",
                f"LOO validation requires at least 3 studies; "
                f"have {len(de_dfs) if de_dfs else 0}.")
            return

        params = dict(self._ctx('params'))
        if params.get('calibration') == 'cc_perm':
            self.log_message.emit(
                "LOO: the pooling run was calibrated by permutation; LOO "
                "uses each method's analytical p-value in every fold, so "
                "its consensus is the analytical one.")
        params['calibration'] = 'analytical'

        self._loo_btn.setEnabled(False)
        self._loo_tab.clear()
        self._loo_tab.set_status("Starting LOO worker...")

        self.log_message.emit(
            f"LOO: starting K={len(de_dfs)} folds, analytical p-values")

        self._loo_worker = ConsensusLOOWorker(
            de_dfs, labels, params,
            replication_mode='direction_only')
        self._loo_worker.fold_progress.connect(self._on_loo_fold_progress)
        run_worker(
            self._loo_worker,
            on_finished=self._on_loo_finished,
            on_failed=self._on_loo_failed,
            on_progress=self._on_loo_progress,
        )

    def _on_loo_progress(self, message):
        self._loo_tab.set_status(message)
        self.log_message.emit(f"  loo: {message}")

    def _on_loo_fold_progress(self, fold_one_based, n_folds, name):
        if self.progress_bar is not None:
            self.progress_bar.setRange(0, n_folds)
            self.progress_bar.setValue(fold_one_based)

    def _on_loo_finished(self, result):
        self._loo_btn.setEnabled(True)
        self._loo_done = True
        self._sync_buttons()
        if self.progress_bar is not None:
            self.progress_bar.setRange(0, 0)
        self._loo_result = result

        self.loo_complete.emit(result)

        self._loo_tab.populate(result)
        self._loo_tab.set_status("LOO complete.")
        self.log_message.emit(
            f"LOO complete: avg replication "
            f"{result['avg_replication_pct']:.1f}% "
            f"(range {result['min_replication_pct']:.1f}-"
            f"{result['max_replication_pct']:.1f}%)")

        from kosmic.meta_analysis.io import record_meta_stage
        params = self._ctx('params') or {}
        record_meta_stage(self._project_folder, 'meta_loo', {
            'n_folds': len(self._ctx('de_dfs') or []),
            'studies': list(self._ctx('labels') or []),
            'replication_mode': 'direction_only',
            'pooling_methods': list(params.get('method_keys') or []),
            'calibration': 'analytical',
            'avg_replication_pct': round(
                float(result['avg_replication_pct']), 2),
            'min_replication_pct': round(
                float(result['min_replication_pct']), 2),
            'max_replication_pct': round(
                float(result['max_replication_pct']), 2),
        }, selection=self._selection)

    def _on_loo_failed(self, message):
        self._loo_btn.setEnabled(True)
        if self.progress_bar is not None:
            self.progress_bar.setRange(0, 0)
        self._loo_tab.set_status(f"LOO failed: {message.splitlines()[0]}")
        self.log_message.emit(f"LOO failed: {message}")
        dialogs.warning(self, "LOO Failed", message)

    # --- Replicator characterisation ---
    def _show_replicator_characterisation(self):
        """
        Show feature comparison between replicated and failed consensus genes,
        pooled across LOO folds.
        """
        if self._loo_result is None:
            dialogs.warning(
                self, "No LOO Result",
                "Run an LOO validation first. The characterisation "
                "pools per-fold per_gene tables to compare features "
                "of replicated vs failed consensus genes.")
            return

        try:
            from kosmic.meta_analysis.consensus_loo import (
                characterise_per_gene,
                characterise_per_study,
                characterise_replicators,
            )
            rep = characterise_replicators(self._loo_result)
            per_study = characterise_per_study(self._loo_result)
            per_gene = characterise_per_gene(self._loo_result)
        except Exception as e:
            dialogs.warning(
                self, "Characterisation Failed", str(e))
            return

        dlg = QDialog(self)
        dlg.setWindowTitle("Replicator Characterisation")
        dlg.resize(1000, 700)
        lay = QVBoxLayout(dlg)

        n_total = rep['n_genes_total']
        counts = rep['n_per_reason']
        n_rep = int(counts.get('replicated', 0))
        n_wd  = int(counts.get('wrong_direction', 0))
        n_ns  = int(counts.get('not_significant', 0))
        n_ms  = int(counts.get('missing', 0))
        header = QLabel(
            f"Pooled across {rep['n_folds']} LOO folds: {n_total} "
            f"gene-fold rows (one per (gene, fold) pair -- a gene "
            f"that's consensus in every fold contributes "
            f"{rep['n_folds']} rows).  "
            f"replicated {n_rep}, wrong_direction {n_wd}, "
            f"not_significant {n_ns}, missing {n_ms}.")
        header.setWordWrap(True)
        header.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
            | Qt.TextInteractionFlag.TextSelectableByKeyboard)
        lay.addWidget(header)

        sub_tabs = QTabWidget()
        lay.addWidget(sub_tabs, stretch=1)

        # ----- Tab 1: feature comparison -----
        t1 = QWidget()
        t1_lay = QVBoxLayout(t1)
        t1_lay.setContentsMargins(4, 4, 4, 4)

        explain = SecondaryLabel(
            "Compare the mean / median of each feature between "
            "replicated and wrong_direction groups. Features that "
            "differ substantially are candidates for a post-hoc "
            "filter that would improve strict replication.\n"
            "Typical pattern when a filter is useful: replicated "
            "genes have larger |log2FC|, lower heterogeneity_i2, "
            "more studies, and smaller SE than wrong_direction "
            "failures.")
        explain.setWordWrap(True)
        t1_lay.addWidget(explain)

        summary = rep['feature_summary']
        feat_table = ResultsTable()
        feat_table.setSelectionBehavior(
            QAbstractItemView.SelectionBehavior.SelectRows)

        features = ('abs_consensus_log2FC', 'heterogeneity_i2',
                    'n_studies', 'se_approx', 'consensus_fdr')
        _NICE = {
            'abs_consensus_log2FC': '|log2FC|',
            'heterogeneity_i2':     'I2',
            'n_studies':            'n_studies',
            'se_approx':            'SE',
            'consensus_fdr':        'Cons. FDR',
        }
        cols = [Column('Reason', 'reason', 's'),
                Column('N', 'n', 'd')]
        for feat in features:
            for stat in ('mean', 'median'):
                cols.append(Column(
                    f'{_NICE[feat]} {stat}', f'{feat}_{stat}', '.3f'))

        def _decorate(item, row, col_i):
            # Swap to scientific for very small feature values.
            if col_i < 2:
                return
            key = cols[col_i].key
            v = row.get(key, float('nan'))
            try:
                f = float(v)
            except (TypeError, ValueError):
                return
            if np.isfinite(f) and abs(f) < 1e-3 and f != 0:
                item.setText(f'{f:.2e}')

        feat_table.set_schema(cols)
        feat_table.set_data(summary, decorate=_decorate)
        t1_lay.addWidget(feat_table)

        hint = self._interpret_replicator_summary(summary, rep)
        hint_label = QLabel(hint)
        hint_label.setWordWrap(True)
        hint_label.setProperty("role", "headline")
        hint_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
            | Qt.TextInteractionFlag.TextSelectableByKeyboard)
        t1_lay.addWidget(hint_label)
        sub_tabs.addTab(t1, "Feature comparison")

        # ----- Tab 2: per held-out study -----
        t2 = QWidget()
        t2_lay = QVBoxLayout(t2)
        t2_lay.setContentsMargins(4, 4, 4, 4)
        t2_explain = SecondaryLabel(
            "One row per LOO fold (= one per held-out study). High "
            "wrong_direction % in a single study suggests a "
            "study-specific artifact (e.g. DESeq2 normalisation flip, "
            "batch effect) rather than a gene-level problem.")
        t2_explain.setWordWrap(True)
        t2_lay.addWidget(t2_explain)

        ps_table = ResultsTable()
        ps_table.set_schema([
            Column('Held out',     'study_held_out',      's'),
            Column('Consensus',    'n_consensus',         'd'),
            Column('Replicated',   'n_replicated',        'd'),
            Column('Wrong dir',    'n_wrong_direction',   'd'),
            Column('Not sig',      'n_not_significant',   'd'),
            Column('Missing',      'n_missing',           'd'),
            Column('Replicated %', 'pct_replicated',      '.1f'),
            Column('Wrong dir %',  'pct_wrong_direction', '.1f'),
            Column('Not sig %',    'pct_not_significant', '.1f'),
        ])
        ps_table.set_data(per_study)
        t2_lay.addWidget(ps_table)
        sub_tabs.addTab(t2, "Per held-out study")

        # ----- Tab 3: per-gene breakdown -----
        t3 = QWidget()
        t3_lay = QVBoxLayout(t3)
        t3_lay.setContentsMargins(4, 4, 4, 4)

        n_unique_genes = len(per_gene)
        n_wd_gt0 = int((per_gene['n_wrong_direction'] > 0).sum()) \
            if len(per_gene) else 0
        t3_summary = SecondaryLabel(
            f"{n_unique_genes} unique consensus genes across all folds. "
            f"{n_wd_gt0} had at least one wrong-direction fold. "
            f"Top of the list = genes most often contradicted by "
            f"their held-out study. Sorted by wrong-direction fold "
            f"count descending. If the same ~5% of genes account for "
            f"~50% of wrong-direction failures, those specific genes "
            f"are the concrete filter targets. Table capped at top "
            f"500 to keep the UI responsive.")
        t3_summary.setWordWrap(True)
        t3_lay.addWidget(t3_summary)

        pg_shown = per_gene.head(500) if len(per_gene) else per_gene
        pg_table = ResultsTable()
        pg_table.set_schema([
            Column('Gene',          'gene',                 's'),
            Column('N folds',       'n_folds',              'd'),
            Column('Replicated',    'n_replicated',         'd'),
            Column('Wrong dir',     'n_wrong_direction',    'd'),
            Column('Not sig',       'n_not_significant',    'd'),
            Column('Missing',       'n_missing',            'd'),
            Column('Wrong dir %',   'pct_wrong_direction',  '.1f'),
            Column('Replicated %',  'pct_replicated',       '.1f'),
            Column('|log2FC| mean', 'abs_log2FC_mean',      '.3f'),
            Column('|log2FC| max',  'abs_log2FC_max',       '.3f'),
            Column('I2 mean',       'i2_mean',              '.2f'),
            Column('I2 max',        'i2_max',               '.2f'),
        ])
        pg_table.set_data(pg_shown)
        t3_lay.addWidget(pg_table)
        sub_tabs.addTab(t3, "Per-gene breakdown")

        close_btn = QPushButton("Close")
        close_btn.clicked.connect(dlg.accept)
        lay.addWidget(close_btn)

        dlg.exec()

    def _interpret_replicator_summary(self, summary, rep):
        """
        Plain-English read on whether replicated vs wrong-direction differ
        on the key features. Heuristic, not a formal test.
        """
        if len(summary) == 0:
            return "(no rows in the summary)"
        df = summary.set_index('reason')
        if ('replicated' not in df.index
                or 'wrong_direction' not in df.index):
            return "Not enough data to compare groups."
        if df.loc['replicated', 'n'] == 0:
            return "No replicated genes in this run."
        if df.loc['wrong_direction', 'n'] == 0:
            return ("No wrong-direction failures in this run. "
                    "A filter on the replicator features would "
                    "have nothing to remove.")

        lines = []
        lines.append(
            f"n replicated = {int(df.loc['replicated','n'])},  "
            f"n wrong_direction = {int(df.loc['wrong_direction','n'])}.")

        # |log2FC|
        r_lfc = df.loc['replicated', 'abs_consensus_log2FC_median']
        w_lfc = df.loc['wrong_direction', 'abs_consensus_log2FC_median']
        if pd.notna(r_lfc) and pd.notna(w_lfc):
            ratio = r_lfc / w_lfc if w_lfc > 0 else float('inf')
            arrow = ">" if r_lfc > w_lfc else "<"
            lines.append(
                f"|log2FC|: replicated {arrow} wrong "
                f"({r_lfc:.2f} vs {w_lfc:.2f}; "
                f"ratio {ratio:.1f}x)" +
                ("  <-- filter candidate" if ratio > 1.3 else ""))

        # I^2
        r_i2 = df.loc['replicated', 'heterogeneity_i2_median']
        w_i2 = df.loc['wrong_direction', 'heterogeneity_i2_median']
        if pd.notna(r_i2) and pd.notna(w_i2):
            arrow = "<" if r_i2 < w_i2 else ">"
            lines.append(
                f"Heterogeneity I2: replicated {arrow} wrong "
                f"({r_i2:.2f} vs {w_i2:.2f})" +
                ("  <-- filter candidate"
                 if (w_i2 - r_i2) > 0.1 else ""))

        # n_studies
        r_n = df.loc['replicated', 'n_studies_mean']
        w_n = df.loc['wrong_direction', 'n_studies_mean']
        if pd.notna(r_n) and pd.notna(w_n):
            arrow = ">" if r_n > w_n else "<"
            lines.append(
                f"n_studies: replicated {arrow} wrong "
                f"({r_n:.1f} vs {w_n:.1f})")

        # SE
        r_se = df.loc['replicated', 'se_approx_median']
        w_se = df.loc['wrong_direction', 'se_approx_median']
        if pd.notna(r_se) and pd.notna(w_se):
            arrow = "<" if r_se < w_se else ">"
            lines.append(
                f"SE: replicated {arrow} wrong "
                f"({r_se:.3f} vs {w_se:.3f})")

        return "\n".join(lines)



class _OlinkTab(QWidget):
    """Which pooled genes are measurable on a routine Olink assay."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(8)

        self._caption = QLabel(
            "Clinical-measurability flag, NOT a validation: panel "
            "membership says nothing about whether the protein is "
            "actually changed in disease.")
        self._caption.setWordWrap(True)
        self._caption.setProperty("role", "padded_status")
        lay.addWidget(self._caption)

        self._body = SecondaryLabel("Run a meta-analysis to see panel coverage.")
        self._body.setWordWrap(True)
        lay.addWidget(self._body)
        lay.addStretch()

    def populate(self, meta_df):
        if meta_df is None or meta_df.empty:
            self._body.setText("Run a meta-analysis to see panel coverage.")
            return
        from kosmic.meta_analysis.olink_panels import panel_summary
        try:
            summary = panel_summary(meta_df, fdr_threshold=DEFAULT_FDR)
        except (KeyError, ValueError) as exc:
            self._body.setText(f"Panel coverage unavailable: {exc}")
            return
        n = summary['n_consensus']
        lines = [f"{n:,} significant genes at FDR < {DEFAULT_FDR}.", ""]
        for info in summary['panels'].values():
            lines.append(
                f"{info['label']}: {info['n_on_panel']:,} "
                f"({info['pct']:.1f}%)")
        self._body.setText("\n".join(lines))
