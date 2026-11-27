# Background workers for the Discovery Meta-Analysis page and the
# Validation step.
#
# 'GeneMAWorker' runs the selected pooling methods over the studies'
# DE results, with one shared case/control permutation calibration
# across methods. 'ReproducibilityWorker' computes cross-dataset
# reproducibility; 'ConsensusLOOWorker' runs the leave-one-study-out
# replication of the consensus, with analytical p-values. All call into 'kosmic.meta_analysis' and carry no
# analysis logic themselves.
from __future__ import annotations

from PyQt6.QtCore import pyqtSignal

from kosmic import DEFAULT_FDR
from kosmic.gui.shared.widgets import BaseWorker


class ReproducibilityWorker(BaseWorker):
    """Run cross-dataset reproducibility analysis off the GUI thread."""

    def __init__(self, datasets, labels):
        super().__init__()
        self.datasets = datasets
        self.labels = labels

    def _run(self):
        from kosmic.meta_analysis.reproducibility import run_reproducibility
        return run_reproducibility(
            self.datasets, self.labels, threshold=DEFAULT_FDR,
            progress_cb=lambda m: self.progress.emit(m))


class GeneMAWorker(BaseWorker):
    """
    Run N pooling methods with shared CC permutation.

    Emits 'finished_ok' with a dict '{meta_df, method_dfs, method_keys}'.
    """

    def __init__(self, datasets, labels, params):
        super().__init__()
        self.datasets = datasets
        self.labels = labels
        self.params = params
        # Set when the user stops an exact permutation run: the run
        # ended on request, it did not fail (ADR-018).
        self.stopped = False

    def _run(self):
        method_keys = self.params['method_keys']
        calibration = self.params.get('calibration', 'analytical')
        min_st = self.params.get('min_studies', 3)
        n_cc_perms = self.params.get('cc_n_perms', 1000)
        n_methods = len(method_keys)

        # Step 1: Analytical pooling for each method
        from kosmic.meta_analysis.pooling_dispatch import (
            RULE_METHODS, get_analytical_pool_fn)
        analytical_dfs = {}
        for i, key in enumerate(method_keys):
            self.progress.emit(
                f"Analytical pooling {i+1}/{n_methods}: {key}...")
            pool_fn = get_analytical_pool_fn(
                key, min_st, min_votes=self.params.get('min_votes'))
            meta_df = pool_fn(self.datasets, min_studies=min_st)
            analytical_dfs[key] = meta_df

        # Step 2: CC permutation calibration (if selected). A rule method
        # (vote counting) has no p-value to calibrate and is kept as it is.
        rules = {k: analytical_dfs.pop(k) for k in list(analytical_dfs)
                 if k in RULE_METHODS}
        if calibration == 'cc_perm' and not analytical_dfs:
            method_dfs = dict(analytical_dfs)
        elif calibration == 'cc_perm':
            pb_paths = self.params.get('pseudobulk_paths', [])
            if not pb_paths:
                raise RuntimeError(
                    "No pseudobulk data. Run DE with "
                    "'Save pseudobulk' first.")

            pb_data = self._load_pseudobulk(pb_paths)
            if not pb_data:
                raise RuntimeError("Failed to load pseudobulk data.")

            from kosmic.meta_analysis.cc_permutation import (
                CCPermutationCancelled, consensus_cc_permutation)

            cc_de_method = self.params.get('de_method', 'deseq2_fast')
            self.progress.emit(
                f"CC permutation (shared DE, {cc_de_method})...")
            try:
                method_dfs = consensus_cc_permutation(
                    pb_data, analytical_dfs,
                    n_perms=n_cc_perms, seed=42,
                    de_method=cc_de_method,
                    min_studies=min_st,
                    progress_cb=lambda cur, tot: self.progress.emit(
                        f"CC permutation {cur}/{tot}"),
                    status_cb=lambda msg: self.progress.emit(msg),
                    resume_dir=self.params.get('cc_resume_dir'),
                    cancelled=self.isInterruptionRequested,
                    gene_universe=self.params.get('cc_gene_universe'),
                    refilter=self.params.get('cc_refilter', True),
                )
            except CCPermutationCancelled:
                self.stopped = True
                raise
            self.progress.emit("CC permutation complete")
        else:
            method_dfs = analytical_dfs
        method_dfs.update(rules)

        # Step 3: Merge (computes per-method FDR + consensus FDR =
        # max of per-method FDR, so a gene passes consensus iff it
        # passes every individual method's FDR threshold).
        self.progress.emit("Merging consensus results...")
        from kosmic.meta_analysis.pooling_dispatch import (
            merge_consensus_methods)
        consensus_df = merge_consensus_methods(method_keys, method_dfs)

        self.progress.emit(
            f"Pooling complete: {len(consensus_df)} genes")

        # The genes every method tested: saved with the run so the merged
        # arm can correct its FDR over the same genes.
        from kosmic.meta_analysis.gene_set import genes_tested
        return {
            'meta_df': consensus_df,
            'method_dfs': method_dfs,
            'method_keys': method_keys,
            'tested_genes': genes_tested(method_dfs, method_keys),
        }

    def _load_pseudobulk(self, pb_paths):
        from kosmic.meta_analysis.io import load_pseudobulk_set
        return load_pseudobulk_set(
            pb_paths, labels=self.labels, progress_cb=self.progress.emit)


class ConsensusLOOWorker(BaseWorker):
    """
    Held-out replication LOO across all studies.

    Re-runs the consensus pipeline once per fold (K folds), holding
    out one study each time, then tests whether each fold's consensus
    genes are independently replicated by the held-out study.
    """

    fold_progress = pyqtSignal(int, int, str)  # (fold_1based, n_folds, study_name)

    def __init__(self, datasets, labels, params,
                 replication_mode='strict'):
        super().__init__()
        self.datasets = datasets
        self.labels = labels
        self.params = dict(params, calibration='analytical')
        self.replication_mode = replication_mode

    def _run(self):
        from kosmic.meta_analysis.consensus_loo import run_consensus_loo

        K = len(self.datasets)
        if K < 3:
            raise RuntimeError(
                f"LOO validation requires at least 3 studies; got K={K}.")

        self.progress.emit(
            f"LOO: K={K} folds, mode={self.replication_mode}, "
            f"analytical p-values")

        def _fold_cb(j, n, name):
            self.fold_progress.emit(j, n, name)
            self.progress.emit(f"Fold {j}/{n}: held out {name}")

        def _stage_cb(msg):
            self.progress.emit(msg)

        result = run_consensus_loo(
            self.datasets, self.labels, self.params,
            replication_mode=self.replication_mode,
            fold_progress_cb=_fold_cb,
            stage_progress_cb=_stage_cb,
        )

        self.progress.emit(
            f"LOO complete: avg replication "
            f"{result['avg_replication_pct']:.1f}% "
            f"(range {result['min_replication_pct']:.1f}-"
            f"{result['max_replication_pct']:.1f}%)")
        return result



__all__ = [
    "ConsensusLOOWorker",
    "GeneMAWorker",
    "ReproducibilityWorker",
]
