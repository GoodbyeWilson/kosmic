"""Preranked GSEA: the DE page's 'Rank genes by' choice, and the meta-analysis
Enrichment step saving each library GSEA under the pooling run it ranked, which
Figure Export then reads with that run (kosmic.meta_analysis.saved)."""
import os
import time

import pandas as pd
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


DE = pd.DataFrame({'names': ['A', 'B', 'C'], 'logfoldchanges': [3.0, -0.5, 0.2],
                   'statistic': [1.0, -6.0, 4.0], 'pvals_adj': [0.2, 0.01, 0.03],
                   'pvals': [0.1, 0.001, 0.003]})


class _Ws:
    """The parts of the DE workspace the Enrichment page reads for GSEA."""

    def __init__(self, de):
        from PyQt6.QtCore import QObject, pyqtSignal

        class _Sig(QObject):
            log_message = pyqtSignal(str)
            status_message = pyqtSignal(str)
        self._sig = _Sig()
        self.log_message = self._sig.log_message
        self.status_message = self._sig.status_message
        self.de_results = de
        self.gene_de_genome_wide = de
        self.progress_bar = None
        self.gsea_library_name = None
        self.project_dir = None


def _de_page(de):
    from kosmic.gui.de_analysis.pages.enrichment_page import EnrichmentPage
    return EnrichmentPage(_Ws(de))


def _capture(monkeypatch):
    """Stop the GSEA worker from running; record the ranking it was given."""
    import kosmic.gui.de_analysis.pages.enrichment_page as ep
    import kosmic.gui.de_analysis.workers as workers
    seen = {}

    class FakeWorker:
        def __init__(self, rank_df, lib_id, *a, **k):
            seen['rank'] = rank_df.set_index('names')['logfoldchanges'].to_dict()
            seen['library'] = lib_id
            seen['gene_sets'] = k.get('gene_sets')
    monkeypatch.setattr(workers, 'LibraryGseaWorker', FakeWorker)
    monkeypatch.setattr(ep, 'run_worker', lambda *a, **k: None)
    return seen


def test_the_de_page_runs_gsea_of_hallmark_ranked_by_the_statistic(app):
    page = _de_page(DE)
    assert page._library_combo.currentData() == 'MSigDB_Hallmark_2026.2_Hs'
    assert page._rank_by() == 'statistic'
    assert not hasattr(page, '_method_combo') and not hasattr(page, '_rank_combo')
    assert 'Wald statistic' in page._about.text()


def test_gsea_ranks_by_the_test_statistic(app, monkeypatch):
    seen = _capture(monkeypatch)
    page = _de_page(DE)
    page._run_gsea()
    assert seen['rank'] == {'A': 1.0, 'B': -6.0, 'C': 4.0}
    params = page._enrichment_params()
    assert params['method'] == 'gsea' and params['rank_by'] == 'statistic'
    assert (params['gsea_min_size'], params['gsea_max_size']) == (15, 500)


def test_the_chosen_gene_sets_are_a_library_of_their_own(app, monkeypatch, tmp_path):
    """GSEA of the gene sets chosen on Gene DE runs here, as the first
    library, through the same test; its results keep their own file (the
    one Figure Export reads), so a library run does not replace them."""
    from kosmic.de.fgsea import FGSEA_RESULTS_FILE, GSEA_LIBRARY_RESULTS_FILE
    from kosmic.gui.de_analysis.pages.enrichment_page import CHOSEN, EnrichmentPage
    seen = _capture(monkeypatch)
    ws = _Ws(DE)
    page = EnrichmentPage(ws)
    assert page._library_combo.findData(CHOSEN) == -1      # none chosen: not offered
    ws.pathway_gene_sets = {'P1': ['A', 'B'], 'P2': ['C']}
    ws.geneset_label = 'Metabolic'
    page._populate_libraries()
    assert page._library_combo.itemText(0) == 'Your gene sets: Metabolic'
    page._library_combo.setCurrentIndex(0)
    page._run_gsea()
    assert seen['gene_sets'] == {'P1': ['A', 'B'], 'P2': ['C']}
    ws.run_folder = lambda: tmp_path
    page._results_folder = lambda: tmp_path
    assert page._gsea_results_path().name == FGSEA_RESULTS_FILE
    page._gsea_library_id = 'MSigDB_Hallmark_2026.2_Hs'
    assert page._gsea_results_path().name == GSEA_LIBRARY_RESULTS_FILE


def test_results_follow_the_library_chosen(app):
    """A library's results are shown under its own name only: choosing
    another clears them, choosing it again shows them again."""
    page = _de_page(DE)
    res = pd.DataFrame({'names': ['HALLMARK_X', 'HALLMARK_Y'], 'nes': [2.1, -1.5],
                        'es': [0.6, -0.4], 'pvals': [0.001, 0.2],
                        'pvals_adj': [0.002, 0.3], 'leading_edge': ['A;B', 'C']})
    page._running_choice = page._library_combo.currentData()
    page._show_gsea_results(res, save=False)
    assert page._table.rowCount() == 2
    assert not page._results_section.isHidden()
    assert page._tested_value.text() == '2 gene sets'
    assert page._sig_value.text() == '1 gene set'
    page._library_combo.setCurrentIndex(page._library_combo.currentIndex() + 1)
    assert page._table.rowCount() == 0 and page._results_section.isHidden()
    page._library_combo.setCurrentIndex(page._library_combo.currentIndex() - 1)
    assert page._table.rowCount() == 2


def test_a_result_without_the_statistic_is_not_ranked_by_something_else(app, monkeypatch):
    seen = _capture(monkeypatch)
    page = _de_page(DE.drop(columns='statistic'))
    page._run_gsea()
    assert 'rank' not in seen
    assert "no 'statistic' column" in page._status_label.text()
    assert page._run_btn.isEnabled()


def test_the_meta_step_ranks_by_a_methods_z(app):
    from kosmic.gui.meta_analysis.pages.enrichment_step import MetaEnrichmentPage
    p = MetaEnrichmentPage()
    assert p._rank_by() == 'z_stat'
    assert 'Rank genes by' in p._about.text()


def _tables():
    """A consensus run's merged table (REML's z) and each method's own."""
    z = {'reml': [1.0, -6.0, 4.0], 'sumrank': [5.0, -2.0, 0.5],
         'stouffer': [2.0, -3.0, 3.5], 'vote_count': [1, -3, 2]}
    dfs = {k: DE.assign(z_stat=v) for k, v in z.items()}
    return dfs['reml'], dfs


def test_a_single_method_run_names_its_ranking_and_keeps_its_file_name(app, monkeypatch, tmp_path):
    from kosmic.gui.meta_analysis.pages.enrichment_step import MetaEnrichmentPage
    seen = _capture(monkeypatch)
    merged, dfs = _tables()
    p = MetaEnrichmentPage()
    p.set_project_folder(tmp_path, selection='decontX_counts/Cardiomyocyte')
    p.set_meta_results(dfs['stouffer'], run_stem='consensus_stouffer_analytical',
                       method_dfs={'stouffer': dfs['stouffer']}, method_keys=['stouffer'])
    assert p._rank_combo.isHidden()
    assert p._ranking_label.text().startswith("Ranked by Stouffer's combined Z.")
    p._run_gsea()
    assert seen['rank'] == {'A': 2.0, 'B': -3.0, 'C': 3.5}
    assert p._gsea_results_path().name == 'consensus_stouffer_analytical_gsea_MSigDB_Hallmark_2026.2_Hs.csv'
    assert p._enrichment_params()['rank_method'] == 'stouffer'


def test_a_consensus_run_lets_you_pick_the_ranking(app, monkeypatch, tmp_path):
    from kosmic.gui.meta_analysis.pages.enrichment_step import MetaEnrichmentPage
    seen = _capture(monkeypatch)
    merged, dfs = _tables()
    keys = ['sumrank', 'stouffer', 'reml', 'vote_count']
    p = MetaEnrichmentPage()
    p.set_project_folder(tmp_path, selection='decontX_counts/Cardiomyocyte')
    stem = 'consensus_sumrank_stouffer_reml_vote_count_analytical'
    p.set_meta_results(merged, run_stem=stem, method_dfs=dfs, method_keys=keys)
    # REML first, then the run's order; vote counting is not offered.
    combo = [p._rank_combo.itemData(i) for i in range(p._rank_combo.count())]
    assert combo == ['reml', 'sumrank', 'stouffer']
    assert not p._rank_combo.isHidden()
    assert "REML's pooled z" in p._ranking_label.text()

    p._rank_combo.setCurrentIndex(combo.index('sumrank'))
    assert "SumRank's z" in p._ranking_label.text()
    p._run_gsea()
    assert seen['rank'] == {'A': 5.0, 'B': -2.0, 'C': 0.5}
    assert p._gsea_results_path().name == f'{stem}_gsea_sumrank_MSigDB_Hallmark_2026.2_Hs.csv'
    assert p._enrichment_params()['rank_method'] == 'sumrank'


def test_the_merged_table_stands_in_for_the_base_methods_own(app, monkeypatch):
    from kosmic.gui.meta_analysis.pages.enrichment_step import MetaEnrichmentPage
    seen = _capture(monkeypatch)
    merged, _ = _tables()
    p = MetaEnrichmentPage()
    p.set_meta_results(merged, run_stem='consensus_reml_analytical',
                       method_dfs=None, method_keys=['reml'])
    p._run_gsea()
    assert seen['rank'] == {'A': 1.0, 'B': -6.0, 'C': 4.0}


def test_a_vote_counting_run_is_not_ranked(app, monkeypatch):
    from kosmic.gui.meta_analysis.pages.enrichment_step import MetaEnrichmentPage
    seen = _capture(monkeypatch)
    _, dfs = _tables()
    p = MetaEnrichmentPage()
    p.set_meta_results(dfs['vote_count'], run_stem='consensus_vote_count_analytical',
                       method_dfs={'vote_count': dfs['vote_count']},
                       method_keys=['vote_count'])
    assert 'Vote counting' in p._ranking_label.text()
    p._run_gsea()
    assert 'rank' not in seen


def test_the_run_context_hands_over_each_methods_table(app):
    from kosmic.gui.meta_analysis.pages.gene_ma_page import GeneMAPage
    page = GeneMAPage()
    ctx = page.get_run_context()
    assert ctx['run_method_keys'] is None and ctx['method_dfs'] is None
    merged, dfs = _tables()
    page._meta_df, page._method_keys, page._method_dfs = merged, ['reml', 'sumrank'], dfs
    ctx = page.get_run_context()
    assert ctx['run_method_keys'] == ['reml', 'sumrank'] and ctx['method_dfs'] is dfs


def test_the_meta_step_saves_gsea_under_the_run_it_ranked(app, tmp_path):
    from kosmic.gui.meta_analysis.pages.enrichment_step import MetaEnrichmentPage
    from kosmic.paths import meta_output_dir

    p = MetaEnrichmentPage()
    p.set_project_folder(tmp_path, selection='decontX_counts/Cardiomyocyte')
    p._gsea_library_id = 'MSigDB_Hallmark_2026.2_Hs'
    folder = meta_output_dir(tmp_path, 'decontX_counts/Cardiomyocyte')
    p.set_meta_results(DE.assign(z_stat=DE['statistic']), run_stem='consensus_reml_analytical')
    assert p._gsea_results_path() == folder / 'consensus_reml_analytical_gsea_MSigDB_Hallmark_2026.2_Hs.csv'
    p.set_meta_results(DE.assign(z_stat=DE['statistic']), run_stem='consensus_stouffer_analytical')
    assert p._gsea_results_path().name == 'consensus_stouffer_analytical_gsea_MSigDB_Hallmark_2026.2_Hs.csv'
    p.set_meta_results(DE.assign(z_stat=DE['statistic']))       # run not known: the old name
    assert p._gsea_results_path().name == 'gsea_library_results_MSigDB_Hallmark_2026.2_Hs.csv'


def test_the_run_context_names_the_saved_run(app):
    from kosmic.gui.meta_analysis.pages.gene_ma_page import GeneMAPage
    page = GeneMAPage()
    assert page.get_run_context()['run_stem'] is None          # nothing run yet
    page._meta_df = pd.DataFrame({'names': ['A']})
    page._method_keys = ['reml']
    assert page.get_run_context()['run_stem'] == 'consensus_reml_analytical'


def test_figure_export_reads_each_runs_own_gsea(tmp_path):
    from kosmic.meta_analysis.saved import MetaRun, figure_inputs
    from kosmic.paths import meta_output_dir

    folder = meta_output_dir(tmp_path, 'decontX_counts/Cardiomyocyte')
    folder.mkdir(parents=True)
    runs = {}
    for k in ('reml', 'stouffer'):
        runs[k] = folder / f'consensus_{k}_analytical.csv'
        runs[k].write_text('names\nA\n')
        pd.DataFrame({'names': [f'SET_{k.upper()}'], 'nes': [1.0], 'pvals_adj': [0.01]}).to_csv(
            folder / f'consensus_{k}_analytical_gsea_MSigDB_Hallmark_2026.2_Hs.csv', index=False)
        time.sleep(0.02)
    # An older-style file, newer than both: it must not be taken for either run.
    pd.DataFrame({'names': ['SET_OLD'], 'nes': [1.0], 'pvals_adj': [0.01]}).to_csv(
        folder / 'gsea_library_results_MSigDB_Hallmark_2026.2_Hs.csv', index=False)
    for k in ('reml', 'stouffer'):
        fi = figure_inputs(MetaRun(tmp_path, 'decontX_counts/Cardiomyocyte', runs[k]))
        assert list(fi['gsea_library_results']['names']) == [f'SET_{k.upper()}']
    # A run with no GSEA of its own falls back to the older-style file.
    other = folder / 'consensus_sumrank_analytical.csv'
    other.write_text('names\nA\n')
    fi = figure_inputs(MetaRun(tmp_path, 'decontX_counts/Cardiomyocyte', other))
    assert list(fi['gsea_library_results']['names']) == ['SET_OLD']
