"""The DE workspace is one flow, with no analysis mode to choose: Load Data,
Gene DE, Pathway DE, Enrichment, Methods. Gene sets are optional and chosen
on the Gene DE page; with them, Gene DE corrects its FDR over their genes,
shows the pathway views, and Pathway DE scores them."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

SETS = {'Glycolysis': ['HK2', 'PKM', 'LDHA'], 'TCA': ['CS', 'IDH2']}


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.fixture
def ws(app):
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    return DEWorkspace()


def test_the_steps_are_one_flow(ws):
    assert [t for t, _ in ws.STEPS] == [
        'Load Data', 'Gene Differential Expression', 'Pathway Differential Expression',
        'Enrichment', 'Methods']
    for i, page in enumerate((ws.setup_page, ws.gene_de_page, ws.pathway_de_page,
                              ws.enrichment_page, ws.methods_page)):
        ws.switch_tab(i)
        assert ws.stack.currentWidget() is page
    for gone in ('analysis_mode', 'choose_page', 'gene_set_page', 'steps_for_mode',
                 'mode_changed'):
        assert not hasattr(ws, gone), gone


def test_without_gene_sets_the_analysis_is_genome_wide(ws):
    page = ws.gene_de_page
    assert not ws.uses_gene_sets
    assert page._fdr_scope() == 'genome'
    assert page._committed_fdr_genes() is None
    assert not page._clear_sets_btn.isEnabled()


def test_chosen_gene_sets_set_the_fdr_scope_and_the_views(ws):
    page = ws.gene_de_page
    seen = []
    ws.gene_sets_changed.connect(lambda: seen.append(True))
    ws.set_gene_sets(SETS, 'Metabolic')
    assert seen and ws.uses_gene_sets
    assert ws.geneset_label == 'Metabolic: 2 pathways (5 genes)'
    assert page._fdr_scope() == 'gene_sets'
    assert page._committed_fdr_genes() == {'HK2', 'PKM', 'LDHA', 'CS', 'IDH2'}
    assert page._clear_sets_btn.isEnabled()
    for attr in ('_pw_gene_tab_idx', '_topde_tab_idx'):
        assert page.tabs.isTabVisible(getattr(page, attr))

    ws.set_gene_sets({})
    assert not ws.uses_gene_sets and ws.geneset_label == ''
    assert page._fdr_scope() == 'genome'
    for attr in ('_pw_gene_tab_idx', '_topde_tab_idx'):
        assert not page.tabs.isTabVisible(getattr(page, attr))


def test_pathway_de_asks_for_gene_sets_when_none_are_chosen(ws):
    ws.switch_tab(ws.STEP_PATHWAY_DE)
    page = ws.pathway_de_page
    assert page.status_label.text() == 'Choose gene sets to score their pathways.'
    # Chosen here or on Gene DE: one choice. Run greys out and says why.
    assert page._sets_btn.text() == 'Choose...'
    assert not page.run_pathway_btn.isEnabled()
    text, _state = ws.compute_sidebar_status()
    assert text == 'Choose gene sets to score'


def test_the_dialog_applies_the_sets_only_when_used(ws):
    from kosmic.gui.de_analysis.gene_set_dialog import GeneSetDialog
    dlg = GeneSetDialog(ws)
    assert not ws.uses_gene_sets                 # opening it changes nothing
    dlg.reject()
    assert not ws.uses_gene_sets
    dlg = GeneSetDialog(ws)
    dlg._use()
    assert ws.uses_gene_sets
    assert ws.geneset_label.startswith(dlg.explorer.current_name())


def test_pathway_de_is_ready_once_gene_sets_are_chosen(ws):
    ws.switch_tab(ws.STEP_PATHWAY_DE)
    ws.set_gene_sets(SETS, 'Metabolic')
    ws.switch_tab(ws.STEP_PATHWAY_DE)
    page = ws.pathway_de_page
    assert page._sets_btn.text().startswith('Metabolic')
    assert page._sets_note.text() == '2 pathways to score.'
    # No results yet: the results rows and the checks wait for a run.
    assert page._results_section.isHidden()
    assert not page.export_btn.isEnabled()
    assert not page.spill_btn.isEnabled()


def test_ambient_check_offers_only_contamination_measures(ws):
    """QC's pct_counts_mt and pct_counts_in_top_50_genes are not
    contamination: only the contamination panels and DecontX's estimate
    are offered, by name."""
    import numpy as np
    import pandas as pd
    from anndata import AnnData
    obs = pd.DataFrame({'pct_counts_mt': [1.0, 2.0],
                        'pct_counts_in_top_50_genes': [30.0, 40.0],
                        'pct_counts_cardiomyocyte': [0.5, 0.7],
                        'decontX_contamination': [0.1, 0.2]},
                       index=['c0', 'c1'])
    ws.current_adata = AnnData(np.ones((2, 3)), obs=obs)
    page = ws.pathway_de_page
    assert page._spill_metric_columns() == [
        'pct_counts_cardiomyocyte', 'decontX_contamination']
    page._populate_spill_metrics()
    names = [page.spill_metric_combo.itemText(i)
             for i in range(page.spill_metric_combo.count())]
    assert names == ["Cardiomyocyte (cardiac snRNA)", "DecontX estimate"]


def test_advanced_settings_is_wide_enough_for_its_rows(ws):
    """The dialog had a fixed width narrower than the gene filter line, which
    cut "Test a gene with at least" short. Every label gets its full width."""
    from PyQt6.QtWidgets import QLabel
    dlg = ws.gene_de_page._advanced_dialog
    dlg.adjustSize()
    dlg.layout().activate()
    assert dlg.width() >= dlg.layout().totalMinimumSize().width()
    short = [lab.text() for lab in dlg.findChildren(QLabel)
             if lab.isVisibleTo(dlg) and not lab.wordWrap()
             and lab.width() < lab.sizeHint().width()]
    assert short == []
