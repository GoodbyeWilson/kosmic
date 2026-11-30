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
    assert 'Choose gene sets on the Gene DE page' in ws.pathway_de_page.status_label.text()
    text, _state = ws.compute_sidebar_status()
    assert text == 'Choose gene sets on the Gene DE page'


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
    assert ws.pathway_de_page.status_label.text() == 'Ready to score 2 pathways. Click Run.'
