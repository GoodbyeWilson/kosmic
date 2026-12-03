"""The page frame (ADR-020): an optional page header and action bar in every
page base, the four step states, and the dataset context in the sidebar."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.mark.parametrize('base', ['SimplePage', 'SidebarPage', 'SidebarTabbedPage', 'TabbedPage'])
def test_every_page_base_offers_the_slots_on_first_use(app, base):
    from kosmic.gui.shared import widgets
    page = getattr(widgets, base)()
    assert page.page_header is None and page._action_bar is None   # nothing until asked
    header = page.set_page_header("Quality Control", "Filter low-quality cells.")
    assert page._page_outer.itemAt(0).widget() is header            # at the top
    bar = page.action_bar
    outer = page._page_outer
    assert outer.itemAt(outer.count() - 1).widget() is bar          # at the foot
    assert page.action_bar is bar and page.set_page_header("QC") is header


def test_the_header_shows_the_four_step_states(app):
    from kosmic.gui.shared.widgets import STEP_STATUS, PageHeader
    header = PageHeader()
    header.set_text("Decontaminate", "Remove ambient RNA.")
    assert header.chip.isHidden()
    for status, (text, state) in STEP_STATUS.items():
        header.set_status(status)
        assert header.chip.text() == text
        assert header.chip.property("role") == f"chip_{state}"
    assert set(STEP_STATUS) == {'running', 'completed', 'not_run', 'optional', 'attention'}
    header.set_status('attention', "2 samples failed")
    assert header.chip.text() == "2 samples failed"
    header.set_status(None)
    assert header.chip.isHidden()


def test_the_action_bar_navigates(app):
    from kosmic.gui.shared.widgets import PageActionBar, PrimaryButton
    bar = PageActionBar()
    assert bar.previous_btn.isHidden() and bar.continue_btn.isHidden()
    assert bar.isHidden()                      # nothing to show: no empty strip
    seen = []
    bar.set_previous("Marker Check", lambda: seen.append('back'))
    bar.set_continue("Decontaminate", lambda: seen.append('on'))
    run = PrimaryButton("Run DecontX")
    bar.add_primary(run)
    assert bar.continue_btn.text() == "Continue to Decontaminate"
    assert bar.previous_btn.text() == "Marker Check"
    bar.previous_btn.click()
    bar.continue_btn.click()
    assert seen == ['back', 'on']
    bar.set_continue_visible(False)
    assert bar.continue_btn.isHidden()
    assert run.parent() is bar
    assert not bar.isHidden()                  # Previous and Run still shown
    bar.previous_btn.hide()
    run.hide()
    assert bar.isHidden()
    run.show()                                 # a page showing its button again
    assert not bar.isHidden()


def test_decontaminate_uses_the_frame(app):
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    page = ws.decontx_tab
    assert page.page_header.title.text() == "Decontaminate"     # the step's name
    assert page.page_header.chip.text() == "Optional"
    bar = page.action_bar
    assert bar.previous_btn.text() == "Marker Check"
    assert bar.continue_btn.isHidden()                       # the last step
    assert page._run_btn.parent() is bar and page._recheck_btn.parent() is bar


def test_the_load_data_pages_continue_from_the_action_bar(app):
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    de = DEWorkspace()
    bar = de.setup_page.action_bar
    assert bar.continue_btn.text() == "Continue to Gene DE"
    # Nothing loaded yet: Continue is there but unavailable, so the bar
    # does not appear and disappear as the page loads.
    assert not bar.continue_btn.isHidden() and not bar.continue_btn.isEnabled()
    assert not hasattr(de.setup_page, '_continue_btn')

    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    bar = ws.download_tab.action_bar
    assert bar.continue_btn.text() == "Continue to Gene Names"
    assert not hasattr(ws.download_tab, '_continue_btn')


def test_the_sidebar_shows_the_dataset_context(app):
    from kosmic.gui.shared.workflow_sidebar import WorkflowSidebar
    bar = WorkflowSidebar()
    assert bar._context.isHidden()
    bar.set_context("Chaffin", "357,437 cells · 36,492 genes")
    assert not bar._context.isHidden()
    assert bar._context_title.text() == "Chaffin"
    assert bar._context_detail.text() == "357,437 cells · 36,492 genes"
    bar.set_context(None)
    assert bar._context.isHidden()


def test_stage_two_pages_have_the_frame(app):
    """ADR-020 stage 2: each step page's header is its step, with Previous
    and Continue to the steps either side; figures name themselves."""
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    from kosmic.gui.meta_analysis.workspace import MetaAnalysisWorkspace
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    de = DEWorkspace()
    page = de.enrichment_page
    assert page.page_header.title.text() == "Enrichment"
    assert page.action_bar.previous_btn.text() == "Pathway Differential Expression"
    assert page.action_bar.continue_btn.text() == "Continue to Methods"
    page.action_bar.continue_btn.click()
    assert de.stack.currentWidget() is de.methods_page
    assert de.methods_page.action_bar.continue_btn.isHidden()    # the last step
    assert de.pathway_de_page.page_header.title.text() == "Pathway Differential Expression"

    meta = MetaAnalysisWorkspace()
    assert meta._agreement_page.page_header.title.text() == "Study agreement"
    assert meta._agreement_page.action_bar.previous_btn.text() == "Enrichment"
    assert meta._methods_page.page_header.title.text() == "Methods"

    scrna = ScRNAWorkspace()
    bar = scrna.decontx_tab.action_bar
    assert scrna.decontx_tab.page_header.title.text() == "Decontaminate"
    assert bar.previous_btn.text() == "Marker Check" and bar.continue_btn.isHidden()
    assert not hasattr(scrna, 'filter_tab')                  # no Subset step

    from kosmic.gui.figure_export.pages.volcano import VolcanoPage
    from kosmic.gui.figure_export.workspace import FigureExportWorkspace
    figures = FigureExportWorkspace()
    volcano = next(p for p in figures.findChildren(VolcanoPage))
    assert volcano.page_header.title.text() == "Volcano Plot"
    assert volcano.page_header.purpose.text().startswith("Every gene's change")


def test_every_workflow_page_leads_on(app):
    """Each step page has its step as the header, Previous (but the first)
    and Continue (but the last); Continue turns blue once the step is done."""
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    from kosmic.gui.meta_analysis.workspace import MetaAnalysisWorkspace
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    scrna, de, meta = ScRNAWorkspace(), DEWorkspace(), MetaAnalysisWorkspace()
    for ws, steps in ((scrna, scrna.WORKFLOW_STEPS), (de, de.STEPS), (meta, meta.STEPS)):
        pages = dict(ws._framed_pages)
        if ws is meta:
            pages[0] = None                         # Load Data: its own bar
        assert sorted(pages) == list(range(len(steps))), (type(ws).__name__, sorted(pages))
        for i, page in ws._framed_pages.items():
            assert page.page_header.title.text() == steps[i][0]
            bar = page.action_bar
            assert bar.continue_btn.isHidden() == (i == len(steps) - 1), (steps[i][0])
            if 0 < i:
                assert bar.previous_btn.text() == steps[i - 1][0], steps[i][0]
    bar = scrna.gene_names_tab.action_bar
    assert bar.continue_btn.objectName() == "secondary_button"      # not done yet
    scrna.mark_step_complete(1)
    assert bar.continue_btn.objectName() == "primary_button"
    assert scrna.gene_names_tab._apply_btn.parent() is bar
    # Inspect's Save sits at the foot of its setup form, not in the bar.
    save = scrna.inspect_tab.save_setup_btn
    assert save.parent() is not scrna.inspect_tab.action_bar
    assert type(save.parent()).__name__ == '_StageActions'


def test_qc_shows_one_stage_at_a_time(app, tmp_path):
    """QC: a step bar over one screen per stage (filter, doublets,
    normalise), the next stage to do shown; the stage's action in the action
    bar says what it does; Skip on the optional stage; Normalise shows each
    cell's total counts."""
    import anndata
    import numpy as np
    import pandas as pd
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    qc = ws.qc_tab
    assert qc._stage_order == ('filter', 'doublets', 'normalise')
    rng = np.random.default_rng(0)
    counts = rng.poisson(5, (40, 30)).astype(np.float32) * 10
    qc.adata = anndata.AnnData(counts)
    qc.h5ad_path = tmp_path / "s.h5ad"
    qc._update_controls()
    assert qc._step_bar.current() == 'filter' and not qc._filter_go.isHidden()
    assert qc._doublet_go.isHidden()                         # another stage's action
    assert qc.page_header.chip.text() == "0 of 3 done"
    # The histogram's live count names the action.
    qc._qc_histogram.set_data(pd.DataFrame(
        {'n_genes_by_counts': rng.integers(100, 3000, 40).astype(float)}))
    qc._qc_histogram.set_threshold('n_genes_by_counts', 'min', 1000)
    assert qc._filter_go.text().startswith("Remove ") and "would be removed" in qc._filter_preview.text()
    # Filtered: on to the next stage, with its Skip.
    qc.adata.obs['n_genes_by_counts'] = rng.integers(400, 3000, 40)
    qc.adata.obs['pct_counts_mt'] = rng.uniform(0, 4, 40)
    qc.adata.obs['total_counts'] = rng.integers(1000, 20000, 40).astype(float)
    qc._update_controls()
    # Filter has run: it stays shown (its result), and Next takes you on.
    assert qc._step_bar.current() == 'filter' and qc._step_bar.state('filter') == 'done'
    assert not qc._data_note.isHidden() and "at least" in qc._data_note.text()
    assert not qc._pager.next_btn.isHidden() and qc._pager.next_btn.text() == "Next: Doublets"
    qc._pager.next_btn.click()
    assert qc._step_bar.current() == 'doublets'
    qc._doublet_skip.click()
    assert qc._step_bar.current() == 'normalise' and qc._step_bar.state('doublets') == 'skipped'
    assert qc.page_header.chip.text() == "2 of 3 done"
    # Normalise: each cell's total counts, and what normalising will do.
    assert not qc._norm_go.isHidden()
    assert "Normalising rescales every cell to" in qc._norm_preview.text()
    qc.adata.X = np.log1p(qc.adata.X / 100)                  # normalised
    qc._update_controls()
    assert "already normalised" in qc._data_note.text()
    qc._show_stage('normalise')
    assert qc._norm_preview.text().split("<br>")[1].startswith("Normalised")


def test_cluster_shows_one_stage_at_a_time(app, tmp_path):
    """Cluster: a step bar over one screen per stage (PCA, Clustering,
    Annotate, Subcluster), the next stage to do shown; each stage's action
    in the action bar; Annotate's names the chosen method."""
    import anndata
    import numpy as np
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    cl = ws.cluster_tab
    assert cl._pager.order == ('pca', 'clustering', 'annotate', 'subcluster')
    rng = np.random.default_rng(0)
    a = anndata.AnnData(rng.poisson(2, (50, 20)).astype(np.float32))
    cl.set_data(a, str(tmp_path / "s.h5ad"))
    assert cl._step_bar.current() == 'pca' and not cl.run_pca_btn.isHidden()
    # Next is there before PCA has run, greyed, and says why.
    assert not cl._pager.next_btn.isHidden() and not cl._pager.next_btn.isEnabled()
    assert cl._pager.next_btn.toolTip() == "Run this stage first."
    assert cl.run_cluster_btn.isHidden()                      # another stage's action
    assert cl.page_header.chip.text() == "0 of 3 done"
    # PCA and clustering done (new data): on to Annotate.
    b = a.copy()
    b.obsm['X_pca'] = rng.normal(size=(50, 5))
    b.obsm['X_umap'] = rng.normal(size=(50, 2))
    b.obs['leiden'] = (np.arange(50) % 3).astype(str)
    cl.set_data(b, str(tmp_path / "t.h5ad"))
    assert cl._step_bar.current() == 'annotate' and cl.page_header.chip.text() == "2 of 3 done"
    assert not cl._annot_go.isHidden() and cl._annot_go.text() == "Annotate"
    cl.annotate_tab.method_combo.setCurrentIndex(3)
    assert cl._annot_go.text() == "Annotate"                 # the method is chosen above it
    assert all(btn.isHidden() for btn in cl._annot_methods)  # one Run, in the action bar
    # Clustering and Subcluster share the UMAP.
    cl._pager.show('subcluster')
    assert cl._umap_slots['subcluster'].indexOf(cl._umap_container) >= 0
    cl._pager.show('clustering')
    assert cl._umap_slots['clustering'].indexOf(cl._umap_container) >= 0
    assert cl._pager.next_btn.text() == "Next: Annotate"
    # Annotated: Subcluster (optional, after the last required stage) is
    # reached from the step bar, not by Next; Continue is the way on.
    b.obs['cell_type'] = 'T cell'
    cl._sync_stages()
    cl._pager.show('annotate')
    assert cl._pager.next_btn.isHidden()
    assert not cl.action_bar._continue_held
    # A stage's action sits at the foot of its settings, not in the action bar.
    assert cl._annot_go.parentWidget() is not cl.action_bar
    assert cl.run_pca_btn.parentWidget() is not cl.action_bar


def test_staged_pages_reset_when_the_study_closes(app):
    """Closing the study resets QC and Cluster without error."""
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    ws.qc_tab.reset_state()
    ws.cluster_tab.reset_state()
    assert ws.cluster_tab.page_header.chip.text() == "0 of 3 done"
