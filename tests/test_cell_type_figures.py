"""Cell Types figures: marker dot plot, marker score embeddings, composition."""
from __future__ import annotations

import os
from unittest import mock

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from kosmic.visualisation.scrna.composition import composition_table, create_composition_plot
from kosmic.visualisation.scrna.markers import (
    create_marker_dotplot, create_marker_score_grid, order_rows, panel_scores, scale_scores,
)
from kosmic.visualisation.scrna.umap import _soft_palette, category_colours

PANEL = {'Cardiomyocyte': ['TNNT2', 'MYH6'], 'Fibroblast': ['DCN', 'LUM'],
         'Endothelial': ['VWF', 'PECAM1']}


def _adata(seed=0):
    """Three typed cell populations, each expressing its own panel genes,
    plus filler genes; X is log1p of counts per 10,000."""
    rng = np.random.default_rng(seed)
    types = ['Ventricular Cardiomyocyte', 'Fibroblast', 'Endothelial Cell', 'Unknown']
    genes = [g for gs in PANEL.values() for g in gs] + [f'G{i}' for i in range(60)]
    n = 400
    labels = np.repeat(types, n // 4)
    counts = rng.poisson(1.0, (n, len(genes))).astype(float)
    for t, (_, gs) in zip(types, PANEL.items()):
        for g in gs:
            counts[labels == t, genes.index(g)] += 30
    x = np.log1p(counts / counts.sum(1, keepdims=True) * 1e4)
    obs = pd.DataFrame({
        'cell_type': pd.Categorical(labels),
        '_role': np.tile(['control', 'disease'], n // 2),
        'sample': [f's{i % 6}' for i in range(n)],
    }, index=[f'c{i}' for i in range(n)])
    a = ad.AnnData(X=sp.csr_matrix(x.astype(np.float32)), obs=obs,
                   var=pd.DataFrame(index=genes))
    a.obsm['X_umap'] = rng.normal(size=(n, 2))
    return a


def test_bundled_cardiac_panel_loads():
    from kosmic.reference.marker_panels import builtin_panels
    panel = builtin_panels()['Cardiac (human, curated)']
    assert len(panel) == 17 and panel['Cardiomyocyte'][0] == 'TNNT2'


def test_rows_follow_the_panel_by_expression_not_name():
    mean = pd.DataFrame({'LYVE1+ Macrophage': [0, 0, 3], 'Fibro': [0, 2, 0], 'CM': [4, 0, 0]},
                        index=['TNNT2', 'DCN', 'CD163'])
    owner = {'TNNT2': 'Cardiomyocyte', 'DCN': 'Fibroblast', 'CD163': 'Myeloid'}
    assert order_rows(mean, owner) == ['CM', 'Fibro', 'LYVE1+ Macrophage']


def test_scaled_scores_span_zero_to_one():
    v = scale_scores(np.r_[np.zeros(990), np.linspace(1, 5, 10)])
    assert v.min() == 0 and v.max() == 1


def test_panel_scores_peak_in_the_marked_type():
    a = _adata()
    scores = panel_scores(a, PANEL)
    cm = (a.obs['cell_type'] == 'Ventricular Cardiomyocyte').to_numpy()
    v, genes = scores['Cardiomyocyte']
    assert genes == ['TNNT2', 'MYH6']
    assert v[cm].mean() > 5 * v[~cm].mean()


def test_composition_rows_sum_to_100_largest_first():
    pct = composition_table(['A', 'A', 'A', 'B', 'A', 'B'], ['x', 'x', 'x', 'x', 'y', 'y'],
                            ['y', 'x'])
    assert list(pct.index) == ['y', 'x'] and list(pct.columns) == ['A', 'B']
    assert np.allclose(pct.sum(axis=1), 100)


def test_composition_colours_match_the_embedding_plot():
    labels = ['b', 'a', 'c', 'a']
    assert category_colours(labels) == dict(zip(['a', 'b', 'c'], _soft_palette(3)))


def test_pastel_gives_twenty_types_distinct_colours_without_red_or_blue():
    from kosmic.visualisation.style import DOWN_COLOR, UP_COLOR
    colours = _soft_palette(20, 'Pastel')
    assert len(set(colours)) == 20
    assert not {UP_COLOR, DOWN_COLOR} & set(colours)


def test_a_category_keeps_its_colour_when_another_study_holds_more():
    full = category_colours(['a', 'b', 'c'])
    assert category_colours(['a', 'c'], categories=['a', 'b', 'c']) == full
    # Without the project's categories, 'c' takes 'b's colour.
    assert category_colours(['a', 'c'])['c'] == full['b']


def _project_of_two(tmp_path):
    """Two studies whose cell types differ: B has 'Myeloid' renamed to
    'Monocyte', which sorts between A's types."""
    from tests.study_folder import make_study_folder
    from kosmic.scrna.load.h5ad_meta import registered_h5ad
    a = make_study_folder(tmp_path, 'StudyA')
    b = make_study_folder(tmp_path, 'StudyB')
    path = registered_h5ad(b)
    adata = ad.read_h5ad(path)
    adata.obs['cell_type'] = adata.obs['cell_type'].cat.rename_categories(
        {'Myeloid': 'Monocyte'})
    adata.write_h5ad(path)
    return a, b


def test_project_categories_span_every_study(tmp_path):
    from kosmic.scrna.load.h5ad_meta import project_categories, read_obs_categories
    a, b = _project_of_two(tmp_path)
    assert read_obs_categories(next((b / 'processed_data').glob('*.h5ad')), 'cell_type') == [
        'Endothelial', 'Fibroblast', 'Monocyte']
    assert project_categories(a, 'cell_type') == [
        'Endothelial', 'Fibroblast', 'Monocyte', 'Myeloid']
    assert project_categories(a, 'no_such_column') == []


def test_umap_page_colours_a_cell_type_alike_in_every_study(qapp, tmp_path):
    from tests.study_folder import figure_workspace
    from kosmic.gui.figure_export.pages.umap import UMAPPage
    from kosmic.visualisation.scrna import umap
    a, b = _project_of_two(tmp_path)
    used = {}
    real = umap.create_embedding_plot

    def spy(*args, **kwargs):
        used[study] = kwargs['colours']
        return real(*args, **kwargs)

    with mock.patch.object(umap, 'create_embedding_plot', spy):
        for study in (a, b):
            ws = figure_workspace(study=study)
            ws.source.scrna_adata()   # starts the read of the study's file
            ws.source.wait()
            page = UMAPPage(ws)
            _open(page, qapp)
        assert used[a]['Fibroblast'] == used[b]['Fibroblast']
        assert used[a]['Myeloid'] != used[b]['Monocyte']

        # Off, each study colours only its own types, as before.
        page._controls.same_colours.setChecked(False)
        _open(page, qapp)
        assert used[b] == category_colours(['Endothelial', 'Fibroblast', 'Monocyte'])


def test_plots_render():
    a = _adata()
    from kosmic.scrna.inspect.gene_group import marker_panel, summarise_gene_group
    genes, owner = marker_panel(PANEL, cell_types=list(PANEL))
    s = summarise_gene_group(a, genes, group_col='cell_type')
    for fig in (create_marker_dotplot(s.mean_matrix, s.pct_matrix, owner),
                create_marker_score_grid(a.obsm['X_umap'], panel_scores(a, PANEL)),
                create_composition_plot(composition_table(a.obs['cell_type'], a.obs['_role']),
                                        category_colours(a.obs['cell_type']),
                                        blocks=[('Control', 1), ('Disease', 1)])):
        assert fig is not None
        plt.close(fig)


@pytest.fixture
def qapp():
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    from PyQt6.QtWidgets import QApplication
    from kosmic.gui.figure_export.pages._base import wait_for_renders
    yield QApplication.instance() or QApplication([])
    # A page discarded while its preview renders would take the thread with it.
    wait_for_renders()


def _open(page, qapp):
    """Open *page* as the Figures workspace does, wait for the preview it
    starts, and check the preview was drawn."""
    from kosmic.gui.figure_export.pages._base import wait_for_renders
    page.on_activated()
    wait_for_renders()
    qapp.processEvents()   # deliver the finished render to the page
    assert page._preview._pixmap is not None, page._status_lbl.text()


def _workspace(a):
    from tests.study_folder import figure_workspace
    return figure_workspace(scrna_adata=a)


def _export(page, path):
    from PyQt6.QtWidgets import QFileDialog
    with mock.patch.object(QFileDialog, 'getSaveFileName', return_value=(str(path), '')):
        page._export_current()
    assert page._status_lbl.text().startswith('Exported'), page._status_lbl.text()


def test_dot_plot_page_exports_numbers_without_unlabelled_cells(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.cell_types import MarkerDotPlotPage, _expression_label
    a = _adata()
    assert 'log1p(CP10K)' in _expression_label(a)
    page = MarkerDotPlotPage(_workspace(a))
    _open(page, qapp)
    _export(page, tmp_path / 'dot.png')
    table = pd.read_csv(tmp_path / 'dot.csv')
    assert 'Unknown' not in set(table['cell_type'])
    assert {'gene', 'marks', 'mean_expression', 'pct_expressing'} <= set(table.columns)


def test_score_page_renders(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.cell_types import MarkerScoreUMAPPage
    page = MarkerScoreUMAPPage(_workspace(_adata()))
    _open(page, qapp)
    _export(page, tmp_path / 'scores.png')


@pytest.mark.parametrize('by_sample', [False, True])
def test_composition_page(qapp, tmp_path, by_sample):
    from kosmic.gui.figure_export.pages.cell_types import BARS_SAMPLE, CompositionPage
    page = CompositionPage(_workspace(_adata()))
    _open(page, qapp)
    if by_sample:
        # Changing a control starts a new preview, as in the app.
        page._controls.bars.setCurrentText(BARS_SAMPLE)
        _open(page, qapp)
    _export(page, tmp_path / 'comp.png')
    table = pd.read_csv(tmp_path / 'comp.csv', index_col='cell_type')
    assert 'Unknown' not in table.index
    assert list(table.columns) == ([f's{i}' for i in (0, 2, 4, 1, 3, 5)] if by_sample
                                   else ['Control', 'Disease'])
    assert np.allclose(table.sum(), 100, atol=0.01)


def _atlas():
    """The test dataset as an atlas: three studies in a stored order that
    is not alphabetical."""
    a = _adata()
    a.obs['study'] = pd.Categorical(np.tile(['Zeta', 'Alpha', 'Mid'], a.n_obs // 3 + 1)[:a.n_obs],
                                    categories=['Zeta', 'Alpha', 'Mid'])
    return a


def test_study_bars_are_offered_only_for_an_atlas(qapp):
    from kosmic.gui.figure_export.pages.cell_types import (BARS_STUDY, BARS_STUDY_CONDITION,
                                                           CompositionPage)
    for a, offered in ((_adata(), False), (_atlas(), True)):
        page = CompositionPage(_workspace(a))
        _open(page, qapp)
        items = {page._controls.bars.itemText(i) for i in range(page._controls.bars.count())}
        assert ({BARS_STUDY, BARS_STUDY_CONDITION} <= items) is offered


@pytest.mark.parametrize('by_condition', [True, False])
def test_composition_by_study_exports_percentages_and_counts(qapp, tmp_path, by_condition):
    from kosmic.gui.figure_export.pages.cell_types import (BARS_STUDY, BARS_STUDY_CONDITION,
                                                           CompositionPage)
    a = _atlas()
    page = CompositionPage(_workspace(a))
    _open(page, qapp)
    page._controls.bars.setCurrentText(BARS_STUDY_CONDITION if by_condition else BARS_STUDY)
    page._controls.counts.setChecked(True)
    page._controls.unit.setCurrentText('Nuclei')
    _open(page, qapp)
    t = page._table()
    studies = ['Zeta', 'Alpha', 'Mid']                     # the stored order
    if by_condition:
        assert t['blocks'] == [(s, 2) for s in studies]
        assert t['labels'] == ['Control', 'Disease'] * 3
    else:
        assert t['blocks'] is None and t['labels'] == studies

    _export(page, tmp_path / 'comp.png')
    pct = pd.read_csv(tmp_path / 'comp.csv', index_col='cell_type')
    counts = pd.read_csv(tmp_path / 'comp_counts.csv', index_col='cell_type')
    bars = ([f'{s} {r}' for s in studies for r in ('Control', 'Disease')] if by_condition
            else studies)
    assert list(pct.columns) == bars and list(counts.columns) == bars
    assert np.allclose(pct.sum(), 100, atol=0.01)
    labelled = a.obs[a.obs['cell_type'] != 'Unknown']
    assert counts.loc['Total'].sum() == len(labelled)
    assert counts.loc['Total', 'Zeta Control' if by_condition else 'Zeta'] == (
        ((labelled['study'] == 'Zeta')
         & ((labelled['_role'] == 'control') | (not by_condition))).sum())
    assert 'Unknown' not in counts.index


def test_composition_plot_labels_bars_with_their_counts_and_unit():
    pct = composition_table(['a', 'b', 'a'], ['x', 'y', 'y'])
    fig = create_composition_plot(pct, {'a': 'red', 'b': 'blue'}, bar_labels=['NF', 'DCM'],
                                  bar_counts=[1, 2000], unit='Nuclei')
    ax = fig.axes[0]
    assert [t.get_text() for t in ax.get_xticklabels()] == ['NF\n1', 'DCM\n2,000']
    assert ax.get_ylabel() == 'Nuclei (%)'
    plt.close(fig)


def test_quitting_waits_for_a_running_preview(qapp):
    """A preview still rendering is waited for, not destroyed mid-run."""
    import time
    from kosmic.gui.figure_export.pages import _base
    from kosmic.gui.figure_export.pages.cell_types import CompositionPage

    page = CompositionPage(_workspace(_adata()))
    page.on_activated()
    slow = page._make_render_func()
    page._make_render_func = lambda: (lambda: (time.sleep(0.5), slow())[1])
    page._render()
    assert _base._LIVE_RENDERS
    _base.wait_for_renders()
    assert not _base._LIVE_RENDERS
    del page   # destroying the page now leaves no thread running


def test_scores_on_raw_counts_match_scores_on_log_normalised():
    """panel_scores normalises a counts-only dataset itself."""
    rng = np.random.default_rng(1)
    # Enough genes over a range of levels for score_genes' control bins.
    rates = np.geomspace(0.05, 20, 1000)
    counts = rng.poisson(rates, (300, 1000)).astype(np.float32)
    counts[:100, :3] += 40
    counts[::2] *= 25               # half the cells sequenced far deeper
    genes = [f'g{i}' for i in range(1000)]
    raw = ad.AnnData(X=sp.csr_matrix(counts), var=pd.DataFrame(index=genes))
    norm = ad.AnnData(
        X=sp.csr_matrix(np.log1p(counts / counts.sum(1, keepdims=True) * 1e4).astype(np.float32)),
        var=pd.DataFrame(index=genes))
    panel = {'T': ['g0', 'g1', 'g2']}
    np.testing.assert_allclose(panel_scores(raw, panel)['T'][0],
                               panel_scores(norm, panel)['T'][0], atol=1e-4)


def test_background_cells_score_zero():
    """Cells within the background spread are drawn at zero, not faintly."""
    rng = np.random.default_rng(0)
    v = scale_scores(np.r_[rng.normal(0, 1, 9900), rng.normal(10, 1, 100)])
    assert np.mean(v[:9900] > 0) < 0.05
    assert np.median(v[9900:]) > 0.5
