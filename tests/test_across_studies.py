"""The studies' own DE results side by side (kosmic.meta_analysis.across_studies)
and the two Meta figures drawn from them: DE Genes by Study and Replicated
Genes."""
import os
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

from kosmic.meta_analysis.across_studies import (  # noqa: E402
    counts_matrix, de_counts_by_study, pick_genes, replicated_genes,
)


def _table(genes, lfc, padj):
    return pd.DataFrame({'names': genes, 'logfoldchanges': lfc, 'se': 0.2,
                         'pvals': padj, 'pvals_adj': padj})


def _save(project, study, cell_type, table, counts='decontX_counts', cells=None):
    folder = project / study / 'results/de_analysis/statistics' / counts / cell_type
    folder.mkdir(parents=True, exist_ok=True)
    stem = f'{study}_{cell_type}'
    table.to_csv(folder / f'{stem}_DE_deseq2.csv', index=False)
    if cells is not None:
        pd.DataFrame({'donor': ['d1', 'd2'], 'n_cells': [cells, cells]}).to_csv(
            folder / f'{stem}_pseudobulk_donors.csv', index=False)


def test_de_counts_by_study_counts_each_studys_calls(tmp_path):
    g = list('ABCD')
    _save(tmp_path, 'S1', 'Fibroblast', _table(g, [1, -1, 1, 0.5], [.01, .01, .5, np.nan]),
          cells=10)
    _save(tmp_path, 'S2', 'Fibroblast', _table(g, [1, 1, 1, 1], [.01, .01, .01, .01]),
          cells=10)
    _save(tmp_path, 'S1', 'Cardiomyocyte', _table(g, [1, 1, 1, 1], [.01] * 4), cells=50)
    _save(tmp_path, 'S1', 'Cardiomyocyte', _table(g, [1] * 4, [.01] * 4),
          counts='original_counts')                      # other counts: not read
    t = de_counts_by_study(tmp_path, 'decontX_counts', study_order=['S2'])
    assert t.attrs['studies'] == ['S2', 'S1']
    assert t.attrs['cell_types'] == ['Cardiomyocyte', 'Fibroblast']   # most nuclei first
    row = t.set_index(['cell_type', 'study']).loc[('Fibroblast', 'S1')]
    assert row[['tested', 'significant', 'up', 'down']].tolist() == [3, 2, 1, 1]
    m = counts_matrix(t)
    assert list(m.columns) == ['S2', 'S1'] and np.isnan(m.loc['Cardiomyocyte', 'S2'])
    assert m.loc['Cardiomyocyte', 'S1'] == 4


def test_the_atlas_and_whole_study_runs_are_not_counted(tmp_path):
    _save(tmp_path, 'S1', 'Fibroblast', _table(['A'], [1], [.01]))
    _save(tmp_path, '_master', 'Fibroblast', _table(['A'], [1], [.01]))
    whole = tmp_path / 'S1/results/de_analysis/statistics/decontX_counts'
    _table(['A'], [1], [.01]).to_csv(whole / 'S1_DE_deseq2.csv', index=False)
    t = de_counts_by_study(tmp_path, 'decontX_counts')
    assert t[['cell_type', 'study']].values.tolist() == [['Fibroblast', 'S1']]


STUDIES = [('S1', _table(list('ABCDE'), [2, -1, 1, 3, .5], [.01, .01, .01, .01, .5])),
           ('S2', _table(list('ABCDE'), [1, -2, -1, 1, .5], [.01, .01, .01, .5, .5])),
           ('S3', _table(list('ABCD'), [1.5, -1, 1, 2], [.01, .5, .5, .01]))]
RESULTS = pd.DataFrame({'names': list('ABCDE')})


def test_replicated_genes_need_enough_studies_in_one_direction():
    t = replicated_genes(RESULTS, STUDIES, min_studies=2)
    # A: 3 up; B: 2 down; C: up and down (left out); D: 2 up; E: none.
    assert list(t.index) == ['A', 'D', 'B']
    assert t.loc['A', 'studies_significant'] == 3 and t.loc['B', 'direction'] == 'down'
    assert t.loc['D', ['S1', 'S2', 'S3']].tolist() == [3, 1, 2]
    assert list(replicated_genes(RESULTS, STUDIES, min_studies=3).index) == ['A']


def test_genes_shown_are_the_top_of_each_direction_or_those_typed():
    t = replicated_genes(RESULTS, STUDIES, min_studies=2)
    shown, missing = pick_genes(t, per_direction=1)
    assert list(shown.index) == ['A', 'B'] and missing == []
    shown, missing = pick_genes(t, genes=['B', 'C', 'A'])
    assert list(shown.index) == ['B', 'A'] and missing == ['C']


def test_both_heatmaps_draw_and_handle_missing_cells():
    from kosmic.visualisation.meta.study_heatmaps import (
        create_de_counts_heatmap, create_replicated_genes_heatmap,
    )
    m = pd.DataFrame({'S1': [10, 5], 'S2': [np.nan, 0]}, index=['CM', 'FB'])
    fig = create_de_counts_heatmap(m, title='Counts')
    assert '–' in [t.get_text() for t in fig.axes[0].texts]
    plt.close(fig)
    lfc = pd.DataFrame({'S1': [1.2, -0.5], 'S2': [np.nan, -1.0]}, index=['A', 'B'])
    fig = create_replicated_genes_heatmap(lfc, title='Genes', subtitle='2 genes')
    assert fig.axes[1]._colorbar.mappable.get_clim() == (-2.0, 2.0)
    plt.close(fig)
    assert create_de_counts_heatmap(pd.DataFrame()) is None
    assert create_replicated_genes_heatmap(pd.DataFrame()) is None


@pytest.fixture(scope='module')
def qapp():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _page(cls, inputs):
    return cls(SimpleNamespace(meta_ws=SimpleNamespace(figure_inputs=lambda: inputs),
                               data_version=lambda: 0))


def test_replicated_genes_page_draws_and_exports_the_list(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.meta_figures import ReplicatedGenesPage
    inputs = {'gene_results': RESULTS, 'gene_studies': STUDIES,
              'selection': 'decontX_counts/CM', 'project_folder': None}
    page = _page(ReplicatedGenesPage, inputs)
    page.on_activated()
    controls = page._controls
    assert controls.min_studies.value() == 2 and controls.min_studies.maximum() == 3
    plt.close(page._make_render_func()())
    (csv,) = page._export_companions(tmp_path / 'replicated.png')
    table = pd.read_csv(csv, index_col='gene')
    assert list(table.index) == ['A', 'D', 'B'] and table['shown'].all()

    controls.genes.blockSignals(True)
    controls.genes.setText('B, ZZZ')
    assert page._list()[2] == ['ZZZ'] and list(page._list()[1].index) == ['B']


def test_de_genes_by_study_page_reads_the_selections_counts(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.meta_figures import StudyDECountsPage
    _save(tmp_path, 'S1', 'CM', STUDIES[0][1])
    _save(tmp_path, 'S2', 'CM', STUDIES[1][1])
    inputs = {'gene_results': RESULTS, 'gene_studies': [('S2_CM', None), ('S1_CM', None)],
              'selection': 'decontX_counts/CM', 'project_folder': str(tmp_path)}
    page = _page(StudyDECountsPage, inputs)
    assert page.dependencies_met()
    plt.close(page._make_render_func()())
    (csv,) = page._export_companions(tmp_path / 'counts.png')
    table = pd.read_csv(csv)
    assert table['study'].tolist() == ['S2', 'S1']           # the run's order
    assert table['significant'].tolist() == [3, 4]
    assert page._default_export_basename() == 'de_genes_by_study_significant'
    # Every cell type: saved beside the cell types' folders, not in CM's.
    assert page._default_export_dir() == (tmp_path / 'meta_analysis' / 'decontX_counts'
                                         / 'All_Cell_Types')

    no_project = _page(StudyDECountsPage, {**inputs, 'project_folder': None})
    assert not no_project.dependencies_met()


@pytest.mark.parametrize('which', ['counts', 'replicated', 'labels'])
def test_heatmap_cells_export_as_separate_shapes_with_gaps(which, tmp_path):
    """Each cell is its own rectangle, not one image under white grid lines,
    so a vector editor can select it; neighbouring cells do not touch."""
    from matplotlib.colors import to_rgba
    from matplotlib.patches import Rectangle
    from kosmic.visualisation.meta.study_heatmaps import (
        create_de_counts_heatmap, create_replicated_genes_heatmap,
    )
    from kosmic.visualisation.scrna.label_agreement import create_label_agreement_heatmap
    from kosmic.visualisation.style import MISSING_COLOR, save_figure
    m = pd.DataFrame({'S1': [10, 5, 1], 'S2': [np.nan, 0, 3]}, index=['CM', 'FB', 'EC'])
    fig = {'counts': lambda: create_de_counts_heatmap(m),
           'replicated': lambda: create_replicated_genes_heatmap(m),
           'labels': lambda: create_label_agreement_heatmap(m.fillna(0))}[which]()
    ax = fig.axes[0]
    assert not ax.images and not ax.collections
    cells = [p for p in ax.patches if isinstance(p, Rectangle)]
    assert len(cells) == m.size
    assert all(0.8 < c.get_width() < 1 and 0.8 < c.get_height() < 1 for c in cells)
    if which != 'labels':
        assert cells[1].get_facecolor() == to_rgba(MISSING_COLOR)       # CM, S2
    svg = save_figure(fig, tmp_path / 'heatmap.svg', dpi=100).read_text()
    assert svg.count('<image') == 1                                     # the colour bar only
