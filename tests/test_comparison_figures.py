"""The Methods Comparison figures (ADR-017 §6, ADR-021 §5): the Venn
diagram, the Genes called by cell type heatmap, and the Figure Export
pages drawing them from saved comparison tables."""
import os
from types import SimpleNamespace

import numpy as np
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from kosmic.comparison.agreement import region_counts  # noqa: E402
from tests.test_comparison_tables import COUNTS, _hand_made, _project  # noqa: E402

SETS = {'pb_merged': {'A', 'B', 'C', 'D'}, 'ma_reml': {'A', 'B', 'E'}, 'ma_vote': {'A'}}


def test_region_counts_cover_every_region():
    assert region_counts(SETS) == {(1, 0, 0): 2, (0, 1, 0): 1, (0, 0, 1): 0,
                                   (1, 1, 0): 1, (1, 0, 1): 0, (0, 1, 1): 0, (1, 1, 1): 1}
    assert region_counts({'x': {'A'}, 'y': {'A', 'B'}}) == {(1, 0): 0, (0, 1): 1, (1, 1): 1}


FOUR = {'a': set('ABCDEFGH'), 'b': set('ABCDE'), 'c': set('ABXY'), 'd': set('AZ')}


@pytest.mark.parametrize('n', [2, 3, 4])
def test_the_venn_plot_writes_each_non_empty_region_and_a_key(n):
    from kosmic.visualisation.comparison.venn import create_venn_plot
    sets = dict(list(FOUR.items())[:n])
    fig = create_venn_plot(sets, {m: m.upper() for m in sets}, n_compared=20, title='T',
                           rule_text='adjusted p < 0.05')
    texts = sorted(t.get_text() for t in fig.axes[0].texts)
    regions = [v for v in region_counts(sets).values() if v]
    assert len(texts) <= len(regions)            # a region too thin to draw has no label
    assert set(texts) <= {f"{v:,}" for v in regions}
    legend = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert legend[0] == 'A (8 genes)' and len(legend) == n
    note = next(t.get_text() for t in fig.texts if t.get_text().startswith('Called'))
    assert 'Called: adjusted p < 0.05.' in note and '20 genes compared' in note
    assert not any('$' in t for t in texts + legend)


def test_the_shapes_are_drawn_in_proportion_to_the_genes_called():
    from kosmic.visualisation.venn_layout import venn_layout
    geom, _ = venn_layout({'big': set(range(400)), 'small': set(range(100))})
    (_, _, r_big, _, _), (_, _, r_small, _, _) = geom
    assert (r_big / r_small) ** 2 == pytest.approx(4.0)


def test_each_count_is_written_inside_its_own_region():
    # A crescent's mean point lies in the circle it wraps; the label must not.
    from kosmic.visualisation.comparison.venn import _inside, region_positions
    from kosmic.visualisation.venn_layout import venn_layout
    geom, _ = venn_layout({'outer': set(range(1000)), 'inner': set(range(500))})
    x, y = region_positions(geom, 2)[(1, 0)]
    inside = _inside(geom, np.array([x]), np.array([y]))[:, 0]
    assert inside.tolist() == [True, False]


def test_the_venn_plot_needs_two_to_four_sets():
    from kosmic.visualisation.comparison.venn import create_venn_plot
    assert create_venn_plot({'a': {'A'}}) is None
    assert create_venn_plot({k: {'A'} for k in 'abcde'}) is None


@pytest.fixture(scope='module')
def qapp():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.fixture
def project(tmp_path):
    return _project(tmp_path)


def _saved(project):
    """Every cell type's tables saved: Endothelial (merged, REML, Stouffer)."""
    from kosmic.comparison.run import run_every_cell_type
    _hand_made(project)
    return run_every_cell_type(project, COUNTS)


def _workspace(project=None, held=None):
    from kosmic.gui.figure_export.workspace import FigureExportWorkspace
    ws = FigureExportWorkspace()
    if project is not None:
        ws.set_project(project)
    if held is not None:
        from kosmic.comparison.saving import load_tables
        tables = load_tables(held)
        ws.set_comparison_workspace(SimpleNamespace(
            figure_inputs=lambda: {'tables': tables, 'project_folder': project}))
    return ws


def _page(ws, cls):
    return next(p for p in ws._pages if isinstance(p, cls))


def test_the_comparison_section_lists_the_venn_greyed_without_a_comparison(qapp):
    from kosmic.gui.figure_export.pages.methods_comparison import MethodsVennPage
    ws = _workspace()
    ws.show_section('compare')
    page = _page(ws, MethodsVennPage)
    assert not page.dependencies_met()
    assert 'Run Methods Comparison' in page.unavailable_reason()
    assert not ws._run_row.isVisibleTo(ws)


def test_the_cell_type_list_offers_every_saved_comparison(qapp, project):
    from kosmic.gui.figure_export.pages.methods_comparison import (
        GenesCalledByCellTypePage, MethodsVennPage,
    )
    _saved(project)
    ws = _workspace(project)
    ws.show_section('compare')
    labels = [ws._run_combo.itemText(i) for i in range(ws._run_combo.count())]
    assert ws._run_label.text() == "Cell type:"
    # One entry per cell type; the counts folder is read by the heatmap only.
    assert labels == ['Endothelial']
    venn = _page(ws, MethodsVennPage)
    assert ws.comparison_inputs()['tables'].cell_type == 'Endothelial'
    assert ws.comparison_inputs()['all'].every
    assert venn.dependencies_met()
    # The heatmap draws every cell type, whatever is chosen, and hides the list.
    heat = _page(ws, GenesCalledByCellTypePage)
    assert heat.dependencies_met()
    ws._stack.setCurrentWidget(heat)
    ws._show_comparison_row()
    assert not ws._run_row.isVisibleTo(ws)
    ws._stack.setCurrentWidget(venn)
    ws._show_comparison_row()
    assert ws._run_row.isVisibleTo(ws)


def test_the_venn_page_draws_saved_calls_and_exports_the_figure_only(qapp, project):
    from kosmic.gui.figure_export.pages import _base
    from kosmic.gui.figure_export.pages.methods_comparison import MethodsVennPage
    folder = _saved(project) / 'cell_types/Endothelial'
    ws = _workspace(project, held=folder)
    ws.show_section('compare')
    page = _page(ws, MethodsVennPage)
    assert page.dependencies_met()
    tables = page._tables()
    page._controls.populate(tables.methods, tables.labels)
    assert page._controls.chosen() == ['pb_merged', 'ma_reml', 'ma_stouffer']
    for box in page._controls.method_boxes[2:]:
        box.blockSignals(True)
        box.setCurrentIndex(box.findData(None))    # two methods
        box.blockSignals(False)
    fig = page._make_render_func()()
    legend = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert legend == ['Merged pseudobulk (4 genes)', 'REML (3 genes)']
    note = next(t.get_text() for t in fig.texts if t.get_text().startswith('Called'))
    assert '8 genes compared' in note
    assert page._default_export_dir() == folder
    assert page._export_companions(folder / 'methods_venn.pdf') == []
    _base.wait_for_renders()


def test_the_upset_page_reads_the_saved_directions(qapp, project):
    from kosmic.gui.figure_export.pages import _base
    from kosmic.gui.figure_export.pages.upset import MethodsUpSetPage
    folder = _saved(project) / 'cell_types/Endothelial'
    ws = _workspace(project, held=folder)
    ws.show_section('compare')
    page = _page(ws, MethodsUpSetPage)
    tables = page._tables()
    page._controls.populate(tables.methods, tables.labels)
    page._controls.direction.blockSignals(True)
    page._controls.direction.setCurrentIndex(page._controls.direction.findData('down'))
    page._controls.direction.blockSignals(False)
    sets = page._sets()
    assert {m: len(g) for m, g in sets.items()} == {'pb_merged': 1, 'ma_reml': 0,
                                                    'ma_stouffer': 1}
    assert page._export_companions(folder / 'methods_upset.pdf') == []
    _base.wait_for_renders()


def test_the_heatmap_reads_the_summary_and_names_what_is_left_out(qapp, project):
    from kosmic.comparison.saving import genes_called_matrix, load_tables
    all_folder = _saved(project)
    tables = load_tables(all_folder)
    matrix, left_out = genes_called_matrix(tables, 'percent')
    assert list(matrix.index) == ['Endothelial (n = 8)']
    assert list(matrix.columns) == ['Merged pseudobulk', 'Stouffer', 'REML']
    assert matrix.iloc[0].tolist() == pytest.approx([50, 50, 37.5])
    counts, _ = genes_called_matrix(tables, 'n')
    assert counts.iloc[0].tolist() == [4, 4, 3]
    # The study folders' other cell types have DE tables but no meta-analysis.
    assert left_out and all(x.endswith(': no saved meta-analysis run for this cell type')
                            for x in left_out)


def test_the_heatmap_page_draws_percent_or_counts_and_exports_the_figure_only(qapp, project):
    from kosmic.gui.figure_export.pages import _base
    from kosmic.gui.figure_export.pages.methods_comparison import GenesCalledByCellTypePage
    all_folder = _saved(project)
    ws = _workspace(project)
    ws.show_section('compare')
    page = _page(ws, GenesCalledByCellTypePage)
    page.on_activated()
    assert list(page._controls.methods.checks) == ['pb_merged', 'ma_stouffer', 'ma_reml']
    fig = page._make_render_func()()
    cells = sorted(t.get_text() for t in fig.axes[0].texts)
    assert cells == ['37.5', '50.0', '50.0']
    # A method unticked is left out of the heatmap; none ticked, nothing to draw.
    checks = page._controls.methods.checks
    checks['ma_reml'].blockSignals(True)
    checks['ma_reml'].setChecked(False)
    fig = page._make_render_func()()
    assert sorted(t.get_text() for t in fig.axes[0].texts) == ['50.0', '50.0']
    for c in checks.values():
        c.blockSignals(True)
        c.setChecked(False)
    assert not page.dependencies_met() and 'at least one method' in page.unavailable_reason()
    for c in checks.values():
        c.setChecked(True)
        c.blockSignals(False)
    assert 'denominator of %' in fig._supxlabel.get_text()
    page._controls.value.blockSignals(True)
    page._controls.value.setCurrentIndex(page._controls.value.findData('n'))
    page._controls.value.blockSignals(False)
    fig = page._make_render_func()()
    assert sorted(t.get_text() for t in fig.axes[0].texts) == ['3', '4', '4']
    assert page._default_export_dir() == all_folder
    assert page._export_companions(all_folder / 'heatmap.pdf') == []
    _base.wait_for_renders()


def test_the_heatmap_names_a_cell_type_and_a_method_left_out():
    from pathlib import Path

    import pandas as pd

    from kosmic.comparison.saving import SavedTables, genes_called_matrix
    summary = pd.DataFrame({
        'cell_type': ['A', 'A', 'A', 'B', 'B'],
        'method': ['pb_merged', 'ma_reml', 'ma_vote', 'pb_merged', 'ma_reml'],
        'label': ['Merged pseudobulk', 'REML', 'Vote counting', 'Merged pseudobulk', 'REML'],
        'genes compared': [10, 10, 10, 20, 20], 'n called': [5, 4, 1, 10, 2],
        '% of genes compared': [50, 40, 10, 50, 10]})
    skipped = pd.DataFrame({'cell_type': ['C'], 'method': [''],
                            'reason': ['No saved meta-analysis run for this cell type. Run it.']})
    t = SavedTables(Path('original_counts'), {'cell_types': ['A', 'B']}, summary, pd.DataFrame(), pd.DataFrame(),
                    skipped=skipped)
    matrix, left_out = genes_called_matrix(t, 'n')
    assert list(matrix.columns) == ['Merged pseudobulk', 'REML', 'Vote counting']
    assert np.isnan(matrix.loc['B (n = 20)', 'Vote counting'])
    assert left_out == ['C: no saved meta-analysis run for this cell type',
                        'Vote counting: no saved result for B']
    # Only the methods chosen: an unchosen method is neither drawn nor named.
    matrix, left_out = genes_called_matrix(t, 'n', ['pb_merged', 'ma_reml'])
    assert list(matrix.columns) == ['Merged pseudobulk', 'REML']
    assert left_out == ['C: no saved meta-analysis run for this cell type']
