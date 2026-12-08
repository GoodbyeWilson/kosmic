"""UpSet plots (kosmic.visualisation.upset) and their two Figure Export pages:
the genes each method of a comparison calls, and the genes each study of a
gene meta-analysis calls significant."""
import json
import os
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

from kosmic.visualisation.upset import create_upset_plot, intersections  # noqa: E402

SETS = {'a': set('ABCDE'), 'b': set('ABCF'), 'c': set('AG')}


def test_intersections_are_exclusive_and_ordered_by_degree_then_size():
    t = intersections(SETS)
    got = dict(zip(t['members'], t['size']))
    # A in all three; B, C in a and b only; D, E in a only; F in b only; G in c only.
    assert got == {('a', 'b', 'c'): 1, ('a', 'b'): 2, ('a',): 2, ('b',): 1, ('c',): 1}
    assert list(t['members']) == [('a', 'b', 'c'), ('a', 'b'), ('a',), ('b',), ('c',)]
    assert t['size'].sum() == len(set().union(*SETS.values()))   # each item once
    assert t.set_index('members').loc[[('a', 'b')], 'items'].iloc[0] == ['B', 'C']


def test_a_given_order_is_kept_with_empty_columns():
    order = [('c',), ('a', 'c'), ('b', 'a')]
    t = intersections(SETS, order)
    assert list(t['members']) == [('c',), ('a', 'c'), ('a', 'b')]   # members in set order
    assert list(t['size']) == [1, 0, 2]


def test_the_plot_draws_one_bar_per_intersection_with_its_count():
    fig = create_upset_plot(SETS, bar_colours=lambda m: 'red' if len(m) == 1 else None,
                            title='T')
    bars_ax = fig.axes[0]
    assert len(bars_ax.patches) == 5
    labels = [t.get_text() for t in bars_ax.texts]
    assert labels == ['1', '2', '2', '1', '1']
    assert bars_ax.spines['bottom'].get_visible() and bars_ax.get_ylim()[0] == 0
    # One dot per matrix position: none drawn over another.
    dots = np.vstack([c.get_offsets() for c in fig.axes[1].collections])
    assert len(dots) == 5 * 3 and len({tuple(d) for d in dots}) == 15
    assert all(p.get_linewidth() == 0 for p in bars_ax.patches)     # bars: fill, no outline
    from matplotlib.colors import to_hex
    fig.canvas.draw()
    texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_text()]
    assert texts and {to_hex(t.get_color()) for t in texts} == {'#000000'}   # all black
    plt.close(fig)
    assert create_upset_plot({}) is None
    assert create_upset_plot({'a': set(), 'b': set()}) is None


def test_study_call_sets_count_each_direction_separately():
    from kosmic.meta_analysis.direction import study_call_sets
    s1 = pd.DataFrame({'names': list('ABC'), 'logfoldchanges': [1, -1, 1],
                       'pvals_adj': [.01, .01, .5]})
    s2 = pd.DataFrame({'names': list('ABC'), 'logfoldchanges': [-1, -1, 1],
                       'pvals_adj': [.01, .01, .01]})
    results = pd.DataFrame({'names': list('AB')})          # C is not a gene of the run
    studies = [('S1', s1), ('S2', s2)]
    assert study_call_sets(results, studies, 'up') == {'S1': {'A'}, 'S2': set()}
    every = study_call_sets(results, studies, 'any')
    assert every['S1'] == {('A', 'up'), ('B', 'down')}
    assert every['S2'] == {('A', 'down'), ('B', 'down')}
    got = dict(zip(*intersections(every)[['members', 'size']].T.values))
    assert got == {('S1', 'S2'): 1, ('S1',): 1, ('S2',): 1}   # A counted once each way
    with pytest.raises(ValueError):
        study_call_sets(results, studies, 'sideways')


# -- Figure Export pages ---------------------------------------------------------

@pytest.fixture(scope='module')
def qapp():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _bundle():
    from kosmic.comparison.agreement import Rule
    from kosmic.comparison.bundle import ComparisonBundle
    from kosmic.comparison.standard import COLUMNS
    called = {'pb_merged': {'A': 1, 'B': 1, 'C': -1}, 'ma_reml': {'A': 1, 'D': -1},
              'ma_vote': {'A': 1}}
    rows = []
    for m, calls in called.items():
        for i, g in enumerate('ABCD'):
            p = 0.01 if g in calls else 0.5
            rows.append({'gene': g, 'method': m, 'effect': float(calls.get(g, 1)),
                         'direction': calls.get(g, 1), 'stat': 0.0, 'pvalue': p,
                         'padj': p if m != 'ma_vote' else np.nan, 'tested': True,
                         'called': g in calls, 'rank': i + 1})
    return ComparisonBundle.build(pd.DataFrame(rows)[COLUMNS], Rule(),
                                  {'cell_type': 'Ventricular Cardiomyocyte'})


def test_methods_upset_page_draws_by_direction_and_group(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.upset import MethodsUpSetPage
    from kosmic.visualisation.style import BOTH_METHODS_COLOR, MERGED_ONLY_COLOR
    bundle = _bundle()
    page = MethodsUpSetPage(SimpleNamespace(
        comparison_inputs=lambda: {'bundle': bundle}, data_version=lambda: 0))
    controls = page._controls
    controls.populate(bundle.methods)
    assert controls.chosen() == ['pb_merged', 'ma_reml']       # vote counting unticked
    assert page._sets() == {'pb_merged': {'A', 'B', 'C'}, 'ma_reml': {'A', 'D'}}
    colour = page._group_colour(['pb_merged', 'ma_reml'])
    assert colour(('Merged pseudobulk', 'REML')) == BOTH_METHODS_COLOR
    assert colour(('Merged pseudobulk',)) == MERGED_ONLY_COLOR
    plt.close(page._make_render_func()())

    controls.direction.blockSignals(True)
    controls.direction.setCurrentIndex(controls.direction.findData('down'))
    assert page._sets() == {'pb_merged': {'C'}, 'ma_reml': {'D'}}
    assert page._group_colour(['pb_merged', 'ma_reml']) is None
    csv, params = page._export_companions(tmp_path / 'upset.pdf')
    rows = pd.read_csv(csv)
    assert set(rows['called_by']) == {'Merged pseudobulk', 'REML'}
    assert json.loads(params.read_text())['direction'] == 'down'
    assert page._default_export_basename() == 'methods_upset_down'

    controls.method_checks['ma_reml'].blockSignals(True)
    controls.method_checks['ma_reml'].setChecked(False)
    assert page._sets() is None and 'two methods' in page.unavailable_reason()


def test_study_upset_page_shares_one_column_order(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.upset import StudyUpSetPage
    s = [pd.DataFrame({'names': list('ABC'), 'logfoldchanges': lfc, 'se': 0.2,
                       'pvals': .01, 'pvals_adj': padj})
         for lfc, padj in (([1, -1, 1], [.01, .01, .01]), ([1, -1, -1], [.01, .5, .01]),
                           ([1, 1, 1], [.01, .5, .5]))]
    inputs = {'gene_results': pd.DataFrame({'names': list('ABC')}),
              'gene_studies': [('S1_CM', s[0]), ('S2_CM', s[1]), ('S3_CM', s[2])],
              'selection': 'decontX_counts/CM', 'project_folder': None}
    page = StudyUpSetPage(SimpleNamespace(
        meta_ws=SimpleNamespace(figure_inputs=lambda: inputs), data_version=lambda: 0))
    assert page.dependencies_met()
    sets, order = page._sets_and_order()
    assert list(sets) == ['S1', 'S2', 'S3'] and order[0] == ('S1', 'S2', 'S3')
    controls = page._controls
    controls.direction.blockSignals(True)
    controls.direction.setCurrentIndex(controls.direction.findData('up'))
    up, same = page._sets_and_order()
    assert same == order and up['S1'] == {'A', 'C'}
    fig = page._make_render_func()()
    assert len(fig.axes[0].patches) == len(order)              # empty columns kept
    plt.close(fig)
    (csv,) = page._export_companions(tmp_path / 'study_upset.png')
    rows = pd.read_csv(csv)
    assert set(rows['direction']) == {'up'}
    assert rows.set_index('gene').loc['A', 'called_by'] == 'S1 + S2 + S3'
