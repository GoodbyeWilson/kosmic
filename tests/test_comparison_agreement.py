"""How the methods of a comparison agree (kosmic.comparison.agreement):
pairwise measures and nesting, the genes each group of methods calls, and
the saved comparison's provenance and listing (ADR-017 §5, ADR-021)."""
import json

import numpy as np
import pandas as pd
import pytest

from kosmic.comparison.agreement import (
    call_sets, gene_characteristics, method_groups, pairwise,
)


def _calls(method, genes, called, direction, rank=None, in_universe=None):
    """A calls table's rows for one method (agreement's module header)."""
    n = len(genes)
    return pd.DataFrame({
        'gene': genes, 'method': method, 'direction': direction,
        'rank': pd.Series(range(1, n + 1) if rank is None else rank, dtype='Int64'),
        'in_universe': [True] * n if in_universe is None else in_universe,
        'significant': called})


@pytest.fixture
def table():
    """Over A-E: merged calls A B C D, REML calls A B E, vote counting A E."""
    g = list('ABCDE')
    return pd.concat([
        _calls('pb_merged', g, [True, True, True, True, False], [1, 1, -1, 1, 1]),
        _calls('ma_reml', g, [True, True, False, False, True], [1, -1, -1, 1, 1],
               rank=[1, 2, 4, 5, 3]),
        _calls('ma_vote', g, [True, False, False, False, True], [1, 1, -1, 1, 1],
               rank=[1, 3, 4, 5, 2]),
    ], ignore_index=True)


def test_call_sets_by_direction(table):
    assert call_sets(table) == {'pb_merged': set('ABCD'), 'ma_reml': set('ABE'),
                                'ma_vote': set('AE')}
    assert call_sets(table, 'down') == {'pb_merged': {'C'}, 'ma_reml': {'B'},
                                        'ma_vote': set()}
    with pytest.raises(ValueError):
        call_sets(table, 'sideways')


def test_pairwise_measures_on_known_sets(table):
    pw = pairwise(table).set_index(['method_a', 'method_b'])
    row = pw.loc[('pb_merged', 'ma_reml')]
    assert (row['n_a'], row['n_b'], row['n_both']) == (4, 3, 2)
    assert row['jaccard'] == pytest.approx(2 / 5)
    assert row['pct_a_in_b'] == pytest.approx(50) and row['pct_b_in_a'] == pytest.approx(200 / 3)
    assert row['n_same_direction'] == 1 and row['direction_concordance'] == pytest.approx(0.5)
    # Ranks over A-E: merged 1 2 3 4 5, REML 1 2 4 5 3.
    assert row['spearman'] == pytest.approx(0.7)
    assert pw.loc[('ma_reml', 'ma_vote'), 'n_both'] == 2
    assert pw.loc[('ma_reml', 'ma_vote'), 'pct_b_in_a'] == pytest.approx(100)


def test_no_shared_calls_gives_no_concordance():
    t = pd.concat([_calls('pb_merged', ['A', 'B'], [True, False], [1, 1]),
                   _calls('ma_reml', ['A', 'B'], [False, False], [1, 1])],
                  ignore_index=True)
    row = pairwise(t).iloc[0]
    assert row['n_both'] == 0 and np.isnan(row['direction_concordance'])
    assert row['pct_a_in_b'] == 0 and np.isnan(row['pct_b_in_a'])   # REML calls nothing


# --- per gene, and by the methods calling it --------------------------------

def _study(lfc, padj):
    return pd.DataFrame({'names': list('ABC'), 'logfoldchanges': lfc, 'pvals_adj': padj})


STUDIES = [('S1', _study([1.0, -0.5, 0.2], [0.01, 0.5, 0.9])),
           ('S2', _study([0.8, 0.4, 0.1], [0.20, 0.6, 0.9])),
           ('S3', _study([1.2, -0.1, np.nan], [0.03, 0.7, np.nan]))]
REML = pd.DataFrame({'names': list('ABC'), 'logfoldchanges': [1.0, -0.1, 0.15],
                     'heterogeneity_i2': [0.0, 0.6, 0.1],
                     'pi_lower': [0.2, -1.5, -0.4], 'pi_upper': [1.8, 1.3, 0.7]})


def test_gene_characteristics_from_the_studies_and_reml():
    g = gene_characteristics(STUDIES, REML)
    assert list(g['same_direction']) == [True, False, False]   # C missing in S3
    assert list(g['n_studies_significant']) == [2, 0, 0]
    assert list(g['no_single_study']) == [False, True, True]
    assert g.at['B', 'i2'] == 0.6


def test_without_reml_the_reml_columns_are_empty():
    g = gene_characteristics(STUDIES, None)
    assert g['reml_effect'].isna().all() and g['i2'].isna().all()


def test_method_groups_summarise_the_genes_each_group_calls():
    t = pd.concat([_calls('pb_merged', list('ABC'), [True, True, False], [1, -1, 1]),
                   _calls('ma_reml', list('ABC'), [True, False, False], [1, -1, 1])],
                  ignore_index=True)
    groups = method_groups(t, gene_characteristics(STUDIES, REML)).set_index('methods')
    assert list(groups.index) == ['pb_merged + ma_reml', 'pb_merged']
    assert groups.at['pb_merged + ma_reml', 'genes'] == 1
    assert groups.at['pb_merged', 'no_single_study'] == 1.0
    assert groups.at['pb_merged', 'median_abs_reml_effect'] == pytest.approx(0.1)


# --- the saved comparison -----------------------------------------------------

def test_a_saved_comparison_records_one_provenance_stage_and_is_listed(tmp_path):
    from kosmic.comparison.run import run_every_cell_type
    from kosmic.comparison.saving import saved_tables
    from tests.test_comparison_tables import COUNTS, _hand_made, _project
    project = _project(tmp_path)
    _hand_made(project)
    out = run_every_cell_type(project, COUNTS)
    record = json.loads((out / 'provenance.json').read_text())
    assert [s['stage'] for s in record['stages']] == ['methods_comparison']
    # A second save replaces the stage rather than adding one.
    run_every_cell_type(project, COUNTS)
    record = json.loads((out / 'provenance.json').read_text())
    assert len(record['stages']) == 1
    assert saved_tables(project) == [(COUNTS, 'Endothelial')]
    assert saved_tables(tmp_path / 'nowhere') == []
