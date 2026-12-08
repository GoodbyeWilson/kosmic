"""The Methods Comparison's calls from each method's saved FDR (ADR-017 §9),
the meta-analysis settings it reads runs by, and the genes each group of
methods calls (kosmic.comparison.agreement, .ma, .bundle)."""
import numpy as np
import pandas as pd
import pytest

from kosmic.comparison import bundle as B
from kosmic.comparison.agreement import (
    Rule, apply_rule, call_sets, gene_characteristics, method_groups, shared_universe,
)
from kosmic.comparison.ma import _settings_from
from kosmic.comparison.standard import COLUMNS


def _rows(method, genes, p, direction, padj=None, tested=None, called=None):
    n = len(genes)
    df = pd.DataFrame({'gene': genes, 'method': method,
                       'effect': np.array(direction, dtype=float), 'direction': direction,
                       'stat': 0.0, 'pvalue': p, 'padj': p if padj is None else padj,
                       'tested': [True] * n if tested is None else tested,
                       'called': [False] * n if called is None else called})
    df['rank'] = pd.Series(pd.Series(p).rank(method='first'), dtype='Int64')
    return df[COLUMNS]


@pytest.fixture
def table():
    """Merged tested A-F (F's adjusted p withheld by DESeq2's independent
    filter, raw p kept) and G; REML tested A-F, not G."""
    g = list('ABCDEFG')
    merged = _rows('pb_merged', g, [.001, .004, .01, .2, .5, .002, .001],
                   [1, 1, -1, 1, 1, 1, 1],
                   padj=[.004, .01, .02, .3, .6, np.nan, .004],
                   tested=[True, True, True, True, True, False, True])
    reml = _rows('ma_reml', g, [.002, .01, .3, .4, .02, .003, np.nan],
                 [1, -1, -1, 1, 1, 1, 0],
                 tested=[True] * 6 + [False])
    return pd.concat([merged, reml], ignore_index=True)


def test_compared_genes_are_those_every_method_saved_an_fdr_for(table):
    assert shared_universe(table) == set('ABCDE')


def test_each_method_is_called_with_its_saved_fdr(table, monkeypatch):
    import kosmic.numerical
    monkeypatch.setattr(kosmic.numerical, 'bh_fdr',
                        lambda *a, **k: pytest.fail('no FDR is computed here'))
    out = apply_rule(table, Rule())
    m = out[(out.method == 'pb_merged') & out.in_universe].set_index('gene')
    assert list(m['padj_used']) == [.004, .01, .02, .3, .6]
    assert call_sets(out)['pb_merged'] == set('ABC')


def test_the_rule_has_no_fdr_scope():
    with pytest.raises(TypeError):
        Rule(fdr_over='compared')
    assert 'as the method saved it' in Rule().text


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
    assert list(g['pi_excludes_0']) == [True, False, False]
    assert g.at['B', 'i2'] == 0.6


def test_without_reml_the_reml_columns_are_empty():
    g = gene_characteristics(STUDIES, None)
    assert g['pi_excludes_0'].isna().all() and g['i2'].isna().all()


def test_method_groups_summarise_the_genes_each_group_calls():
    t = pd.concat([_rows('pb_merged', list('ABC'), [.001, .001, .9], [1, -1, 1]),
                   _rows('ma_reml', list('ABC'), [.001, .9, .9], [1, -1, 1])],
                  ignore_index=True)
    groups = method_groups(apply_rule(t, Rule()),
                           gene_characteristics(STUDIES, REML)).set_index('methods')
    assert list(groups.index) == ['pb_merged + ma_reml', 'pb_merged']
    assert groups.at['pb_merged + ma_reml', 'genes'] == 1
    assert groups.at['pb_merged + ma_reml', 'pi_excludes_0'] == 1.0
    assert groups.at['pb_merged', 'no_single_study'] == 1.0
    assert groups.at['pb_merged', 'median_abs_reml_effect'] == pytest.approx(0.1)


def test_a_saved_comparison_keeps_its_genes_and_groups(tmp_path):
    t = pd.concat([_rows('pb_merged', list('ABC'), [.001, .001, .9], [1, -1, 1]),
                   _rows('ma_reml', list('ABC'), [.001, .9, .9], [1, -1, 1])],
                  ignore_index=True)
    bundle = B.ComparisonBundle.build(t, Rule(), {}, genes=gene_characteristics(STUDIES, REML))
    folder = bundle.save(tmp_path, 'decontX_counts/Endothelial_Cell')
    assert (folder / B.GROUPS_FILE).is_file() and (folder / B.GENES_FILE).is_file()
    again = B.load(folder)
    assert 'earlier_note' not in again.params
    pd.testing.assert_frame_equal(again.method_groups, bundle.method_groups,
                                  check_dtype=False)
    assert again.recut(Rule('top_n', top_n=1)).genes is not None


def _resave(folder, change):
    import json
    params = json.loads((folder / B.PARAMS_FILE).read_text())
    change(params)
    (folder / B.PARAMS_FILE).write_text(json.dumps(params))


def test_a_comparison_that_recomputed_fdr_loads_as_saved_and_is_labelled(tmp_path):
    t = _rows('pb_merged', list('AB'), [.01, .9], [1, 1])
    folder = B.ComparisonBundle.build(t, Rule(), {}).save(tmp_path, 'c/x')
    _resave(folder, lambda p: p['rule'].update(fdr_over='compared'))
    old = B.load(folder)
    assert old.rule == Rule() and 'corrected each method' in old.params['earlier_note']
    assert 'earlier_note' not in old.recut(Rule()).params      # re-cut: saved FDRs


def test_a_comparison_that_pooled_a_method_stays_labelled_after_a_recut(tmp_path):
    t = _rows('pb_merged', list('AB'), [.01, .9], [1, 1])
    folder = B.ComparisonBundle.build(
        t, Rule(), {'sources': {'ma_reml': {'source': 'pooled'}}}).save(tmp_path, 'c/x')
    old = B.load(folder)
    assert 'pooled REML itself' in old.params['earlier_note']
    assert 'pooled REML itself' in old.recut(Rule()).params['earlier_note']


# --- the meta-analysis settings saved runs are read by ------------------------

def test_the_saved_runs_gene_set_settings_are_read():
    s = _settings_from({'min_studies': 3, 'current_symbols_only': True,
                        'drop_inconsistent_merges': True}, 'run.csv')
    assert s.current_symbols_only and s.drop_inconsistent_merges
    old = _settings_from({'min_studies': 3}, 'old.csv')
    assert not old.current_symbols_only and not old.drop_inconsistent_merges
