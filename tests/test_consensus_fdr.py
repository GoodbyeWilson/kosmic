"""The consensus table's per-method FDR is BH over the genes that method tested.

A gene a method did not test has no p-value and no FDR there (blank, as R's
p.adjust gives NA), and it does not count in that method's BH denominator.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from kosmic.meta_analysis.pooling_dispatch import merge_consensus_methods
from kosmic.numerical import bh_fdr


def _pooled(genes, pvals):
    return pd.DataFrame({'names': genes, 'pvals_pooled': pvals,
                         'logfoldchanges': 0.5})


def test_each_method_is_adjusted_over_its_own_genes():
    reml = _pooled(['A', 'B', 'C', 'D'], [0.01, 0.02, 0.03, 0.5])
    stouffer = _pooled(['A', 'B'], [0.01, 0.02])          # tested two genes only
    out = merge_consensus_methods(['reml', 'stouffer'],
                                  {'reml': reml, 'stouffer': stouffer}).set_index('names')
    # Stouffer's FDR is BH over its own two p-values, not over four with two at 1.
    np.testing.assert_allclose(out.loc[['A', 'B'], 'fdr_stouffer'],
                               bh_fdr([0.01, 0.02]))
    assert out.loc[['C', 'D'], 'fdr_stouffer'].isna().all()
    assert out.loc[['C', 'D'], 'pvals_stouffer'].isna().all()
    np.testing.assert_allclose(out['fdr_reml'], bh_fdr([0.01, 0.02, 0.03, 0.5]))


def test_the_consensus_is_blank_where_a_method_did_not_test_the_gene():
    reml = _pooled(['A', 'B', 'C'], [0.001, 0.002, 0.003])
    stouffer = _pooled(['A', 'B'], [0.001, 0.002])
    out = merge_consensus_methods(['reml', 'stouffer'],
                                  {'reml': reml, 'stouffer': stouffer}).set_index('names')
    assert (out.loc[['A', 'B'], 'fdr'] < 0.05).all()
    assert np.isnan(out.loc['C', 'fdr'])              # not "passes on REML alone"
    assert np.isnan(out.loc['C', 'pvals_pooled'])


def test_a_missing_p_value_is_blank_and_not_counted():
    reml = _pooled(['A', 'B', 'C'], [0.01, np.nan, 0.02])
    out = merge_consensus_methods(['reml'], {'reml': reml}).set_index('names')
    assert np.isnan(out.loc['B', 'fdr_reml'])
    np.testing.assert_allclose(out.loc[['A', 'C'], 'fdr_reml'], bh_fdr([0.01, 0.02]))
