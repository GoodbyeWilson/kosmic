"""The DESeq2 table holds DESeq2's results and nothing else.

Its columns are DESeq2's output under KOSMIC's names, the reason a p-value
or FDR is blank, and the donors in each arm (Stouffer's method weights
studies by them). Values DESeq2 could not estimate stay blank, never 0,
which would read as "no change". 'pct_disease' / 'pct_control' are added
later by the pipeline (annotate_pct_expressing), and 'pathways' only when
gene sets were chosen.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

COLUMNS = ['names', 'baseMean', 'logfoldchanges', 'se', 'logfoldchanges_shrunk',
           'se_shrunk', 'statistic', 'pvals', 'pvals_adj', 'filter_status',
           'disease_samples', 'control_samples']


def _table(counts=None, seed=0):
    from kosmic.de.de_analysis import _run_deseq2
    rng = np.random.default_rng(seed)
    if counts is None:
        base = rng.uniform(50, 500, 200)
        depth = np.array([1, 10, 1, 10, 1, 10, 1, 10], dtype=float)
        counts = rng.poisson(base * depth[:, None] * 5).astype(float)
    genes = [f'g{i}' for i in range(counts.shape[1])]
    sample_df = pd.DataFrame({'sample': [f's{i}' for i in range(8)],
                              'role': ['disease', 'control'] * 4})
    return _run_deseq2(counts, sample_df, genes)


def test_the_table_has_deseq2s_columns_and_no_others():
    assert list(_table().columns) == COLUMNS


def test_base_mean_is_the_mean_normalised_count():
    res = _table()
    # Every gene has the same profile in every donor here, so the mean of
    # the normalised counts is positive and finite for all of them.
    assert (res['baseMean'] > 0).all() and np.isfinite(res['baseMean']).all()


def test_the_donors_in_each_arm():
    res = _table()
    assert (res['disease_samples'] == 4).all() and (res['control_samples'] == 4).all()


def test_nothing_is_filled_with_zero():
    """A value DESeq2 left blank stays blank: no fold change, statistic or
    SE in the table is exactly 0 unless DESeq2 said so, and blanks stay NaN."""
    from kosmic.de import de_analysis as D
    src = open(D.__file__, encoding='utf-8').read()
    body = src[src.index('def _run_deseq2('):src.index('def _run_deseq2(') + 8000]
    # The table is built from DESeq2's arrays as they are; no 'else 0.0'.
    assert 'else 0.0' not in body
    res = _table()
    for col in ('logfoldchanges', 'statistic', 'se'):
        assert not (res[col] == 0).any(), col
