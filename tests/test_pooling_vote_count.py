"""Vote counting: a gene passes when at least N studies call it significant
in the same direction and none in the opposite one (#30)."""
from __future__ import annotations

import pandas as pd
import pytest

from kosmic.meta_analysis.pooling.vote_count import significant_by, vote_count_fast, vote_levels
from kosmic.meta_analysis.pooling_dispatch import (
    get_analytical_pool_fn, merge_consensus_methods,
)


def _study(name, rows):
    """rows: {gene: (log2fc, padj)}."""
    return pd.DataFrame({
        'names': list(rows),
        'logfoldchanges': [v[0] for v in rows.values()],
        'se': 0.3,
        'pvals': [v[1] / 10 for v in rows.values()],
        'pvals_adj': [v[1] for v in rows.values()],
        'dataset': name,
    })


@pytest.fixture
def studies():
    return [
        _study('A', {'UP': (1.0, 0.001), 'MIX': (1.0, 0.001), 'NONE': (0.1, 0.6)}),
        _study('B', {'UP': (1.2, 0.002), 'MIX': (-1.0, 0.001), 'NONE': (-0.1, 0.7)}),
        _study('C', {'UP': (0.9, 0.010), 'MIX': (1.1, 0.002), 'NONE': (0.2, 0.5)}),
        _study('D', {'MIX': (0.5, 0.3), 'NONE': (0.0, 0.9)}),   # UP not measured
    ]


def _row(df, gene):
    return df.set_index('names').loc[gene]


def test_votes_count_significant_studies_in_one_direction(studies):
    res = vote_count_fast(studies, min_studies=2, min_votes=3)
    up, mix = _row(res, 'UP'), _row(res, 'MIX')
    assert (up['votes'], up['n_tested']) == (3, 3)        # absent from D: not in the denominator
    assert (mix['votes'], mix['n_tested']) == (2, 4)      # 2 up, 1 down, 1 not significant
    assert _row(res, 'NONE')['votes'] == 0


def test_a_gene_passes_with_n_votes_and_no_conflict(studies):
    res = vote_count_fast(studies, min_studies=2, min_votes=2)
    assert bool(_row(res, 'UP')['vote_pass'])
    assert not _row(res, 'MIX')['vote_pass']              # 2 up but 1 down: a conflict
    assert bool(_row(res, 'MIX')['vote_conflict'])
    assert not _row(res, 'NONE')['vote_pass']
    # Every gene keeps its level, as the Study Agreement figure counts it.
    assert [_row(res, g)['vote_level'] for g in ('UP', 'MIX', 'NONE')] == [
        '3/4', 'conflict', '0/4']
    assert not _row(vote_count_fast(studies, min_studies=2), 'UP')['vote_pass']  # default: all 4


def test_the_rule_is_an_fdr_of_0_or_1_in_the_consensus(studies):
    vote = get_analytical_pool_fn('vote_count', 2, min_votes=3)(studies)
    reml = get_analytical_pool_fn('reml', 2)(studies)
    merged = merge_consensus_methods(['reml', 'vote_count'],
                                     {'reml': reml, 'vote_count': vote}).set_index('names')
    assert merged.loc['UP', 'fdr_vote_count'] == 0.0
    assert merged.loc['MIX', 'fdr_vote_count'] == 1.0
    assert merged.loc['MIX', 'fdr'] == 1.0                # fails the rule, fails consensus
    assert merged.loc['UP', 'votes'] == 3                 # carried for the Results table
    assert merged.loc['UP', 'vote_level'] == '3/4'


def test_a_study_without_adjusted_p_values_cannot_vote(studies):
    studies[0] = studies[0].drop(columns='pvals_adj')
    up = _row(vote_count_fast(studies, min_studies=2), 'UP')
    assert (up['votes'], up['n_tested']) == (2, 2)


def test_min_studies_admits_on_the_tested_count(studies):
    res = vote_count_fast(studies, min_studies=4)
    assert 'UP' not in set(res['names']) and 'MIX' in set(res['names'])


def test_levels_count_genes_by_studies_agreeing(studies):
    pooled = get_analytical_pool_fn('reml', 2)(studies)
    levels = vote_levels(pooled, 4, significant=pooled['names'].eq('UP'))
    assert list(levels.index) == ['0/4', '1/4', '2/4', '3/4', '4/4', 'conflict']
    assert levels.loc['3/4', ['up', 'down', 'total', 'significant']].tolist() == [1, 0, 1, 1]
    assert levels.loc['conflict', 'total'] == 1 and levels.loc['0/4', 'total'] == 1


def test_cc_permutation_leaves_the_rule_alone():
    from kosmic.meta_analysis.cc_permutation import _MATRIX_POOLERS
    from kosmic.meta_analysis.pooling_dispatch import RULE_METHODS
    assert not set(RULE_METHODS) & set(_MATRIX_POOLERS)


def test_the_selection_is_worded_by_the_methods_run(studies):
    from kosmic.meta_analysis.pooling.vote_count import describe_selection
    vote = get_analytical_pool_fn('vote_count', 2, min_votes=3)(studies)
    assert describe_selection(['vote_count'], vote, 4) == (
        'genes pass', 'at least 3 of 4 studies agreeing')
    assert describe_selection(['reml'], vote, 4) == ('significant genes', 'FDR < 0.05')
    assert describe_selection(['reml', 'vote_count'], vote, 4) == (
        'consensus genes', 'FDR < 0.05 and at least 3 of 4 studies agreeing')


def test_direction_agreement_counts_genes_significant_in_one_study():
    """Genes significant in one study only, by how many of the other
    studies change them in the same direction (below significance)."""
    from kosmic.meta_analysis.direction import direction_agreement
    studies = [
        _study('A', {'ALL': (1.0, 0.001), 'NONE': (-1.0, 0.001), 'TWO': (1.0, 0.5),
                     'GAP': (1.0, 0.001), 'BOTH': (1.0, 0.001)}),
        _study('B', {'ALL': (0.2, 0.6), 'NONE': (0.3, 0.6), 'TWO': (-0.5, 0.01),
                     'BOTH': (0.9, 0.01)}),
        _study('C', {'ALL': (0.1, 0.9), 'NONE': (0.2, 0.9), 'TWO': (-0.1, 0.9),
                     'GAP': (0.4, 0.9), 'BOTH': (0.2, 0.9)}),
    ]
    pooled = pd.DataFrame({'names': ['ALL', 'NONE', 'TWO', 'GAP', 'BOTH']})
    out = direction_agreement(pooled, studies)
    assert list(out.index) == ['0/2', '1/2', '2/2']
    # ALL: up in A, up in B and C -> 2/2. NONE: down in A, up in B and C -> 0/2.
    # TWO: down in B, up in A, down in C -> 1/2. BOTH is significant twice and
    # GAP has no fold change in B: neither is counted; GAP is reported.
    assert out['total'].tolist() == [1, 1, 1]
    assert out.loc['2/2', ['up', 'down']].tolist() == [1, 0]
    assert out.loc['0/2', ['up', 'down']].tolist() == [0, 1]
    assert out.loc['1/2', ['up', 'down']].tolist() == [0, 1]
    assert out.attrs['not_in_every_study'] == 1
    # The genes counted are vote counting's one-study level.
    from kosmic.meta_analysis.direction import annotate_direction
    levels = vote_levels(annotate_direction(pooled, studies), 3)
    assert levels.loc['1/3', 'total'] == out['total'].sum() + out.attrs['not_in_every_study']


def test_several_methods_call_a_gene_only_when_every_one_does():
    """The consensus rule: every method's FDR below the threshold; a method
    that did not test the gene does not call it."""
    df = pd.DataFrame({'fdr_reml': [0.01, 0.01, 0.20, 0.01],
                       'fdr_stouffer': [0.02, 0.30, 0.01, None]})
    assert significant_by(df, ['reml']).tolist() == [True, True, False, True]
    assert significant_by(df, ['reml', 'stouffer']).tolist() == [True, False, False, False]
    assert significant_by(df, ['sumrank']) is None and significant_by(df, []) is None
