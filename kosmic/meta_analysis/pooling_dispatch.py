# Pooling-method dispatch + consensus merge helper.
#
# Two functions:
#   'get_analytical_pool_fn(key, min_studies)' returns a callable that
#   runs one pooling method. Used by both single-method and consensus
#   gene-level MA ('gene_ma_page'), pathway MA ('pathway_ma_page') and
#   LOO validation.
#   Every result carries the per-study direction columns added by
#   'kosmic.meta_analysis.direction.annotate_direction' (n_up, n_down,
#   direction_conflict), whichever method produced it.
#
#   'merge_consensus_methods(method_keys, method_dfs)' merges N pooled
#   DataFrames into a consensus frame (per-method FDRs + max-FDR consensus).
#   Only used in consensus mode.
#
#   'describe_pooling_method(key, n_studies)' states in words what a key
#   runs, for the methods text.
#
# The methods: REML random effects ('reml'), SumRank ('sumrank', or
# 'sumrank_top<NN>' for each gene's best NN% of studies), Stouffer's Z
# ('stouffer') and vote counting ('vote_count').

from __future__ import annotations

import re
from typing import Callable, Dict, List, Optional

import numpy as np
import pandas as pd


#: Methods that apply a rule rather than a test: their table carries a
#: boolean '<rule column>' instead of a p-value to adjust, and CC
#: permutation does not calibrate them.
RULE_METHODS = {'vote_count': 'vote_pass'}

_METHOD_NAMES = {
    'reml': 'REML random effects',
    'sumrank': 'SumRank',
    'stouffer': ("Stouffer's Z, each study weighted by the square root of "
                 "its effective number of donors"),
    'vote_count': 'vote counting',
}


def sumrank_proportion(key: str) -> Optional[float]:
    """The share of studies a SumRank key sums: 1.0 for 'sumrank', 0.5 for
    'sumrank_top50' (any 'sumrank_top<NN>', NN from 1 to 99); None for
    another key."""
    if key == 'sumrank':
        return 1.0
    m = re.fullmatch(r'sumrank_top(\d{1,2})', key)
    if m and 1 <= int(m.group(1)) <= 99:
        return int(m.group(1)) / 100.0
    return None


def sumrank_key(percent: int) -> str:
    """The SumRank key for summing each gene's best 'percent'% of studies."""
    percent = int(percent)
    return 'sumrank' if percent >= 100 else f'sumrank_top{percent}'


def describe_pooling_method(key: str, n_studies: Optional[int] = None) -> str:
    """The pooling a key runs, in words, for the methods text.

    SumRank over each gene's best share of studies sums its best r study
    ranks, r = ceil(k x share), and tests that sum against the top-r null.
    """
    prop = sumrank_proportion(key)
    if prop is not None and prop < 1.0:
        pct = int(round(prop * 100))
        from kosmic.meta_analysis.pooling.sumrank import top_r
        r = (f", r = {top_r(n_studies, prop)} of k = {n_studies}"
             if n_studies else "")
        return (f"SumRank over the best {pct}% of each gene's study ranks "
                f"(top-r sum{r})")
    return _METHOD_NAMES.get(key, key)


def get_analytical_pool_fn(pooling_key: str,
                           min_studies: int,
                           min_votes: Optional[int] = None) -> Callable:
    """Return 'fn(datasets, min_studies=...)' for the given pooling key.

    Keys: 'reml', 'sumrank', 'sumrank_top<NN>' (NN from 1 to 99),
    'stouffer', 'vote_count'.
    'min_votes' is the vote-counting threshold (default: every study).
    The returned table has the columns added by 'annotate_direction'.
    """
    from kosmic.meta_analysis.direction import annotate_direction
    from kosmic.meta_analysis.pooling.reml import reml_fast
    from kosmic.meta_analysis.pooling.sumrank import sumrank_fast
    from kosmic.meta_analysis.pooling.stouffer import stouffer_fast
    from kosmic.meta_analysis.pooling.vote_count import vote_count_fast

    _ms = min_studies
    # Each lambda accepts an optional min_studies override; defaults to
    # the value captured when the dispatcher was constructed.
    dispatch = {
        'reml':       lambda ds, min_studies=_ms: reml_fast(ds, min_studies=min_studies),
        'sumrank':    lambda ds, min_studies=_ms: sumrank_fast(ds, min_studies=min_studies),
        'stouffer':   lambda ds, min_studies=_ms: stouffer_fast(ds, min_studies=min_studies),
        'vote_count': lambda ds, min_studies=_ms: vote_count_fast(ds, min_studies=min_studies, min_votes=min_votes),
    }
    prop = sumrank_proportion(pooling_key)
    if pooling_key not in dispatch and prop is not None:
        dispatch[pooling_key] = (
            lambda ds, min_studies=_ms: sumrank_fast(
                ds, min_studies=min_studies, proportion_top=prop))
    if pooling_key not in dispatch:
        raise KeyError(
            f"Unknown pooling_key {pooling_key!r}. "
            f"Known keys: {sorted(dispatch.keys())}")
    pool = dispatch[pooling_key]

    def pool_with_direction(ds, min_studies=_ms):
        return annotate_direction(pool(ds, min_studies=min_studies), ds)

    return pool_with_direction


def merge_consensus_methods(method_keys: List[str],
                            method_dfs: Dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Merge N pooling-method DataFrames into a consensus DataFrame.

    Per-method raw p-values are stored as 'pvals_<key>' and per-method
    BH-FDRs as 'fdr_<key>', each method's FDR over the genes that method
    tested (BH over its own p-values). A gene a method did not test has
    no p-value and no FDR there (blank, not 1). The consensus FDR is the
    max of the per-method FDRs, so a gene passes consensus iff every
    method tested it and passes its FDR threshold; it is blank when any
    method did not test the gene.

    The base method's columns (logfoldchanges, ci_lower, ci_upper,
    heterogeneity_i2, n_studies, etc.) are preserved on the merged
    output. The base method is 'reml' when it is among the keys (it
    populates the standard effect-size columns); otherwise the first key
    in 'method_keys'.

    Parameters
    ----------
    method_keys : list of str
        Method keys in the order they were pooled.
    method_dfs : dict
        Mapping '{key: pooled_DataFrame}'. Each pooled DataFrame must
        have a 'names' column and a 'pvals_pooled' column.

    Returns
    -------
    DataFrame
        With columns: names, logfoldchanges, ..., pvals_<key> (per
        method), fdr_<key> (per method), pvals_pooled (worst case),
        fdr (consensus = max per-method FDR), pooling_method='consensus'.
    """
    from kosmic.numerical import bh_fdr

    if not method_keys:
        raise ValueError("method_keys must not be empty")
    if not method_dfs:
        raise ValueError("method_dfs must not be empty")

    # Per-method input validation -- a None result or a missing
    # 'names' column is a dispatch bug upstream (e.g. a pooling
    # function that returned 'pd.DataFrame()' instead of a
    # schema-preserving empty frame). Surface it with a descriptive
    # error instead of letting it blow up later on a KeyError.
    for key in method_keys:
        mdf = method_dfs.get(key)
        if mdf is None:
            raise ValueError(
                f"Pooling method '{key}' returned None. "
                f"This is a dispatch bug in get_analytical_pool_fn.")
        if 'names' not in mdf.columns:
            raise ValueError(
                f"Pooling method '{key}' returned a DataFrame without "
                f"a 'names' column (cols: {list(mdf.columns)}, "
                f"len={len(mdf)}). Check the pooling function for "
                f"this method.")

    base_key = 'reml' if 'reml' in method_keys else method_keys[0]

    base_df = method_dfs[base_key].set_index('names')
    consensus = base_df.copy()

    for key in method_keys:
        mdf = method_dfs[key].set_index('names')
        rule_col = RULE_METHODS.get(key)
        if rule_col and rule_col in mdf.columns:
            # A rule has no p-value to adjust: passing is FDR 0, failing 1.
            # A gene the rule did not consider stays blank.
            tested = consensus.index.isin(mdf.index)
            passes = mdf[rule_col].reindex(consensus.index).fillna(False).astype(bool).values
            consensus[f'pvals_{key}'] = np.where(tested, np.where(passes, 1e-300, 1.0), np.nan)
            consensus[f'fdr_{key}'] = np.where(tested, np.where(passes, 0.0, 1.0), np.nan)
            for col in ('votes', 'vote_level', 'vote_fraction', 'vote_conflict',
                        'vote_pass', 'min_votes', 'n_tested'):
                if col in mdf.columns and col not in consensus.columns:
                    consensus[col] = mdf[col].reindex(consensus.index).values
            continue
        # BH over the genes this method tested (bh_fdr leaves a missing p
        # blank and does not count it), then onto the consensus genes.
        own_p = mdf['pvals_pooled'].astype(float)
        own_fdr = pd.Series(bh_fdr(own_p.to_numpy()), index=own_p.index)
        consensus[f'pvals_{key}'] = own_p.reindex(consensus.index).values
        consensus[f'fdr_{key}'] = own_fdr.reindex(consensus.index).values

    # Worst case across the methods; blank when any method has none.
    pval_cols = [f'pvals_{k}' for k in method_keys]
    consensus['pvals_pooled'] = consensus[pval_cols].max(axis=1, skipna=False)

    fdr_cols = [f'fdr_{k}' for k in method_keys]
    consensus['fdr'] = consensus[fdr_cols].max(axis=1, skipna=False)

    consensus['pooling_method'] = 'consensus'
    return consensus.reset_index()
