"""How the methods of a comparison agree (ADR-017 §5, ADR-021).

The functions read a long table of calls, one row per gene and method,
with ``gene``, ``method``, ``direction``, ``rank``, ``in_universe`` (the
gene is in the gene set compared) and ``significant`` (the method calls
it), as :mod:`kosmic.comparison.tables` builds from the saved results.
Every call uses the adjusted p-value the method saved; nothing here
computes an FDR.

:func:`pairwise` reports, for each pair of methods, the genes both call,
the share of each method's calls the other also makes (nesting), the
Jaccard index, the fraction of the shared calls with the same direction,
and the Spearman correlation of the two methods' ranks over the genes
compared. :func:`region_counts` counts the genes in each region of a Venn
diagram.

:func:`gene_characteristics` and :func:`method_groups` describe the genes
each group of methods calls, from the studies' own results and the REML
fit: whether the studies agree in direction, REML's effect, how
heterogeneous the studies are, and whether any single study calls the
gene.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd


def methods_in(results: pd.DataFrame) -> list:
    """The methods in a standard table, in their first-seen order."""
    return list(dict.fromkeys(results['method']))


def call_sets(table: pd.DataFrame, direction: str = 'any') -> dict:
    """``{method: set of genes}`` called in a calls table (module header).

    ``direction`` 'up' or 'down' keeps the genes a method calls with that
    direction (its ``direction`` 1 or -1); 'any' keeps every call.
    """
    keep = table['significant']
    if direction == 'up':
        keep = keep & (table['direction'] > 0)
    elif direction == 'down':
        keep = keep & (table['direction'] < 0)
    elif direction != 'any':
        raise ValueError(f"direction must be 'any', 'up' or 'down', not {direction!r}")
    return {m: set(table.loc[(table['method'] == m) & keep, 'gene'])
            for m in methods_in(table)}


def pairwise(table: pd.DataFrame) -> pd.DataFrame:
    """One row per pair of methods in a calls table (module header).

    Columns: ``method_a, method_b, n_a, n_b, n_both, pct_a_in_b,
    pct_b_in_a, jaccard, n_same_direction, direction_concordance,
    spearman``. The nesting percentages are the share of one method's
    calls the other also makes (``n_both / n_a * 100`` and ``n_both / n_b
    * 100``, NaN when the method calls nothing; ADR-021). Concordance is
    over the genes both call (NaN when there are none); the Spearman
    correlation is of the two methods' ranks over the genes compared.
    """
    from scipy.stats import spearmanr

    inside = table[table['in_universe']]
    sets = call_sets(table)
    rank = inside.pivot_table(index='gene', columns='method', values='rank', aggfunc='first')
    direction = inside.pivot_table(index='gene', columns='method', values='direction',
                                   aggfunc='first')
    rows = []
    for a, b in combinations(methods_in(table), 2):
        both = sets[a] & sets[b]
        union = sets[a] | sets[b]
        same = int((direction.loc[list(both), a] == direction.loc[list(both), b]).sum()) \
            if both else 0
        r = rank[[a, b]].dropna().astype(float) if {a, b} <= set(rank.columns) else None
        rho = float(spearmanr(r[a], r[b]).statistic) if r is not None and len(r) > 2 \
            else np.nan
        rows.append({'method_a': a, 'method_b': b, 'n_a': len(sets[a]), 'n_b': len(sets[b]),
                     'n_both': len(both),
                     'pct_a_in_b': 100 * len(both) / len(sets[a]) if sets[a] else np.nan,
                     'pct_b_in_a': 100 * len(both) / len(sets[b]) if sets[b] else np.nan,
                     'jaccard': len(both) / len(union) if union else np.nan,
                     'n_same_direction': same,
                     'direction_concordance': same / len(both) if both else np.nan,
                     'spearman': rho})
    return pd.DataFrame(rows, columns=['method_a', 'method_b', 'n_a', 'n_b', 'n_both',
                                       'pct_a_in_b', 'pct_b_in_a', 'jaccard', 'n_same_direction',
                                       'direction_concordance', 'spearman'])


def region_counts(sets: dict) -> dict:
    """``{tuple of membership flags: number of genes}`` for every region of
    the methods in ``sets``, (1, 0), (0, 1), (1, 1) and so on, the empty
    region left out."""
    from itertools import product
    methods = list(sets)
    every = set().union(*sets.values())
    out = {}
    for flags in product((0, 1), repeat=len(methods)):
        if not any(flags):
            continue
        out[flags] = sum(1 for g in every
                         if all((g in sets[m]) == bool(f) for m, f in zip(methods, flags)))
    return out


def gene_characteristics(study_tables, reml: pd.DataFrame = None,
                         alpha: float = None) -> pd.DataFrame:
    """Per gene, what the studies and the REML fit say about it.

    ``study_tables`` is ``[(name, DataFrame)]``, each study's own DE table
    (``names``, ``logfoldchanges``, ``pvals_adj``); ``reml`` the REML pooled
    table, or None. Columns:

    - ``n_studies``: studies reporting a log2 fold change;
    - ``same_direction``: reported by every study, all with the same sign;
    - ``n_studies_significant``: studies whose own FDR is below ``alpha``;
    - ``no_single_study``: none of them;
    - ``reml_effect`` and ``i2`` from REML; NA without REML.
    """
    from kosmic import DEFAULT_FDR
    alpha = DEFAULT_FDR if alpha is None else alpha
    lfc, sig = {}, {}
    for name, df in study_tables:
        d = df.drop_duplicates('names').set_index('names')
        lfc[name] = pd.to_numeric(d['logfoldchanges'], errors='coerce')
        padj = (pd.to_numeric(d['pvals_adj'], errors='coerce') if 'pvals_adj' in d
                else pd.Series(np.nan, index=d.index))
        sig[name] = padj < alpha
    L = pd.DataFrame(lfc)
    S = pd.DataFrame(sig).reindex(L.index).eq(True)
    out = pd.DataFrame(index=L.index)
    out.index.name = 'gene'
    out['n_studies'] = L.notna().sum(axis=1)
    signs = np.sign(L)
    out['same_direction'] = (L.notna().all(axis=1) & (signs.nunique(axis=1) == 1)
                             & (signs.abs().min(axis=1) > 0))
    out['n_studies_significant'] = S.sum(axis=1)
    out['no_single_study'] = out['n_studies_significant'] == 0
    cols = {'reml_effect': 'logfoldchanges', 'i2': 'heterogeneity_i2'}
    r = (reml.drop_duplicates('names').set_index('names')
         if reml is not None and len(reml) else None)
    for new, old in cols.items():
        out[new] = (pd.to_numeric(r[old], errors='coerce').reindex(out.index)
                    if r is not None and old in r else np.nan)
    return out


GROUP_COLUMNS = ['methods', 'n_methods', 'genes', 'same_direction',
                 'median_abs_reml_effect', 'median_i2', 'no_single_study']


def method_groups(table: pd.DataFrame, genes: pd.DataFrame = None) -> pd.DataFrame:
    """One row per group of methods that call the same genes.

    For every gene compared that at least one method in ``table`` calls
    (a calls table, module header), the group is exactly the methods calling it
    (``methods``, joined with ' + ' in the table's method order). Per group:
    the number of genes and, from ``genes`` (:func:`gene_characteristics`),
    the fraction with the same direction in every study, the median |REML
    log2 fold change|, the median I^2 and the fraction no single study
    calls.
    """
    order = methods_in(table)
    called = table[table['in_universe'] & table['significant']]
    groups = called.groupby('gene')['method'].agg(
        lambda ms: ' + '.join(m for m in order if m in set(ms)))
    g = genes.reindex(groups.index) if genes is not None else None

    def frac(col, idx):
        if g is None or col not in g:
            return np.nan
        v = g.loc[idx, col].dropna().astype(float)
        return float(v.mean()) if len(v) else np.nan

    def med(col, idx, absolute=False):
        if g is None or col not in g:
            return np.nan
        v = pd.to_numeric(g.loc[idx, col], errors='coerce').dropna()
        v = v.abs() if absolute else v
        return float(v.median()) if len(v) else np.nan

    rows = []
    for label, idx in groups.groupby(groups).groups.items():
        rows.append({'methods': label, 'n_methods': label.count(' + ') + 1,
                     'genes': len(idx), 'same_direction': frac('same_direction', idx),
                     'median_abs_reml_effect': med('reml_effect', idx, absolute=True),
                     'median_i2': med('i2', idx),
                     'no_single_study': frac('no_single_study', idx)})
    out = pd.DataFrame(rows, columns=GROUP_COLUMNS)
    return out.sort_values(['n_methods', 'genes'], ascending=[False, False]
                           ).reset_index(drop=True)
