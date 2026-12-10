# Per-study direction of effect for pooled meta-analysis tables.
#
# A gene that is significantly up-regulated in one study and significantly
# down-regulated in another can still be called significant by a pooling
# method (most easily by SumRank over the best share of studies, which
# leaves the other studies out). 'annotate_direction' adds three columns to a pooled table
# so that such genes can be identified:
#
#   n_up                number of studies with study FDR < threshold and
#                       a positive log2 fold change
#   n_down              the same for a negative log2 fold change
#   direction_conflict  True when both n_up and n_down are non-zero
#
# The counts are computed from the per-study input tables, not from the
# 'study_effects' column of the pooled table, because the p-value stored
# there depends on the pooling method (SumRank records the raw p-value,
# the effect-size methods the adjusted one). A study is counted only if
# its table has a 'pvals_adj' column; 'studies_without_adjusted_p' lists
# the studies that do not, so that the caller can report them.
#
# 'direction_agreement' takes the genes significant in one study only and
# counts how many of the other studies change them in the same direction,
# by the sign of a fold change that is not significant there (the Direction
# Agreement figures).
# 'study_call_sets' gives each study's significant genes, by direction,
# for the Study UpSet figure.
from __future__ import annotations

from typing import List, Optional, Sequence

import numpy as np
import pandas as pd

from kosmic import DEFAULT_FDR


def _study_name(df: pd.DataFrame, index: int) -> str:
    """Name a study table the way 'pooling_core' does."""
    if 'dataset' in df.columns and len(df) > 0:
        return str(df['dataset'].iloc[0])
    return f'Study_{index + 1}'


def studies_without_adjusted_p(datasets: Sequence[pd.DataFrame]) -> List[str]:
    """Return the names of the study tables that have no 'pvals_adj' column.

    These studies are left out of the 'n_up' / 'n_down' counts made by
    'annotate_direction'.

    Parameters
    ----------
    datasets : sequence of DataFrame
        The per-study tables passed to a pooling function.

    Returns
    -------
    list of str
        Study names, from the 'dataset' column where present and
        'Study_<i>' otherwise.
    """
    return [_study_name(df, i) for i, df in enumerate(datasets)
            if 'pvals_adj' not in df.columns]


def unadjusted_warning(datasets: Sequence[pd.DataFrame]) -> Optional[str]:
    """Describe the studies left out of the direction counts, or None.

    Parameters
    ----------
    datasets : sequence of DataFrame
        The per-study tables passed to a pooling function.

    Returns
    -------
    str or None
        A message for the output panel, or None when every study has
        'pvals_adj'.
    """
    missing = studies_without_adjusted_p(datasets)
    if not missing:
        return None
    if len(missing) == len(datasets):
        return ("No study has adjusted p-values (pvals_adj), so the "
                "Up / Down / Conflict columns are not computed.")
    return (f"No adjusted p-values (pvals_adj) in {', '.join(missing)}. "
            "These studies are not counted in the Up / Down / Conflict "
            "columns.")


def annotate_direction(meta_df: pd.DataFrame,
                       datasets: Sequence[pd.DataFrame],
                       fdr: float = DEFAULT_FDR) -> pd.DataFrame:
    """Add 'n_up', 'n_down' and 'direction_conflict' to a pooled table.

    Parameters
    ----------
    meta_df : DataFrame
        Pooled result with a 'names' column (genes or pathways).
    datasets : sequence of DataFrame
        The per-study tables that were pooled. Each needs 'names' and
        'logfoldchanges'; a table without 'pvals_adj' is not counted.
    fdr : float
        Study-level FDR threshold below which an effect is counted as
        significant.

    Returns
    -------
    DataFrame
        A copy of 'meta_df' with the three columns added. Rows whose name
        does not occur in any counted study get zero counts. When no study
        can be counted (none has 'pvals_adj'), the columns are not added,
        so that the absence of counts is not read as the absence of
        conflicts.
    """
    out = meta_df.copy()
    counted = [df for df in datasets
               if 'pvals_adj' in df.columns and 'logfoldchanges' in df.columns]
    if 'names' not in out.columns or not counted:
        return out

    names = pd.Index(out['names'])
    n_up = np.zeros(len(out), dtype=int)
    n_down = np.zeros(len(out), dtype=int)

    for df in counted:
        # Pooling assigns duplicate names last-wins, so do the same here.
        study = df.drop_duplicates('names', keep='last').set_index('names')
        padj = pd.to_numeric(study['pvals_adj'], errors='coerce')
        lfc = pd.to_numeric(study['logfoldchanges'], errors='coerce')
        sig = padj < fdr
        up = (sig & (lfc > 0)).reindex(names, fill_value=False).to_numpy()
        down = (sig & (lfc < 0)).reindex(names, fill_value=False).to_numpy()
        n_up += up.astype(int)
        n_down += down.astype(int)

    out['n_up'] = n_up
    out['n_down'] = n_down
    out['direction_conflict'] = (n_up > 0) & (n_down > 0)
    return out


def direction_agreement(meta_df: pd.DataFrame,
                        datasets: Sequence[pd.DataFrame],
                        fdr: float = DEFAULT_FDR) -> pd.DataFrame:
    """Genes significant in one study only, by how many of the other
    studies change them in the same direction.

    A gene's change in a study where it is not significant is still a
    direction: this asks whether a single study's finding is a direction
    the other studies share, below their significance threshold, or one
    they do not. A study calls a gene as 'annotate_direction' counts it
    (study FDR < 'fdr' and a non-zero log2 fold change), so the genes
    counted here are the 1/k level of 'vote_levels'. Only genes with a log2
    fold change in every study are counted, so each has the same number of
    other studies; the others are reported, not counted.

    Parameters
    ----------
    meta_df : DataFrame
        Pooled result with a 'names' column: the genes of the run.
    datasets : sequence of DataFrame
        The per-study tables that were pooled, each with 'names',
        'logfoldchanges' and 'pvals_adj'; a table without 'pvals_adj' is
        not counted.
    fdr : float
        Study-level FDR threshold.

    Returns
    -------
    DataFrame
        One row per level, '0/m' ... 'm/m' (m, the other studies: one fewer
        than the studies counted), with columns 'up', 'down' (the direction
        in the study where the gene is significant) and 'total'. Its
        ``attrs['not_in_every_study']`` is the number of genes significant
        in one study only that some other study has no fold change for.
        Empty when fewer than two studies can be counted.
    """
    counted = [df for df in datasets
               if 'pvals_adj' in df.columns and 'logfoldchanges' in df.columns]
    if 'names' not in meta_df.columns or len(counted) < 2:
        return pd.DataFrame(columns=['up', 'down', 'total'])

    names = pd.Index(meta_df['names'])
    lfc, sig = [], []
    for df in counted:
        study = df.drop_duplicates('names', keep='last').set_index('names')
        effect = pd.to_numeric(study['logfoldchanges'], errors='coerce').reindex(names)
        padj = pd.to_numeric(study['pvals_adj'], errors='coerce').reindex(names)
        lfc.append(effect.to_numpy(float))
        sig.append((padj < fdr).to_numpy() & (effect != 0).to_numpy())
    lfc, sig = np.column_stack(lfc), np.column_stack(sig)

    one = sig.sum(axis=1) == 1
    complete = np.isfinite(lfc).all(axis=1)
    keep = one & complete
    sign = np.sign(lfc[keep])
    own = (sign * sig[keep]).sum(axis=1)               # the significant study's sign
    same = (sign == own[:, None]).sum(axis=1) - 1      # the other studies sharing it

    others = len(counted) - 1
    rows = [{'level': f'{v}/{others}',
             'up': int(((same == v) & (own > 0)).sum()),
             'down': int(((same == v) & (own < 0)).sum()),
             'total': int((same == v).sum())} for v in range(others + 1)]
    out = pd.DataFrame(rows).set_index('level')
    out.attrs['not_in_every_study'] = int((one & ~complete).sum())
    return out


def count_significant_conflicts(meta_df: pd.DataFrame,
                                fdr_col: str = 'fdr',
                                fdr: float = DEFAULT_FDR) -> tuple:
    """Count significant rows and, among them, direction conflicts.

    Parameters
    ----------
    meta_df : DataFrame
        Pooled table carrying 'fdr_col' and, optionally, the columns
        added by 'annotate_direction'.
    fdr_col : str
        Column holding the pooled FDR.
    fdr : float
        Pooled FDR threshold.

    Returns
    -------
    tuple of (int, int or None)
        The number of rows with 'fdr_col' below 'fdr', and how many of
        those have 'direction_conflict' set. The second value is None
        when the table has no 'direction_conflict' column: a result saved
        before the column existed, or one where no study had adjusted
        p-values.
    """
    if fdr_col not in meta_df.columns:
        return 0, None
    sig = pd.to_numeric(meta_df[fdr_col], errors='coerce') < fdr
    if 'direction_conflict' not in meta_df.columns:
        return int(sig.sum()), None
    conflict = meta_df['direction_conflict'].fillna(False).astype(bool)
    return int(sig.sum()), int((sig & conflict).sum())


def study_call_sets(meta_df: pd.DataFrame, studies: Sequence[tuple],
                    direction: str = 'any', fdr: float = DEFAULT_FDR) -> dict:
    """``{study label: set}`` of the run's genes each study calls significant,
    for the Study UpSet figure.

    A study calls a gene as 'annotate_direction' counts it: study FDR below
    'fdr', in the direction of its log2 fold change. 'up' and 'down' give
    the genes called in that direction. 'any' gives the pairs
    ``(gene, 'up')`` and ``(gene, 'down')``: a gene called up in some studies
    and down in others is counted once in each direction, so an
    intersection never mixes the two.

    Parameters
    ----------
    meta_df : DataFrame
        Pooled result with a 'names' column: the genes of the run.
    studies : sequence of (label, DataFrame)
        The per-study tables, each with 'names', 'logfoldchanges' and
        'pvals_adj'; a table without 'pvals_adj' calls no gene.
    direction : 'any', 'up' or 'down'
    fdr : float
        Study-level FDR threshold.
    """
    if direction not in ('any', 'up', 'down'):
        raise ValueError(f"direction must be 'any', 'up' or 'down', not {direction!r}")
    names = set(meta_df['names'])
    out = {}
    for label, df in studies:
        d = df.drop_duplicates('names', keep='last')
        d = d[d['names'].isin(names)]
        lfc = pd.to_numeric(d['logfoldchanges'], errors='coerce')
        padj = (pd.to_numeric(d['pvals_adj'], errors='coerce') if 'pvals_adj' in d
                else pd.Series(np.nan, index=d.index))
        sig = padj < fdr
        up = set(d.loc[sig & (lfc > 0), 'names'])
        down = set(d.loc[sig & (lfc < 0), 'names'])
        out[label] = (up if direction == 'up' else down if direction == 'down'
                      else {(g, 'up') for g in up} | {(g, 'down') for g in down})
    return out
