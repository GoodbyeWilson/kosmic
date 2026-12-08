"""The studies' own DE results side by side, before any pooling.

Two Meta figures read the per-study DE tables without a pooling method:

- :func:`de_counts_by_study`: for every cell type with per-study DE on one
  counts source, the genes each study tested and called significant (up
  and down). It reads every study's saved DE in the project, so a cell
  type without a meta-analysis run is included.
- :func:`replicated_genes`: the genes of a run that at least a given number
  of its studies call significant in the same direction and none in the
  opposite one (the vote-counting rule), with each study's log2 fold
  change; :func:`pick_genes` chooses the ones a figure shows.

A study calls a gene as the Study Agreement figure counts it
(:mod:`kosmic.meta_analysis.direction`): study FDR below the threshold
and a non-zero log2 fold change.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from kosmic import DEFAULT_FDR

#: The values :func:`de_counts_by_study` gives per study and cell type.
COUNT_COLUMNS = ('significant', 'up', 'down', 'tested')


def _calls(df: pd.DataFrame, fdr: float):
    """(log2 fold change, significant) per row of a study's DE table."""
    lfc = pd.to_numeric(df['logfoldchanges'], errors='coerce')
    padj = (pd.to_numeric(df['pvals_adj'], errors='coerce') if 'pvals_adj' in df
            else pd.Series(np.nan, index=df.index))
    return lfc, (padj < fdr) & (lfc != 0) & lfc.notna(), padj.notna()


def de_counts_by_study(project_folder, counts: Optional[str],
                       fdr: float = DEFAULT_FDR,
                       study_order: Sequence[str] = ()) -> pd.DataFrame:
    """Genes each study tested and called significant, per cell type.

    Parameters
    ----------
    project_folder : path
    counts : str or None
        The counts folder ('decontX_counts'); the DESeq2 tables in its
        cell-type folders are read (ADR-015). Tables saved before results
        were kept per counts are in no counts folder and are not read.
    fdr : float
        Study-level FDR threshold.
    study_order : sequence of str
        Studies to put first, in this order; the others follow by name.

    Returns
    -------
    DataFrame
        One row per study and cell type: 'cell_type', 'study', 'tested'
        (genes with an adjusted p-value), 'significant', 'up', 'down' and
        'cells' (the nuclei in the table's pseudobulk donors, NA when that
        file is missing). Rows are ordered by cell type, most nuclei over
        all studies first, then by study. ``attrs['studies']`` and
        ``attrs['cell_types']`` give the two orders. The atlas
        (``_master``) is not a study and is not read.
    """
    from kosmic.meta_analysis.io import discover_de_results
    from kosmic.meta_analysis.saved import de_table_cells

    entries = [e for e in discover_de_results(Path(project_folder))
               if e['file_type'] == 'de_results' and e['de_method'] == 'deseq2'
               and e.get('counts') == counts]

    rows, seen = [], set()
    for e in entries:
        # A per-cell-type run sits in statistics/<counts>/<cell type>/
        # (ADR-015); a whole-study run in statistics/<counts>/ is not counted.
        path = Path(e['path'])
        cell_type = (path.parent.name if counts and path.parent.parent.name == counts
                     else None)
        key = (e['analysis_folder'], cell_type)
        if cell_type is None or key in seen:
            continue
        seen.add(key)
        try:
            df = pd.read_csv(e['path'], usecols=lambda c: c in (
                'names', 'logfoldchanges', 'pvals_adj'))
        except (OSError, ValueError):
            continue
        if 'logfoldchanges' not in df:
            continue
        lfc, sig, tested = _calls(df, fdr)
        rows.append({'cell_type': cell_type.replace('_', ' '),
                     'study': e['analysis_folder'],
                     'tested': int(tested.sum()), 'significant': int(sig.sum()),
                     'up': int((sig & (lfc > 0)).sum()),
                     'down': int((sig & (lfc < 0)).sum()),
                     'cells': de_table_cells(e['path'])})
    out = pd.DataFrame(rows, columns=['cell_type', 'study', 'tested', 'significant',
                                      'up', 'down', 'cells'])
    first = [s for s in study_order if s in set(out['study'])]
    studies = first + sorted(set(out['study']) - set(first))
    cells = out.groupby('cell_type')['cells'].apply(
        lambda v: v.dropna().sum() if v.notna().any() else -1)
    cell_types = sorted(cells.index, key=lambda ct: (-cells[ct], ct))
    out['_ct'] = out['cell_type'].map({c: i for i, c in enumerate(cell_types)})
    out['_st'] = out['study'].map({s: i for i, s in enumerate(studies)})
    out = out.sort_values(['_ct', '_st']).drop(columns=['_ct', '_st']).reset_index(drop=True)
    out.attrs['studies'] = studies
    out.attrs['cell_types'] = cell_types
    return out


def counts_matrix(table: pd.DataFrame, value: str = 'significant') -> pd.DataFrame:
    """One value of :func:`de_counts_by_study` as cell types x studies, in
    the table's orders; NaN where a study has no table for a cell type."""
    m = table.pivot(index='cell_type', columns='study', values=value)
    return m.reindex(index=table.attrs.get('cell_types', m.index),
                     columns=table.attrs.get('studies', m.columns))


def replicated_genes(meta_df: pd.DataFrame, studies: Sequence[tuple],
                     min_studies: int, fdr: float = DEFAULT_FDR) -> pd.DataFrame:
    """The run's genes that at least 'min_studies' studies call significant
    in one direction, and no study in the other.

    Parameters
    ----------
    meta_df : DataFrame
        Pooled result with a 'names' column: the genes of the run.
    studies : sequence of (label, DataFrame)
        The per-study tables, each with 'names', 'logfoldchanges' and
        'pvals_adj'.
    min_studies : int
    fdr : float
        Study-level FDR threshold.

    Returns
    -------
    DataFrame
        Indexed by gene: 'direction' ('up' or 'down'), 'studies_significant',
        'median_log2fc' (over the studies with a fold change) and one column
        per study with its log2 fold change (NaN where it has none). Most
        studies first, then the largest absolute median log2 fold change.
    """
    names = pd.Index(pd.unique(meta_df['names']))
    lfc, sig = {}, {}
    for label, df in studies:
        d = df.drop_duplicates('names', keep='last').set_index('names')
        effect, called, _tested = _calls(d, fdr)
        lfc[label] = effect.reindex(names)
        sig[label] = called.reindex(names, fill_value=False).astype(bool)
    L, S = pd.DataFrame(lfc, index=names), pd.DataFrame(sig, index=names)
    up = (S & (L > 0)).sum(axis=1)
    down = (S & (L < 0)).sum(axis=1)
    keep = (np.maximum(up, down) >= max(int(min_studies), 1)) & ((up == 0) | (down == 0))
    out = pd.DataFrame({'direction': np.where(up > 0, 'up', 'down'),
                        'studies_significant': np.maximum(up, down),
                        'median_log2fc': L.median(axis=1)}, index=names)[keep]
    out = out.join(L[keep])
    out.index.name = 'gene'
    order = np.lexsort((-out['median_log2fc'].abs().to_numpy(),
                        -out['studies_significant'].to_numpy()))
    return out.iloc[order]


def pick_genes(table: pd.DataFrame, per_direction: int = 5,
               genes: Sequence[str] = ()) -> tuple[pd.DataFrame, list]:
    """The genes of a :func:`replicated_genes` table a figure shows.

    'genes', when given, in that order (those not on the list are
    returned separately); otherwise the first 'per_direction' up and the
    first 'per_direction' down, in the table's order.

    Returns
    -------
    (DataFrame, list of str)
        The rows shown, and the requested genes that are not on the list.
    """
    genes = [g for g in genes if g]
    if genes:
        missing = [g for g in genes if g not in table.index]
        return table.loc[[g for g in genes if g in table.index]], missing
    n = max(int(per_direction), 0)
    return pd.concat([table[table['direction'] == 'up'].head(n),
                      table[table['direction'] == 'down'].head(n)]), []
