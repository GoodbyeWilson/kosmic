# Agreement between two cell-type label columns.
#
# The same nuclei can be labelled twice: by annotating a study on its own
# ('cell_type') and by the atlas the study is part of ('cell_type_atlas'),
# or by KOSMIC and by the authors ('cell_type_author'). This module counts
# how the two labellings of each nucleus compare: a table of nuclei per
# pair of labels, and the share that carry the same label in both columns.
# A label counts as the same only when the two names are identical; no
# mapping between vocabularies is assumed.
#
# Nuclei without a label in either column (missing or empty) are left out,
# as are nuclei whose role is 'exclude'. Labels such as 'Unknown' are kept:
# a nucleus called Unknown in one column and typed in the other is a
# disagreement.
#
# 'project_agreement' pools every study of a project (the atlas folder is
# not a study and is skipped), reading only the two label columns and the
# role from each study's file.
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

#: Values that mean "no label".
MISSING = {'', 'nan', 'none', '<na>'}


def _labels(values) -> np.ndarray:
    return np.asarray(pd.Series(values).astype(str).str.strip(), dtype=object)


def _usable(a, b, role=None) -> np.ndarray:
    keep = ~(pd.Series(a).str.lower().isin(MISSING).to_numpy()
             | pd.Series(b).str.lower().isin(MISSING).to_numpy())
    if role is not None:
        keep &= pd.Series(np.asarray(role, dtype=str)).str.lower().ne('exclude').to_numpy()
    return keep


def agreement_table(labels_a, labels_b, role=None) -> pd.DataFrame:
    """Nuclei per pair of labels: one row per label of *labels_a*, one
    column per label of *labels_b*.

    Rows run from the most to the least common label. Columns follow the
    rows for labels found in both columns, so the nuclei with the same
    label lie on the diagonal; labels found only in *labels_b* follow,
    most common first. Nuclei without a label in either column, and those
    whose *role* is 'exclude', are left out.
    """
    a, b = _labels(labels_a), _labels(labels_b)
    keep = _usable(a, b, role)
    counts = pd.crosstab(pd.Series(a[keep], name='labels'),
                         pd.Series(b[keep], name='compared_with'))
    return order_table(counts)


def order_table(counts: pd.DataFrame) -> pd.DataFrame:
    """*counts* with rows by total (largest first) and columns matched to
    the rows, then the remaining columns by total."""
    if counts.empty:
        return counts
    rows = list(counts.sum(axis=1).sort_values(ascending=False, kind='stable').index)
    col_tot = counts.sum(axis=0).sort_values(ascending=False, kind='stable')
    cols = [r for r in rows if r in counts.columns]
    cols += [c for c in col_tot.index if c not in cols]
    return counts.reindex(index=rows, columns=cols)


def same_label(counts: pd.DataFrame) -> dict:
    """{'nuclei', 'same', 'percent'} for a table from 'agreement_table':
    the nuclei compared, those with the same label in both columns, and
    that share in percent (NaN when there are none)."""
    n = int(counts.to_numpy().sum())
    same = int(sum(counts.at[lab, lab] for lab in counts.index if lab in counts.columns))
    return {'nuclei': n, 'same': same, 'percent': 100.0 * same / n if n else float('nan')}


def project_agreement(project_dir, column_a: str, column_b: str):
    """Agreement of two label columns pooled over a project's studies.

    Returns ``(counts, by_study, skipped)``: the pooled table (as
    'agreement_table'), a frame with one row per study compared and a
    final 'All studies' row (columns nuclei, same, percent), and the
    studies left out with the reason (a study without a file, or without
    one of the columns).
    """
    from kosmic.paths import MASTER_ACCESSION, list_studies
    from kosmic.scrna.load.h5ad_meta import read_obs_values, registered_h5ad

    project = Path(project_dir)
    tables, rows, skipped = [], [], []
    for name in list_studies(project):
        if name == MASTER_ACCESSION:
            continue
        path = registered_h5ad(project / name)
        if path is None:
            skipped.append((name, 'no dataset'))
            continue
        obs = read_obs_values(path, [column_a, column_b, '_role'])
        missing = [c for c in (column_a, column_b) if c not in obs.columns]
        if missing:
            skipped.append((name, f"no {', '.join(missing)} column"))
            continue
        t = agreement_table(obs[column_a], obs[column_b], obs.get('_role'))
        if t.empty:
            skipped.append((name, 'no nuclei labelled in both columns'))
            continue
        tables.append(t)
        rows.append({'study': name, **same_label(t)})
    if not tables:
        return pd.DataFrame(), pd.DataFrame(columns=['nuclei', 'same', 'percent']), skipped
    pooled = order_table(pd.concat(tables).groupby(level=0).sum().fillna(0).astype(int))
    pooled.index.name, pooled.columns.name = 'labels', 'compared_with'
    by_study = pd.DataFrame(rows + [{'study': 'All studies', **same_label(pooled)}])
    return pooled, by_study.set_index('study'), skipped
