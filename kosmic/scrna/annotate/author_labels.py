# Comparing clusters with the labels the authors deposited.
#
# Many public objects carry the authors' own cell-type calls. The Annotate
# tab keeps them in obs['cell_type_author'] before writing its own labels
# (keep_author_labels), and this module summarises how the clusters line up with them: per
# cluster, which author label dominates and what share of the cluster it
# covers; overall, what share of author-labelled cells carry their
# cluster's dominant label (cluster purity against the authors). No mapping
# between the two vocabularies is assumed, so the figure says how cleanly
# the clustering reproduces the authors' partition, not whether the names
# agree.
#
# Cells the authors left unlabelled (NaN, empty, 'unknown', 'NA' and the
# like) are counted separately and never as disagreement.
#
# 'cell_type' is the authors' only while KOSMIC has not written it. A
# second annotation run used to copy the first run's labels into
# 'cell_type_author', and the Annotate table then showed KOSMIC's own
# earlier labels as the authors' (GSE304499, three CellTypist runs).
# KOSMIC's annotation leaves 'cell_type_auto' and its record in uns;
# atlas labels propagated into a study without labels of its own are also
# in 'cell_type_atlas'. Either means the labels are not the authors'.
#
# A combined dataset holds the labels of several studies, each in its own
# authors' vocabulary ('CM' in one, 'Cardiomyocyte' in another), so no
# single name can dominate a cluster even when every study agrees with it.
# Given each cell's study, agreement is counted within each study: a cell
# agrees when it carries the most common label of its own study in its
# cluster.
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

UNLABELLED = frozenset({'', 'nan', 'none', 'na', 'n/a', 'unknown', 'unassigned',
                        'unlabelled', 'unlabeled', 'undefined'})


def author_label_series(values) -> np.ndarray:
    """Author labels as a string array with unlabelled cells set to ''.

    Accepts any obs column (categorical, object, numeric); labels are
    compared case-insensitively against UNLABELLED.
    """
    arr = pd.Series(values).astype(object)
    out = np.where(arr.isna(), '', arr.astype(str).values).astype(object)
    low = np.char.lower(np.char.strip(out.astype(str)))
    out[np.isin(low, list(UNLABELLED))] = ''
    return out


@dataclass
class AuthorBreakdown:
    """Author labels within one cluster.

    'n_agree' is the number of labelled cells carrying the most common
    label, counted within each study when 'by_study' is set.
    """
    counts: pd.Series          # label -> cells, descending, unlabelled removed
    n_unlabelled: int
    n_agree: int = 0
    by_study: Optional[dict] = None   # study -> (top label, its cells, labelled cells)

    @property
    def n_labelled(self) -> int:
        return int(self.counts.sum())

    @property
    def top(self) -> tuple[str, int]:
        if self.counts.empty:
            return '', 0
        return str(self.counts.index[0]), int(self.counts.iloc[0])

    @property
    def agreement(self) -> float:
        """Share of the labelled cells that carry the most common label."""
        return self.n_agree / self.n_labelled if self.n_labelled else float('nan')

    def describe(self, max_rows: int = 6) -> str:
        """Multi-line text: the labels and their shares, per study when grouped."""
        if self.by_study:
            lines = [f"{study}: {lb} {100 * k / n:.0f}% of {n:,} labelled"
                     for study, (lb, k, n) in self.by_study.items()]
        else:
            n = self.n_labelled
            lines = [f"{lb}: {c:,} ({100 * c / n:.1f}%)"
                     for lb, c in self.counts.head(max_rows).items()]
            rest = self.counts.iloc[max_rows:]
            if len(rest):
                lines.append(f"{len(rest)} other labels: {int(rest.sum()):,}")
        if self.n_unlabelled:
            lines.append(f"no author label: {self.n_unlabelled:,}")
        return "\n".join(lines)


def author_breakdown(labels: np.ndarray, studies=None) -> AuthorBreakdown:
    """Count author labels in one cluster (labels from author_label_series).

    'studies', each cell's study, makes agreement count within each study;
    without it, or with a single study, the cluster is one group.
    """
    arr = np.asarray(labels, dtype=object)
    labelled = arr != ''
    counts = pd.Series(arr[labelled]).value_counts()
    b = AuthorBreakdown(counts=counts, n_unlabelled=int((~labelled).sum()),
                        n_agree=int(counts.iloc[0]) if len(counts) else 0)
    if studies is not None:
        st = np.asarray(studies, dtype=object)[labelled].astype(str)
        if len(set(st)) > 1:
            per = pd.Series(arr[labelled]).groupby(st).value_counts()
            b.by_study = {}
            for study, sub in per.groupby(level=0):
                sub = sub.droplevel(0).sort_values(ascending=False)
                b.by_study[study] = (str(sub.index[0]), int(sub.iloc[0]), int(sub.sum()))
            b.n_agree = sum(k for _, k, _ in b.by_study.values())
    return b


def study_groups(obs: pd.DataFrame, col: str = 'study'):
    """Each cell's study when 'obs' combines more than one, else None."""
    if col in obs.columns and obs[col].nunique() > 1:
        return obs[col].astype(str).to_numpy()
    return None


# uns entries written only by KOSMIC's annotation methods.
_ANNOTATION_UNS = ('cluster_annotation_details', 'celltypist_model')


def labels_are_authors(adata, uns=None) -> bool:
    """True when obs['cell_type'] holds labels that came with the file.

    False when there is no 'cell_type', or when KOSMIC wrote it: an
    annotation run ('cell_type_auto' in obs, or its record in uns) or
    atlas labels propagated into the study ('cell_type' equal to
    'cell_type_atlas' in every cell, or in every study of a combined
    dataset). 'uns' is the study's uns when
    'adata' is a working subset that does not carry it.
    """
    obs = adata.obs
    uns = adata.uns if uns is None else uns
    if 'cell_type' not in obs.columns:
        return False
    if 'cell_type_auto' in obs.columns or any(k in uns for k in _ANNOTATION_UNS):
        return False
    return not _propagated(obs).all()


def _propagated(obs: pd.DataFrame) -> np.ndarray:
    """Cells whose 'cell_type' is the atlas label propagated into them.

    Judged per study when obs has a 'study' column: a combined dataset
    built after propagation holds, side by side, studies that kept their
    authors' labels and studies that had none and were given the atlas's.
    A study counts as propagated when its 'cell_type' equals
    'cell_type_atlas' in every cell.
    """
    out = np.zeros(len(obs), dtype=bool)
    if 'cell_type_atlas' not in obs.columns:
        return out
    own = obs['cell_type'].astype(object).where(obs['cell_type'].notna(), '').astype(str)
    atlas = obs['cell_type_atlas'].astype(object).where(
        obs['cell_type_atlas'].notna(), '').astype(str)
    same = (own.to_numpy() == atlas.to_numpy())
    groups = (obs['study'].astype(str).to_numpy() if 'study' in obs.columns
              else np.zeros(len(obs), dtype=object))
    for g in pd.unique(groups):
        rows = groups == g
        if same[rows].all():
            out[rows] = True
    return out


def keep_author_labels(adata, uns=None) -> bool:
    """Copy the file's own labels to obs['cell_type_author'] before an
    annotation replaces 'cell_type'.

    Does nothing when 'cell_type_author' already exists or the labels
    are KOSMIC's (labels_are_authors, which 'uns' is passed to). In a
    combined dataset, the cells of studies that were given the atlas's
    labels are left unlabelled. Returns True when it copied.
    """
    if 'cell_type_author' in adata.obs.columns or not labels_are_authors(adata, uns):
        return False
    labels = adata.obs['cell_type'].astype(object).copy()
    labels[_propagated(adata.obs)] = np.nan       # studies given the atlas's labels
    adata.obs['cell_type_author'] = pd.Categorical(labels)
    return True
