"""Cluster-vs-author-label summaries (kosmic.scrna.annotate.author_labels)."""
import numpy as np
import pandas as pd

from kosmic.scrna.annotate.author_labels import (
    author_breakdown, author_label_series,
)


def test_unlabelled_values_are_blanked():
    s = pd.Categorical(['CM', 'unknown', None, 'NA', '', 'Fib', 'Unassigned'])
    out = author_label_series(s)
    assert list(out) == ['CM', '', '', '', '', 'Fib', '']


def test_breakdown_top_and_describe():
    b = author_breakdown(np.array(['CM'] * 90 + ['Fib'] * 10 + [''] * 5, dtype=object))
    assert b.n_labelled == 100 and b.n_unlabelled == 5
    assert b.top == ('CM', 90)
    text = b.describe()
    assert 'CM: 90 (90.0%)' in text and 'no author label: 5' in text


def test_breakdown_all_unlabelled():
    b = author_breakdown(np.array(['', ''], dtype=object))
    assert b.n_labelled == 0 and b.top == ('', 0)


def test_a_combined_atlas_is_compared_within_each_study():
    # Two studies name the same cells differently; neither name covers the
    # cluster, but each study agrees with itself.
    labels = author_label_series(['CM'] * 60 + ['Cardiomyocyte'] * 35 + ['FB'] * 5)
    studies = ['A'] * 60 + ['B'] * 40
    b = author_breakdown(labels, studies)
    assert b.n_agree == 95 and b.agreement == 0.95
    assert b.by_study == {'A': ('CM', 60, 60), 'B': ('Cardiomyocyte', 35, 40)}
    assert author_breakdown(labels).agreement == 0.6
