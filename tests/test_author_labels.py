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


# --- Which labels count as the authors' -----------------------------------
# GSE304499 has no author labels, yet after three CellTypist runs its
# 'cell_type_author' held the first run's subclasses ('061 STR D1 Gaba'):
# each run copied any 'cell_type' it found, KOSMIC's own included.

def _adata(**obs):
    import anndata as ad
    n = len(next(iter(obs.values())))
    a = ad.AnnData(X=np.zeros((n, 2), dtype=np.float32))
    for k, v in obs.items():
        a.obs[k] = pd.Categorical(v)
    return a


def test_deposited_labels_are_the_authors():
    from kosmic.scrna.annotate.author_labels import keep_author_labels
    a = _adata(cell_type=['CM', 'Fib'])
    assert keep_author_labels(a)
    assert list(a.obs['cell_type_author']) == ['CM', 'Fib']
    a.obs['cell_type'] = pd.Categorical(['x', 'y'])          # a later run
    assert not keep_author_labels(a)                          # the first copy stays
    assert list(a.obs['cell_type_author']) == ['CM', 'Fib']


def test_kosmic_annotation_is_not_the_authors():
    from kosmic.scrna.annotate.author_labels import keep_author_labels, labels_are_authors
    a = _adata(cell_type=['Neuron', 'Microglia'], cell_type_auto=['Neuron', 'Microglia'])
    assert not keep_author_labels(a) and 'cell_type_author' not in a.obs
    # The column can be gone (a working subset); the record in uns is not.
    b = _adata(cell_type=['Neuron', 'Microglia'])
    assert not labels_are_authors(b, {'celltypist_model': {'name': 'm'}})
    assert not labels_are_authors(_adata(leiden=['0', '1']))   # no labels at all


def test_propagated_atlas_labels_are_not_the_authors():
    from kosmic.scrna.annotate.author_labels import labels_are_authors
    same = _adata(cell_type=['CM', None], cell_type_atlas=['CM', None])
    assert not labels_are_authors(same)
    own = _adata(cell_type=['Cardiomyocyte', 'Fibro'], cell_type_atlas=['CM', 'Fib'])
    assert labels_are_authors(own)


def test_a_second_annotation_run_keeps_no_author_column(tmp_path, monkeypatch):
    """The worker, twice on a study without author labels."""
    import os
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    from PyQt6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])  # noqa: F841 -- held for the test
    import anndata as ad
    import kosmic.scrna.annotate.reference as ref_mod
    from kosmic.gui.scrna.tabs.annotate_tab import ReferenceAnnotationWorker

    a = ad.AnnData(X=np.ones((6, 3), dtype=np.float32))
    a.obs['leiden'] = pd.Categorical(['0'] * 3 + ['1'] * 3)

    def fake_run(adata, ref, min_correlation=0.3, progress_callback=None, **kw):
        adata.obs['cell_type'] = pd.Categorical(['CM'] * 3 + ['Fib'] * 3)
        return adata, {'0': 'CM', '1': 'Fib'}, {'0': {}, '1': {}}

    monkeypatch.setattr(ref_mod, 'run_reference_annotation', fake_run)
    for _ in range(2):
        a, _msg = ReferenceAnnotationWorker(a, 'any', str(tmp_path / 's.h5ad'))._run()
    assert 'cell_type_author' not in a.obs


def test_a_combined_dataset_keeps_only_the_studies_own_labels():
    """Step 07 of the DCM workflow: concatenated after propagation, study B
    had no labels and carries the atlas's; study A kept its authors'."""
    from kosmic.scrna.annotate.author_labels import keep_author_labels
    a = _adata(study=['A', 'A', 'B', 'B'],
               cell_type=['Cardiomyocyte', 'Fibro', 'CM', 'Fib'],
               cell_type_atlas=['CM', 'Fib', 'CM', 'Fib'])
    assert keep_author_labels(a)
    got = a.obs['cell_type_author'].astype(object).where(a.obs['cell_type_author'].notna(), None)
    assert list(got) == ['Cardiomyocyte', 'Fibro', None, None]
