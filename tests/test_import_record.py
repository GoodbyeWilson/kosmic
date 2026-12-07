"""A dataset converted on the Dataset screen is named after its study and
its import is the study's 'load' stage.

GSE229373 was deposited as fourteen 'GSM..._matrix.mtx.gz' triplets in
the study's raw_data/ folder. Converted, it was saved as 'raw_data.h5ad',
so the study and its methods were called 'raw_data', and no 'load' stage
was written, so the methods did not say which files were read.
"""
from __future__ import annotations

import gzip
import os
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

N_GENES, N_CELLS = 50, 6


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _write_triplet(folder, prefix):
    X = np.full((N_GENES, N_CELLS), 3, dtype=np.int64)
    mmwrite(str(folder / 'tmp.mtx'), csr_matrix(X))
    with open(folder / 'tmp.mtx', 'rb') as src, \
            gzip.open(folder / f'{prefix}_matrix.mtx.gz', 'wb') as dst:
        shutil.copyfileobj(src, dst)
    (folder / 'tmp.mtx').unlink()
    with gzip.open(folder / f'{prefix}_features.tsv.gz', 'wt') as f:
        f.writelines(f"ENSMUSG{i:05d}\tGene{i}\tGene Expression\n" for i in range(N_GENES))
    with gzip.open(folder / f'{prefix}_barcodes.tsv.gz', 'wt') as f:
        f.writelines(f"{'ACGT' * 4}{b:02d}-1\n" for b in range(N_CELLS))


def test_a_layout_folder_is_named_after_the_study(app, tmp_path):
    from kosmic.gui.scrna.tabs.download_tab import study_file_stem
    study = tmp_path / 'GSE229373'
    assert study_file_stem('raw_data', study) == 'GSE229373'
    assert study_file_stem('filtered_feature_bc_matrix', study) == 'GSE229373'
    assert study_file_stem('GSM7159394_sample9', study) == 'GSM7159394_sample9'
    assert study_file_stem('a/b', study) == 'a_b'


def test_sample_triplets_in_raw_data_are_recorded_as_the_load_stage(app, tmp_path):
    from kosmic import provenance
    from kosmic.gui.intake.workers import TenXFolderConvertWorker, _record_import
    from kosmic.gui.scrna.tabs.download_tab import study_file_stem
    from kosmic.scrna.load.h5ad_meta import save_h5ad

    study = tmp_path / 'GSE229373'
    raw = study / 'raw_data'
    raw.mkdir(parents=True)
    for prefix in ('GSM7159394_sample9', 'GSM7159395_sample10'):
        _write_triplet(raw, prefix)

    [(name, adata)], _ = TenXFolderConvertWorker([raw])._run()
    assert name == 'raw_data'
    assert sorted(adata.obs['sample'].unique()) == ['GSM7159394_sample9',
                                                    'GSM7159395_sample10']
    record = adata.uns['kosmic_import']
    assert record['source_folder'] == 'raw_data'
    assert record['source_files'] == ['GSM7159394_sample9_matrix.mtx.gz',
                                      'GSM7159395_sample10_matrix.mtx.gz']

    out = study / 'processed_data' / f"{study_file_stem(name, study)}.h5ad"
    out.parent.mkdir()
    save_h5ad(adata, out)
    _record_import(out, adata)

    rec = provenance.load(out.parent)
    assert rec['study'] == 'GSE229373'
    load = provenance.last_stage(rec, 'load')['params']
    assert load['file'] == 'GSE229373.h5ad'
    assert load['n_cells'] == 2 * N_CELLS
    assert load['source_files'] == record['source_files']   # a list, not its text
    text = provenance.render_methods(rec)
    assert 'Study: GSE229373' in text
    assert 'GSM7159394_sample9_matrix.mtx.gz' in text


def test_nested_import_records_stay_json(app):
    from kosmic.gui.intake.workers import _plain
    got = _plain({'a': {'n': np.int64(3), 'ok': True}, 'files': ('x', 'y'),
                  'p': np.float64(0.5), 'path': Path('raw_data')})
    assert got == {'a': {'n': 3, 'ok': True}, 'files': ['x', 'y'], 'p': 0.5,
                   'path': 'raw_data'}
    assert type(got['a']['n']) is int


def test_a_file_of_several_plates_is_named_after_the_study(app, tmp_path):
    """GSE148405: one counts table, cells 'P209_A1' ... on three plates.
    It was saved as 'P209.h5ad', after the plate of its first cell."""
    import pandas as pd
    from kosmic.gui.intake.workers import BatchConvertWorker, _convert_tsv
    from kosmic.gui.scrna.tabs.download_tab import study_file_stem

    study = tmp_path / 'GSE148405'
    raw = study / 'raw_data'
    raw.mkdir(parents=True)
    cells = [f'{p}_{w}' for p in ('P209', 'P210', 'P211') for w in ('A1', 'A2', 'B1')]
    table = pd.DataFrame(3, index=[f'Gene{i}' for i in range(N_GENES)], columns=cells)
    table.index.name = 'GeneID'
    table.to_csv(raw / 'GSE148405_counts.csv.gz')

    [(name, adata)], _ = BatchConvertWorker([raw / 'GSE148405_counts.csv.gz'],
                                            _convert_tsv, label='TSV')._run()
    assert sorted(adata.obs['sample'].unique()) == ['P209', 'P210', 'P211']
    assert name == 'GSE148405_counts'
    assert study_file_stem(name, study, adata) == 'GSE148405'


def test_a_file_of_one_sample_keeps_its_name(app, tmp_path):
    import anndata as ad
    import pandas as pd
    from kosmic.gui.scrna.tabs.download_tab import study_file_stem
    a = ad.AnnData(X=np.zeros((2, 1), dtype=np.float32))
    a.obs['sample'] = pd.Categorical(['GSM1_WT1'] * 2)
    assert study_file_stem('GSM1_WT1', tmp_path / 'GSE1', a) == 'GSM1_WT1'
