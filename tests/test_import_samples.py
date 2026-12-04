"""Samples recovered from cell names when one file holds several samples
(kosmic.scrna.load.samples). The names are the forms found in GEO deposits."""
from __future__ import annotations

import numpy as np
import pytest
from anndata import AnnData
from scipy.sparse import csr_matrix

from kosmic.scrna.load.samples import SAMPLES_FROM_PREFIX, assign_samples, samples_from_cell_names


@pytest.mark.parametrize('names, tags', [
    # Seurat merge(add.cell.ids=...) (GSE198835)
    (['453_GAAGGGTAGCGCTGAA-1', '465_CATCAAGCATGTCTAG-1'], ['453', '465']),
    # sample name with dashes before the barcode (GSE292341)
    (['AD-DHA-3-20-Hip_TGGATCATCGCTTGCT-1', 'WT-1-19-Hip_AACCTTTAGTGAGTGC-1'],
     ['AD-DHA-3-20-Hip', 'WT-1-19-Hip']),
    # library names with dots, barcode without suffix (GSE143758)
    (['NP40.Batch1_Wt-Hip-S2-R_CTTACCGTCCGCGGTA', 'EZ.Batch1_HipR-AD-G3-2w_GTACTTTCACATGGGA'],
     ['NP40.Batch1_Wt-Hip-S2-R', 'EZ.Batch1_HipR-AD-G3-2w']),
    # plate and well (GSE148405)
    (['P209_A1', 'P209_P24', 'P210_B12'], ['P209', 'P209', 'P210']),
    # barcode first, tag last
    (['AAACCTGAGAAACCAT-1_s1', 'AAACCTGCATTTGCTT-1_s2'], ['s1', 's2']),
])
def test_tags_from_deposit_cell_names(names, tags):
    assert samples_from_cell_names(names).tolist() == tags


@pytest.mark.parametrize('names', [
    ['AAACCTGAGAAACCAT-1', 'AAACCTGCATTTGCTT-1'],          # plain 10x barcodes
    ['GSM1_AAACCTGAGAAACCAT-1', 'GSM1_AAACCTGCATTTGCTT-1'],  # one tag only
    ['453_GAAGGGTAGCGCTGAA-1', 'cell_without_barcode'],      # not every cell
    ['Cell_0', 'Cell_1'],
])
def test_no_tags_when_names_do_not_carry_samples(names):
    assert samples_from_cell_names(names) is None


def _adata(names, **obs):
    a = AnnData(X=csr_matrix(np.ones((len(names), 2), dtype=np.float32)))
    a.obs_names = names
    for k, v in obs.items():
        a.obs[k] = v
    return a


def test_assign_samples_records_the_rule():
    a = _adata(['453_GAAGGGTAGCGCTGAA-1', '465_CATCAAGCATGTCTAG-1'])
    assign_samples(a, 'GSE198835')
    assert a.obs['sample'].tolist() == ['453', '465']
    assert a.uns['kosmic_import']['samples_from'] == SAMPLES_FROM_PREFIX


def test_assign_samples_keeps_a_deposited_sample_column():
    a = _adata(['453_GAAGGGTAGCGCTGAA-1', '465_CATCAAGCATGTCTAG-1'], sample=['m1', 'm2'])
    assign_samples(a, 'file')
    assert a.obs['sample'].tolist() == ['m1', 'm2']


def test_assign_samples_falls_back_to_suffix_then_file_name():
    a = _adata(['AAACCTGAGAAACCAT-1', 'AAACCTGCATTTGCTT-2'])
    assign_samples(a, 'agg')
    assert a.obs['sample'].tolist() == ['agg_1', 'agg_2']
    b = _adata(['AAACCTGAGAAACCAT-1', 'AAACCTGCATTTGCTT-1'])
    assign_samples(b, 'WT_1')
    assert b.obs['sample'].tolist() == ['WT_1', 'WT_1']


def test_combined_table_import_splits_samples(tmp_path):
    """A dense table holding several samples imports as several samples."""
    from kosmic.scrna.load.converters import tsv_to_h5ad
    cells = ['AD-1-19-Hip_TGGATCATCGCTTGCT-1', 'AD-1-19-Hip_AACCTTTAGTGAGTGC-1',
             'WT-1-19-Hip_AGCATCACAGGCTTGC-1']
    path = tmp_path / 'GSE292341_Hip_counts_all_samples.csv'
    path.write_text('gene,' + ','.join(cells) + '\nXkr4,1,0,2\nRp1,0,3,1\n')
    adata = tsv_to_h5ad(path)
    assert adata.obs['sample'].tolist() == ['AD-1-19-Hip', 'AD-1-19-Hip', 'WT-1-19-Hip']
