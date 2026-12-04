"""ERCC spike-in rows are removed on import (kosmic.scrna.load.spike_ins)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.sparse import csr_matrix

from kosmic.scrna.load.spike_ins import drop_spike_ins, spike_in_mask


def _adata(genes, ids=None):
    a = AnnData(X=csr_matrix(np.ones((3, len(genes)), dtype=np.float32)))
    a.var_names = genes
    if ids is not None:
        a.var['gene_ids'] = ids
    return a


def test_ercc_rows_are_recognised_by_name_or_id():
    var = pd.DataFrame({'gene_ids': ['ENSMUSG1', 'ERCC-00002', 'ENSMUSG3']},
                       index=['Xkr4', 'spike1', 'ERCC_00003'])
    assert spike_in_mask(var).tolist() == [False, True, True]
    # Genes whose names merely start with the letters are kept.
    assert not spike_in_mask(pd.DataFrame(index=['Ercc1', 'Ercc6l', 'ERCC-2'])).any()


def test_drop_spike_ins_records_the_count():
    a = drop_spike_ins(_adata(['ERCC-00002', 'Xkr4', 'ERCC-00003', 'Rp1']))
    assert list(a.var_names) == ['Xkr4', 'Rp1']
    assert a.uns['kosmic_import']['spike_ins_removed'] == 2


def test_a_matrix_without_spike_ins_is_returned_unchanged():
    a = _adata(['Xkr4', 'Rp1'])
    assert drop_spike_ins(a) is a and 'kosmic_import' not in a.uns


def test_plate_table_import_drops_spike_ins(tmp_path):
    """GSE148405's layout: ERCC rows first, then genes; cells are plate wells."""
    from kosmic.scrna.load.converters import tsv_to_h5ad
    path = tmp_path / 'GSE148405_counts.csv'
    path.write_text('"GeneID","P209_A1","P209_A2","P210_A1"\n'
                    '"ERCC-00002",5,0,7\n"ERCC-00003",1,1,0\n'
                    '"Xkr4",2,0,1\n"Rp1",0,4,3\n')
    a = tsv_to_h5ad(path)
    assert list(a.var_names) == ['Xkr4', 'Rp1']
    assert a.obs['sample'].tolist() == ['P209', 'P209', 'P210']
    assert a.uns['kosmic_import']['spike_ins_removed'] == 2
