# ERCC spike-in rows removed on import.
#
# Plate-based protocols (Smart-seq2, CEL-seq2) add the 92 synthetic ERCC
# RNAs to every well, and deposits keep their counts as rows beside the
# genes ('ERCC-00002' ... ; GSE148405). They are not expression of the
# sample: left in, they add to each cell's total and detected-gene count,
# take part in normalisation and highly variable gene selection, and
# appear in differential expression. KOSMIC uses them for nothing, so
# every import removes them, and the number removed is written to
# uns['kosmic_import'] for the 'load' provenance stage.
#
# A row is a spike-in when its name, or its id in var['gene_ids'], is
# 'ERCC-' or 'ERCC_' followed by five digits.
from __future__ import annotations

from typing import Callable, Optional

import numpy as np
import pandas as pd

_ERCC = r'(?i)^ERCC[-_]\d{5}$'


def spike_in_mask(var) -> np.ndarray:
    """Boolean mask over 'var' rows: True for an ERCC spike-in.

    Parameters
    ----------
    var : pandas.DataFrame
        An AnnData's var; its index and, when present, 'gene_ids' are tested.
    """
    mask = pd.Series(var.index.astype(str)).str.match(_ERCC).to_numpy(dtype=bool)
    if 'gene_ids' in var.columns:
        mask = mask | var['gene_ids'].astype(str).str.match(_ERCC).to_numpy(dtype=bool)
    return mask


def drop_spike_ins(adata, progress: Optional[Callable[[str], None]] = None):
    """Remove ERCC spike-in rows and record how many were removed.

    Returns
    -------
    anndata.AnnData
        'adata' itself when it has none, otherwise a copy without them,
        with 'spike_ins_removed' in uns['kosmic_import'].
    """
    mask = spike_in_mask(adata.var)
    n = int(mask.sum())
    if n == 0 or n == adata.n_vars:
        return adata
    adata = adata[:, ~mask].copy()
    adata.uns.setdefault('kosmic_import', {})['spike_ins_removed'] = n
    if progress:
        progress(f"  Removed {n} ERCC spike-in rows; they are not genes.")
    return adata
