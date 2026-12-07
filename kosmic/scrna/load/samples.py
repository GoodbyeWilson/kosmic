# Samples from cell names, for files that hold several samples in one matrix.
#
# A combined deposit often records which sample a cell came from only in
# the cell's name: Seurat's 'merge(add.cell.ids=...)' writes
# '453_GAAGGGTAGCGCTGAA-1' (GSE198835, mouse 453), a dense table may use
# 'AD-DHA-3-20-Hip_TGGATCATCGCTTGCT-1' (GSE292341) or
# 'EZ.Batch1_HipR-AD-G3-2w_CTTACCGTCCGCGGTA' (GSE143758), and a
# plate-based deposit 'P209_A1' (plate P209, well A1; GSE148405).
# Imported as one file, every cell would otherwise be one sample, and a
# pseudobulk of one sample per study has no replicates.
#
# The tag is what remains of the name once the cell's own identifier is
# removed: a 10x barcode (12 or more of A, C, G, T, N, with an optional
# '-1' style suffix) or a plate well (row A-P, column 1-24), joined to the
# tag by '_', '.', ':', '#' or '-'. The barcode may come first
# ('GAAG...-1_453') or last. The tags are used only when every cell has
# one and there are at least two; otherwise the numeric suffix of an
# aggregated 10x run is tried (large_10x.split_by_barcode_suffix), and
# failing that the whole file is one sample. The rule used is written to
# the 'samples_from' entry of uns['kosmic_import'] so the 'load'
# provenance stage records it, and the Inspect screen shows the samples
# for checking.
from __future__ import annotations

import re
from typing import Optional

import pandas as pd

_SEP = r'[_.:#-]'
# Atomic: a barcode keeps its '-1' suffix, so 'AAAC...-1' is not read as
# barcode 'AAAC...', separator '-', tag '1'.
_BARCODE = r'(?>[ACGTN]{12,}(?:-\d+)?)'
_WELL = r'[A-P](?:[1-9]|1\d|2[0-4])'
_TAG_THEN_ID = re.compile(rf'^(?P<tag>.+?){_SEP}(?:{_BARCODE}|{_WELL})$')
_ID_THEN_TAG = re.compile(rf'^{_BARCODE}{_SEP}(?P<tag>.+)$')

SAMPLES_FROM_PREFIX = 'cell-name tag (the part of each cell name before its barcode or well)'


def samples_from_cell_names(names) -> Optional[pd.Series]:
    """The sample tag of every cell name, or None when the names carry none.

    Parameters
    ----------
    names : sequence of str
        Cell names (obs_names).

    Returns
    -------
    pandas.Series or None
        One tag per name, in order. None unless every name has a tag and
        there are at least two distinct tags.
    """
    names = pd.Series(list(map(str, names)))
    if names.empty:
        return None
    tags = names.str.extract(_TAG_THEN_ID)['tag']
    if tags.isna().any():
        tags = names.str.extract(_ID_THEN_TAG)['tag']
    if tags.isna().any() or (tags == '').any() or tags.nunique() < 2:
        return None
    return tags


def assign_samples(adata, name: str) -> None:
    """Set obs['sample'] for a freshly imported file.

    An existing obs['sample'] with more than one value is kept (a
    deposited object or metadata table already says). Otherwise the
    samples come from the cell names (:func:`samples_from_cell_names`);
    failing that a one-valued obs['sample'] is kept, then the barcode
    suffix of an aggregated 10x run is tried, and otherwise every cell is
    sample 'name'.
    """
    if 'sample' in adata.obs.columns and adata.obs['sample'].nunique() > 1:
        return
    tags = samples_from_cell_names(adata.obs_names)
    if tags is not None:
        adata.obs['sample'] = tags.to_numpy()
        record = adata.uns.setdefault('kosmic_import', {})
        record['samples_from'] = SAMPLES_FROM_PREFIX
        return
    from kosmic.scrna.load.large_10x import split_by_barcode_suffix
    split_by_barcode_suffix(adata, name)   # keeps an existing obs['sample']
