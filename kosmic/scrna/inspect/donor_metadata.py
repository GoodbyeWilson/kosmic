# Metadata from a table (a paper's supplementary table, a clinical sheet,
# a depositor's per-cell annotation) joined onto obs by sample id or by
# cell name.
#
# Deposited objects often carry only the donor id and the arm; age, sex
# and aetiology live in the paper. This module reads such a table, works
# out which of its columns identifies the study's samples, reports how
# many samples it matches, and writes the chosen columns into obs, one
# value per cell. Only the chosen columns: a supplementary table has a
# dozen clinical fields no design will use, and every column added is one
# more entry in every metadata dropdown.
#
# Some deposits record genotype, region or mouse per cell instead, in a
# separate file: a plate-based table whose cell metadata is in the GEO
# sample titles (GSE148405), or a 'meta.rds' data frame beside a counts
# matrix (GSE295077). The same table can then be keyed on the cell names
# ('by="cell"'); match_level says which of the two a key column matches.
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Sequence

import pandas as pd

#: Column names, lower-cased, that carry a role the analysis uses. These
#: are pre-selected in the import dialog; everything else is opt-in.
SEX_LIKE = ('sex', 'gender', 'donor_sex')
AGE_LIKE = ('age', 'age_years', 'donor_age', 'age_at_death', 'age at death')


#: Name given to a table's unnamed first column (R row names).
ROW_NAMES = 'row_names'


def read_table(path) -> pd.DataFrame:
    """Read a CSV, TSV, Excel or R data-frame (.rds) table into strings.

    Values are kept as text: '9' and 'NICM (chemo)' are both just labels
    until the user decides what a column is for, and a numeric age
    survives the round trip through obs either way. R row names (an
    unnamed first column in a CSV written by R, or the row names of an
    .rds data frame) become a column named 'row_names', since they are
    often the cell names.
    """
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in ('.xlsx', '.xls'):
        df = pd.read_excel(path, dtype=str)
    elif suffix == '.rds':
        import pyreadr
        objects = pyreadr.read_r(str(path))
        frames = [o for o in objects.values() if isinstance(o, pd.DataFrame)]
        if not frames:
            raise ValueError(f"{path.name} does not hold a data frame.")
        df = frames[0]
        # Row names 1..n are R's default and carry nothing.
        default = [str(i) for i in range(1, len(df) + 1)]
        if (not isinstance(df.index, pd.RangeIndex)
                and list(map(str, df.index)) != default):
            df = df.rename_axis(ROW_NAMES).reset_index()
        df = df.astype(str).replace({'nan': ''})
    elif suffix == '.tsv' or suffix == '.txt':
        df = pd.read_csv(path, sep='\t', dtype=str)
    else:
        df = pd.read_csv(path, sep=None, engine='python', dtype=str)
    df.columns = [str(c).strip() for c in df.columns]
    if df.columns[0] in ('', 'Unnamed: 0') and ROW_NAMES not in df.columns:
        df = df.rename(columns={df.columns[0]: ROW_NAMES})
    return df.apply(lambda col: col.str.strip() if col.dtype == object else col)


def match_column(table: pd.DataFrame, sample_ids: Sequence[str]) -> Optional[str]:
    """The table column whose values best cover the study's sample ids.

    Returns None when no column matches even one id.
    """
    ids = set(map(str, sample_ids))
    best, best_n = None, 0
    for col in table.columns:
        n = len(ids & set(table[col].dropna().astype(str)))
        if n > best_n:
            best, best_n = col, n
    return best


@dataclass
class MatchReport:
    key_column: str
    n_samples: int
    n_matched: int
    unmatched_samples: list = field(default_factory=list)   # in obs, not in table
    unmatched_rows: list = field(default_factory=list)      # in table, not in obs
    duplicate_keys: list = field(default_factory=list)      # table rows sharing a key


def match_report(table: pd.DataFrame, key_column: str,
                 sample_ids: Sequence[str]) -> MatchReport:
    """How the table's key column lines up with the study's sample ids."""
    ids = [str(s) for s in pd.unique(pd.Series(list(sample_ids)))]
    keys = table[key_column].dropna().astype(str)
    key_set = set(keys)
    dup = sorted(keys[keys.duplicated()].unique())
    return MatchReport(
        key_column=key_column,
        n_samples=len(ids),
        n_matched=sum(1 for s in ids if s in key_set),
        unmatched_samples=[s for s in ids if s not in key_set],
        unmatched_rows=sorted(k for k in key_set if k not in set(ids)),
        duplicate_keys=dup,
    )


def suggested_columns(table: pd.DataFrame, key_column: str,
                      existing: Sequence[str] = ()) -> list[str]:
    """Columns to pre-select: sex-like and age-like, not already in obs."""
    existing_lower = {str(c).lower() for c in existing}
    out = []
    for col in table.columns:
        if col == key_column or col.lower() in existing_lower:
            continue
        low = col.lower()
        if low in SEX_LIKE or low in AGE_LIKE:
            out.append(col)
    return out


def column_summary(table: pd.DataFrame, col: str, n_examples: int = 3) -> tuple[int, str]:
    """(number of distinct values, a few example values) for the dialog."""
    values = table[col].dropna().astype(str)
    values = values[values != '']
    distinct = values.unique()
    return len(distinct), ', '.join(distinct[:n_examples])


def safe_obs_name(name: str, existing: Sequence[str] = ()) -> str:
    """An obs column name from a table header: lower-case, spaces and
    punctuation to underscores, unique against ``existing``."""
    import re
    base = re.sub(r'[^0-9a-zA-Z]+', '_', str(name)).strip('_').lower() or 'column'
    out, i = base, 2
    existing = set(map(str, existing))
    while out in existing:
        out = f"{base}_{i}"
        i += 1
    return out


def match_level(table: pd.DataFrame, sample_ids: Sequence[str],
                cell_names: Sequence[str]) -> tuple[Optional[str], str]:
    """(key column, 'sample' or 'cell'): what the table identifies.

    The best column against the sample ids and the best against the cell
    names are compared by the fraction of ids each matches; a table that
    covers at least as much of the cells as of the samples is a per-cell
    table. A per-sample table holds no cell names, so a per-cell table
    that also carries the sample id (GSE148405: each cell's plate, which
    is the imported sample) is still per-cell. The column is None when
    nothing matches.
    """
    sample_ids = [str(s) for s in pd.unique(pd.Series(list(sample_ids)))]
    cell_names = list(map(str, cell_names))
    s_col = match_column(table, sample_ids)
    c_col = match_column(table, cell_names)

    def coverage(col, ids):
        if col is None or not ids:
            return 0.0
        return len(set(ids) & set(table[col].dropna().astype(str))) / len(ids)

    cells = coverage(c_col, cell_names)
    if cells > 0 and cells >= coverage(s_col, sample_ids):
        return c_col, 'cell'
    return s_col, 'sample'


def apply_metadata(adata, sample_col: Optional[str], table: pd.DataFrame, key_column: str,
                   columns: Sequence[str], rename: Optional[dict] = None,
                   by: str = 'sample') -> dict:
    """Write ``columns`` from ``table`` into ``adata.obs`` by sample id or cell name.

    With ``by='sample'`` the key column is matched to ``obs[sample_col]``;
    with ``by='cell'`` to the cell names, and ``sample_col`` is not used.
    Cells with no row in the table get an empty value, never an error:
    papers and deposits disagree on the odd id. A table with duplicate
    keys uses the first row for each. Returns ``{obs_name: table_column}``
    for what was written.

    ``rename`` maps table column -> obs column name; unspecified columns
    get :func:`safe_obs_name`.
    """
    if by not in ('sample', 'cell'):
        raise ValueError(f"by must be 'sample' or 'cell', not {by!r}")
    rename = dict(rename or {})
    keyed = table.dropna(subset=[key_column]).copy()
    keyed[key_column] = keyed[key_column].astype(str)
    keyed = keyed.drop_duplicates(subset=[key_column], keep='first').set_index(key_column)
    if by == 'cell':
        samples = pd.Series(adata.obs_names.astype(str), index=adata.obs_names)
    else:
        samples = adata.obs[sample_col].astype(str)
    written = {}
    for col in columns:
        obs_name = rename.get(col) or safe_obs_name(col, list(adata.obs.columns) + list(written))
        values = samples.map(keyed[col]).fillna('')
        adata.obs[obs_name] = pd.Categorical(values.astype(str))
        written[obs_name] = col
    return written
