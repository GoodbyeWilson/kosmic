"""Per-donor metadata import (kosmic.scrna.inspect.donor_metadata).

A paper's supplementary table joined onto obs by sample id: the key
column is found by coverage, the match is reported rather than assumed,
only the chosen columns are written, unmatched samples get blanks, and
sex- and age-like columns are the ones suggested by default.
"""
import anndata as ad
import numpy as np
import pandas as pd
import pytest

from kosmic.scrna.inspect.donor_metadata import (
    ROW_NAMES, apply_metadata, column_summary, match_column, match_level, match_report,
    read_table, safe_obs_name, suggested_columns,
)


def _adata():
    obs = pd.DataFrame({'sample': ['D1'] * 3 + ['D2'] * 3 + ['D3'] * 2},
                       index=[f'c{i}' for i in range(8)])
    return ad.AnnData(X=np.zeros((8, 2), dtype=np.float32), obs=obs,
                      var=pd.DataFrame(index=['A', 'B']))


def _table():
    return pd.DataFrame({
        'Samples': ['D1', 'D2', 'D9'],
        'Age': ['9', '48', '60'],
        'Sex': ['male', 'female', 'female'],
        'Etiology of HF': ['NICM (familial)', 'No HF', 'No HF'],
        'BMI': ['16', '37.7', '24'],
    })


def test_read_table_csv_tsv_and_strip(tmp_path):
    t = _table()
    csv = tmp_path / 't.csv'
    t.to_csv(csv, index=False)
    tsv = tmp_path / 't.tsv'
    t.to_csv(tsv, sep='\t', index=False)
    for p in (csv, tsv):
        df = read_table(p)
        assert list(df.columns) == list(t.columns)
        assert df['Age'].tolist() == ['9', '48', '60']       # kept as text


def test_key_column_is_the_one_covering_sample_ids():
    assert match_column(_table(), ['D1', 'D2', 'D3']) == 'Samples'
    assert match_column(_table(), ['X', 'Y']) is None


def test_match_report_counts_both_directions():
    r = match_report(_table(), 'Samples', ['D1', 'D2', 'D3'])
    assert (r.n_samples, r.n_matched) == (3, 2)
    assert r.unmatched_samples == ['D3']
    assert r.unmatched_rows == ['D9']
    assert r.duplicate_keys == []


def test_match_report_flags_duplicate_keys():
    t = pd.concat([_table(), _table().iloc[[0]]])
    assert match_report(t, 'Samples', ['D1']).duplicate_keys == ['D1']


def test_suggested_columns_are_sex_and_age_only():
    assert suggested_columns(_table(), 'Samples') == ['Age', 'Sex']
    # already in obs -> not suggested again
    assert suggested_columns(_table(), 'Samples', existing=['sex']) == ['Age']


def test_column_summary():
    n, examples = column_summary(_table(), 'Sex')
    assert n == 2 and examples == 'male, female'


def test_safe_obs_name():
    assert safe_obs_name('Etiology of HF') == 'etiology_of_hf'
    assert safe_obs_name('Age', existing=['age']) == 'age_2'


def test_apply_writes_chosen_columns_per_cell_with_blanks_for_unmatched():
    a = _adata()
    written = apply_metadata(a, 'sample', _table(), 'Samples', ['Sex', 'Age'])
    assert written == {'sex': 'Sex', 'age': 'Age'}
    assert a.obs['sex'].astype(str).tolist() == ['male'] * 3 + ['female'] * 3 + [''] * 2
    assert a.obs['age'].astype(str).tolist() == ['9'] * 3 + ['48'] * 3 + [''] * 2
    assert 'bmi' not in a.obs.columns                       # not chosen, not written


def test_apply_honours_rename_and_first_duplicate_row():
    a = _adata()
    t = pd.concat([_table(), pd.DataFrame({'Samples': ['D1'], 'Age': ['99'], 'Sex': ['female'],
                                           'Etiology of HF': ['x'], 'BMI': ['1']})])
    written = apply_metadata(a, 'sample', t, 'Samples', ['Age'], rename={'Age': 'donor_age'})
    assert written == {'donor_age': 'Age'}
    assert a.obs.loc['c0', 'donor_age'] == '9'


# ----------------------------------------------------------------------
# Per-cell tables (a depositor's cell annotation)
# ----------------------------------------------------------------------
def _cell_table():
    return pd.DataFrame({
        'cell': ['c0', 'c1', 'c2', 'c3', 'c4', 'c5', 'c9'],
        'genotype': ['WT', 'WT', '5xFAD', '5xFAD', 'WT', '5xFAD', 'WT'],
        'mouse': ['m1', 'm1', 'm2', 'm2', 'm3', 'm4', 'm5'],
    })


def test_match_level_tells_a_cell_table_from_a_sample_table():
    a = _adata()
    assert match_level(_cell_table(), a.obs['sample'], a.obs_names) == ('cell', 'cell')
    assert match_level(_table(), a.obs['sample'], a.obs_names) == ('Samples', 'sample')
    assert match_level(pd.DataFrame({'x': ['q']}), a.obs['sample'], a.obs_names)[0] is None


def test_a_cell_table_that_also_names_the_sample_is_per_cell():
    """GSE148405: one row per cell with its plate, and the plates are the
    imported samples. Every sample and every cell match; it is per cell."""
    a = _adata()
    t = pd.DataFrame({'cell': a.obs_names, 'plate': a.obs['sample'].to_numpy(),
                      'mouse': [f'm{i // 2}' for i in range(a.n_obs)]})
    assert match_level(t, a.obs['sample'], a.obs_names) == ('cell', 'cell')


def test_apply_by_cell_writes_each_cells_own_row():
    a = _adata()
    written = apply_metadata(a, None, _cell_table(), 'cell', ['genotype', 'mouse'], by='cell')
    assert written == {'genotype': 'genotype', 'mouse': 'mouse'}
    assert a.obs['mouse'].astype(str).tolist() == ['m1', 'm1', 'm2', 'm2', 'm3', 'm4', '', '']
    assert a.obs['genotype'].astype(str).tolist()[:3] == ['WT', 'WT', '5xFAD']


def test_r_row_names_become_a_column(tmp_path):
    path = tmp_path / 'meta.csv'
    pd.DataFrame({'genotype': ['WT', '5xFAD']}, index=['c0', 'c1']).to_csv(path)
    t = read_table(path)
    assert list(t.columns) == [ROW_NAMES, 'genotype']
    assert t[ROW_NAMES].tolist() == ['c0', 'c1']


def test_read_table_reads_an_rds_data_frame(tmp_path):
    pyreadr = pytest.importorskip('pyreadr')     # optional: RDS files only
    path = tmp_path / 'meta.rds'
    pyreadr.write_rds(str(path), _cell_table())
    t = read_table(path)
    assert list(t.columns) == ['cell', 'genotype', 'mouse']   # default row names dropped
    assert t['mouse'].tolist()[:2] == ['m1', 'm1']
