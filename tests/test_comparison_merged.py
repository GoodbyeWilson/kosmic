"""Merged pseudobulk: finding the atlas's saved run, and saying where to make one
(ADR-017 §3, §9)."""
import json

import pandas as pd
import pytest

anndata = pytest.importorskip("anndata")

from kosmic.comparison.design import Design  # noqa: E402
from kosmic.comparison.merged import (  # noqa: E402
    fdr_scope_note, find_saved_merged, where_to_fit,
)

CT = 'Ventricular Cardiomyocyte'


def _design(**kw):
    base = dict(covariates=['sex'], mapping={'sex_inferred': 'sex'}, sample_column='sample',
                cell_type_column='cell_type', cell_type=CT, counts='original_counts',
                min_cells=5, min_counts=0)
    return Design(**{**base, **kw})


def _save_run(project, counts, covariates, method='deseq2'):
    folder = project / '_master/results/de_analysis/statistics' / counts / 'Ventricular_Cardiomyocyte'
    folder.mkdir(parents=True)
    path = folder / f'_master_Ventricular_Cardiomyocyte_DE_{method}.csv'
    pd.DataFrame({'names': ['A'], 'logfoldchanges': [1.0], 'pvals': [0.01],
                  'pvals_adj': [0.02], 'se': [0.3]}).to_csv(path, index=False)
    path.with_suffix('.json').write_text(json.dumps({
        'cell_type': CT, 'covariates': covariates, 'sample_column': 'sample',
        'min_cells': 5, 'min_counts': 0, 'counts_source': 'raw'}), encoding='utf-8')
    return path


def test_a_matching_saved_run_is_found(tmp_path):
    _save_run(tmp_path, 'original_counts', ['sex', 'study'])
    saved = find_saved_merged(tmp_path, _design())
    assert saved is not None and saved.matches
    assert saved.read()['names'].tolist() == ['A']


def test_a_saved_run_without_study_is_found_but_does_not_match(tmp_path):
    _save_run(tmp_path, 'original_counts', ['sex'])
    saved = find_saved_merged(tmp_path, _design())
    assert saved is not None and not saved.matches
    assert any('study' in d for d in saved.differences)


def test_a_run_on_other_counts_is_not_the_selections(tmp_path):
    _save_run(tmp_path, 'decontX_counts', ['sex', 'study'])
    assert find_saved_merged(tmp_path, _design()) is None


def test_no_atlas_folder_means_no_saved_run(tmp_path):
    assert find_saved_merged(tmp_path, _design()) is None


def test_where_to_fit_names_the_screen_and_the_design():
    text = where_to_fit(_design())
    assert 'Gene DE on the atlas (_master)' in text and 'Run per cell type' in text
    assert CT in text and 'original counts' in text and '~sex + study + condition' in text
    assert 'only the genes its meta-analysis tested' in text


def test_a_merged_fdr_over_the_meta_analysis_genes_needs_no_note():
    assert fdr_scope_note({'fdr_scope': 'meta_genes'}) == ''
    assert fdr_scope_note({'fdr_scope': 'gene_sets_and_meta_genes'}) == ''
    assert 'every gene' in fdr_scope_note({'fdr_scope': 'genome'})
    assert 'every gene' in fdr_scope_note({})
