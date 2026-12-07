"""Stage 2 of ADR-014: reading what the DE steps saved to a study folder,
and saving what they did not (run records, over-representation tables,
GSEA running-enrichment curves)."""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
import pytest

from kosmic.de import saved
from tests.study_folder import make_study_folder, write_de_outputs

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture
def study(tmp_path):
    return write_de_outputs(make_study_folder(tmp_path, form='counts'))


def test_runs_are_listed_with_cell_types_and_methods(study):
    runs = saved.list_gene_de_runs(study)
    assert [(r.cell_type, r.method) for r in runs] == [
        (None, 'deseq2'),                         # the whole study first
        ('Endothelial', 'deseq2'),                # from the run records
        ('Fibroblast', 'deseq2'),
        ('Myeloid NN', 'deseq2'),                 # lower-case file name
    ]
    assert runs[0].label == 'StudyA (deseq2, original counts)'
    # Tables only: the pseudobulk files are not runs.
    assert all('_DE_' in r.path.name for r in runs)
    # The summary's de_path points to another computer; paths are found in
    # the study folder: the whole study in its counts folder, each cell
    # type in its own folder within it.
    counts = study / 'results' / 'de_analysis' / 'statistics' / 'original_counts'
    assert runs[0].path.parent == counts
    assert all(r.path.parent.parent == counts for r in runs[1:])
    assert all(r.path.is_file() for r in runs)


def test_a_run_table_reads_back(study):
    run = saved.list_gene_de_runs(study)[1]
    df = saved.read_gene_de(run)
    assert 'names' in df.columns and len(df) == 60
    run.path.write_text('not,a\ntable')
    assert saved.read_gene_de(run) is None


def test_a_run_record_round_trips_and_names_the_count_source(study):
    from kosmic.scrna.load.h5ad_meta import read_counts_adata, registered_h5ad

    h5ad = registered_h5ad(make_study_folder(study.parent, 'Other', form='log'))
    adata = read_counts_adata(h5ad, counts_layer='decontX_counts')
    record = saved.build_run_record(
        adata, method='deseq2', sample_col='sample', condition_col='condition',
        disease_label='Disease', control_label='Control', min_cells=10, min_counts=0,
        pathway_gene_sets={'Glycolysis': ['PKM', 'HK2']}, geneset_label='1 pathway',
        h5ad_path=h5ad)
    assert record['counts_source'] == 'decontX_counts'
    assert record['dataset_file'] == h5ad.name          # the name only
    run = saved.list_gene_de_runs(study)[1]
    assert saved.read_run_record(run.path)['cell_type'] == 'Endothelial'
    saved.save_run_record(run.path, {**record, 'cell_type': 'Endothelial'})
    back = saved.read_run_record(run.path)
    assert back['pathway_gene_sets'] == {'Glycolysis': ['PKM', 'HK2']}
    assert back['counts_source'] == 'decontX_counts'
    json.loads(run.record_path.read_text())             # plain JSON
    # The record's cell type is used for the run's label.
    saved.save_run_record(run.path, {**record, 'cell_type': 'Endothelial cell'})
    assert saved.list_gene_de_runs(study)[1].cell_type == 'Endothelial cell'
    # A record is not taken for a run of its own.
    assert len(saved.list_gene_de_runs(study)) == 4


def test_pathway_outputs_are_found_in_the_runs_folder(study):
    from kosmic.de.fgsea import (
        FGSEA_RESULTS_FILE, GSEA_LIBRARY_RESULTS_FILE, load_fgsea_results,
    )
    from kosmic.de.pathway_scoring import PER_DONOR_SCORES_FILE, load_per_donor_scores
    d = saved.downstream_dir(study)
    assert list(pd.read_csv(d / 'pathway_de_results.csv')['names']) == ['Glycolysis', 'OXPHOS']
    assert list(pd.read_csv(d / 'parent_pathway_de_results.csv')['names']) == ['Glycolysis']
    assert load_per_donor_scores(d / PER_DONOR_SCORES_FILE)['names'] == ['Glycolysis', 'OXPHOS']
    assert not (d / f'parent_{PER_DONOR_SCORES_FILE}').exists()
    assert list(load_fgsea_results(d / FGSEA_RESULTS_FILE)['names']) == ['HALLMARK_A', 'HALLMARK_B']
    assert list(load_fgsea_results(d / GSEA_LIBRARY_RESULTS_FILE)['nes']) == [1.8, -1.2]


def test_gsea_details_round_trip(study):
    from kosmic.de.fgsea import GSEA_LIBRARY_RESULTS_FILE
    path = saved.downstream_dir(study) / GSEA_LIBRARY_RESULTS_FILE
    assert saved.read_gsea_details(path) == (None, '')  # a run saved before
    details = {'HALLMARK_A': {'RES': np.linspace(0, 0.5, 60), 'hits': [3, 7, 40],
                              'es': 0.5, 'nes': 1.8},
               'odd name / with, punctuation': {'RES': np.zeros(60), 'hits': [],
                                                'es': -0.1, 'nes': -0.4}}
    saved.save_gsea_details(path, details, 'MSigDB Hallmark')
    back, library = saved.read_gsea_details(path)
    assert library == 'MSigDB Hallmark'
    assert list(back) == list(details)
    for term, d in details.items():
        np.testing.assert_array_equal(back[term]['RES'], d['RES'])
        assert back[term]['hits'] == d['hits']
        assert back[term]['es'] == d['es'] and back[term]['nes'] == d['nes']


def test_batch_de_saves_a_record_beside_each_table(tmp_path):
    from kosmic.de import batch as B
    from tests.test_de_batch import _adata

    record = {'counts_source': 'raw', 'geneset_label': 'x', 'pathway_gene_sets': {}}
    runs = B.run_de_by_cell_type(
        _adata(), 'cell_type', 'donor', 'condition', tmp_path / 'GSE1', 'GSE1',
        de_method='deseq2', min_cells=10, detection_min_pct=0.0, run_record=record)
    for r in runs:
        rec = saved.read_run_record(r.de_path)
        assert rec['cell_type'] == r.cell_type
        assert rec['cell_type_column'] == 'cell_type'
        assert rec['method'] == 'deseq2' and rec['counts_source'] == 'raw'
    listed = saved.list_gene_de_runs(tmp_path / 'GSE1')
    assert {r.cell_type for r in listed} == {r.cell_type for r in runs}


def test_a_run_record_keeps_the_gene_filters_and_fdr_scope_only_when_given():
    filters = {'filter_min_count': 10, 'exclude_gene_groups': ('mitochondrial',)}
    record = saved.build_run_record(
        None, method='deseq2', sample_col='sample', condition_col='condition',
        disease_label='D', control_label='C', filters=filters, fdr_scope='genome')
    assert record['filters'] == {'filter_min_count': 10,
                                 'exclude_gene_groups': ['mitochondrial']}
    assert record['fdr_scope'] == 'genome'
    json.dumps(record)
    old = saved.build_run_record(None, method='deseq2', sample_col='sample',
                                 condition_col='condition', disease_label='D',
                                 control_label='C')
    assert 'filters' not in old and 'fdr_scope' not in old   # "not recorded", not a value


def test_the_whole_study_export_saves_a_record(app, tmp_path):
    from kosmic.gui.de_analysis.workers import MetaExportWorker
    from tests.study_folder import de_table

    w = MetaExportWorker(None, 'sample', 'condition', 10, 'deseq2',
                         de_table(['A', 'B']), tmp_path / 'S', 'S',
                         run_record={'counts_source': 'raw', 'cell_type': None})
    w._run()                         # the pseudobulk step fails without data; reported
    (run,) = saved.list_gene_de_runs(tmp_path / 'S')
    assert run.method == 'deseq2' and run.cell_type is None
    assert saved.read_run_record(run.path)['method'] == 'deseq2'


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _enrichment_page(study):
    from kosmic.gui.de_analysis.pages.enrichment_page import EnrichmentPage
    from kosmic.gui.meta_analysis.pages.enrichment_step import _MetaEnrichmentContext

    ws = _MetaEnrichmentContext()
    ws.set_meta_results(pd.DataFrame({'names': ['PKM', 'HK2'], 'logfoldchanges': [1.0, -1.0],
                                      'fdr': [0.01, 0.2], 'pvals_pooled': [0.001, 0.1]}))
    ws.project_dir = study
    return EnrichmentPage(ws), ws


def test_the_enrichment_page_saves_gsea_curves(app, study):
    from kosmic.de.fgsea import GSEA_LIBRARY_RESULTS_FILE
    page, ws = _enrichment_page(study)
    ws.run_folder = lambda: saved.downstream_dir(study, 'raw')   # as the app names it
    ws.gsea_library_name = 'MSigDB Hallmark'
    ws.gsea_library_details = {'HALLMARK_A': {'RES': np.linspace(0, 1, 5), 'hits': [1],
                                              'es': 0.9, 'nes': 2.0}}
    page._show_gsea_results(pd.DataFrame({
        'names': ['HALLMARK_A'], 'nes': [2.0], 'es': [0.9], 'pvals': [0.001],
        'pvals_adj': [0.01], 'leading_edge': ['PKM']}))
    details, library = saved.read_gsea_details(
        saved.downstream_dir(study, 'raw') / GSEA_LIBRARY_RESULTS_FILE)
    assert library == 'MSigDB Hallmark' and list(details) == ['HALLMARK_A']
