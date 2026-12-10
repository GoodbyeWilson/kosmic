"""Stage 5b of ADR-014: the Meta figures draw a meta-analysis run saved in
the project folder when the Meta-Analysis workspace holds none, and a
copied project (without raw_data/) exports every figure.
"""
from __future__ import annotations

import json
import os
import shutil
import time

import numpy as np
import pandas as pd
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

from kosmic.de import saved as de_saved  # noqa: E402
from kosmic.meta_analysis import saved  # noqa: E402
from kosmic.meta_analysis.io import discover_de_results  # noqa: E402
from kosmic.paths import meta_output_dir  # noqa: E402
from tests.study_folder import (  # noqa: E402
    complete_de_outputs, make_study_folder, write_de_outputs,
)

STUDIES = ('StudyA', 'StudyB', 'StudyC')
SELECTION = 'original_counts/Endothelial'   # <counts>/<cell type> (ADR-015)


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _pooled(genes, *, seed=0):
    """A pooled table with the columns a gene-level run saves."""
    rng = np.random.default_rng(seed)
    lfc = rng.normal(size=len(genes))
    se = rng.random(len(genes)) * 0.2 + 0.1
    p = rng.random(len(genes)) ** 4
    return pd.DataFrame({
        'names': genes, 'logfoldchanges': lfc, 'se': se,
        'ci_lower': lfc - 1.96 * se, 'ci_upper': lfc + 1.96 * se,
        'pvals_pooled': p, 'pvals_reml': p, 'fdr': np.minimum(p * 3, 1.0),
        'fdr_reml': np.minimum(p * 3, 1.0), 'tau_squared': 0.02,
        'heterogeneity_i2': 0.3, 'n_studies': 3, 'pooling_method': 'consensus',
        'n_up': rng.integers(0, 4, len(genes)), 'n_down': 0})


def _write_run(folder, stem, table, params):
    folder.mkdir(parents=True, exist_ok=True)
    table.to_csv(folder / f'{stem}.csv', index=False)
    (folder / f'{stem}.json').write_text(json.dumps({'parameters': params}), encoding='utf-8')


def make_project(root, *, gsea_details=True):
    """Three studies with DE outputs and the meta-analysis runs a session
    saves: two gene-level runs of one selection, the
    Enrichment step's library GSEA, and an older run of 'mixed'."""
    project = root / 'Project'
    for name in STUDIES:
        complete_de_outputs(write_de_outputs(make_study_folder(project, name=name)))
    found = discover_de_results(project)
    gene_names = [f'{s}_Endothelial' for s in STUDIES]
    genes = list(pd.read_csv(found[0]['path'])['names'])
    sel = meta_output_dir(project, SELECTION)
    _write_run(meta_output_dir(project, 'original_counts/mixed'), 'consensus_reml_analytical',
               _pooled(genes, seed=5), {'de_method': 'analytical', 'study_names': gene_names})
    time.sleep(0.02)
    _write_run(sel, 'consensus_reml_cc', _pooled(genes, seed=2),
               {'de_method': 'deseq2_vec', 'study_names': gene_names})
    time.sleep(0.02)
    # A run records its permutation engine as 'de_method' ('analytical' here),
    # not the studies' DE method: the studies' tables are still found.
    _write_run(sel, 'consensus_reml_stouffer_vote_count_analytical', _pooled(genes),
               {'de_method': 'analytical', 'study_names': gene_names})
    # The Enrichment step's GSEA of the newest run, named after the run it ranked.
    gsea = sel / 'consensus_reml_stouffer_vote_count_analytical_gsea_Hallmark.csv'
    pd.DataFrame({'names': ['HALLMARK_A', 'HALLMARK_B'], 'nes': [1.8, -1.2], 'es': [0.5, -0.3],
                  'pvals': [0.001, 0.04], 'pvals_adj': [0.01, 0.2],
                  'leading_edge': ['VWF;PECAM1', 'LYZ']}).to_csv(gsea, index=False)
    if gsea_details:
        de_saved.save_gsea_details(gsea, {
            t: {'es': e, 'nes': n, 'RES': np.linspace(0, e, 50).tolist(), 'hits': [3, 10, 20]}
            for t, e, n in (('HALLMARK_A', 0.5, 1.8), ('HALLMARK_B', -0.3, -1.2))}, 'Hallmark')
    return project


@pytest.fixture
def project(tmp_path):
    return make_project(tmp_path)


# -- Listing and reading runs ----------------------------------------------------------

def test_runs_are_listed_by_selection_newest_first(project):
    runs = saved.list_meta_runs(project)
    assert [(r.selection, r.gene_path.name) for r in runs] == [
        (SELECTION, 'consensus_reml_stouffer_vote_count_analytical.csv'),
        (SELECTION, 'consensus_reml_cc.csv'),
        ('original_counts/mixed', 'consensus_reml_analytical.csv')]
    assert runs[0].label == 'Endothelial, original counts: reml + stouffer + vote count (analytical)'
    assert runs[1].label == 'Endothelial, original counts: reml (calibrated)'


def test_a_saved_run_gives_the_figure_inputs_keys(project, app):
    from kosmic.gui.meta_analysis.workspace import MetaAnalysisWorkspace
    run = saved.list_meta_runs(project)[0]
    inputs = saved.figure_inputs(run)
    held = MetaAnalysisWorkspace().figure_inputs()
    assert set(held) <= set(inputs)
    pd.testing.assert_frame_equal(inputs['gene_results'], pd.read_csv(run.gene_path))
    assert inputs['selection'] == SELECTION and inputs['project_folder'] == str(project)
    assert [n for n, _ in inputs['gene_studies']] == [f'{s}_Endothelial' for s in STUDIES]
    assert inputs['missing_gene_studies'] == []
    assert 'pathway_results' not in inputs and 'pathway_studies' not in inputs
    assert inputs['gsea_library_name'] == 'Hallmark'
    assert set(inputs['gsea_library_details']) == {'HALLMARK_A', 'HALLMARK_B'}
    assert inputs['enrichment_ranking'] is inputs['gene_results']


def test_availability_reads_no_table(project, monkeypatch):
    reads = []
    monkeypatch.setattr(pd, 'read_csv', lambda *a, **k: reads.append(a))
    inputs = saved.figure_inputs(saved.list_meta_runs(project)[0])
    assert all(inputs.available(k) for k in (
        'gene_results', 'gene_studies',
        'gsea_library_results', 'gsea_library_details'))
    assert inputs['missing_gene_studies'] == []       # from the file listing
    assert reads == []


def test_study_tables_are_the_meta_workspaces(project, app):
    """The forest plot reads the same numbers from a saved run as from the
    workspace: both load through load_study_de."""
    from kosmic.gui.meta_analysis.workspace import MetaAnalysisWorkspace
    ws = MetaAnalysisWorkspace()
    ws._project_folder = str(project)       # not set_project_directory_external: no QSettings
    ws._rescan_project()
    held = {d['name']: d['df'] for d in ws._all_gene_datasets}
    names = [f'{s}_Endothelial' for s in STUDIES]
    tables, missing = saved.study_tables(project, names, de_method='deseq2')
    assert missing == []
    for name, df in tables:
        pd.testing.assert_frame_equal(df, held[name])


def test_a_study_without_a_table_is_reported(project):
    shutil.rmtree(project / 'StudyB' / 'results')
    tables, missing = saved.study_tables(
        project, [f'{s}_Endothelial' for s in STUDIES], de_method='deseq2')
    assert missing == ['StudyB_Endothelial'] and len(tables) == 2


# -- Figure Export -----------------------------------------------------------------

def _workspace(app, project, study='StudyA'):
    from kosmic.gui.figure_export.workspace import FigureExportWorkspace
    ws = FigureExportWorkspace()
    ws.set_project(project)
    ws.set_study(project / study)
    ws.source.scrna_adata()
    ws.source.wait()
    app.processEvents()
    return ws


def _draw(app, page):
    from kosmic.gui.figure_export.pages._base import wait_for_renders
    if hasattr(page._controls, 'populate_items'):
        df = page._results()
        page._controls.populate_items(list(df.sort_values('fdr')['names'].astype(str)))
    page.on_activated()
    wait_for_renders()
    app.processEvents()
    return page._preview._pixmap is not None


def test_every_meta_figure_draws_a_saved_run(app, project):
    ws = _workspace(app, project)
    assert ws.meta_ws is None
    ws.show_section('meta')
    for section, _group, page in ws._entries:
        if section != 'meta':
            continue
        assert ws._available(page), (page.TITLE, page.unavailable_reason())
        assert _draw(app, page), (page.TITLE, page._status_lbl.text())
    # The enrichment figures are listed there too, drawing the saved run.
    from kosmic.gui.figure_export.pages.library_gsea_mountain import LibraryGseaMountainPage
    assert any(isinstance(p, LibraryGseaMountainPage)
               for section, _g, p in ws._entries if section == 'meta')


def test_the_run_picker_chooses_the_meta_run(app, project):
    from kosmic.gui.figure_export.pages.meta_figures import MetaVolcanoPage
    ws = _workspace(app, project)
    ws.show_section('meta')
    runs = saved.list_meta_runs(project)
    cell_types, analyses = ws._run_combo, ws._analysis_combo
    # Two lists: the cell type (each selection with a saved run), then that
    # cell type's analyses (methods and calibration), newest first.
    assert [cell_types.itemText(i) for i in range(cell_types.count())] == [
        'Endothelial, original counts', 'mixed, original counts']
    assert not ws._run_row.isHidden() and not ws._analysis_row.isHidden()
    first = runs[0]
    assert cell_types.currentText() == first.cell_type_label
    assert [analyses.itemText(i) for i in range(analyses.count())] == [
        r.analysis_label for r in runs if r.selection == first.selection]
    page = next(p for p in ws._pages if isinstance(p, MetaVolcanoPage))
    pd.testing.assert_frame_equal(page._results(), pd.read_csv(first.gene_path))

    # Another analysis of the same cell type.
    other = next(r for r in runs if r.selection == first.selection and r != first)
    before = ws.data_version()
    analyses.setCurrentIndex(analyses.findText(other.analysis_label))
    assert ws.data_version() > before
    pd.testing.assert_frame_equal(page._results(), pd.read_csv(other.gene_path))

    # Another cell type: its run, the analysis list refilled.
    mixed = next(r for r in runs if r.selection == 'original_counts/mixed')
    cell_types.setCurrentIndex(cell_types.findText(mixed.cell_type_label))
    pd.testing.assert_frame_equal(page._results(), pd.read_csv(mixed.gene_path))
    assert [analyses.itemText(i) for i in range(analyses.count())] == [mixed.analysis_label]
    assert page._default_export_dir() == meta_output_dir(project, 'original_counts/mixed')


def test_the_meta_workspaces_run_comes_first(app, project):
    from types import SimpleNamespace
    held = {'gene_results': _pooled(['A', 'B']),
            'pathway_results': None, 'gene_studies': [], 'pathway_studies': [],
            'selection': 'x', 'project_folder': str(project)}
    ws = _workspace(app, project)
    ws.set_meta_workspace(SimpleNamespace(figure_inputs=lambda: held))
    ws.show_section('meta')
    assert ws._run_combo.itemText(0) == 'Run in the Meta-Analysis workspace'
    assert ws.meta_inputs() is held
    ws._run_combo.setCurrentIndex(1)
    assert ws.meta_inputs() is not held


def test_direction_agreement_uses_any_run_of_a_cell_type(project):
    """Direction agreement does not depend on the pooling method: a cell
    type without the chosen analysis is drawn from its newest run that
    pooled the same number of studies; vote levels need the same analysis."""
    chosen = next(r for r in saved.list_meta_runs(project)
                  if r.gene_path.name == 'consensus_reml_cc.csv')
    names = [f'{s}_Endothelial' for s in STUDIES]
    genes = list(pd.read_csv(chosen.gene_path)['names'])
    _write_run(meta_output_dir(project, 'original_counts/Fibroblast'),
               'consensus_sumrank_analytical', _pooled(genes),
               {'de_method': 'analytical', 'study_names': names})
    _write_run(meta_output_dir(project, 'original_counts/Pericyte'),
               'consensus_sumrank_analytical', _pooled(genes),
               {'de_method': 'analytical', 'study_names': names[:2]})
    same = saved.runs_by_cell_type(chosen)
    assert [(r.selection, r.gene_path.name) for r in same] == [
        (SELECTION, 'consensus_reml_cc.csv')]
    found = {r.selection: r.gene_path.name
             for r in saved.runs_by_cell_type(chosen, same_analysis=False)}
    # Endothelial keeps the analysis chosen although a newer run exists;
    # Pericyte pooled two studies, not three.
    assert found == {SELECTION: 'consensus_reml_cc.csv',
                     'original_counts/Fibroblast': 'consensus_sumrank_analytical.csv'}


def test_study_agreement_draws_every_cell_type(app, project, tmp_path):
    """Every cell type: the saved runs like the one shown, one per cell type
    (the mixed selection left out): Study Agreement and Direction Agreement."""
    from kosmic.gui.figure_export.pages.meta_figures import (
        DirectionAgreementByCellTypePage, VoteLevelsByCellTypePage, VoteLevelsPage,
    )
    from kosmic.meta_analysis.saved import DIRECTION, VOTES
    run = saved.list_meta_runs(project)[0]
    assert [r.selection for r in saved.runs_by_cell_type(run)] == [SELECTION]
    assert saved.nuclei_analysed(run) is None or saved.nuclei_analysed(run) > 0
    ws = _workspace(app, project)
    ws.show_section('meta')
    one = next(p for p in ws._pages if type(p) is VoteLevelsPage)
    pages = {VOTES: next(p for p in ws._pages if type(p) is VoteLevelsByCellTypePage),
             DIRECTION: next(p for p in ws._pages
                             if isinstance(p, DirectionAgreementByCellTypePage))}
    assert one._default_export_dir() == meta_output_dir(project, SELECTION)
    for view, page in pages.items():
        assert page.dependencies_met(), page.unavailable_reason()
        fig = page._make_render_func()()
        assert fig is not None
        plt.close(fig)
        csv, *book = page._export_companions(tmp_path / f'{view}.png')
        if view == VOTES:
            # A workbook beside the CSV: Vote levels, then a sheet for each
            # 'Significant by' option holding only its own numbers, its
            # percentages formulas over the Vote levels counts.
            import openpyxl
            wb = openpyxl.load_workbook(book[0])
            assert wb.sheetnames == ['Vote levels', 'REML']
            ws = wb['REML']
            levels = ('0/3', '1/3', '2/3', '3/3', 'conflict')
            assert [c.value for c in ws[1]] == ['cell_type', 'REML n', 'REML % of genes'] + [
                h for lv in levels for h in (f'{lv} n', f'% of {lv}')]
            master = [c.value for c in wb['Vote levels'][1]]
            column = {h: openpyxl.utils.get_column_letter(i)
                      for i, h in enumerate(master, start=1)}
            assert ws['A2'].value == 'Endothelial'
            assert ws['C2'].value == (f"=IF('Vote levels'!{column['genes']}2=0,\"\","
                                      f"ROUND(B2/'Vote levels'!{column['genes']}2*100,2))")
            assert ws['E2'].value == (f"=IF('Vote levels'!{column['0/3 n']}2=0,\"\","
                                      f"ROUND(D2/'Vote levels'!{column['0/3 n']}2*100,2))")
        else:
            assert not book
        table = pd.read_csv(csv, index_col='cell_type')
        assert list(table.index) == ['Endothelial'] and table.loc['Endothelial', 'significant'] >= 0
        assert page._default_export_basename().endswith('_by_cell_type')
        # Every cell type: saved beside the cell types' folders, not in the one chosen.
        assert page._default_export_dir() == (meta_output_dir(project, 'original_counts')
                                                / 'All_Cell_Types')
        row = table.loc['Endothelial']
        shares = [c for c in table.columns if c.endswith('% of significant')]
        if view == VOTES:
            # Every level from 0/k, then conflict, as a count and a percentage:
            # the counts add up to the run's genes.
            assert list(table.columns) == [
                'genes', 'significant', 'significant % of genes', '0/3 n', '0/3 % of genes'] + [
                f'{lv}{c}' for lv in ('1/3', '2/3', '3/3', 'conflict')
                for c in (' n', ' % of genes', ' % of significant')]
            counts = [c for c in table.columns if c.endswith(' n')]
            assert row[counts].sum() == row['genes']
            assert row['genes'] - row['0/3 n'] == row['significant']
            of_genes = [c for c in table.columns
                        if c.endswith(' % of genes') and c != 'significant % of genes']
            assert row[of_genes].sum() == pytest.approx(100, abs=0.05)
        else:
            # The genes significant in one study only, by the other studies
            # sharing the direction, and those left out for want of a fold
            # change in every study.
            assert list(table.columns) == ['genes', 'significant', 'not in every study'] + [
                f'{lv}{c}' for lv in ('0/2', '1/2', '2/2')
                for c in (' n', ' % of significant')]
            assert row[[c for c in table.columns if c.endswith(' n')]].sum() == row['significant']
        if row['significant']:
            assert row[shares].sum() == pytest.approx(100, abs=0.05)


def test_a_missing_study_greys_only_the_figures_drawn_from_every_study(app, project):
    from kosmic.gui.figure_export.pages.meta_figures import (
        LeaveOneOutPage, MetaVolcanoPage, ReplicatedGenesPage, StudyDECountsPage,
        StudyForestPage,
    )
    shutil.rmtree(project / 'StudyB' / 'results' / 'de_analysis' / 'statistics')
    ws = _workspace(app, project)
    pages = {type(p): p for p in ws._pages}
    assert ws._available(pages[MetaVolcanoPage])
    # DE Genes by Study counts the studies whose tables are there.
    assert ws._available(pages[StudyDECountsPage])
    for cls in (StudyForestPage, LeaveOneOutPage, ReplicatedGenesPage):
        assert not ws._available(pages[cls])
        assert 'StudyB_Endothelial' in pages[cls].unavailable_reason()


def test_gsea_curves_saved_before_they_were_kept_grey_the_mountain(app, tmp_path):
    project = make_project(tmp_path, gsea_details=False)
    inputs = saved.figure_inputs(saved.list_meta_runs(project)[0])
    assert inputs.available('gsea_library_results')
    assert not inputs.available('gsea_library_details')
    assert inputs['gsea_library_details'] is None and inputs['gsea_library_name'] == 'Hallmark'


def test_a_new_study_redraws_although_an_id_is_reused(app, project):
    """Previews are cached against data_version: a study change bumps it,
    so a preview of the last study is not reused when a new object happens
    to get the old one's id."""
    from kosmic.gui.figure_export.pages.umap import UMAPPage
    ws = _workspace(app, project)
    page = next(p for p in ws._pages if isinstance(p, UMAPPage))
    assert _draw(app, page)
    version = ws.data_version()
    assert page._cached_data_version == version
    ws.set_study(project / 'StudyB')
    assert ws.data_version() > version and page._cached_pixmap is None
    ws.source.wait()


def test_a_study_folder_renamed_while_shown_greys_its_figures(app, project):
    ws = _workspace(app, project)
    (project / 'StudyA').rename(project / 'StudyA_old')
    for section, _group, page in ws._entries:
        if section in ('meta', 'compare'):     # project figures, not a study's
            continue
        assert not ws._available(page), page.TITLE
        assert page.unavailable_reason() == (
            f"The study folder {project / 'StudyA'} cannot be found."), page.TITLE


def test_a_copied_project_without_raw_data_exports_every_figure(app, project, tmp_path):
    """Lab workstation to laptop: the project folder is copied without
    raw_data/, and every figure is available from the copy and exports into
    the copy's folders."""
    from unittest import mock
    from PyQt6.QtWidgets import QFileDialog
    copy = tmp_path / 'Laptop' / 'Project'
    shutil.copytree(project, copy, ignore=shutil.ignore_patterns('raw_data'))
    shutil.rmtree(project)                       # nothing may come from the original
    assert not any(p.name == 'raw_data' for p in copy.rglob('*'))
    ws = _workspace(app, copy)
    for section in ('scrna', 'de', 'meta'):
        ws.show_section(section)
        for sec, _group, page in ws._entries:
            if sec != section:
                continue
            assert ws._available(page), (page.TITLE, page.unavailable_reason())
            assert _draw(app, page), (page.TITLE, page._status_lbl.text())
            target = page._default_export_dir() / f'{page._default_export_basename()}.png'
            with mock.patch.object(QFileDialog, 'getSaveFileName', return_value=(str(target), '')):
                page._export_current()
            assert page._status_lbl.text().startswith('Exported'), (page.TITLE,
                                                                   page._status_lbl.text())
            assert target.is_file() and copy in target.parents


def test_agreement_by_cell_type_counts_the_genes_methods_call(project):
    """Per level, the genes every chosen method calls; a run without one of
    the methods is left out."""
    from kosmic.meta_analysis.saved import VOTES, agreement_by_cell_type, agreement_counts_and_percent
    runs = saved.runs_by_cell_type(saved.list_meta_runs(project)[0])
    table = agreement_by_cell_type(runs, VOTES, 3, significant_by=['reml'])
    row = table.loc['Endothelial']
    levels = ['0/3', '1/3', '2/3', '3/3', 'conflict']
    assert row['by method'] == sum(row[f'{lv} by method'] for lv in levels)
    assert all(row[f'{lv} by method'] <= row[lv] for lv in levels)
    out = agreement_counts_and_percent(table, VOTES, 'REML')
    assert {'REML n', 'REML % of genes', '3/3 REML n', '3/3 REML % of REML',
            '3/3 REML % of level'} <= set(out.columns)
    of_method = [f'{lv} REML % of REML' for lv in levels]
    if row['by method']:
        assert out.loc['Endothelial', of_method].sum() == pytest.approx(100, abs=0.05)

    # With a method chosen, each bar is the method's genes, by level.
    from kosmic.visualisation.meta.vote_levels import create_agreement_by_cell_type_plot
    fig = create_agreement_by_cell_type_plot(table, VOTES, note='REML', by_method=True)
    ax = fig.axes[0]
    widths = sum(p.get_width() for p in ax.patches)
    assert widths == pytest.approx(100 if row['by method'] else 0, abs=0.01)
    plt.close(fig)

    missing = agreement_by_cell_type(runs, VOTES, 3, significant_by=['reml', 'sumrank'])
    assert missing.empty and missing.attrs['left_out'] == ['Endothelial']
