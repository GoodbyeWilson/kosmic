"""Running a comparison end to end, and the Methods Comparison page (ADR-021:
the saved results are read, and nothing is fitted, pooled or corrected)."""
import json
import os

import numpy as np
import pandas as pd
import pytest

anndata = pytest.importorskip("anndata")
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from kosmic.comparison.run import (  # noqa: E402
    available_selections, run_every_cell_type,
)

CT, SLUG = 'Ventricular Cardiomyocyte', 'Ventricular_Cardiomyocyte'
STUDIES = ('S1', 'S2', 'S3')


def _obs(study):
    rows = []
    for role in ('disease', 'control'):
        for i in range(3):
            rows += [(f'{study}_{role}{i}', role, ('female', 'male')[i % 2], CT)] * 20
    return pd.DataFrame(rows, columns=['sample', '_role', 'sex_inferred', 'cell_type'])


def _de_table(seed, n=60):
    rng = np.random.default_rng(seed)
    lfc = rng.normal(0, 0.05, n)
    lfc[:5] += 2.0
    p = np.clip(np.exp(-np.abs(lfc) * 8), 1e-12, 1)
    return pd.DataFrame({'names': [f'G{i}' for i in range(n)], 'logfoldchanges': lfc,
                         'se': 0.2, 'pvals': p, 'pvals_adj': np.minimum(p * 10, 1),
                         'pct_disease': 0.6, 'pct_control': 0.6,
                         'disease_samples': 2, 'control_samples': 2})


@pytest.fixture
def project(tmp_path):
    rng = np.random.default_rng(0)
    atlas_obs = []
    for k, study in enumerate(STUDIES):
        obs = _obs(study)
        proc = tmp_path / study / 'processed_data'
        proc.mkdir(parents=True)
        a = anndata.AnnData(X=np.zeros((len(obs), 2), np.float32),
                            obs=obs.set_axis([f'c{i}' for i in range(len(obs))]))
        a.uns['sex_column'] = 'sex_inferred'
        a.write_h5ad(proc / f'{study}.h5ad')
        run = tmp_path / study / 'results/de_analysis/statistics/original_counts' / SLUG
        run.mkdir(parents=True)
        path = run / f'{study}_{SLUG}_DE_deseq2.csv'
        _de_table(k).to_csv(path, index=False)
        path.with_suffix('.json').write_text(json.dumps({
            'method': 'deseq2', 'cell_type': CT, 'cell_type_column': 'cell_type_atlas',
            'sample_column': 'sample', 'condition_column': '_role', 'counts_source': 'raw',
            'min_cells': 5, 'min_counts': 0, 'covariates': ['sex_inferred'],
            'dataset_file': f'{study}.h5ad'}), encoding='utf-8')
        atlas_obs.append(obs.rename(columns={'sex_inferred': 'sex'}).assign(study=study))
    obs = pd.concat(atlas_obs, ignore_index=True)
    obs.index = [f'm{i}' for i in range(len(obs))]
    X = rng.poisson(8, size=(len(obs), 60)).astype(np.float32)
    X[obs['_role'].values == 'disease', :5] *= 4
    master = tmp_path / '_master/processed_data'
    master.mkdir(parents=True)
    anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=[f'G{i}' for i in range(60)])
                    ).write_h5ad(master / 'master.h5ad')
    return tmp_path


MA_PARAMS = {'min_studies': 3, 'independent_filter': {'active': False}}


def save_merged(project, covariates=('sex', 'study'), fdr_scope='meta_genes'):
    """A merged run on the atlas as Gene DE saves it."""
    folder = project / '_master/results/de_analysis/statistics/original_counts' / SLUG
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f'_master_{SLUG}_DE_deseq2.csv'
    t = _de_table(9)
    t['statistic'] = t['logfoldchanges'] / 0.2
    t.to_csv(path, index=False)
    path.with_suffix('.json').write_text(json.dumps({
        'method': 'deseq2', 'cell_type': CT, 'sample_column': 'sample',
        'covariates': list(covariates), 'design': '~' + ' + '.join(covariates) + ' + condition',
        'min_cells': 5, 'min_counts': 0, 'counts_source': 'raw', 'fdr_scope': fdr_scope}),
        encoding='utf-8')
    return path


def save_ma(project, *keys):
    """Single-method meta-analysis runs as Gene Meta-Analysis saves them."""
    from kosmic.meta_analysis.direction import annotate_direction
    from kosmic.meta_analysis.pooling_dispatch import RULE_METHODS, get_analytical_pool_fn
    from kosmic.numerical import bh_fdr
    from kosmic.paths import meta_output_dir
    (sel,) = available_selections(project)
    folder = meta_output_dir(project, sel.path)
    folder.mkdir(parents=True, exist_ok=True)
    tables = [_de_table(k) for k in range(len(STUDIES))]
    for key in keys:
        df = annotate_direction(get_analytical_pool_fn(key, 3)(tables, min_studies=3), tables)
        if key not in RULE_METHODS:
            df[f'fdr_{key}'] = bh_fdr(df['pvals_pooled'].values)
        path = folder / f'consensus_{key}_analytical.csv'
        df.to_csv(path, index=False)
        path.with_suffix('.json').write_text(json.dumps({'parameters': {
            'method_keys': [key], 'study_names': list(sel.names), **MA_PARAMS}}),
            encoding='utf-8')


ALL_KEYS = ('reml', 'sumrank', 'stouffer', 'vote_count')


@pytest.fixture
def saved(project):
    """The project with every method's saved result."""
    save_merged(project)
    save_ma(project, *ALL_KEYS)
    return project


def _nothing_computed(monkeypatch):
    import kosmic.de.batch
    import kosmic.meta_analysis.pooling_dispatch
    import kosmic.numerical
    fail = lambda *a, **k: pytest.fail('the comparison computed a result')  # noqa: E731
    monkeypatch.setattr(kosmic.numerical, 'bh_fdr', fail)
    monkeypatch.setattr(kosmic.meta_analysis.pooling_dispatch, 'get_analytical_pool_fn', fail)
    monkeypatch.setattr(kosmic.de.batch, 'run_de_by_cell_type', fail)


def test_selections_are_cell_types_run_in_two_or_more_studies(project):
    (sel,) = available_selections(project)
    assert sel.cell_type == CT and sel.counts == 'original_counts'
    assert sel.path == f'original_counts/{SLUG}' and sel.studies == list(STUDIES)
    assert sel.names[0] == f'S1_{SLUG}'
    assert sel.restricted(['S1', 'S3']).studies == ['S1', 'S3']


def _run_one(project):
    """Compare every cell type on the counts (here the one) and return
    that cell type's folder."""
    from kosmic.comparison.saving import cell_type_folder
    run_every_cell_type(project, 'original_counts')
    return cell_type_folder(project, 'original_counts', SLUG)


def test_saved_results_are_read_and_nothing_is_computed(saved, monkeypatch):
    from kosmic.comparison.saving import load_tables
    _nothing_computed(monkeypatch)
    t = load_tables(_run_one(saved))
    assert t.methods == ['pb_merged', 'ma_reml', 'ma_stouffer', 'ma_sumrank', 'ma_vote']
    assert t.params['missing'] == []
    # Each call uses the FDR the method saved.
    reml = pd.read_csv(saved / 'meta_analysis/original_counts' / SLUG
                       / 'consensus_reml_analytical.csv').set_index('names')
    assert t.calls.loc['G0', 'ma_reml padj'] == pytest.approx(reml.at['G0', 'fdr_reml'])
    assert {f'G{i}' for i in range(5)} <= t.sets['ma_reml']
    assert t.method_groups is not None and len(t.method_groups) > 0


def test_methods_without_a_saved_result_are_left_out(project):
    from kosmic.comparison.saving import load_tables
    save_merged(project, fdr_scope='genome')
    save_ma(project, 'reml', 'stouffer')
    t = load_tables(_run_one(project))
    assert t.methods == ['ma_reml', 'ma_stouffer']
    (miss,) = t.params['missing']
    assert miss['method'] == 'Merged pseudobulk' and 'meta-analysis genes' in miss['reason']


def test_a_differing_merged_design_is_recorded_not_asked(saved):
    from kosmic.comparison.saving import load_tables
    save_merged(saved, covariates=('sex',))          # study left out
    t = load_tables(_run_one(saved))
    assert 'pb_merged' in t.methods
    assert any('study' in d for d in t.params['merged']['design_differences'])


def test_every_cell_type_is_saved_in_the_counts_folder(saved):
    from kosmic.comparison.saving import load_tables
    folder = run_every_cell_type(saved, 'original_counts')
    assert folder == saved / 'methods_comparison/original_counts'
    t = load_tables(folder)
    assert t.every and set(t.summary['cell_type']) == {CT}
    # A cell type's folder holds its gene-level tables only; its rows of
    # the counts folder's tables are read with them.
    one = folder / 'cell_types' / SLUG
    assert sorted(p.name for p in one.iterdir()) == ['calls.csv', 'genes.csv', 'params.json']
    t = load_tables(one)
    assert not t.every and t.cell_type == CT and 'cell_type' not in t.summary
    assert len(t.summary) == len(t.methods) and t.calls is not None


def test_without_two_methods_nothing_is_saved(project):
    save_ma(project, 'reml')
    with pytest.raises(ValueError, match='No cell type'):
        run_every_cell_type(project, 'original_counts')
    assert not (project / 'methods_comparison').exists()


# -- the page -------------------------------------------------------------------

@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.fixture
def workspace(app):
    from PyQt6.QtCore import QEvent
    from kosmic.gui.comparison.workspace import ComparisonWorkspace
    ws = ComparisonWorkspace()
    yield ws
    for w in list(ws.compare_page._workers):
        w.wait()
    ws.close()
    ws.deleteLater()
    app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    app.processEvents()


def _wait(app, page):
    for w in list(page._workers):
        w.wait()
    app.processEvents()


def test_the_page_lists_no_cell_type_before_a_run_and_hides_one_counts_source(app, workspace,
                                                                              saved):
    workspace.set_project_directory_external(saved)
    page = workspace.compare_page
    assert page.cell_type_combo.count() == 0 and page.cell_types == [SLUG]
    assert page.counts() == 'original_counts'
    assert not page._counts_row.isVisibleTo(page)
    assert page.run_btn.isEnabled() and workspace.tables is None
    assert 'No comparison is saved' in page.rule_label.text()
    assert page.page_header.chip.text() == "Not run"


def test_running_compares_every_cell_type_and_shows_one(app, workspace, saved):
    workspace.set_project_directory_external(saved)
    page = workspace.compare_page
    page._on_run()
    _wait(app, page)
    # Every cell type is saved in the counts folder; the page shows one.
    assert (saved / 'methods_comparison/original_counts/params.json').is_file()
    assert (saved / f'methods_comparison/original_counts/cell_types/{SLUG}/calls.csv').is_file()
    assert [page.cell_type_combo.itemText(i)
            for i in range(page.cell_type_combo.count())] == [CT]
    assert workspace.tables is not None and not workspace.tables.every
    headers = [page.pairwise_table.horizontalHeaderItem(c).text()
               for c in range(page.pairwise_table.columnCount())]
    assert headers[0] == 'Method A' and {'A in B (%)', 'B in A (%)'} <= set(headers)
    assert page.pairwise_table.rowCount() > 0 and page.groups_table.rowCount() > 0
    assert 'genes compared' in page.rule_label.text()
    assert page.run_state.text().startswith('1 cell types compared')
    assert page.page_header.chip.text() == "1 cell types"
    # Two methods compared: both, A only, B only, adding up to each method's calls.
    a, b = page.method_a_combo.currentData(), page.method_b_combo.currentData()
    assert a and b and a != b and page.two_methods_table.rowCount() == 3
    called = dict(zip(workspace.tables.summary['method'], workspace.tables.summary['n called']))
    n = [int(page.two_methods_table.item(r, 1).text().replace(',', '')) for r in range(3)]
    assert n[0] + n[1] == called[a] and n[0] + n[2] == called[b]


def test_a_comparison_saved_by_an_earlier_kosmic_asks_for_a_new_run(app, workspace, saved):
    folder = saved / 'methods_comparison/original_counts' / SLUG
    folder.mkdir(parents=True)
    (folder / 'results.csv').write_text('gene\n', encoding='utf-8')
    (folder / 'params.json').write_text('{}', encoding='utf-8')
    workspace.set_project_directory_external(saved)
    page = workspace.compare_page
    assert 'earlier KOSMIC' in page.rule_label.text() and workspace.tables is None
