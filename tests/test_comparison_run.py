"""Running a comparison end to end, and the Methods Comparison page (ADR-017;
§9: saved results are read, and nothing is fitted, pooled or corrected)."""
import json
import os

import numpy as np
import pandas as pd
import pytest

anndata = pytest.importorskip("anndata")
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from kosmic.comparison.agreement import Rule  # noqa: E402
from kosmic.comparison.run import available_selections, check, run_comparison  # noqa: E402

CT, SLUG = 'Ventricular Cardiomyocyte', 'Ventricular_Cardiomyocyte'
STUDIES = ('S1', 'S2', 'S3')
ALL = ['pb_merged', 'ma_reml', 'ma_sumrank', 'ma_stouffer', 'ma_vote']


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
    from kosmic.meta_analysis.pooling_dispatch import RULE_METHODS, get_analytical_pool_fn
    from kosmic.numerical import bh_fdr
    from kosmic.paths import meta_output_dir
    (sel,) = available_selections(project)
    folder = meta_output_dir(project, sel.path)
    folder.mkdir(parents=True, exist_ok=True)
    tables = [_de_table(k) for k in range(len(STUDIES))]
    for key in keys:
        df = get_analytical_pool_fn(key, 3)(tables, min_studies=3)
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


def test_without_saved_results_nothing_runs_and_each_says_where_to_make_it(project,
                                                                          monkeypatch):
    _nothing_computed(monkeypatch)
    (sel,) = available_selections(project)
    c = check(project, sel)
    assert c.design.formula == '~sex + study + condition' and c.saved is None
    missing = c.missing(ALL)
    assert set(missing) == set(ALL)
    assert 'Gene DE on the atlas' in missing['pb_merged']
    assert '~sex + study + condition' in missing['pb_merged']
    assert 'Gene Meta-Analysis' in missing['ma_reml']
    with pytest.raises(ValueError, match='Fewer than two'):
        run_comparison(project, sel, ALL, Rule(), checked=c)
    assert not (project / '_master/results').exists()
    assert not (project / 'methods_comparison').exists()


def test_saved_results_are_read_with_their_own_fdr(saved, monkeypatch):
    _nothing_computed(monkeypatch)
    (sel,) = available_selections(saved)
    b = run_comparison(saved, sel, ALL, Rule())
    assert {s['source'] for s in b.params['sources'].values()} == {'saved'}
    assert set(b.methods) == set(ALL) and b.params['missing'] == {}
    assert 'fdr_scope_note' not in b.params
    assert (saved / 'methods_comparison' / sel.path / 'results.csv').is_file()
    # Each call uses the FDR the method saved.
    reml = pd.read_csv(saved / 'meta_analysis' / sel.path / 'consensus_reml_analytical.csv')
    used = b.results[b.results.method == 'ma_reml'].set_index('gene')['padj']
    assert used.loc['G0'] == pytest.approx(reml.set_index('names').at['G0', 'fdr_reml'])
    assert {f'G{i}' for i in range(5)} <= b.sets['ma_reml']


def test_methods_without_a_saved_result_are_left_out(project):
    save_merged(project)
    save_ma(project, 'reml')
    (sel,) = available_selections(project)
    b = run_comparison(project, sel, ALL, Rule())
    assert set(b.methods) == {'pb_merged', 'ma_reml'}
    assert set(b.params['missing']) == {'ma_sumrank', 'ma_stouffer', 'ma_vote'}


def test_a_merged_fdr_over_every_gene_is_noted(project):
    save_merged(project, fdr_scope='genome')
    save_ma(project, 'reml')
    (sel,) = available_selections(project)
    b = run_comparison(project, sel, ['pb_merged', 'ma_reml'], Rule())
    assert 'different denominators' in b.params['fdr_scope_note']


def _break_saved_design(project, sel):
    save_merged(project, covariates=('sex',))          # study left out
    return check(project, sel)


def test_a_differing_saved_run_needs_a_choice_and_is_never_refitted(saved):
    (sel,) = available_selections(saved)
    c = _break_saved_design(saved, sel)
    assert c.needs_choice
    with pytest.raises(ValueError, match='Gene DE'):
        run_comparison(saved, sel, ['pb_merged', 'ma_reml'], Rule(), checked=c)
    anyway = run_comparison(saved, sel, ['pb_merged', 'ma_reml'], Rule(),
                            merged_action='saved', checked=c)
    assert any('study' in d for d in anyway.params['design_differences'])
    with pytest.raises(ValueError, match='merged_action'):
        run_comparison(saved, sel, ['pb_merged', 'ma_reml'], Rule(),
                       merged_action='refit', checked=c)


def test_one_method_is_not_a_comparison(project):
    (sel,) = available_selections(project)
    with pytest.raises(ValueError, match='two methods'):
        run_comparison(project, sel, ['ma_reml'], Rule())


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


def test_the_page_lists_the_selection_and_checks_its_design(app, workspace, saved):
    workspace.set_project_directory_external(saved)
    page = workspace.compare_page
    assert page.selection_combo.count() == 1 and page.study_list.count() == 3
    _wait(app, page)
    assert page.checked is not None
    assert '~sex + study + condition' in page.design_label.text()
    assert 'Every method chosen has a saved result' in page.missing_label.text()
    assert page.run_btn.isEnabled()
    page.method_checks['ma_sumrank'].setChecked(False)
    for m in ('ma_reml', 'ma_stouffer', 'ma_vote'):
        page.method_checks[m].setChecked(False)
    assert not page.run_btn.isEnabled()          # one method left


def test_the_page_names_missing_results_and_where_to_make_them(app, workspace, project,
                                                              monkeypatch):
    save_ma(project, 'reml')
    workspace.set_project_directory_external(project)
    page = workspace.compare_page
    _wait(app, page)
    text = page.missing_label.text()
    assert 'Merged pseudobulk' in text and 'Gene DE on the atlas' in text
    assert 'SumRank' in text and 'REML:' not in text
    warned = []
    monkeypatch.setattr('kosmic.gui.shared.dialogs.warning',
                        lambda parent, title, text: warned.append(text))
    monkeypatch.setattr('kosmic.gui.comparison.pages.compare_page._comparison_worker',
                        lambda *a: pytest.fail('nothing to compare'))
    for m in ('ma_sumrank', 'ma_stouffer', 'ma_vote'):
        page.method_checks[m].setChecked(False)
    page._on_run()                                # merged + REML: only REML is saved
    assert warned and 'Gene DE on the atlas' in warned[0]


def test_running_shows_the_summary_and_a_rule_change_recuts_it(app, workspace, saved):
    project = saved
    workspace.set_project_directory_external(project)
    page = workspace.compare_page
    _wait(app, page)
    page._on_run()
    _wait(app, page)
    assert workspace.bundle is not None and page.summary_table.rowCount() == 5
    assert page.pairwise_table.rowCount() == 10
    page.rule_combo.setCurrentIndex(page.rule_combo.findData('top_n'))
    page.top_spin.setValue(3)
    assert workspace.bundle.rule.rule == 'top_n'
    assert all(len(s) == 3 for s in workspace.bundle.sets.values())
    # The saved comparison follows the rule shown, and is shown again on return.
    from kosmic.comparison.bundle import load
    assert load(project / 'methods_comparison' / f'original_counts/{SLUG}').rule.top_n == 3


def test_a_differing_saved_run_asks_and_cancel_runs_nothing(app, workspace, saved,
                                                           monkeypatch):
    project = saved
    (sel,) = available_selections(project)
    _break_saved_design(project, sel)
    workspace.set_project_directory_external(project)
    page = workspace.compare_page
    _wait(app, page)
    asked = {}

    def choose(parent, title, text, options, escape=None):
        asked['options'] = options
        asked['text'] = text
        return asked.get('answer', 'Cancel')

    started = []
    monkeypatch.setattr('kosmic.gui.shared.dialogs.choose', choose)
    monkeypatch.setattr('kosmic.gui.comparison.pages.compare_page._comparison_worker',
                        lambda *a: started.append(a) or _NoWorker())
    page._on_run()
    assert asked['options'] == ['Run anyway', 'Cancel'] and not started
    assert 'does not include study' in asked['text'] and 'Gene DE on the atlas' in asked['text']
    asked['answer'] = 'Run anyway'
    page._on_run()
    assert started[-1][4] == 'saved'


class _NoWorker:
    """Stands in for a worker in the dialog test: nothing runs."""

    def __init__(self):
        from PyQt6.QtCore import QObject, pyqtSignal

        class _S(QObject):
            sig = pyqtSignal(object)
        self._s = _S()
        self.progress = self.progress_pct = self.finished_ok = self.failed = \
            self.finished = self._s.sig

    def start(self):
        pass

    def isRunning(self):
        return False

    def wait(self):
        return True


def test_without_a_saved_reml_run_the_per_gene_reml_columns_are_empty(project):
    save_merged(project)
    save_ma(project, 'stouffer')
    (sel,) = available_selections(project)
    b = run_comparison(project, sel, ['pb_merged', 'ma_stouffer'], Rule())
    assert b.genes is not None and b.genes['i2'].isna().all()


def test_a_run_saves_the_genes_by_the_methods_that_call_them(saved):
    from kosmic.comparison import bundle as B
    project = saved
    (sel,) = available_selections(project)
    # REML not compared: its saved run gives the per-gene summaries.
    b = run_comparison(project, sel, ['pb_merged', 'ma_stouffer'], Rule())
    assert b.genes is not None and {'same_direction', 'pi_excludes_0'} <= set(b.genes.columns)
    assert b.genes['i2'].notna().any()
    groups = b.method_groups
    assert groups['genes'].sum() == len(set().union(*b.sets.values()))
    folder = project / 'methods_comparison' / sel.path
    assert (folder / B.GROUPS_FILE).is_file() and (folder / B.GENES_FILE).is_file()
