"""Label agreement: two label columns compared in one study and pooled
over a project's studies, and the Figure Export page."""
from __future__ import annotations

import os
from unittest import mock

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from kosmic.scrna.annotate.label_agreement import (agreement_table, project_agreement,
                                                   same_label)


def test_table_puts_shared_labels_on_the_diagonal_largest_first():
    a = ['T', 'T', 'T', 'CM', 'CM', 'Fib']
    b = ['T', 'T', 'CM', 'CM', 'CM', 'Other']
    t = agreement_table(a, b)
    assert list(t.index) == ['T', 'CM', 'Fib']
    assert list(t.columns) == ['T', 'CM', 'Other']          # Fib not in b; Other after
    assert t.loc['T', 'T'] == 2 and t.loc['T', 'CM'] == 1
    assert same_label(t) == {'nuclei': 6, 'same': 4, 'percent': pytest.approx(400 / 6)}


def test_missing_labels_and_excluded_nuclei_are_left_out_but_unknown_counts():
    a = ['CM', 'CM', np.nan, 'CM', 'Unknown', '']
    b = ['CM', 'CM', 'CM', 'CM', 'CM', 'CM']
    role = ['control', 'disease', 'control', 'exclude', 'control', 'control']
    s = same_label(agreement_table(a, b, role))
    assert s['nuclei'] == 3 and s['same'] == 2            # Unknown vs CM disagrees


def _study(project, name, a, b, role=None, with_b=True):
    from kosmic.paths import processed_data_dir, scaffold_study
    study = project / name
    scaffold_study(study)
    obs = pd.DataFrame({'cell_type': pd.Categorical(a),
                        '_role': role or ['control'] * len(a)},
                       index=[f'{name}{i}' for i in range(len(a))])
    if with_b:
        obs['cell_type_atlas'] = pd.Categorical(b)
    ad.AnnData(obs=obs).write_h5ad(processed_data_dir(study) / f'{name}.h5ad')
    return study


def _project(tmp_path):
    p = tmp_path / 'Project'
    _study(p, 'S1', ['CM', 'CM', 'Fib', 'Fib'], ['CM', 'CM', 'Fib', 'CM'])
    _study(p, 'S2', ['CM', 'T', 'T'], ['CM', 'T', 'Mac'], role=['control', 'control', 'exclude'])
    _study(p, 'S3', ['CM'], ['CM'], with_b=False)               # no atlas labels
    _study(p, '_master', ['X', 'Y'] * 3, ['Y', 'X'] * 3)        # the atlas: not a study
    return p


def test_project_agreement_pools_the_studies_and_says_which_were_left_out(tmp_path):
    counts, by_study, skipped = project_agreement(_project(tmp_path), 'cell_type',
                                                  'cell_type_atlas')
    assert list(by_study.index) == ['S1', 'S2', 'All studies']
    assert by_study.loc['S1', 'same'] == 3 and by_study.loc['S2', 'nuclei'] == 2
    assert by_study.loc['All studies'].to_dict() == {
        'nuclei': 6, 'same': 5, 'percent': pytest.approx(500 / 6)}
    assert counts.to_numpy().sum() == 6 and counts.loc['CM', 'CM'] == 3
    assert skipped == [('S3', 'no cell_type_atlas column')]


@pytest.fixture
def qapp():
    os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
    from PyQt6.QtWidgets import QApplication
    from kosmic.gui.figure_export.pages._base import wait_for_renders
    yield QApplication.instance() or QApplication([])
    wait_for_renders()


def _open(page, qapp):
    from kosmic.gui.figure_export.pages._base import wait_for_renders
    page.on_activated()
    wait_for_renders()
    qapp.processEvents()
    assert page._preview._pixmap is not None, page._status_lbl.text()


def _export(page, path):
    from PyQt6.QtWidgets import QFileDialog
    with mock.patch.object(QFileDialog, 'getSaveFileName', return_value=(str(path), '')):
        page._export_current()
    assert page._status_lbl.text().startswith('Exported'), page._status_lbl.text()


@pytest.mark.parametrize('pooled', [False, True])
def test_page_compares_cell_type_with_the_atlas_labels(qapp, tmp_path, pooled):
    from kosmic.gui.figure_export.pages.label_agreement import (SCOPE_PROJECT,
                                                                LabelAgreementPage)
    from kosmic.scrna.load.h5ad_meta import registered_h5ad
    from tests.study_folder import figure_workspace

    project = _project(tmp_path)
    s1 = project / 'S1'
    adata = ad.read_h5ad(registered_h5ad(s1))
    page = LabelAgreementPage(figure_workspace(scrna_adata=adata, study=s1))
    _open(page, qapp)
    c = page._controls
    assert (c.column.currentText(), c.other.currentText()) == ('cell_type', 'cell_type_atlas')
    if pooled:
        c.scope.setCurrentText(SCOPE_PROJECT)
        c._on_scope_chosen()                 # as picking it in the list does
        _open(page, qapp)
    _export(page, tmp_path / 'agree.png')
    summary = pd.read_csv(tmp_path / 'agree_summary.csv', index_col='study')
    counts = pd.read_csv(tmp_path / 'agree.csv', index_col=0)
    if pooled:
        assert summary.loc['All studies', 'nuclei'] == 6
        assert 'left out' in summary.loc['S3', 'note']
    else:
        assert list(summary.index) == ['S1'] and summary.loc['S1', 'same'] == 3
    assert counts.to_numpy().sum() == summary['nuclei'].dropna().iloc[-1]


def test_page_starts_on_every_study_for_the_atlas_and_keeps_a_chosen_scope(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.label_agreement import (SCOPE_PROJECT, SCOPE_STUDY,
                                                                LabelAgreementPage)
    from kosmic.scrna.load.h5ad_meta import registered_h5ad
    from tests.study_folder import figure_workspace

    project = _project(tmp_path)
    for name, scope in (('_master', SCOPE_PROJECT), ('S1', SCOPE_STUDY)):
        adata = ad.read_h5ad(registered_h5ad(project / name))
        page = LabelAgreementPage(figure_workspace(scrna_adata=adata, study=project / name))
        _open(page, qapp)
        assert page._controls.scope.currentText() == scope
    # The atlas pooled: its own columns are not read, the studies' are.
    page = LabelAgreementPage(figure_workspace(
        scrna_adata=ad.read_h5ad(registered_h5ad(project / '_master')), study=project / '_master'))
    _open(page, qapp)
    assert page._result()[1].loc['All studies', 'nuclei'] == 6
    # A scope the user picks is kept when the page opens again.
    c = page._controls
    c.scope.setCurrentText(SCOPE_STUDY)
    c._on_scope_chosen()
    page.on_activated()
    assert c.scope.currentText() == SCOPE_STUDY


def test_page_needs_two_different_columns(qapp, tmp_path):
    from kosmic.gui.figure_export.pages.label_agreement import LabelAgreementPage
    from kosmic.scrna.load.h5ad_meta import registered_h5ad
    from tests.study_folder import figure_workspace

    project = _project(tmp_path)
    adata = ad.read_h5ad(registered_h5ad(project / 'S1'))
    page = LabelAgreementPage(figure_workspace(scrna_adata=adata, study=project / 'S1'))
    page.on_activated()
    page._controls.other.setCurrentText('cell_type')
    assert not page.dependencies_met()
