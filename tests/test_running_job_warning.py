"""A QC job still running when the dataset is about to be released.

A running job cannot be stopped, and its result is discarded once the
dataset is released (tests/test_doublet_filter_provenance.py). Opening
another study, restoring the imported data and quitting ask first.
"""
from __future__ import annotations

import os
from types import SimpleNamespace

import anndata
import numpy as np
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


class _Running:
    def isRunning(self):
        return True


@pytest.fixture
def workspace(app, monkeypatch):
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    ws.current_adata = anndata.AnnData(np.zeros((3, 2), dtype=np.float32))
    ws.current_h5ad_path = 'C:/P/GSE1/processed_data/GSE1.h5ad'
    asked = []

    def choose(parent, title, text, options, escape=None):
        asked.append((title, text, list(options)))
        return ws.answer
    monkeypatch.setattr('kosmic.gui.shared.dialogs.choose', choose)
    ws.asked, ws.answer = asked, None
    return ws


def test_nothing_running_asks_nothing(workspace):
    assert workspace.running_jobs() == []
    assert workspace.confirm_discarding_jobs("Open GSE2 anyway", "its result is discarded")
    assert workspace.asked == []


def test_a_running_job_is_named_and_waiting_is_the_default(workspace):
    workspace.qc_tab.scrublet_worker = _Running()
    workspace.qc_tab.normalize_worker = _Running()
    assert workspace.running_jobs() == ['Scrublet', 'normalisation']
    workspace.answer = 'Wait for it'
    assert not workspace.confirm_discarding_jobs("Open GSE2 anyway",
                                                 "its result is discarded")
    title, text, options = workspace.asked[0]
    assert options == ['Wait for it', 'Open GSE2 anyway']
    assert text.startswith('Scrublet and normalisation are still running on GSE1.h5ad.')
    assert 'its result is discarded' in text
    workspace.answer = 'Open GSE2 anyway'
    assert workspace.confirm_discarding_jobs("Open GSE2 anyway", "its result is discarded")


def test_opening_another_study_waits_when_asked_to(workspace):
    import main
    workspace.qc_tab.scrublet_worker = _Running()
    emitted = []
    win = SimpleNamespace(current_accession='GSE1', _scrna_workspace=workspace,
                          current_study_path='C:/P/GSE2',
                          study_changed=SimpleNamespace(emit=emitted.append))
    workspace.answer = 'Wait for it'
    main.AppWindow.set_active_study(win, 'GSE2')
    assert win.current_accession == 'GSE1' and emitted == []
    workspace.answer = 'Open GSE2 anyway'
    main.AppWindow.set_active_study(win, 'GSE2')
    assert win.current_accession == 'GSE2' and len(emitted) == 1


def test_removing_the_open_study_is_not_held_up(workspace):
    import main
    workspace.qc_tab.scrublet_worker = _Running()
    win = SimpleNamespace(current_accession='GSE1', _scrna_workspace=workspace,
                          current_study_path=None,
                          study_changed=SimpleNamespace(emit=lambda _p: None))
    main.AppWindow.set_active_study(win, None)
    assert win.current_accession is None and workspace.asked == []
