"""The Gene DE Run buttons follow the dataset, not only page activation:
a study that finishes loading while the page is open enables them."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from anndata import AnnData


@pytest.fixture(scope="module")
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def test_run_buttons_enable_when_the_dataset_finishes_loading(app):
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    ws = DEWorkspace()
    page = ws.gene_de_page
    page.on_activated()                      # opened before the data arrived
    assert not page.run_btn.isEnabled()
    ws.current_adata = AnnData(np.ones((4, 3)))
    ws.dataset_loaded.emit("study.h5ad")     # the background load finishing
    assert page.run_btn.isEnabled() and page.batch_btn.isEnabled()
    ws.release_dataset()
    assert not page.run_btn.isEnabled()


def test_gene_de_is_one_screen_with_one_run(app, monkeypatch):
    """Gene DE as single-cell analysis's stages: the results on the left,
    the settings in an outlined panel on the right with one Run at its
    foot. The Cells card decides what Run does: each cell type (the
    per-cell-type dialog) or all cells together (one run, no second
    warning: choosing it is the decision)."""
    import pandas as pd
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    from kosmic.gui.shared.widgets.step_bar import _StageActions
    ws = DEWorkspace()
    page = ws.gene_de_page
    assert page.splitter.widget(0).isHidden()                 # no left column
    assert isinstance(page.run_btn.parent(), _StageActions)
    assert page.batch_btn.parent() is None                    # not on screen
    assert page.tabs.cornerWidget() is not None               # 'Results for' slot

    # Several cell types: Run asks, in its popup, whether to compare
    # within each cell type or all cells as one group.
    obs = pd.DataFrame({'cell_type': ['A', 'B'] * 2, 'sample': ['s1', 's2'] * 2,
                        'condition': ['d', 'c'] * 2, '_role': ['disease', 'control'] * 2},
                       index=[f"c{i}" for i in range(4)])
    ws.current_adata = AnnData(np.ones((4, 3)), obs=obs)
    ws.sample_col, ws.condition_col = 'sample', 'condition'
    ran, seen = [], []
    monkeypatch.setattr(page, '_run_analysis', lambda confirmed=False: ran.append(('all', confirmed)))
    monkeypatch.setattr(page, '_start_batch', lambda col, types: ran.append(('each', col)))
    from types import SimpleNamespace
    import kosmic.de.batch as batch
    monkeypatch.setattr(batch, 'plan_cell_types', lambda adata, col, *a, **k: [
        SimpleNamespace(cell_type=t, n_cells=50, n_disease_samples=3,
                        n_control_samples=3, eligible=True, reason='') for t in 'AB'])

    def answer(choice):
        def _exec(dlg):
            seen.append(dlg.windowTitle())
            # Run says what it will run, and greys out with nothing ticked.
            assert dlg.run_btn.text() == "Run 2 cell types"
            dlg.untick_all.click()
            assert not dlg.run_btn.isEnabled()
            assert dlg.run_btn.toolTip() == "Tick at least one cell type."
            dlg.tick_all.click()
            # All cells as one group names the cell types it adds together.
            assert "(A, B)" in dlg.all_card.note.text()
            (dlg.all_radio if choice == 'all' else dlg.each_radio).setChecked(True)
            return True
        return _exec
    monkeypatch.setattr(page, '_exec_dialog', answer('each'))
    page._on_run_clicked()
    monkeypatch.setattr(page, '_exec_dialog', answer('all'))
    page._on_run_clicked()
    assert seen == ["Run DE analysis"] * 2
    assert ran == [('each', 'cell_type'), ('all', True)]
    # One cell type: Run runs, with no popup.
    ran.clear()
    ws.current_adata = AnnData(np.ones((2, 3)), obs=pd.DataFrame(
        {'cell_type': ['A', 'A']}, index=['c0', 'c1']))
    page._on_run_clicked()
    assert ran == [('all', True)]
