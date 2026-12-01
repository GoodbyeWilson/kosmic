"""A study with nothing to compare: a sample column alone is a complete
setup, and Inspect says what works without a comparison."""
from __future__ import annotations

import os

import anndata as ad
import numpy as np
import pandas as pd
import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _study(cols: dict) -> ad.AnnData:
    n = 60
    obs = pd.DataFrame({k: pd.Categorical(v) for k, v in cols.items()},
                       index=[f"c{i}" for i in range(n)])
    return ad.AnnData(np.ones((n, 5), dtype=np.float32), obs=obs)


def test_setup_saved_needs_a_sample_and_a_condition_or_no_comparison():
    from kosmic.scrna.inspect.roles import setup_saved
    donors = [f"D{i % 3}" for i in range(60)]
    assert not setup_saved(_study({'donor': donors}))
    a = _study({'sample': donors})
    assert not setup_saved(a)
    a.uns['no_comparison'] = True
    assert setup_saved(a)
    b = _study({'sample': donors, 'condition': ['NF', 'DCM'] * 30})
    assert setup_saved(b)


def test_inspect_offers_to_save_with_no_comparison(app, tmp_path):
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    ws = ScRNAWorkspace()
    a = _study({'sample': [f"D{i % 3}" for i in range(60)]})
    ws.current_adata, ws.current_h5ad_path = a, str(tmp_path / 's.h5ad')
    ws._adata_version = 1
    tab = ws.inspect_tab
    tab.on_tab_activated()
    text = tab._banner_text.text()
    assert "no comparison" in text and "Differential Expression needs two groups" in text
    assert tab.save_setup_btn.isEnabled()
    a.uns['no_comparison'] = True                 # as Save setup records it
    tab._refresh_setup_completion()
    assert tab._banner_text.text().startswith("Saved, with no comparison")
    assert not tab.save_setup_btn.isEnabled()
