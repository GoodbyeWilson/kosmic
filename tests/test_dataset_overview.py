"""The Load Data layout (ADR-020 5c): loading, the dataset or a message in one
place; checks that pass or warn; Continue that stays put while it waits."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _shown(ov):
    return [name for name in ('loading', 'content', 'message')
            if not getattr(ov, name).isHidden()]


def test_one_state_at_a_time_in_the_same_place(app):
    from kosmic.gui.shared.widgets import DatasetOverview, SecondaryButton
    ov = DatasetOverview(stats=(("cells", "Cells"), ("genes", "Genes")))
    assert _shown(ov) == []                      # nothing until the page says
    ov.show_loading("Loading Chaffin.h5ad", "12.43 GB")
    assert _shown(ov) == ['loading'] and ov.is_loading()
    assert ov.loading.title.text() == "Loading Chaffin.h5ad"
    assert ov.loading.detail.text() == "12.43 GB"
    ov.show_content()
    assert _shown(ov) == ['content'] and not ov.is_loading()
    btn = SecondaryButton("Import external dataset...")
    ov.show_message("No data yet", "Add data on the Overview.", [btn])
    assert _shown(ov) == ['message'] and not btn.isHidden()
    ov.show_message("Not ready", "Finish the pipeline.")
    assert btn.isHidden()                        # a message shows only its buttons


def test_checks_pass_warn_or_state_a_fact(app):
    from kosmic.gui.shared.widgets import DatasetOverview
    ov = DatasetOverview(stats=(("cells", "Cells"),))
    ov.checks.add_row('counts', "Raw counts")
    ov.checks.add_row('mito', "Mitochondrial reads")
    ov.checks.add_row('runs', "Saved gene DE")
    ov.checks.set_value('counts', "Found in the main matrix", ok=True)
    ov.checks.set_value('mito', "31.0% of counts", ok=False)
    ov.checks.set_value('runs', "3 cell types")
    icon = lambda key: ov.checks._rows[key][2].pixmap()  # noqa: E731
    assert not icon('counts').isNull() and not icon('mito').isNull()
    assert icon('runs').isNull()                 # a fact, not a check
    assert ov.checks.value('mito') == "31.0% of counts"
    ov.stats['cells'].set_value("")
    assert ov.stats['cells'].value.text() == "—"
    assert ov.details.body.isHidden()            # file details folded away
    ov.details.toggle.click()
    assert not ov.details.body.isHidden()


def test_continue_waits_in_place(app):
    from kosmic.gui.shared.widgets import PageActionBar
    bar = PageActionBar()
    bar.set_continue("Gene DE", lambda: None, "Go on.")
    bar.set_continue_enabled(False, "Load a dataset first.")
    assert not bar.continue_btn.isHidden() and not bar.isHidden()
    assert not bar.continue_btn.isEnabled()
    assert bar.continue_btn.toolTip() == "Load a dataset first."
    bar.set_continue_enabled(True)
    assert bar.continue_btn.isEnabled() and bar.continue_btn.toolTip() == "Go on."


def test_the_three_pages_share_the_frame(app):
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    from kosmic.gui.meta_analysis.workspace import MetaAnalysisWorkspace
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    scrna, de, meta = ScRNAWorkspace(), DEWorkspace(), MetaAnalysisWorkspace()
    for page in (scrna.download_tab, de.setup_page):
        assert page.page_header.title.text() == "Load Data"
        assert not page.action_bar.continue_btn.isEnabled()
        assert page._overview.maximumWidth() == page._overview.COLUMN_MAX_WIDTH
    assert meta._select_header.title.text() == "Select Studies"
    assert not meta._select_bar.continue_btn.isEnabled()
    assert meta._select_bar.continue_btn.text() == "Continue to Gene Meta-Analysis"
