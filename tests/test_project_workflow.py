"""Project setup (ADR-002, ADR-020 section 5): stage rules, the suggested
next steps, the atlas facts read from its files, and the one-page Project
overview."""
from __future__ import annotations

import json
import os

import pytest

from kosmic.paths import MASTER_ACCESSION, scaffold_study
from kosmic.project_workflow import (
    AtlasFacts, AtlasSummary, NextAction, project_progress, read_atlas_facts,
    read_atlas_summary, study_kind, suggested_actions,
)


def _row(kind="study", raw=False, processed=False, de=False, pb=False,
         configured=True):
    return {"kind": kind, "configured": configured,
            "status": {"raw_data": raw, "processed": processed,
                       "de_results": de, "pseudobulk": pb}}


# ---------------------------------------------------------------------------
# Stage rules
# ---------------------------------------------------------------------------

def test_no_project_completes_nothing():
    p = project_progress(None)
    assert not p.project_open
    assert p.status[1] == "warning"
    assert suggested_actions(p) == []


def test_open_empty_project_asks_for_studies():
    p = project_progress({})
    assert p.project_open and p.n_studies == 0
    assert p.status == ("No studies yet: add one to begin", "warning")
    assert [a.key for a in suggested_actions(p)] == ["add_study"]


def test_two_studies_without_data():
    p = project_progress({"A": _row(), "B": _row()})
    assert p.n_studies == 2
    assert p.missing_data == ["A", "B"]
    assert p.status == ("2 studies without data", "warning")
    assert suggested_actions(p) == [NextAction("add_data", "Add data to A", "A")]


def test_data_stage_counts_real_studies_only():
    # A subset and the atlas always have processed data; they must not
    # mask a study that lacks it, nor count toward the study floor.
    rows = {"A": _row(processed=True), "B": _row(),
            "A_ECs": _row("subset", processed=True),
            MASTER_ACCESSION: _row("atlas", processed=True)}
    p = project_progress(rows)
    assert p.n_studies == 2 and p.n_rows == 3      # the atlas is not a row
    assert p.missing_data == ["B"]
    assert p.has_atlas


def test_review_counts_studies_and_subsets_with_de_and_pseudobulk():
    rows = {"A": _row(processed=True, de=True, pb=True),
            "B": _row(processed=True, de=True),        # no pseudobulk
            "A_ECs": _row("subset", processed=True, de=True, pb=True),
            MASTER_ACCESSION: _row("atlas", processed=True, de=True, pb=True)}
    p = project_progress(rows)
    assert p.n_ready == 2
    assert p.not_analysed == ["B"]
    assert p.status == ("3 studies · 2 with differential expression results", "info")
    # The atlas is built but not named: that is suggested too.
    assert [a.key for a in suggested_actions(p)] == ["open_atlas", "open_de", "continue_meta"]


def test_one_ready_is_not_enough_to_pool():
    rows = {"A": _row(processed=True, de=True, pb=True),
            "B": _row(processed=True)}
    p = project_progress(rows)
    assert p.n_ready == 1
    assert p.status == ("2 studies · 1 with differential expression results", "info")
    # One ready study is not enough to pool: meta-analysis is not offered.
    assert suggested_actions(p) == [NextAction("open_de", "Compare groups in B", "B")]


def test_the_suggestions_follow_the_project_through():
    data = dict(processed=True)
    keys = lambda p: [a.key for a in suggested_actions(p)]  # noqa: E731
    # A study whose samples and conditions are not set: set it up; the
    # other can be compared meanwhile.
    p = project_progress({"A": _row(**data, configured=False), "B": _row(**data)})
    assert suggested_actions(p) == [NextAction("open_scrna", "Set up A", "A"),
                                    NextAction("open_de", "Compare groups in B", "B")]
    rows = {"A": _row(**data), "B": _row(**data),
            MASTER_ACCESSION: _row("atlas", processed=True)}
    # An atlas built but not annotated, then annotated but not propagated.
    p = project_progress(rows, atlas=AtlasFacts(annotated=False))
    assert keys(p) == ["open_atlas", "open_de"]
    p = project_progress(rows, atlas=AtlasFacts(annotated=True, unlabelled=("B",)))
    assert keys(p) == ["propagate", "open_de", "open_atlas_de"]
    # Labels everywhere: compare groups in a study, or on the atlas.
    p = project_progress(rows, atlas=AtlasFacts(annotated=True))
    assert keys(p) == ["open_de", "open_atlas_de"]
    # Without an atlas it is optional and never asked for.
    p = project_progress({"A": _row(**data), "B": _row(**data)})
    assert keys(p) == ["open_de"]
    assert not p.missing_data and not p.has_atlas


def test_one_study_is_a_project_too():
    """One analysed study: nothing pushes it towards meta-analysis."""
    p = project_progress({"A": _row(processed=True, de=True, pb=True)})
    assert p.status == ("1 study · 1 with differential expression results", "success")
    assert suggested_actions(p) == []
    ready = {"A": _row(processed=True, de=True, pb=True),
             "B": _row(processed=True, de=True, pb=True)}
    assert [a.key for a in suggested_actions(project_progress(ready))] == ["continue_meta"]


def test_the_atlas_summary_comes_from_files_already_written(tmp_path, monkeypatch):
    import kosmic.project_workflow as pw
    from kosmic.scrna.load import h5ad_meta
    assert read_atlas_summary(tmp_path) is None                 # no atlas
    master = tmp_path / MASTER_ACCESSION
    scaffold_study(master)
    h5ad = master / "processed_data" / "master.h5ad"
    h5ad.write_bytes(b"")
    monkeypatch.setattr(h5ad_meta, "registered_h5ad", lambda d: h5ad)
    monkeypatch.setattr(pw, "_obs_columns", lambda p: ("cell_type",))
    monkeypatch.setattr(h5ad_meta, "read_obs_categories",
                        lambda p, col: ["EC", "FB", "CM"])
    record = {"fingerprint": {"n_obs": 10, "n_vars": 5},
              "stages": [{"stage": "combine",
                          "params": {"studies": ["A", "B"], "n_cells": 10,
                                     "n_genes": 5}}]}
    (master / "processed_data" / "provenance.json").write_text(json.dumps(record))
    summary = read_atlas_summary(tmp_path)
    assert summary == AtlasSummary(n_cells=10, n_genes=5, studies=("A", "B"),
                                   n_cell_types=3, preview=None)
    # A UMAP saved by Figures is shown; nothing is drawn for the page.
    (master / "figures").mkdir(exist_ok=True)
    (master / "figures" / "embedding_cell_type.png").write_bytes(b"png")
    assert read_atlas_summary(tmp_path).preview.name == "embedding_cell_type.png"


# ---------------------------------------------------------------------------
# Folder kinds come from provenance, not names
# ---------------------------------------------------------------------------

def _write_provenance(study_dir, source=None):
    pd = study_dir / "processed_data"
    pd.mkdir(parents=True, exist_ok=True)
    rec = {"study": study_dir.name, "stages": []}
    if source:
        rec["source"] = source
    (pd / "provenance.json").write_text(json.dumps(rec), encoding="utf-8")


def test_study_kind(tmp_path):
    for name in ("GSE1", "GSE1_ECs", "weird_name", MASTER_ACCESSION):
        scaffold_study(tmp_path / name)
    _write_provenance(tmp_path / "GSE1")
    _write_provenance(
        tmp_path / "GSE1_ECs",
        source=str(tmp_path / "GSE1" / "processed_data" / "GSE1.h5ad"))
    # Underscore in the name is not evidence of a subset.
    assert study_kind(tmp_path / "GSE1") == ("study", None)
    assert study_kind(tmp_path / "weird_name") == ("study", None)
    assert study_kind(tmp_path / "GSE1_ECs") == ("subset", "GSE1")
    assert study_kind(tmp_path / MASTER_ACCESSION) == ("atlas", None)


# ---------------------------------------------------------------------------
# The atlas facts, read from obs column names
# ---------------------------------------------------------------------------

def _write_h5ad(study_dir, obs_cols):
    import numpy as np
    import pandas as pd
    from anndata import AnnData
    obs = pd.DataFrame({c: ["x", "y"] for c in obs_cols}, index=["c1", "c2"])
    ad = AnnData(np.zeros((2, 3), dtype="float32"), obs=obs)
    path = study_dir / "processed_data" / f"{study_dir.name}.h5ad"
    path.parent.mkdir(parents=True, exist_ok=True)
    ad.write_h5ad(path)
    return path


def test_atlas_facts_come_from_the_files(tmp_path, monkeypatch):
    for name in ("A", "B", MASTER_ACCESSION):
        scaffold_study(tmp_path / name)
    assert read_atlas_facts(tmp_path, ["A", "B"]) == AtlasFacts()  # no atlas file
    master = _write_h5ad(tmp_path / MASTER_ACCESSION, ["leiden"])
    _write_h5ad(tmp_path / "A", ["cell_type", "cell_type_atlas"])
    _write_h5ad(tmp_path / "B", ["cell_type"])
    assert read_atlas_facts(tmp_path, ["A", "B"]) == AtlasFacts(annotated=False)

    # The atlas annotated: its file changes, so it is read again.
    _write_h5ad(tmp_path / MASTER_ACCESSION, ["leiden", "cell_type"])
    st = master.stat()
    os.utime(master, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    facts = read_atlas_facts(tmp_path, ["A", "B"])
    assert facts == AtlasFacts(annotated=True, unlabelled=("B",))

    # Unchanged files are not read again.
    from kosmic.scrna.load import h5ad_meta
    calls = []
    real = h5ad_meta.read_obs_columns
    monkeypatch.setattr(h5ad_meta, "read_obs_columns",
                        lambda p: calls.append(p) or real(p))
    assert read_atlas_facts(tmp_path, ["A", "B"]) == facts
    assert calls == []


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def qapp():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture
def project(tmp_path):
    for name in ("GSE1", "GSE2"):
        scaffold_study(tmp_path / name)
        _write_provenance(tmp_path / name)
    (tmp_path / "GSE1" / "raw_data" / "x.h5ad").write_bytes(b"")
    # A subset of GSE2, and the atlas.
    scaffold_study(tmp_path / "GSE2_ECs")
    _write_provenance(tmp_path / "GSE2_ECs",
                      source=str(tmp_path / "GSE2" / "processed_data" / "GSE2.h5ad"))
    scaffold_study(tmp_path / MASTER_ACCESSION)
    return tmp_path


def _rows(ws):
    from PyQt6.QtCore import Qt
    t = ws._study_table
    return [t.item(r, 0).data(Qt.ItemDataRole.UserRole) for r in range(t.rowCount())]


def test_workspace_without_a_project_is_the_welcome_page(qapp):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    assert ws.WORKFLOW_STEPS == () and ws.help_id == "project/index"
    assert ws.compute_sidebar_status()[1] == "warning"
    assert ws._content_stack.currentIndex() == ws._CONTENT_WELCOME
    assert ws._page.page_header.isHidden() and ws._page.action_bar.isHidden()
    ws.deleteLater()


def test_the_page_shows_the_project_its_studies_and_the_next_action(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    assert ws._content_stack.currentIndex() == ws._CONTENT_STUDIES
    header = ws._page.page_header
    assert header.title.text() == project.name
    assert header.purpose.text() == "2 studies · 1 subset"
    # The atlas is not a row; the subset follows its study.
    assert _rows(ws) == ["GSE1", "GSE2", "GSE2_ECs"]
    assert "subset of GSE2" in ws._study_table.item(2, 0).text()
    assert ws._studies_title.text() == "Studies (3)"
    # Neither study has data: the first suggestion names the first; no
    # button goes on to meta-analysis.
    shown = [b.text() for b in ws._suggest_btns if not b.isHidden()]
    assert shown == ["Add data to GSE1"]
    assert ws._page.action_bar.continue_btn.isHidden()
    # Three rows: the table is as tall as them, not the whole page.
    t = ws._study_table
    assert t.maximumHeight() < 400
    ws.deleteLater()


def test_the_page_menu_starts_or_opens_another_project(qapp, project):
    """New project is reachable from the Project page itself, not only from
    the top bar."""
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    asked = []
    ws.new_project_requested.connect(lambda: asked.append("new"))
    actions = {a.text(): a for a in ws._project_more_btn.menu().actions() if a.text()}
    assert {"New project...", "Open another project..."} <= set(actions)
    actions["New project..."].trigger()
    assert asked == ["new"]
    ws.deleteLater()


def test_a_rows_menu_acts_on_its_study(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    opened, imported, actions = [], [], []
    ws.open_in_requested.connect(lambda a, m: opened.append((a, m)))
    ws.import_requested.connect(lambda a, r: imported.append((a, r)))
    ws.study_action_requested.connect(lambda a, k: actions.append((a, k)))
    menu = ws.row_menu("GSE2_ECs")
    by_text = {a.text(): a for a in menu.actions() if a.text()}
    assert list(by_text) == [
        "Open in single-cell analysis", "Open in differential expression",
        "Open results and figures", "Samples and conditions...", "Add data",
        "Details...", "Open folder", "Remove study..."]
    by_text["Samples and conditions..."].trigger()
    by_text["Open folder"].trigger()
    add = by_text["Add data"].menu()
    next(a for a in add.actions() if a.text() == "Import h5ad...").trigger()
    assert opened == [("GSE2_ECs", "inspect")]
    assert actions == [("GSE2_ECs", "open_folder")]
    assert imported == [("GSE2_ECs", "h5ad")]
    ws.deleteLater()


def test_the_details_dialog_shows_a_study(qapp, project):
    from kosmic.gui.project.details_dialog import StudyDetailsDialog
    dlg = StudyDetailsDialog(project / "GSE2_ECs", "subset", "GSE2")
    assert dlg.kind_label.text() == "Subset of GSE2"
    assert [dlg.tabs.tabText(i) for i in range(dlg.tabs.count())] == [
        "Overview", "Data", "Mapping", "Methods"]
    assert dlg.methods_text.toPlainText().startswith("Nothing recorded yet")
    assert dlg.steps.rows["data"][1].property("done") is False   # no data yet
    opened = []
    dlg.open_in.connect(opened.append)
    dlg.buttons["de"].click()
    assert opened == ["de"]


def test_the_atlas_strip(qapp, project, tmp_path):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    # The fixture's _master has no processed data: no atlas yet.
    assert not ws._combine_btn.isHidden() and ws._manage_btn.isHidden()
    assert ws._atlas_chip.text() == "Optional"
    assert ws._atlas_note.text().startswith("Not built.")
    assert ws._atlas_preview.isHidden()
    assert all(ws._atlas_values[k].isHidden() for k, _l in ws._ATLAS_FACTS)
    ws.deleteLater()


def test_the_filters_narrow_the_table(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    assert ws._filter_buttons["no_data"].text() == "Without data (3)"
    ws._set_filter("ready")
    assert all(ws._study_table.isRowHidden(r) for r in range(3))
    ws._set_filter("all")
    assert not any(ws._study_table.isRowHidden(r) for r in range(3))
    ws.deleteLater()


def test_show_empty_returns_to_welcome(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    ws.show_empty()
    assert ws._content_stack.currentIndex() == ws._CONTENT_WELCOME
    assert ws._page.action_bar.isHidden()
    ws.deleteLater()


def test_with_no_project_the_overview_offers_new_open_and_home(qapp):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_empty()
    asked = []
    ws.new_project_requested.connect(lambda: asked.append("new"))
    ws.home_requested.connect(lambda: asked.append("home"))
    from PyQt6.QtWidgets import QPushButton
    buttons = {b.text(): b for b in ws.findChildren(QPushButton)}
    buttons["New project..."].click()
    buttons["Recent projects are on Home"].click()
    assert asked == ["new", "home"] and "Open project..." in buttons
    ws.deleteLater()


def test_the_shared_gene_count_reads_only_independent_studies(qapp, project, monkeypatch):
    """The atlas and subsets are made from the studies; counting them made
    the atlas line say "across 6 studies" for five."""
    from kosmic.gui.project import workspace as wsmod
    started = []
    monkeypatch.setattr(wsmod, "run_worker", lambda worker, **kw: started.append(worker))
    scaffold_study(project / MASTER_ACCESSION)
    ws = wsmod.ProjectWorkspace()
    ws.show_project(project, None)
    assert started and sorted(started[-1]._accessions) == ["GSE1", "GSE2"]
    ws.deleteLater()
