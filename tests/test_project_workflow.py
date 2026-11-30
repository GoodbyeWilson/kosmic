"""Project setup (ADR-002, ADR-020 section 5): stage rules, the next action,
the atlas facts read from its files, and the one-page Project workspace."""
from __future__ import annotations

import json
import os

import pytest

from kosmic.paths import MASTER_ACCESSION, scaffold_study
from kosmic.project_workflow import (
    STAGE_ANALYSIS, STAGE_ATLAS, STAGE_DATA, STAGE_REVIEW, STAGE_STUDIES,
    STAGES, OPTIONAL_STAGES, AtlasFacts, NextAction, next_action,
    project_progress, read_atlas_facts, study_kind,
)


def _row(kind="study", raw=False, processed=False, de=False, pb=False,
         configured=True):
    return {"kind": kind, "configured": configured,
            "status": {"raw_data": raw, "processed": processed,
                       "de_results": de, "pseudobulk": pb}}


# ---------------------------------------------------------------------------
# Stage rules
# ---------------------------------------------------------------------------

def test_six_steps_declared_the_atlas_optional():
    assert [name for name, _ in STAGES] == [
        "Project", "Studies", "Data", "Shared atlas", "Study analysis", "Review"]
    assert OPTIONAL_STAGES == {STAGE_ATLAS}


def test_no_project_completes_nothing():
    p = project_progress(None)
    assert p.complete == (False,) * 6
    assert p.status[1] == "warning"
    assert next_action(p) is None


def test_open_empty_project_completes_only_the_project_step():
    p = project_progress({})
    assert p.complete == (True,) + (False,) * 5
    assert p.current_stage == STAGE_STUDIES
    assert "add at least 2" in p.status[0]
    assert next_action(p).key == "add_study"


def test_two_studies_without_data():
    p = project_progress({"A": _row(), "B": _row()})
    assert p.complete[STAGE_STUDIES] and not p.complete[STAGE_DATA]
    assert p.missing_data == ["A", "B"]
    assert p.status == ("2 studies without data", "warning")
    assert next_action(p) == NextAction("add_data", "Add data to A", "A")


def test_data_stage_counts_real_studies_only():
    # A subset and the atlas always have processed data; they must not
    # mask a study that lacks it, nor count toward the study floor.
    rows = {"A": _row(processed=True), "B": _row(),
            "A_ECs": _row("subset", processed=True),
            MASTER_ACCESSION: _row("atlas", processed=True)}
    p = project_progress(rows)
    assert p.n_studies == 2 and p.n_rows == 3      # the atlas is not a row
    assert p.missing_data == ["B"]
    assert p.complete[STAGE_ATLAS]
    assert not p.complete[STAGE_DATA]


def test_review_counts_studies_and_subsets_with_de_and_pseudobulk():
    rows = {"A": _row(processed=True, de=True, pb=True),
            "B": _row(processed=True, de=True),        # no pseudobulk
            "A_ECs": _row("subset", processed=True, de=True, pb=True),
            MASTER_ACCESSION: _row("atlas", processed=True, de=True, pb=True)}
    p = project_progress(rows)
    assert p.n_ready == 2
    assert p.complete[STAGE_REVIEW]
    assert not p.complete[STAGE_ANALYSIS]               # B is not analysed
    assert p.status == ("2 of 3 ready for meta-analysis", "success")
    assert next_action(p).key == "continue_meta"


def test_one_ready_is_not_enough_to_pool():
    rows = {"A": _row(processed=True, de=True, pb=True),
            "B": _row(processed=True)}
    p = project_progress(rows)
    assert not p.complete[STAGE_REVIEW]
    assert p.status == ("1 of 2 ready for meta-analysis", "info")
    assert next_action(p) == NextAction("open_de", "Open B in DE", "B")


def test_the_next_action_follows_the_project_through():
    data = dict(processed=True)
    # A study whose samples and conditions are not set: Inspect it first.
    p = project_progress({"A": _row(**data, configured=False), "B": _row(**data)})
    assert next_action(p) == NextAction("open_scrna", "Open A in scRNA", "A")
    rows = {"A": _row(**data), "B": _row(**data),
            MASTER_ACCESSION: _row("atlas", processed=True)}
    # An atlas built but not annotated, then annotated but not propagated.
    p = project_progress(rows, atlas=AtlasFacts(annotated=False))
    assert next_action(p).key == "open_atlas"
    p = project_progress(rows, atlas=AtlasFacts(annotated=True, unlabelled=("B",)))
    assert next_action(p).key == "propagate"
    # Labels everywhere: on to DE.
    p = project_progress(rows, atlas=AtlasFacts(annotated=True))
    assert next_action(p).key == "open_de"
    # Without an atlas it is optional and never asked for.
    p = project_progress({"A": _row(**data), "B": _row(**data)})
    assert next_action(p).key == "open_de"
    assert p.complete[STAGE_DATA] and not p.complete[STAGE_ATLAS]


def test_every_study_analysed_completes_the_analysis_stage():
    rows = {"A": _row(processed=True, de=True, pb=True),
            "B": _row(processed=True, de=True, pb=True)}
    p = project_progress(rows)
    assert p.complete == (True, True, True, False, True, True)
    assert p.current_stage is None                   # the atlas is optional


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
    assert ws._page.page_header.isHidden() and ws._stage_wrap.isHidden()
    assert ws._page.action_bar.isHidden()
    ws.deleteLater()


def _card_states(ws):
    return [c.state for c in ws._stages._cards]


def test_one_page_shows_the_project_on_its_first_step_not_done(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    assert ws._content_stack.currentIndex() == ws._CONTENT_STUDIES
    assert ws._page.page_header.title.text() == "Project setup"
    # Two studies, neither processed: project and studies done, data next.
    assert _card_states(ws) == ["done", "done", "current", "todo", "todo", "todo"]
    assert ws._stages.selected() == STAGE_DATA
    assert ws._step_kicker.text() == "STEP 3 OF 6" and ws._step_title.text() == "Data"
    assert ws._step_status[STAGE_DATA].text() == "Without data: GSE1, GSE2."
    # The atlas is not a row; the subset follows its study.
    assert _rows(ws) == ["GSE1", "GSE2", "GSE2_ECs"]
    assert "subset of GSE2" in ws._study_table.item(2, 0).text()
    assert ws._studies_title.text() == "Studies (3)"
    # The foot names the next action.
    assert ws._next_btn.text() == "Add data to GSE1" and not ws._next_btn.isHidden()
    assert ws._page.action_bar.continue_btn.isHidden()   # nothing ready yet
    ws.deleteLater()


def test_each_step_shows_its_guidance_and_actions(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    for i, (name, _help) in enumerate(STAGES):
        ws._stages._cards[i].clicked.emit()
        assert ws._stages.selected() == i
        assert ws._step_pages.currentIndex() == i
        assert ws._step_title.text().startswith(name)
    assert ws._step_title.text() == "Review"
    assert not ws._step_meta_btn.isEnabled()         # nothing ready
    helped = []
    ws.help_requested.connect(helped.append)
    ws._step_help_btn.click()
    assert helped == ["project/review"]
    # A refresh of the same project keeps the step the user chose.
    ws.show_project(project, None)
    assert ws._stages.selected() == STAGE_REVIEW
    ws.deleteLater()


def test_the_study_card_follows_the_selected_study(qapp, project):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.show_project(project, None)
    assert ws._details_name.text() == "GSE1" and not ws._details_panel.isHidden()
    got, opened = [], []
    ws.import_requested.connect(lambda a, r: got.append((a, r)))
    ws.open_in_requested.connect(lambda a, m: opened.append((a, m)))
    ws._select_study_row("GSE2_ECs")
    assert ws._details_kind.text() == "Subset of GSE2"
    assert ws._step_import_btn.text() == "Import data into GSE2_ECs"
    ws._emit_import("h5ad")
    ws._samples_btn.click()
    assert got == [("GSE2_ECs", "h5ad")]
    assert opened == [("GSE2_ECs", "inspect")]
    assert ws._study_steps._rows["data"][1].property("done") is False   # no data yet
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
    assert ws._stage_wrap.isHidden() and ws._page.action_bar.isHidden()
    ws.deleteLater()


def test_recent_projects_render_on_the_welcome_page(qapp, tmp_path):
    from kosmic.gui.project.workspace import ProjectWorkspace
    ws = ProjectWorkspace()
    ws.set_recent_projects([str(tmp_path), str(tmp_path / "missing")])
    assert ws._recents_layout.count() == 1
    ws.deleteLater()
