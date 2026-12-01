"""The New project wizard (ADR-020 section 5a, B) and the import queue it
uses: conversions one at a time, each study's state reported, the wizard
finishable while they run."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


# ---------------------------------------------------------------------------
# The import queue
# ---------------------------------------------------------------------------

class _Runner:
    """Stands in for run_worker: holds each job until the test ends it."""

    def __init__(self):
        self.jobs = []

    def __call__(self, worker, on_finished, on_failed, on_progress):
        self.jobs.append((worker, on_finished, on_failed))


def test_the_queue_converts_one_study_at_a_time(app, tmp_path):
    from kosmic.gui.intake.import_queue import (
        CONVERTING, DONE, FAILED, QUEUED, ImportQueue,
    )
    run = _Runner()
    queue = ImportQueue(make_worker=lambda job: job.accession, run=run)
    states, ended = [], []
    queue.state_changed.connect(lambda a, s, _m: states.append((a, s)))
    queue.finished.connect(lambda a, m, n: ended.append(("done", a, n)))
    queue.failed.connect(lambda a, m, n: ended.append(("failed", a, n)))

    queue.enqueue("A", tmp_path / "A", tmp_path / "A.h5ad", "h5ad", notify=False)
    queue.enqueue("B", tmp_path / "B", tmp_path / "B.rds", "rds", notify=True)
    # A converts; B waits until A ends.
    assert [w for w, *_ in run.jobs] == ["A"]
    assert states == [("A", QUEUED), ("A", CONVERTING), ("B", QUEUED)]
    assert queue.is_busy()

    run.jobs[0][1]((None, "A imported"))          # A finishes
    assert [w for w, *_ in run.jobs] == ["A", "B"]
    run.jobs[1][2]("bad file")                    # B fails
    assert ended == [("done", "A", False), ("failed", "B", True)]
    assert states[-2:] == [("B", CONVERTING), ("B", FAILED)] and ("A", DONE) in states
    assert not queue.is_busy()


def test_the_queue_refuses_what_it_cannot_convert(app, tmp_path):
    from kosmic.gui.intake.import_queue import ImportQueue
    queue = ImportQueue(make_worker=lambda job: job, run=_Runner())
    with pytest.raises(ValueError):
        queue.enqueue("A", tmp_path, tmp_path / "x", "geo")


# ---------------------------------------------------------------------------
# The wizard
# ---------------------------------------------------------------------------

@pytest.fixture
def wizard(app, tmp_path):
    from kosmic.gui.project.new_project_wizard import NewProjectWizard
    w = NewProjectWizard(last_directory=str(tmp_path))
    yield w
    w.deleteLater()


def test_create_project_needs_a_name(wizard, tmp_path):
    from kosmic.gui.project.new_project_wizard import CREATE, STUDIES
    assert wizard.page() == CREATE
    assert not wizard._next_btn.isEnabled()                # no name yet
    wizard.name_edit.setText("bad/name")
    assert not wizard._next_btn.isEnabled()
    created = []
    wizard.project_created.connect(created.append)
    wizard.name_edit.setText("Heart DCM")
    assert str(tmp_path / "Heart DCM") in wizard.path_preview.text()
    wizard._next_btn.click()
    assert created == [str(tmp_path / "Heart DCM")]
    assert wizard.page() == STUDIES


def test_studies_are_added_once_and_made_on_continue(wizard):
    from kosmic.gui.project.new_project_wizard import IMPORT
    wizard.name_edit.setText("P")
    wizard._next_btn.click()
    assert not wizard._next_btn.isEnabled()                # no studies yet
    wizard.accession_edit.setText("GSE1, GSE2, GSE1")
    wizard._add_accessions()
    assert wizard._studies() == ["GSE1", "GSE2"]
    made = []
    wizard.studies_added.connect(made.append)
    wizard._next_btn.click()
    assert made == [["GSE1", "GSE2"]] and wizard.page() == IMPORT
    # Back and on again: nothing is made twice.
    wizard._back_btn.click()
    wizard._next_btn.click()
    assert made == [["GSE1", "GSE2"]]


def test_the_import_page_shows_each_studys_state(wizard):
    from kosmic.gui.project.new_project_wizard import REVIEW
    wizard.name_edit.setText("P")
    wizard._next_btn.click()
    wizard.accession_edit.setText("GSE1, GSE2")
    wizard._add_accessions()
    wizard._next_btn.click()
    chips = wizard._import_widgets
    assert chips["GSE1"].text() == "No data yet"
    asked = []
    wizard.import_requested.connect(lambda a, r: asked.append((a, r)))
    btn = next(b for b in wizard.findChildren(type(wizard._cancel_btn))
               if b.text() == "Add data")
    next(a for a in btn.menu().actions() if a.text() == "Import h5ad...").trigger()
    assert asked == [("GSE1", "h5ad")]
    wizard.set_import_state("GSE1", "converting", "Converting GSE1.h5ad")
    wizard.set_import_state("GSE2", "queued")
    assert chips["GSE1"].text() == "Converting" and chips["GSE2"].text() == "Waiting"
    # Finishable while conversions run.
    wizard._next_btn.click()
    assert wizard.page() == REVIEW and wizard._next_btn.text() == "Finish"
    assert "Still converting in the background: 2" in wizard.review_lines.text()
    wizard._next_btn.click()
    assert wizard.result() == wizard.DialogCode.Accepted


_WINDOW = '''
import os, sys
from pathlib import Path
os.environ['QT_QPA_PLATFORM'] = 'offscreen'
sys.path.insert(0, {root!r})
from PyQt6.QtCore import QSettings
from PyQt6.QtWidgets import QApplication
app = QApplication(sys.argv[:1])
import main
from kosmic.gui.project import new_project_wizard as wiz
tmp = Path({tmp!r})
main.QSettings = lambda *a: QSettings(str(tmp / 'settings.ini'), QSettings.Format.IniFormat)

def fake_exec(self):
    # What a user does: name the project, add two studies, finish.
    self.name_edit.setText("P")
    self._location = tmp
    self._next_btn.click()
    self.accession_edit.setText("GSE1, GSE2")
    self._add_accessions()
    self._next_btn.click()
    self._next_btn.click()
    self._next_btn.click()
    return 1

wiz.NewProjectWizard.exec = fake_exec
win = main.AppWindow()
win.open_new_project_wizard()
project = tmp / "P"
assert win.current_project_dir == project, win.current_project_dir
assert (project / "GSE1" / "raw_data").is_dir() and (project / "GSE2").is_dir()
assert win._stack.currentWidget().isAncestorOf(win._project_workspace) \
    or win._stack.currentWidget() is win._project_workspace
assert win._project_workspace._studies_title.text() == "Studies (2)"
sys.stdout.write('WINDOW_OK\\n')
sys.stdout.flush()
os._exit(0)
'''


def test_the_main_window_makes_what_the_wizard_asks_for(tmp_path):
    import subprocess
    import sys
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run(
        [sys.executable, '-c', _WINDOW.format(root=root, tmp=str(tmp_path))],
        capture_output=True, text=True, timeout=180)
    assert 'WINDOW_OK' in out.stdout, out.stderr[-3000:]
