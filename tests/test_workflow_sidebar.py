"""The left pane is the workflow only: the steps, in groups, and a link that
opens the study's (or project's) folder. It shows no files."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def test_the_steps_show_in_their_groups(app):
    from kosmic.gui.scrna.workspace import ScRNAWorkspace
    from kosmic.gui.shared.workflow_sidebar import WorkflowSidebar
    bar = WorkflowSidebar()
    bar.set_workflow_steps(ScRNAWorkspace.WORKFLOW_STEPS, ScRNAWorkspace.WORKFLOW_GROUPS)
    steps = bar._workflow_steps
    assert [g.text() for g in steps._group_labels] == ['DATA PREPARATION', 'ANALYSIS']
    assert [lbl.property('first') for lbl in steps._group_labels] == [True, False]
    assert steps._header.isHidden()             # the groups are the headings
    assert len(steps._items) == 7               # step indices are unchanged
    seen = []
    bar.step_clicked.connect(seen.append)
    steps._items[4].clicked.emit()
    assert seen == [4]
    bar.set_workflow_steps(['A', 'B'])          # another workspace: no groups
    assert [g.text() for g in steps._group_labels] == [] and len(steps._items) == 2
    assert not steps._header.isHidden()         # "WORKFLOW" without groups


def test_the_pane_has_no_file_tree(app):
    from PyQt6.QtWidgets import QTreeView
    from kosmic.gui.shared.workflow_sidebar import WorkflowSidebar
    assert WorkflowSidebar().findChildren(QTreeView) == []


def test_the_folder_link_opens_the_folder(app, tmp_path, monkeypatch):
    from kosmic.gui.shared import workflow_sidebar
    opened = []
    monkeypatch.setattr(workflow_sidebar, 'open_in_file_manager', opened.append)
    bar = workflow_sidebar.WorkflowSidebar()
    assert bar._folder_btn.isHidden()           # nothing to open yet
    bar.set_folder(tmp_path, "Open study folder")
    assert not bar._folder_btn.isHidden()
    assert bar._folder_btn.text() == "Open study folder"
    bar._folder_btn.click()
    assert opened == [str(tmp_path)]
    bar.set_folder(None)
    assert bar._folder_btn.isHidden()


_WINDOW = '''
import os, sys
from pathlib import Path
os.environ['QT_QPA_PLATFORM'] = 'offscreen'
sys.path.insert(0, {root!r})
from PyQt6.QtCore import QSettings
from PyQt6.QtWidgets import QApplication
app = QApplication(sys.argv[:1])
import main
from kosmic.paths import scaffold_study
tmp = Path({tmp!r})
main.QSettings = lambda *a: QSettings(str(tmp / 'settings.ini'), QSettings.Format.IniFormat)
win = main.AppWindow()
link = win._sidebar
assert link.folder() is None and link.isHidden()   # Home, no project
project = tmp / 'Project'
project.mkdir()
win._on_project_open_requested(str(project))
win._on_mode_selected('project')
# Project is one page with its own stages and folder button: no sidebar.
assert link.isHidden()
assert not win._project_workspace._page.page_header.isHidden()
scaffold_study(project / 'StudyA')
win.set_active_study('StudyA')
win._on_mode_selected('scrna')
assert link.folder() == str(project / 'StudyA'), link.folder()
assert link._folder_btn.text() == 'Open study folder'
assert [g.text() for g in link._workflow_steps._group_labels] == ['DATA PREPARATION', 'ANALYSIS']
win._on_mode_selected('de')
assert [g.text() for g in link._workflow_steps._group_labels] == ['DATA', 'ANALYSIS', 'REPORT']
win._on_mode_selected('meta')
assert link._folder_btn.text() == 'Open project folder'
assert [g.text() for g in link._workflow_steps._group_labels] == ['DATA', 'ANALYSIS', 'REPORT']
assert not link.isHidden()
for empty in ('compare', 'figures', 'home', 'project'):  # no steps: no sidebar
    win._on_mode_selected(empty)
    assert link.isHidden(), empty
win._on_mode_selected('scrna')
assert not link.isHidden()
sys.stdout.write('WINDOW_OK\\n')
sys.stdout.flush()
os._exit(0)
'''


def test_the_link_follows_the_page_in_front(tmp_path):
    """Study pages open the active study's folder; Meta opens the project's.
    Project, Methods comparison, Figures and Home have no sidebar."""
    import subprocess
    import sys
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run(
        [sys.executable, '-c', _WINDOW.format(root=root, tmp=str(tmp_path))],
        capture_output=True, text=True, timeout=180)
    assert 'WINDOW_OK' in out.stdout, out.stderr[-3000:]
