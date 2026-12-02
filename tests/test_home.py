"""Home: the place for projects -- New project, Open project and the
recent projects -- above the workflow walkthroughs."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.fixture
def home(app):
    from kosmic.gui.home import HomeWorkspace
    w = HomeWorkspace()
    yield w
    w.deleteLater()


def test_new_and_open_are_buttons_on_home(home):
    asked = []
    home.new_project_clicked.connect(lambda: asked.append("new"))
    home.open_project_clicked.connect(lambda: asked.append("open"))
    home.new_btn.click()
    home.open_btn.click()
    assert asked == ["new", "open"]


def test_recent_projects_exist_once_and_the_open_one_is_marked(home, tmp_path):
    a, b = tmp_path / "Heart", tmp_path / "Lung"
    a.mkdir()
    b.mkdir()
    home.set_recent_projects([str(a), str(tmp_path / "gone"), str(b), str(a).upper()],
                             current=str(b))
    rows = home._recent_rows
    assert [r.name_label.text() for r in rows] == ["Heart", "Lung"]
    assert rows[0].toolTip() == str(a) and rows[0].folder_label.text()
    assert [r.current_label.isHidden() for r in rows] == [True, False]
    opened = []
    home.recent_project_clicked.connect(opened.append)
    rows[1].click()
    assert opened == [str(b)]
    home.set_recent_projects([])
    assert home._recent_list.isHidden() and not home._no_recents.isHidden()


_WINDOW = '''
import os, sys
from pathlib import Path
os.environ['QT_QPA_PLATFORM'] = 'offscreen'
sys.path.insert(0, {root!r})
from PyQt6.QtCore import QSettings
from PyQt6.QtWidgets import QApplication
app = QApplication(sys.argv[:1])
import main
tmp = Path({tmp!r})
main.QSettings = lambda *a: QSettings(str(tmp / 'settings.ini'), QSettings.Format.IniFormat)
project = tmp / 'Heart'
project.mkdir()
win = main.AppWindow()
# No project: KOSMIC starts on Home.
assert win._stack.currentIndex() == main.PAGE_HOME
win.settings.setValue('kosmic/recent_projects', [str(project)])
win._refresh_home_recents()
home = win._home_workspace
home._recent_rows[0].click()
# A recent project opens on its Project overview.
assert win.current_project_dir == project
assert win._stack.currentIndex() == main.PAGE_PROJECT
assert win._top_bar._tabs['project'].label == 'Project overview'
# "All projects..." in the project menu goes back to Home, the open
# project marked there.
win._fill_project_menu()
next(a for a in win._top_bar.project_menu.actions() if a.text() == 'All projects...').trigger()
assert win._stack.currentIndex() == main.PAGE_HOME
assert not home._recent_rows[0].current_label.isHidden()
# Home is highlighted, and going there left the project open.
assert win._top_bar._tabs['home'].is_active()
assert win.current_project_dir == project
sys.stdout.write('WINDOW_OK\\n')
sys.stdout.flush()
os._exit(0)
'''


def test_home_opens_projects_and_the_menu_returns_to_it(tmp_path):
    import subprocess
    import sys
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run(
        [sys.executable, '-c', _WINDOW.format(root=root, tmp=str(tmp_path))],
        capture_output=True, text=True, timeout=180)
    assert 'WINDOW_OK' in out.stdout, out.stderr[-3000:]


def test_home_welcomes_and_gets_started(home):
    """Home is an application page: a welcome, the projects, and getting
    started (the routes, each with its icon and one line, and the help)."""
    from PyQt6.QtWidgets import QLabel
    texts = {lbl.text() for lbl in home.findChildren(QLabel)}
    assert {"Welcome to KOSMIC", "Recent projects", "Getting started",
            "Analyse one study"} <= texts
    assert not any("folder" in t and "subfolder" in t for t in texts)
    asked = []
    home.help_clicked.connect(lambda: asked.append("help"))
    home._help_link.click()
    assert asked == ["help"]
    # The routes are to read: no arrow, nothing to click, nothing unfolds.
    from PyQt6.QtCore import Qt
    assert len(home._route_rows) == 4
    for row in home._route_rows:
        assert row._arrow.isHidden()
        assert row.testAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
