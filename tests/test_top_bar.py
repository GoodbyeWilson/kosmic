"""The main window's top bar: the workspaces as tabs across the top, and the
project, settings and help menus that replaced the menu bar."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.fixture
def bar(app):
    from kosmic.gui.shared.top_bar import TopBar
    return TopBar()


def test_the_tabs_are_home_then_the_workspaces_in_order(bar):
    assert [t.label for t in bar._tabs.values()] == [
        'Home', 'Project overview', 'Single-cell analysis',
        'Differential expression', 'Meta-analysis', 'Methods comparison',
        'Figures']


def test_a_click_selects_one_tab(bar):
    seen = []
    bar.mode_selected.connect(seen.append)
    bar._tabs['de'].clicked.emit()
    assert seen == ['de'] and bar._tabs['de'].is_active()
    bar.set_active('home')                      # Home is a tab like the rest
    assert [k for k, t in bar._tabs.items() if t.is_active()] == ['home']
    seen.clear()
    bar._tabs['home'].clicked.emit()
    assert seen == ['home']


def test_a_dropped_bar_is_deleted_at_once_not_by_the_garbage_collector(app):
    """A bar in a reference cycle (a connected lambda that refers to it) is
    deleted by the garbage collector at an arbitrary allocation, which can
    be inside the paint event of one of its own buttons: the process then
    crashes with an access violation."""
    import gc
    from PyQt6 import sip
    from kosmic.gui.shared.top_bar import TopBar
    gc.collect()
    gc.disable()
    try:
        bar = TopBar()
        bar.show()
        button = bar._project_btn
        del bar
        assert sip.isdeleted(button)
    finally:
        gc.enable()


def test_the_logo_opens_home(bar):
    seen = []
    bar.home_clicked.connect(lambda: seen.append(True))
    bar._logo.clicked.emit()
    assert seen


def test_the_project_button_names_the_project(bar):
    assert bar._project_btn.text() == 'No project selected'
    assert bar._project_btn.CAPTION == 'Current project'
    bar.set_project_name('DCM project')
    assert bar._project_btn.text() == 'DCM project'
    bar.set_project_name('x' * 200, 'D:/projects/' + 'x' * 200)
    assert bar._project_btn.text().endswith('…')
    # Once the theme is applied (by any earlier test), a tooltip with a line
    # over 80 characters is stored as wrapped rich text (theme._TooltipWrapper);
    # compare the text it shows, not the markup.
    from PyQt6.QtGui import QTextDocument
    doc = QTextDocument()
    doc.setHtml(bar._project_btn.toolTip())
    assert doc.toPlainText().startswith('D:/projects/')
    # It looks like a control, not a tab: outlined, with a down arrow, and
    # sits after Home, before the divider and the workspace tabs.
    assert bar._project_btn.property('project_menu') is True
    bar.show()
    bar.resize(2000, bar.HEIGHT)
    assert (bar._logo.geometry().right() < bar._tabs['home'].geometry().left()
            < bar._project_btn.geometry().left()
            < bar._divider.geometry().left()
            < bar._tabs['project'].geometry().left())
    assert bar._project_btn.height() <= bar.HEIGHT


def test_the_tabs_drop_their_labels_when_the_window_is_narrow(bar):
    bar.show()                                  # a hidden widget gets no resize events
    bar.resize(4000, bar.HEIGHT)
    assert not any(t._compact for t in bar._tabs.values())
    bar.resize(1000, bar.HEIGHT)                # the window's minimum width
    assert all(t._compact for t in bar._tabs.values())
    assert bar.minimumSizeHint().width() <= 1000
    bar.resize(4000, bar.HEIGHT)
    assert not any(t._compact for t in bar._tabs.values())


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
# Not the user's settings: nothing is reopened, and opening a project
# below does not become their last or recent project.
main.QSettings = lambda *a: QSettings(str(tmp / 'settings.ini'), QSettings.Format.IniFormat)
win = main.AppWindow()
assert win.menuBar().actions() == []
bar = win._top_bar
texts = lambda menu: [a.text() for a in menu.actions() if a.text()]
assert texts(bar.settings_menu) == ['Plot settings...', 'Dark theme'], texts(bar.settings_menu)
assert texts(bar.help_menu) == ['Help on this page', 'Offline help browser',
                                'Output log', 'About KOSMIC'], texts(bar.help_menu)
assert texts(bar.project_menu) == ['Open project...', 'New project...',
                                   'All projects...'], texts(bar.project_menu)
shortcuts = {{a.shortcut().toString() for a in win.actions()}}
assert {{'Ctrl+O', 'Ctrl+,', 'F1', 'Ctrl+Q'}} <= shortcuts, shortcuts

first, second = tmp / 'First project', tmp / 'Second project'
for p in (first, second):
    p.mkdir()
win.set_project_directory(str(first))
win.set_project_directory(str(second))
assert bar._project_btn.text() == 'Second project'
win._fill_project_menu()
assert texts(bar.project_menu) == ['Recent', 'First project',
                                   'Open project...', 'New project...',
                                   'All projects...'], texts(bar.project_menu)
# Folders that are gone are left out; a name used twice shows its parent.
other = tmp / 'elsewhere' / 'First project'
other.mkdir(parents=True)
recents = [str(other), str(second), str(tmp / 'gone'), str(first)]
win.settings.setValue('kosmic/recent_projects', recents)
win._fill_project_menu()
assert texts(bar.project_menu) == [
    'Recent', f'First project  ({{other.parent}})', f'First project  ({{tmp}})',
    'Open project...', 'New project...', 'All projects...'], texts(bar.project_menu)

dark = win._is_dark
win._dark_theme_action.trigger()
assert win._is_dark is (not dark) and win._dark_theme_action.isChecked() is (not dark)
sys.stdout.write('WINDOW_OK\\n')
sys.stdout.flush()
os._exit(0)
'''


def test_the_window_menus_live_in_the_top_bar(tmp_path):
    """No menu bar; the project, settings and help menus hold what the File,
    View and Help menus did, and the shortcuts still work. Run in a fresh
    process, as the launch smoke test is."""
    import subprocess
    import sys
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run(
        [sys.executable, '-c', _WINDOW.format(root=root, tmp=str(tmp_path))],
        capture_output=True, text=True, timeout=180)
    assert 'WINDOW_OK' in out.stdout, out.stderr[-3000:]


def test_the_window_buttons_show_only_when_the_bar_is_the_title_bar(bar):
    buttons = bar._window_buttons
    assert [b.kind for b in buttons] == ['minimise', 'maximise', 'close']
    assert all(b.isHidden() for b in buttons)
    bar.show_window_buttons(True)
    assert not any(b.isHidden() for b in buttons)
    seen = []
    bar.minimise_clicked.connect(lambda: seen.append('min'))
    bar.maximise_clicked.connect(lambda: seen.append('max'))
    bar.close_clicked.connect(lambda: seen.append('close'))
    for b in buttons:
        b.clicked.emit()
    assert seen == ['min', 'max', 'close']
    bar.set_maximised(True)
    assert buttons[1].kind == 'restore'
    bar.set_maximised(False)
    assert buttons[1].kind == 'maximise'


def test_the_bars_empty_space_is_the_title_bar(app):
    """Windows drags the window by the bar's empty space and resizes it by
    its edges; the tabs and buttons stay clickable."""
    from PyQt6.QtCore import QPoint
    from PyQt6.QtWidgets import QVBoxLayout, QWidget
    from kosmic.gui.shared import window_frame
    from kosmic.gui.shared.top_bar import TopBar
    win = QWidget()
    bar = TopBar()
    lay = QVBoxLayout(win)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.addWidget(bar)
    lay.addWidget(QWidget(), 1)
    win.resize(2400, 800)
    win.show()
    app.processEvents()
    frame = window_frame.WindowsFrame.__new__(window_frame.WindowsFrame)
    frame._window, frame._title_bar = win, bar   # the hit test needs no Windows calls
    at = lambda w, x, y: w.mapToGlobal(QPoint(x, y))  # noqa: E731
    gap = (bar._tabs['figures'].geometry().right()
           + bar._settings_btn.geometry().left()) // 2  # between the tabs and the menus
    assert frame.hit_test(at(bar, gap, bar.height() // 2)) == window_frame._HTCAPTION
    assert frame.hit_test(at(bar._tabs['de'], 5, 5)) == window_frame._HTCLIENT
    assert frame.hit_test(at(bar._logo, 5, 5)) == window_frame._HTCLIENT
    assert frame.hit_test(at(win, 500, 2)) == window_frame._HTTOP
    assert frame.hit_test(at(win, 2, 400)) == window_frame._HTLEFT
    assert frame.hit_test(at(win, win.width() - 2, 798)) == window_frame._HTBOTTOMRIGHT
    assert frame.hit_test(at(win, 900, 500)) == window_frame._HTCLIENT
    win.close()
