"""The bottom of the main window: the workspace status is one line in the
status bar, and the output log is a window of its own, opened from the
status bar's Output button, which is marked when a failure is logged."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def test_the_output_log_is_a_window_that_records_while_hidden(app):
    from kosmic.gui.shared.output_panel import OutputPanel
    panel = OutputPanel()
    assert panel.isWindow() and not panel.isVisible()
    panel.log("Project loaded")
    panel.log("Gene DE finished\nsecond line")
    assert "Gene DE finished\nsecond line" in panel.text()
    seen = []
    panel.visibility_changed.connect(seen.append)
    panel.toggle_window()
    assert panel.isVisible() and seen == [True]
    panel.toggle_window()
    assert not panel.isVisible() and seen == [True, False]
    panel.copy_all()
    assert "Project loaded" in app.clipboard().text()
    panel.clear()
    assert panel.text() == ""


@pytest.mark.parametrize('message, problem', [
    ("Import failed: no counts matrix", True),
    ("Error reading Chaffin.h5ad", True),
    ("Traceback (most recent call last):", True),
    ("Gene DE finished: 1,204 genes at FDR 5%", False),
    ("Project: New_QC_DecontX", False),
])
def test_failures_are_recognised(app, message, problem):
    from kosmic.gui.shared.output_panel import OutputPanel, is_problem
    assert is_problem(message) is problem
    panel = OutputPanel()
    seen = []
    panel.problem_logged.connect(seen.append)
    panel.log(message)
    assert seen == ([message.splitlines()[0]] if problem else [])


def test_the_status_is_one_line(app):
    from kosmic.gui.shared.workflow import StepStatusPanel
    status = StepStatusPanel()
    status.update_status("<b>Project:</b> DCM<br>5 of 5 studies ready\nnext", "success")
    assert status._status_label.text() == "<b>Project:</b> DCM · 5 of 5 studies ready · next"
    assert status._status_label.property("role") == "status_success"
    assert status.progress_bar.height() == 6
    bar = status.progress_bar
    assert bar.isHidden()                       # nothing running
    bar.setValue(40)
    assert not bar.isHidden()
    bar.setValue(100)
    assert bar.isHidden()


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
win = main.AppWindow()
win.resize(1400, 900)
win.show()
app.processEvents()
out, status, btn = win._output_panel, win._status_panel, win._output_btn
assert status.parent() is win.statusBar() and btn.parent() is win.statusBar()
assert win._sidebar.findChildren(type(status)) == []
assert not out.isVisible() and out.isWindow(), 'the log is not in the layout'
assert win._splitter.widget(1) is win._stack, 'nothing below the pages'

out.log("Import failed: no counts matrix")
assert btn.property("attention") is True
assert "Import failed: no counts matrix (see Output)" in status._status_label.text()
btn.click()
app.processEvents()
assert out.isVisible() and btn.property("attention") is False
out.log("Error again")                          # the log is open: no mark
assert btn.property("attention") is False
btn.click()
app.processEvents()
assert not out.isVisible()
shortcuts = {{a.shortcut().toString() for a in win.actions()}}
assert 'Ctrl+`' in shortcuts, shortcuts
sys.stdout.write('WINDOW_OK\\n')
sys.stdout.flush()
os._exit(0)
'''


def test_the_window_puts_them_at_the_bottom(tmp_path):
    import subprocess
    import sys
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run(
        [sys.executable, '-c', _WINDOW.format(root=root, tmp=str(tmp_path))],
        capture_output=True, text=True, timeout=180)
    assert 'WINDOW_OK' in out.stdout, out.stderr[-3000:]
