"""One dataset in memory: a load in single-cell analysis or DE frees the other
workspace's copy, and the user is warned first (ADR-020 5c)."""
from __future__ import annotations

import os
import subprocess
import sys

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def test_a_declined_load_waits_for_load_it_here(app, tmp_path, monkeypatch):
    from kosmic.gui.de_analysis.workspace import DEWorkspace
    ws = DEWorkspace()
    page = ws.setup_page
    asked = []
    ws.confirm_load = lambda path: asked.append(path) or False
    started = []
    monkeypatch.setattr(page, '_CountsLoadWorker', None, raising=False)
    monkeypatch.setattr(
        "kosmic.gui.de_analysis.pages.setup_page.run_worker",
        lambda worker, **kw: started.append(worker))
    path = str(tmp_path / "Chaffin.h5ad")
    page._start_load(path)
    assert asked == [path] and started == []
    ov = page._overview
    assert not ov.message.isHidden() and "not loaded here" in ov.message.title.text()
    assert not page._load_here_btn.isHidden()
    page._start_load(path)                    # the automatic load again: not asked twice
    assert asked == [path] and started == []
    page._load_here_btn.click()               # the user asks for it: no second question
    assert asked == [path] and len(started) == 1
    assert ov.is_loading()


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
asked = []
answer = []
def choose(parent, title, text, options, escape=None):
    asked.append((title, text, list(options)))
    return options[0] if answer[-1] == 'load' else escape
main.dialogs.choose = choose
import faulthandler
faulthandler.dump_traceback_later(60, exit=True)
from PyQt6.QtWidgets import QMessageBox
def _no_box(*a, **k):
    raise AssertionError(f"unexpected dialog: {{a[1:3]}}")
for name in ('information', 'warning', 'critical', 'question'):
    setattr(QMessageBox, name, staticmethod(_no_box))
win = main.AppWindow()
from kosmic.paths import scaffold_study
scaffold_study(tmp / 'P' / 'S1')
win.set_project_directory(str(tmp / 'P'))
win.set_active_study('S1')
scrna, de = win._scrna_workspace, win._de_workspace
import anndata, numpy as np
tiny = lambda: anndata.AnnData(np.zeros((3, 2), dtype=np.float32))
held = tmp / 'Chaffin.h5ad'
held.write_bytes(b'x')

# Nothing held elsewhere: no question.
answer.append('load')
assert de.confirm_load(str(held)) and asked == []

# Single-cell holds a study: DE asks, naming what is freed.
scrna.current_adata = tiny()
scrna.current_h5ad_path = str(held)
assert de.confirm_load(str(held)) is True
title, text, options = asked[-1]
assert 'Single-cell analysis has Chaffin.h5ad loaded' in text, text
assert 'reloads it' in text and options == ['Load in differential expression',
                                            'Stay in single-cell analysis']

# Staying: no load, back to single-cell.
answer.append('stay')
assert de.confirm_load(str(held)) is False
app.processEvents()
assert win._stack.currentIndex() == main.PAGE_SCRNA

# Unsaved Inspect setup is named, and staying goes to Inspect.
scrna.inspect_tab._setup_is_dirty = lambda: True
assert de.confirm_load(str(held)) is False
title, text, options = asked[-1]
assert 'not saved' in text and options[1] == 'Go to Inspect'
app.processEvents()
assert scrna.stack.currentWidget() is scrna.inspect_tab

# The other way: DE holds a study it loaded; single-cell asks.
scrna.current_adata = None
de.current_adata = tiny()
de._manual_load = True
de.h5ad_path = str(held)
answer.append('load')
assert scrna.confirm_load(str(held)) is True
assert asked[-1][2][0] == 'Load in single-cell analysis'

# The freed workspace says why when it reloads.
scrna.current_adata = tiny()
scrna.release_dataset = lambda message='': True
win._on_de_dataset_loaded(str(tmp / 'Guo.h5ad'))
assert scrna.release_note == 'It was freed when differential expression loaded Guo.h5ad'
sys.stdout.write('WINDOW_OK\\n')
sys.stdout.flush()
os._exit(0)
'''


def test_the_main_window_asks_before_freeing_the_other_copy(tmp_path):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run(
        [sys.executable, '-c', _WINDOW.format(root=root, tmp=str(tmp_path))],
        capture_output=True, text=True, timeout=180)
    assert 'WINDOW_OK' in out.stdout, out.stderr[-3000:]
