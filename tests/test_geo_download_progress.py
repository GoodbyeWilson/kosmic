"""The GEO download's progress bar for files over 2 GB.

GSE213020_RAW.tar is 20.2 GB. Its byte counts went through a signal
declared 'int', a 32-bit C++ int, and arrived negative; the page took that
for an unknown size and put the bar in busy mode, where it stayed moving
after 'Download complete'.
"""
from __future__ import annotations

import os

import pytest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

SIZE = 20_200_000_000          # GSE213020_RAW.tar


@pytest.fixture(scope='module')
def app():
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


@pytest.fixture
def page(app, tmp_path):
    from kosmic.gui.intake.geo_page import GeoImportPage
    return GeoImportPage(lambda: tmp_path, lambda *_: None, lambda: None)


def test_byte_counts_over_2_gb_arrive_intact(app):
    from kosmic.gui.intake.workers import DownloadWorker
    w = DownloadWorker('https://example.org/x', 'x')
    got = []
    w.bytes_progress.connect(lambda a, b: got.append((a, b)))
    w.bytes_progress.emit(SIZE // 2, SIZE)
    assert got == [(SIZE // 2, SIZE)]


def test_the_bar_shows_progress_and_stops_when_the_download_ends(page):
    bar = page.progress_bar
    page._on_progress(SIZE // 2, SIZE)
    assert (bar.maximum(), bar.value()) == (100, 50)
    page._on_progress(10, 0)                    # a server that sends no size
    assert bar.maximum() == 0                   # busy
    page._on_download_done("Downloaded: x")
    assert (bar.maximum(), bar.value()) == (100, 100)
    page._on_progress(10, 0)
    page._settle_progress(0)                    # as on failure
    assert (bar.maximum(), bar.value()) == (100, 0)


def test_button_labels_show_one_ampersand(page):
    from PyQt6.QtGui import QKeySequence
    from PyQt6.QtWidgets import QPushButton
    btn = page.download_btn
    assert btn.text() == 'Download && Import'           # '&&' is drawn as '&'
    assert isinstance(btn, QPushButton) and btn.shortcut() == QKeySequence()
