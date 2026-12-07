"""Test-wide settings.

pandas copy-on-write is the default from pandas 3, where `to_numpy()` on a
column can return a read-only view; code that writes into such an array
passes with pandas 2 and fails in CI. Switching it on under pandas 2 makes
local runs behave the same way.

Every test waits for the figure previews it started before the next one
runs, so a render from one test does not finish (and draw, or report)
during another.

A Python error raised inside a Qt method (a paintEvent, a sizeHint, a slot)
fails the test that raised it, with its traceback. Left to PyQt, such an
error aborts the whole process: under pytest the traceback is lost with the
captured output, and in CI the crashed worker left the job hanging.
"""
import sys
import traceback

import pandas as pd
import pytest

if int(pd.__version__.split('.')[0]) < 3:
    pd.options.mode.copy_on_write = True


_qt_errors: list[str] = []


def _record_error(kind, value, tb):
    # PyQt calls sys.excepthook for an error in a Qt method and, because the
    # hook is no longer Python's default, does not abort.
    text = ''.join(traceback.format_exception(kind, value, tb))
    _qt_errors.append(text)
    sys.__stderr__.write(text)


sys.excepthook = _record_error


@pytest.fixture(autouse=True)
def _fail_on_errors_inside_qt():
    _qt_errors.clear()
    yield
    if _qt_errors:
        errors, _qt_errors[:] = list(_qt_errors), []
        pytest.fail('Python error inside a Qt method:\n\n' + '\n'.join(errors),
                    pytrace=False)


@pytest.fixture(autouse=True)
def _wait_for_figure_renders():
    yield
    # Only when a test has loaded the figure pages: importing them here
    # would bring Qt into every test.
    base = sys.modules.get('kosmic.gui.figure_export.pages._base')
    if base is not None:
        base.wait_for_renders()
