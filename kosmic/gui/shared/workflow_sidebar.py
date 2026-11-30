# The left pane of the main window: what the page works on (the dataset
# context: a study and its size, or the project), the visible workspace's
# workflow steps, and a link that opens the study's (or project's) folder in
# the file manager. KOSMIC manages the files; the pane does not show them.
from __future__ import annotations

import os
import subprocess
import sys

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QCursor, QPainter, QColor
from PyQt6.QtWidgets import QLabel, QPushButton, QVBoxLayout, QWidget

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.borderless import borderless
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.workflow import WorkflowSteps


def open_in_file_manager(path: str) -> None:
    """Open ``path`` (a folder) in Explorer, Finder or the desktop's file manager."""
    if sys.platform == "win32":
        os.startfile(path)  # noqa: S606 -- a local folder chosen by KOSMIC
    elif sys.platform == "darwin":
        subprocess.Popen(["open", path])
    else:
        subprocess.Popen(["xdg-open", path])


class WorkflowSidebar(QWidget):
    """Dataset context, workflow steps, then (at the foot) "Open study
    folder"."""

    step_clicked = pyqtSignal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumWidth(220)
        self._folder: str | None = None

        layout = borderless(QVBoxLayout, self)

        self._context = QWidget()
        self._context.setAttribute(Qt.WidgetAttribute.WA_StyledBackground)
        self._context.setProperty("role", "dataset_context")
        ctx = QVBoxLayout(self._context)
        ctx.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
        ctx.setSpacing(2)
        self._context_title = QLabel("")
        self._context_title.setProperty("role", "context_title")
        ctx.addWidget(self._context_title)
        self._context_detail = QLabel("")
        self._context_detail.setProperty("role", "context_detail")
        ctx.addWidget(self._context_detail)
        self._context.hide()
        layout.addWidget(self._context)

        self._workflow_steps = WorkflowSteps()
        self._workflow_steps.step_clicked.connect(self.step_clicked.emit)
        layout.addWidget(self._workflow_steps)
        layout.addStretch()

        self._folder_btn = QPushButton()
        self._folder_btn.setProperty("role", "sidebar_link")
        self._folder_btn.setFlat(True)
        self._folder_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self._folder_btn.clicked.connect(self._open_folder)
        self._folder_btn.hide()
        layout.addWidget(self._folder_btn)

    # ---- dataset context -------------------------------------------------------
    def set_context(self, title, detail: str = ""):
        """What the page works on: e.g. ("Chaffin", "357,437 cells ·
        36,492 genes"). Hidden when 'title' is empty."""
        self._context_title.setText(title or "")
        self._context_detail.setText(detail)
        self._context_detail.setVisible(bool(detail))
        self._context.setVisible(bool(title))

    # ---- workflow ------------------------------------------------------------
    def set_workflow_steps(self, steps, groups=None):
        self._workflow_steps.set_steps(steps, groups)

    def set_active_step(self, index: int):
        self._workflow_steps.set_active(index)

    def set_step_complete(self, index: int, complete: bool = True):
        self._workflow_steps.set_complete(index, complete)

    # ---- folder link -----------------------------------------------------------
    def set_folder(self, path, label: str = "Open study folder"):
        """The folder the link opens; hidden when there is none."""
        self._folder = str(path) if path else None
        self._folder_btn.setText(label)
        self._folder_btn.setToolTip(self._folder or "")
        self._folder_btn.setVisible(self._folder is not None)
        self._refresh_folder_icon()

    def folder(self) -> str | None:
        return self._folder

    def _open_folder(self):
        if self._folder and os.path.isdir(self._folder):
            open_in_file_manager(self._folder)

    def _refresh_folder_icon(self):
        self._folder_btn.setIcon(make_icon("folder-open", get_color('fg_secondary'), 16))

    # ---- painting / theme ------------------------------------------------------
    def paintEvent(self, event):
        p = QPainter(self)
        p.fillRect(self.rect(), QColor(get_color('bg_secondary')))
        p.end()
        super().paintEvent(event)

    def refresh_theme(self):
        self._workflow_steps.refresh_theme()
        for w in (self._context, self._context_title, self._context_detail):
            w.style().unpolish(w)
            w.style().polish(w)
        self._folder_btn.style().unpolish(self._folder_btn)
        self._folder_btn.style().polish(self._folder_btn)
        self._refresh_folder_icon()
        self.update()
