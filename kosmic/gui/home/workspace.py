# Home workspace -- KOSMIC's start page, an application page (not a
# project's): showing it leaves the open project open.
#
#   1. Welcome: what KOSMIC is for; New project (the New project wizard),
#      Open project, and the recent projects with their folders.
#   2. Getting started: the routes through KOSMIC, one row each (its
#      icon, its name and the route in one line), to read, not to click;
#      and Open help for the detail.
# Shown at start, and reached from Home in the top bar (or the logo, or
# "All projects..." in the project menu).
from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QCursor, QFontMetrics
from PyQt6.QtWidgets import (
    QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea, QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import PrimaryButton, SecondaryButton, SecondaryLabel


# The routes through KOSMIC: (icon, title, the route in one line).
_ROUTES = (
    ("umap", "Analyse one study",
     "New project → Single-cell analysis → Differential expression → Figures"),
    ("layers", "Compare several studies",
     "Analyse each study → Meta-analysis → Figures"),
    ("merge", "Name the cell types the same way in every study",
     "Create atlas → Name its cell types once → Copy the names to each study"),
    ("forest-plot", "Combine results you already have",
     "Add your differential expression tables → Meta-analysis"),
)


class _Row(QPushButton):
    """One row of a list: an icon, a title over one line of detail, an
    optional note and, if it can be clicked, an arrow. A row that cannot
    be clicked has no arrow, no hover and no hand cursor."""

    _DETAIL_WIDTH = 560

    def __init__(self, icon: str, title: str, detail: str, note: str = "",
                 clickable: bool = True):
        super().__init__()
        self._icon_name = icon
        self._clickable = clickable
        self.setProperty("role", "recent_project" if clickable else "list_row")
        if clickable:
            self.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        else:
            self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(T.SPACE_MD, T.SPACE_SM, T.SPACE_MD, T.SPACE_SM)
        lay.setSpacing(T.SPACE_MD)
        self._icon = QLabel()
        self._icon.setFixedSize(20, 20)
        lay.addWidget(self._icon)
        text = QVBoxLayout()
        text.setSpacing(0)
        self.name_label = QLabel(title)
        self.name_label.setProperty("role", "recent_project_name")
        text.addWidget(self.name_label)
        self.folder_label = QLabel(QFontMetrics(self.font()).elidedText(
            detail, Qt.TextElideMode.ElideMiddle, self._DETAIL_WIDTH))
        self.folder_label.setProperty("role", "recent_project_folder")
        text.addWidget(self.folder_label)
        lay.addLayout(text, 1)
        self.current_label = QLabel(note)
        self.current_label.setProperty("role", "recent_project_folder")
        self.current_label.setVisible(bool(note))
        lay.addWidget(self.current_label)
        self._arrow = QLabel()
        self._arrow.setFixedSize(16, 16)
        self._arrow.setVisible(clickable)
        lay.addWidget(self._arrow)
        for child in (self._icon, self.name_label, self.folder_label,
                      self.current_label, self._arrow):
            child.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.refresh_theme()

    def refresh_theme(self) -> None:
        self._icon.setPixmap(make_icon(self._icon_name, get_color('accent_primary'), 20)
                             .pixmap(20, 20))
        self._arrow.setPixmap(make_icon("chevron-right", get_color('fg_secondary'), 16)
                              .pixmap(16, 16))


def _row_list() -> tuple[QFrame, QVBoxLayout]:
    """The bordered list the rows sit in."""
    frame = QFrame()
    frame.setProperty("role", "recent_projects")
    lay = QVBoxLayout(frame)
    lay.setContentsMargins(T.SPACE_XS, T.SPACE_XS, T.SPACE_XS, T.SPACE_XS)
    lay.setSpacing(2)
    return frame, lay


class _RecentProject(_Row):
    """One recent project: its name, the folder it is in, and "Open now"
    on the one that is open."""

    def __init__(self, path: str, current: bool):
        super().__init__("folder", Path(path).name, str(Path(path).parent),
                         "Open now" if current else "")
        self.path = path
        self.setToolTip(path)


def _same_folder(a: str, b: str) -> bool:
    return os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


class HomeWorkspace(QWidget):
    """KOSMIC's start page: what KOSMIC is for, new, open and recent
    projects, then getting started (the routes, and the help)."""

    new_project_clicked = pyqtSignal()
    open_project_clicked = pyqtSignal()
    recent_project_clicked = pyqtSignal(str)    # absolute path
    help_clicked = pyqtSignal()

    RECENT_LIMIT = 8

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._recent_rows: list[_RecentProject] = []
        self._build_ui()

    def _build_ui(self) -> None:
        # Scrollable, so smaller windows still reach the routes.
        scroll = QScrollArea(self)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)

        body = QWidget()
        scroll.setWidget(body)

        # One centred column, no wider than reads well.
        page = QHBoxLayout(body)
        page.setContentsMargins(T.SPACE_XL, T.SPACE_XL, T.SPACE_XL, T.SPACE_XL)
        page.addStretch(1)
        column = QWidget()
        column.setMaximumWidth(820)
        page.addWidget(column, 100)
        page.addStretch(1)
        outer = QVBoxLayout(column)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(T.SPACE_MD)

        # ---- Welcome and projects -----------------------------------------
        welcome = QLabel("Welcome to KOSMIC")
        welcome.setProperty("role", "section_heading")
        outer.addWidget(welcome)
        purpose = SecondaryLabel(
            "KOSMIC analyses single-cell RNA-seq data: it finds the cell "
            "types, the genes that differ between conditions, and which "
            "changes agree across studies. Your work is kept in projects; "
            "a project holds one or more studies.")
        purpose.setWordWrap(True)
        outer.addWidget(purpose)
        buttons = QHBoxLayout()
        buttons.setSpacing(T.SPACE_SM)
        self.new_btn = PrimaryButton("New project...")
        self.new_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self.new_btn.clicked.connect(self.new_project_clicked.emit)
        buttons.addWidget(self.new_btn)
        self.open_btn = SecondaryButton("Open project...")
        self.open_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self.open_btn.clicked.connect(self.open_project_clicked.emit)
        buttons.addWidget(self.open_btn)
        buttons.addStretch()
        outer.addLayout(buttons)

        outer.addSpacing(T.SPACE_SM)
        recent_title = QLabel("Recent projects")
        recent_title.setProperty("role", "card_subtitle")
        outer.addWidget(recent_title)
        self._recent_list, self._recent_layout = _row_list()
        outer.addWidget(self._recent_list)
        self._no_recents = SecondaryLabel("No recent projects yet.")
        outer.addWidget(self._no_recents)
        self.set_recent_projects([])
        outer.addSpacing(T.SPACE_XL)

        # ---- Getting started: the routes, and the help --------------------
        wf_row = QHBoxLayout()
        wf_header = QLabel("Getting started")
        wf_header.setProperty("role", "card_title")
        wf_row.addWidget(wf_header)
        wf_row.addStretch()
        self._help_link = QPushButton("Open help")
        self._help_link.setProperty("role", "link_accent")
        self._help_link.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self._help_link.setToolTip("The KOSMIC help: every page, step by step")
        self._help_link.clicked.connect(self.help_clicked.emit)
        wf_row.addWidget(self._help_link)
        outer.addLayout(wf_row)
        routes, routes_lay = _row_list()
        self._route_rows: list[_Row] = []
        for icon, title, route in _ROUTES:
            row = _Row(icon, title, route, clickable=False)
            routes_lay.addWidget(row)
            self._route_rows.append(row)
        outer.addWidget(routes)

        outer.addStretch(1)

        # Mount the scroller as this widget's only child.
        wrap = QVBoxLayout(self)
        wrap.setContentsMargins(0, 0, 0, 0)
        wrap.addWidget(scroll)

    def set_recent_projects(self, paths, current: Optional[str] = None) -> None:
        """The recent projects: folders that still exist, newest first, the
        open one marked."""
        for row in self._recent_rows:
            row.deleteLater()
        self._recent_rows = []
        shown: list[str] = []
        for path in paths:
            if not path or not Path(path).is_dir():
                continue
            if any(_same_folder(path, p) for p in shown):
                continue
            shown.append(str(path))
        for path in shown[: self.RECENT_LIMIT]:
            row = _RecentProject(path, bool(current) and _same_folder(path, current))
            row.clicked.connect(lambda _c=False, p=path: self.recent_project_clicked.emit(p))
            self._recent_layout.addWidget(row)
            self._recent_rows.append(row)
        self._recent_list.setVisible(bool(self._recent_rows))
        self._no_recents.setVisible(not self._recent_rows)

    def refresh_theme(self) -> None:
        for row in self._recent_rows + self._route_rows:
            row.refresh_theme()

    def iter_completed_steps(self):
        return iter(())
