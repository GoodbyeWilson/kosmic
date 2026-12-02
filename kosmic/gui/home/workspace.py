# Home workspace -- KOSMIC's start page, an application page (not a
# project's): showing it leaves the open project open.
#
#   1. Welcome: what KOSMIC is for; New project (the New project wizard),
#      Open project, and the recent projects with their folders.
#   2. Getting started: the routes through KOSMIC, each with its icon, a
#      one-line description and its steps (the first, one study, is open),
#      and the help.
# Shown at start, and reached from Home in the top bar (or the logo, or
# "All projects..." in the project menu).
from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

from PyQt6.QtCore import QSize, Qt, pyqtSignal
from PyQt6.QtGui import QCursor, QFontMetrics
from PyQt6.QtWidgets import (
    QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea, QSizePolicy,
    QToolButton, QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import PrimaryButton, SecondaryButton, SecondaryLabel


_WORKFLOWS = (
    {
        'id': 'one',
        'icon': 'umap',
        'title': 'Analyse one study',
        'summary': (
            'Clean the data, group the cells and name the cell types, then '
            'find the genes that differ between the two groups (for '
            'example disease and control) in each cell type.'
        ),
        'flow': (
            ('folder-open', 'New project'),
            ('umap',        'Single-cell\nanalysis'),
            ('volcano',     'Differential\nexpression'),
            ('image',       'Figures'),
        ),
        'steps': (
            'Click New project and add your study.',
            'Open Single-cell analysis and go down the steps on the left, '
            'in order.',
            'Open Differential expression to compare the two groups.',
            'Make figures in Figures.',
        ),
    },
    {
        'id': 'several',
        'icon': 'layers',
        'title': 'Compare several studies',
        'summary': (
            'Analyse each study as above, then use Meta-analysis to see '
            'which genes change in the same direction across the studies.'
        ),
        'flow': (
            ('folder-open', 'New project'),
            ('umap',        'Single-cell\nanalysis\n(each study)'),
            ('volcano',     'Differential\nexpression\n(each study)'),
            ('forest-plot', 'Meta-analysis'),
            ('image',       'Figures'),
        ),
        'steps': (
            'Click New project and add all the studies.',
            'For each study: go through Single-cell analysis, then '
            'Differential expression.',
            'Open Meta-analysis to combine the results.',
            'Make figures in Figures.',
        ),
    },
    {
        'id': 'atlas',
        'icon': 'merge',
        'title': 'Name the cell types the same way in every study',
        'summary': (
            'Join the studies into one atlas, group and name its cells '
            'once, then copy the names back to each study. Use this when '
            'the studies name their cell types differently.'
        ),
        'flow': (
            ('folder-open', 'New project'),
            ('merge',       'Create\natlas'),
            ('cells',       'Name cell\ntypes once'),
            ('split',       'Copy names\nto studies'),
            ('volcano',     'Differential\nexpression'),
        ),
        'steps': (
            'Click New project and add all the studies.',
            'On the Project overview, click Create atlas.',
            'Open the atlas in Single-cell analysis (Manage > Open in '
            'single-cell analysis) and go through the steps.',
            'Back on the Project overview, choose Manage > Propagate labels to '
            'the studies.',
            'Carry on as in Compare several studies, from Differential '
            'expression.',
        ),
    },
    {
        'id': 'existing',
        'icon': 'forest-plot',
        'title': 'Combine results you already have',
        'summary': (
            'Already ran differential expression elsewhere (R, Seurat, '
            "DESeq2)? Put each study's results table in the project and "
            'use Meta-analysis only.'
        ),
        'flow': (
            ('folder-open', 'New project'),
            ('dataset',     'Add results\ntables'),
            ('forest-plot', 'Meta-analysis'),
        ),
        'steps': (
            'Click New project and add one study per results table.',
            "Put each table in that study's folder under "
            'results/de_analysis/statistics/, named '
            '{study}_DE_{method}.csv.',
            'Open Meta-analysis.',
        ),
    },
)


class _RecentProject(QPushButton):
    """One recent project: its name, and the folder it is in."""

    _PATH_WIDTH = 560

    def __init__(self, path: str, current: bool):
        super().__init__()
        self.path = path
        self.setProperty("role", "recent_project")
        self.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self.setToolTip(path)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(T.SPACE_MD, T.SPACE_SM, T.SPACE_MD, T.SPACE_SM)
        lay.setSpacing(T.SPACE_MD)
        self._icon = QLabel()
        self._icon.setFixedSize(20, 20)
        lay.addWidget(self._icon)
        text = QVBoxLayout()
        text.setSpacing(0)
        self.name_label = QLabel(Path(path).name)
        self.name_label.setProperty("role", "recent_project_name")
        text.addWidget(self.name_label)
        self.folder_label = QLabel(QFontMetrics(self.font()).elidedText(
            str(Path(path).parent), Qt.TextElideMode.ElideMiddle, self._PATH_WIDTH))
        self.folder_label.setProperty("role", "recent_project_folder")
        text.addWidget(self.folder_label)
        lay.addLayout(text, 1)
        self.current_label = QLabel("Open now")
        self.current_label.setProperty("role", "recent_project_folder")
        self.current_label.setVisible(current)
        lay.addWidget(self.current_label)
        # An arrow on every row, so the rows read as things to click.
        self._arrow = QLabel()
        self._arrow.setFixedSize(16, 16)
        lay.addWidget(self._arrow)
        for child in (self._icon, self.name_label, self.folder_label,
                      self.current_label, self._arrow):
            child.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.refresh_theme()

    def refresh_theme(self) -> None:
        self._icon.setPixmap(make_icon("folder", get_color('accent_primary'), 20)
                             .pixmap(20, 20))
        self._arrow.setPixmap(make_icon("chevron-right", get_color('fg_secondary'), 16)
                              .pixmap(16, 16))


class _RouteHeader(QToolButton):
    """A route's header: a checkable button laid out like a row (chevron,
    icon, title over a wrapped description), sized by that layout."""

    def sizeHint(self) -> QSize:
        return self.layout().sizeHint() if self.layout() else super().sizeHint()

    def minimumSizeHint(self) -> QSize:
        return QSize(0, self.layout().minimumSize().height()) if self.layout()             else super().minimumSizeHint()

    def hasHeightForWidth(self) -> bool:
        return self.layout() is not None

    def heightForWidth(self, width: int) -> int:
        return self.layout().totalHeightForWidth(width)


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
        self._recent_list = QFrame()
        self._recent_list.setProperty("role", "recent_projects")
        self._recent_layout = QVBoxLayout(self._recent_list)
        self._recent_layout.setContentsMargins(T.SPACE_XS, T.SPACE_XS, T.SPACE_XS, T.SPACE_XS)
        self._recent_layout.setSpacing(2)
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
        outer.addWidget(SecondaryLabel("Pick what you want to do to see its steps."))

        self._route_headers = []
        for entry in _WORKFLOWS:
            outer.addWidget(self._build_walkthrough(entry))

        outer.addStretch(1)

        # Mount the scroller as this widget's only child.
        wrap = QVBoxLayout(self)
        wrap.setContentsMargins(0, 0, 0, 0)
        wrap.addWidget(scroll)

    # ---- Walkthrough row ---------------------------------------------------

    def _build_walkthrough(self, entry: dict) -> QWidget:
        """Header row (clickable) + collapsible body with diagram + steps."""
        container = QFrame()
        container.setProperty("role", "walkthrough_card")
        col = QVBoxLayout(container)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(0)

        # Header: chevron, the route's icon, its title and one line on
        # what it is for. The whole row opens and closes the steps.
        header = _RouteHeader()
        header.setProperty("role", "walkthrough_header")
        header.setCheckable(True)
        header.setChecked(False)
        header.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        header.setMinimumHeight(52)
        policy = QSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        policy.setHeightForWidth(True)
        header.setSizePolicy(policy)
        row = QHBoxLayout(header)
        row.setContentsMargins(T.SPACE_MD, T.SPACE_SM, T.SPACE_MD, T.SPACE_SM)
        row.setSpacing(T.SPACE_SM)
        chevron = QLabel()
        chevron.setFixedSize(14, 14)
        row.addWidget(chevron)
        icon = QLabel()
        icon.setFixedSize(22, 22)
        icon.setPixmap(make_icon(entry['icon'], get_color('accent_primary'), 22)
                       .pixmap(22, 22))
        row.addWidget(icon)
        text = QVBoxLayout()
        text.setSpacing(0)
        title = QLabel(entry['title'])
        title.setProperty("role", "recent_project_name")
        text.addWidget(title)
        summary = SecondaryLabel(entry['summary'])
        summary.setWordWrap(True)
        text.addWidget(summary)
        row.addLayout(text, 1)
        for child in (chevron, icon, title, summary):
            child.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        col.addWidget(header)

        # Body (hidden by default).
        body = QWidget()
        body.setVisible(False)
        b_lay = QVBoxLayout(body)
        b_lay.setContentsMargins(28, 8, 16, 14)
        b_lay.setSpacing(10)

        # Flow diagram
        flow = self._build_flow_diagram(entry['flow'])
        b_lay.addWidget(flow)

        # Numbered steps
        steps = QVBoxLayout()
        steps.setSpacing(4)
        for i, step_text in enumerate(entry['steps'], 1):
            row = QHBoxLayout()
            row.setSpacing(8)
            n_lbl = QLabel(f"{i}.")
            n_lbl.setFixedWidth(20)
            n_lbl.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignRight)
            n_font = n_lbl.font()
            n_font.setBold(True)
            n_lbl.setFont(n_font)
            row.addWidget(n_lbl, 0, Qt.AlignmentFlag.AlignTop)
            txt = SecondaryLabel(step_text)
            txt.setWordWrap(True)
            row.addWidget(txt, 1)
            steps.addLayout(row)
        b_lay.addLayout(steps)

        col.addWidget(body)

        # Toggle: turn the chevron, show or hide the steps.
        def _toggled(checked):
            body.setVisible(checked)
            chevron.setPixmap(make_icon(
                'chevron-down' if checked else 'chevron-right',
                get_color('fg_secondary'), 14).pixmap(14, 14))
        header.toggled.connect(_toggled)
        _toggled(False)
        self._route_headers.append(header)
        # The commonest route starts open, so the steps are seen at once.
        header.setChecked(entry is _WORKFLOWS[0])

        return container

    def _build_flow_diagram(self, steps) -> QWidget:
        wrap = QWidget()
        flow = QHBoxLayout(wrap)
        flow.setSpacing(6)
        flow.setContentsMargins(0, 4, 0, 4)
        flow.setAlignment(Qt.AlignmentFlag.AlignLeft)
        accent = get_color('accent_primary')
        fg2 = get_color('fg_secondary')
        for i, (icon_name, label) in enumerate(steps):
            if i > 0:
                arrow = QLabel("→")
                arrow.setStyleSheet(f"color: {fg2}; font-size: 18px;")
                arrow.setAlignment(Qt.AlignmentFlag.AlignCenter)
                flow.addWidget(arrow)
            node = QWidget()
            n = QVBoxLayout(node)
            n.setContentsMargins(0, 0, 0, 0)
            n.setSpacing(2)
            ic = QLabel()
            ic.setFixedSize(32, 32)
            ic.setAlignment(Qt.AlignmentFlag.AlignCenter)
            ic.setPixmap(make_icon(icon_name, accent, 28).pixmap(QSize(28, 28)))
            n.addWidget(ic, 0, Qt.AlignmentFlag.AlignHCenter)
            name = QLabel(label)
            name.setAlignment(Qt.AlignmentFlag.AlignCenter)
            nf = name.font()
            nf.setPointSize(8)
            name.setFont(nf)
            n.addWidget(name, 0, Qt.AlignmentFlag.AlignHCenter)
            flow.addWidget(node)
        flow.addStretch()
        return wrap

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
        for row in self._recent_rows:
            row.refresh_theme()

    def iter_completed_steps(self):
        return iter(())
