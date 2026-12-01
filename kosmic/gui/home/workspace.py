# Home workspace -- KOSMIC's start page, the place for projects.
#
#   1. Projects: New project (the New project wizard), Open project, and
#      the recent projects with their folders.
#   2. Expandable "How does KOSMIC work?" walkthroughs (collapsed by
#      default) for users who want orientation.
#   3. Tutorial / help quick links in the footer.
# Shown at start when no project is open, and reached from the KOSMIC logo
# at the left of the top bar (and "All projects..." in the project menu).
from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

from PyQt6.QtCore import QSize, Qt, pyqtSignal
from PyQt6.QtGui import QCursor, QFontMetrics
from PyQt6.QtWidgets import (
    QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea,
    QToolButton, QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import PrimaryButton, SecondaryButton, SecondaryLabel


_WORKFLOWS = (
    {
        'id': 'A',
        'title': 'Run each study end-to-end, then compare',
        'summary': (
            'Process each study separately through scRNA + DE, then pool '
            'the DE results in Meta-Analysis. Best when studies are '
            'small / different tissues, or you trust each study\'s '
            'annotations.'
        ),
        'flow': (
            ('folder-open', 'Project'),
            ('umap',        'scRNA\n(each study)'),
            ('volcano',     'DE\n(each study)'),
            ('forest-plot', 'Meta-Analysis'),
            ('image',       'Figures'),
        ),
        'steps': (
            'Open or create a project (one folder per study inside).',
            'For each study: run the scRNA pipeline (QC, clustering, '
            'annotation) end-to-end.',
            'For each study: run pseudobulk DE in the DE workspace.',
            'Run Meta-Analysis across the per-study DE result CSVs to '
            'get consensus DEGs.',
            'Make publication figures in Figures.',
        ),
    },
    {
        'id': 'B',
        'title': 'Unified cell-type labels across studies  (recommended)',
        'summary': (
            'Concatenate all studies into a master dataset, cluster + '
            'annotate once so every cell gets a label from the same model, '
            'split the labels back to each study, then per-study DE with '
            'harmonised cell types. Best for cross-study DE where you '
            'need like-vs-like comparisons.'
        ),
        'flow': (
            ('folder-open', 'Project'),
            ('merge',       'Combine'),
            ('cells',       'Cluster\nmaster'),
            ('split',       'Propagate\nlabels'),
            ('volcano',     'DE\n(each study)'),
            ('forest-plot', 'Meta-Analysis'),
            ('image',       'Figures'),
        ),
        'steps': (
            'Open or create a project with one folder per study.',
            'On the Overview, click "Create atlas" on the Shared atlas '
            'line. Select studies, map condition values to disease / '
            'control roles, build the atlas.',
            'Open the atlas in Single-cell analysis (Manage > "Open in '
            'single-cell analysis") and run the pipeline on it -- one '
            'clustering + annotation pass covers all studies.',
            'Back on the Overview, copy the atlas labels to every study '
            '(Manage > "Propagate labels to the studies...").',
            'For each study: run pseudobulk DE -- now with harmonised '
            'cell-type labels across studies.',
            'Meta-analysis pools the DE results; Figures renders them.',
        ),
    },
    {
        'id': 'C',
        'title': 'Meta-analysis from existing DE results',
        'summary': (
            'Already have DE result CSVs from R / Seurat / DESeq2? Drop '
            'them into per-study folders and use only KOSMIC\'s '
            'Meta-Analysis workspace.'
        ),
        'flow': (
            ('folder-open', 'Project'),
            ('dataset',     'Import DE\nCSVs'),
            ('forest-plot', 'Meta-Analysis'),
        ),
        'steps': (
            'Open or create a project; one folder per study.',
            'Drop each study\'s DE result CSV into '
            '{study}/results/de_analysis/statistics/ with the naming '
            'convention {accession}_DE_{method}.csv.',
            'Open Meta-analysis. Select studies, choose pooling methods '
            '(REML / SumRank / Stouffer / vote counting), '
            'run consensus + LOO validation.',
        ),
    },
    {
        'id': 'D',
        'title': 'Make publication figures from existing data',
        'summary': (
            'Already finished analysis elsewhere? Use Figures to '
            'render publication-quality volcanos, UMAPs, heatmaps and '
            'forest plots from existing processed h5ads + DE results.'
        ),
        'flow': (
            ('folder-open', 'Project'),
            ('image',       'Figures'),
        ),
        'steps': (
            'Open or create a project with your processed h5ads in '
            '{study}/processed_data/ and DE results in '
            '{study}/results/de_analysis/statistics/.',
            'Make a study active and open Figures. Pick a figure '
            'type from the sidebar; controls vary per figure.',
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
        for child in (self._icon, self.name_label, self.folder_label, self.current_label):
            child.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.refresh_theme()

    def refresh_theme(self) -> None:
        self._icon.setPixmap(make_icon("folder", get_color('accent_primary'), 20)
                             .pixmap(20, 20))


def _same_folder(a: str, b: str) -> bool:
    return os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


class HomeWorkspace(QWidget):
    """KOSMIC's start page: new, open and recent projects, then the
    workflow overview and tutorial / help links."""

    new_project_clicked = pyqtSignal()
    open_project_clicked = pyqtSignal()
    recent_project_clicked = pyqtSignal(str)    # absolute path
    tutorial_clicked = pyqtSignal()
    help_clicked = pyqtSignal()

    RECENT_LIMIT = 8

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._recent_rows: list[_RecentProject] = []
        self._build_ui()

    def _build_ui(self) -> None:
        # Scrollable content so smaller windows still reach the footer.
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

        # ---- Projects ------------------------------------------------------
        projects = QLabel("Projects")
        projects.setProperty("role", "section_heading")
        outer.addWidget(projects)
        outer.addWidget(SecondaryLabel(
            "A project is a folder with one subfolder per study."))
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
        recent_title = QLabel("Recent")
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

        # ---- "How does KOSMIC work?" expandable walkthroughs --------------
        wf_header = QLabel("How does KOSMIC work?")
        wf_header.setProperty("role", "card_title")
        outer.addWidget(wf_header)

        wf_hint = SecondaryLabel(
            "Pick the workflow that fits your data, click to expand "
            "for the step-by-step."
        )
        outer.addWidget(wf_hint)
        outer.addSpacing(4)

        for entry in _WORKFLOWS:
            outer.addWidget(self._build_walkthrough(entry))

        outer.addStretch(1)

        # ---- Footer quick links --------------------------------------------
        footer = QHBoxLayout()
        footer.addStretch()
        self._tutorial_link = QPushButton("Take the tutorial")
        self._tutorial_link.setFlat(True)
        self._tutorial_link.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self._tutorial_link.clicked.connect(self.tutorial_clicked.emit)
        footer.addWidget(self._tutorial_link)
        self._help_link = QPushButton("Open help")
        self._help_link.setFlat(True)
        self._help_link.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self._help_link.clicked.connect(self.help_clicked.emit)
        footer.addWidget(self._help_link)
        footer.addStretch()
        outer.addLayout(footer)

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

        # Header: chevron + title + one-line summary (truncated by space).
        header = QToolButton()
        header.setProperty("role", "walkthrough_header")
        header.setText(f"  {entry['title']}")
        header.setCheckable(True)
        header.setChecked(False)
        header.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        header.setToolButtonStyle(
            Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        header.setIcon(make_icon('chevron-right', get_color('fg_secondary'), 14))
        header.setIconSize(QSize(14, 14))
        header.setFixedHeight(34)
        header.setMinimumWidth(0)
        header.setSizePolicy(header.sizePolicy().horizontalPolicy(),
                             header.sizePolicy().verticalPolicy())
        col.addWidget(header)

        # Body (hidden by default).
        body = QWidget()
        body.setVisible(False)
        b_lay = QVBoxLayout(body)
        b_lay.setContentsMargins(28, 8, 16, 14)
        b_lay.setSpacing(10)

        # Summary
        summary = SecondaryLabel(entry['summary'])
        summary.setWordWrap(True)
        b_lay.addWidget(summary)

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

        # Toggle: rotate chevron + show/hide body.
        def _toggled(checked):
            body.setVisible(checked)
            header.setIcon(make_icon(
                'chevron-down' if checked else 'chevron-right',
                get_color('fg_secondary'), 14))
        header.toggled.connect(_toggled)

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
