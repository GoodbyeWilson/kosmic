# Project Workspace: the everyday page for an existing project (ADR-020
# section 5a).
#
#   header        the project's name and one line ("5 studies · Shared
#                 atlas available")
#   studies       Add study, filters and search, the studies table; each
#                 row's menu (right-click, or its ... button) opens the
#                 study in a workspace, adds data, shows its Details,
#                 opens its folder or removes it
#   shared atlas  one line, with Manage (rebuild, propagate, open)
#   foot          where the project stands, and the next action or
#                 Continue to meta-analysis
#
# With no project open the page is the welcome view (open, create, recent).
# Creating a project is guided by the New project wizard. Readiness and the
# next action come from 'kosmic.project_workflow', which reads what is on disk.
#
# Pure UI; AppWindow is the only consumer of its signals.
from __future__ import annotations

from datetime import datetime
from pathlib import Path

from PyQt6.QtCore import QPoint, Qt, pyqtSignal
from PyQt6.QtGui import QColor, QCursor, QFont
from PyQt6.QtWidgets import (
    QAbstractItemView, QFileDialog, QHBoxLayout, QHeaderView, QInputDialog,
    QLabel, QLineEdit, QMenu, QMessageBox, QPushButton, QStackedWidget,
    QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.run_worker import run_worker
from kosmic.gui.shared.widgets.base_worker import BaseWorker
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import (
    CaptionLabel, PrimaryButton, SecondaryButton, SecondaryLabel, SimplePage,
)
from kosmic.gui.project.parts import (
    DOT_COLORS, action_button, card, chip, conditions_text, dot_icon,
    more_button, refresh_icons, set_chip,
)
from kosmic.manifest import study_overview
from kosmic.paths import MASTER_ACCESSION, list_studies
from kosmic.project_workflow import (
    MIN_STUDIES, ProjectProgress, next_action, project_progress,
    read_atlas_facts, study_kind,
)

_FLAG_COLUMNS = (
    ("raw_data",   "Raw"),
    ("processed",  "Processed"),
    ("de_results", "DE"),
    ("pseudobulk", "Pseudobulk"),
)
_COLUMNS = (["Study", "Cells", "Genes"] + [label for _, label in _FLAG_COLUMNS]
            + ["Conditions", "Last modified", "Status", ""])
_COL_FLAGS = 3
_COL_CONDITIONS = _COL_FLAGS + len(_FLAG_COLUMNS)
_COL_MODIFIED = _COL_CONDITIONS + 1
_COL_STATUS = _COL_MODIFIED + 1
_COL_MENU = _COL_STATUS + 1

# The table's readiness filters: (key, label, row test on the status flags).
_FILTERS = (
    ("all", "All", lambda s: True),
    ("no_data", "Without data", lambda s: not s.get("processed")),
    ("not_ready", "Not analysed", lambda s: bool(s.get("processed"))
     and not (s.get("de_results") and s.get("pseudobulk"))),
    ("ready", "Ready", lambda s: bool(s.get("de_results") and s.get("pseudobulk"))),
)

# What the foot says for each next action: (title, detail).
_NEXT_TEXT = {
    "add_study": ("Add your studies",
                  "A meta-analysis needs at least two studies, one folder each."),
    "add_data": ("Add data",
                 "Import or download the dataset for each study."),
    "open_scrna": ("Set samples and conditions",
                   "In single-cell analysis Inspect, say which column holds the "
                   "samples and which the conditions."),
    "open_atlas": ("Annotate the shared atlas",
                   "Cluster and annotate the atlas in single-cell analysis, then "
                   "propagate its labels."),
    "propagate": ("Propagate the atlas labels",
                  "Copy the atlas's cell types onto each study before running DE."),
    "open_de": ("Run differential expression",
                "Each study needs DE results and pseudobulk counts to be pooled."),
}


class _GeneOverlapWorker(BaseWorker):
    """Measure how many gene names the project's studies have in common.

    Reads each study's ``var`` index only -- no expression data -- so this
    stays cheap even where the matrices run to tens of gigabytes. Runs off
    the GUI thread anyway because it touches every study's file. Only the
    independent studies are passed in: the atlas and the subsets are made
    from them, so they would not change the intersection, and counting them
    as studies overstated the count ("across 6 studies" for five).
    """

    def __init__(self, project_dir, accessions, parent=None):
        super().__init__(parent)
        self._project_dir = str(project_dir)
        self._accessions = list(accessions)

    def _run(self):
        from kosmic.scrna.inspect.gene_names import (
            load_locus_groups, load_symbol_lookup,
        )
        from kosmic.scrna.load.gene_overlap import (
            gene_overlap, project_datasets, project_species,
        )

        self.progress.emit("Reading gene names...")
        datasets = project_datasets(self._project_dir, self._accessions)
        # The symbol table of the project's species: the HGNC table would
        # rename mouse genes to unrelated human ones.
        species = project_species(datasets)
        lookup, _ = load_symbol_lookup(species)
        groups = load_locus_groups(species=species)
        protein_coding = {sym for sym, group in groups.items()
                          if group == "protein-coding gene"}
        return gene_overlap(
            datasets, lookup=lookup, protein_coding=protein_coding)


class _ProjectPage(SimplePage):
    CONTENT_MARGINS = (T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
    CONTENT_SPACING = T.SPACE_MD


class ProjectWorkspace(QWidget):
    """KOSMIC Project hub: the studies of an open project."""

    # No workflow sidebar: the page shows the project, not a set of steps.
    WORKFLOW_STEPS = ()
    help_id = "project/index"

    open_requested = pyqtSignal(str)        # absolute path to open
    create_requested = pyqtSignal(str)      # absolute path to scaffold
    recent_project_clicked = pyqtSignal(str)  # absolute path from recents list
    studies_add_requested = pyqtSignal(list)  # accession names to scaffold
    refresh_requested = pyqtSignal()
    study_action_requested = pyqtSignal(str, str)  # (accession, action). action in:
    # 'open_folder', 'remove', 'propagate_labels'.
    combine_requested = pyqtSignal()        # open the Combine modal
    open_in_requested = pyqtSignal(str, str)  # (accession, mode) mode in
    # 'scrna' | 'inspect' | 'de' | 'meta' | 'figures'; AppWindow activates
    # the study + workspace ('figures' shows the study's figures without
    # activating it; 'inspect' opens scRNA on its Inspect step).
    import_requested = pyqtSignal(str, str)  # (accession, route) for a study;
    # route in 'h5ad' | 'rds' | 'csv' | 'geo' | 'assemble'. AppWindow makes
    # that study active, copies the file into raw_data/ and converts it into
    # processed_data/ from here.
    open_project_folder_requested = pyqtSignal()
    progress_changed = pyqtSignal()         # readiness recomputed

    _CONTENT_WELCOME = 0
    _CONTENT_STUDIES = 1

    def __init__(self, last_directory: str = "", parent=None):
        super().__init__(parent)
        self._last_directory = last_directory or str(Path.home())
        self._project_dir: Path | None = None
        self._active_accession: str | None = None
        self._details_accession: str | None = None
        self._row_kinds: dict[str, tuple[str, str | None]] = {}
        self._row_status: dict[str, dict] = {}
        self._filter_key = "all"
        self._progress = ProjectProgress()
        self._next = None
        self._overlap: dict | None = None
        self._build_ui()

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------

    def _build_ui(self):
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        page = self._page = _ProjectPage(self)
        outer.addWidget(page)
        page.set_page_header("", "")

        self._content_stack = QStackedWidget()
        self._content_stack.addWidget(self._build_welcome_pane())
        self._content_stack.addWidget(self._build_studies_pane())
        page.body_layout.addWidget(self._content_stack)

        bar = page.action_bar
        bar.add_secondary(self._build_foot())
        self._next_btn = PrimaryButton("")
        self._next_btn.clicked.connect(self._do_next_action)
        bar.add_primary(self._next_btn)

        self._content_stack.setCurrentIndex(self._CONTENT_WELCOME)
        self._show_project_chrome(False)
        self.refresh_theme()

    def _build_welcome_pane(self) -> QWidget:
        pane = QWidget()
        outer = QVBoxLayout(pane)
        outer.setContentsMargins(40, 60, 40, 40)
        outer.setSpacing(14)
        outer.addStretch(2)

        title = QLabel("Open a project to begin")
        title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        title.setProperty("role", "page_title")
        outer.addWidget(title)

        subtitle = SecondaryLabel(
            "A KOSMIC project is a folder containing one subfolder per "
            "study. Open one, create one, or pick a recent project."
        )
        subtitle.setAlignment(Qt.AlignmentFlag.AlignCenter)
        subtitle.setWordWrap(True)
        outer.addWidget(subtitle)
        outer.addSpacing(8)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        open_btn = PrimaryButton("  Open Project...")
        open_btn.setFixedWidth(200)
        open_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        open_btn.clicked.connect(self.choose_project_to_open)
        btn_row.addWidget(open_btn)
        self._welcome_open_btn = open_btn
        create_btn = SecondaryButton("Create New Project...")
        create_btn.setFixedWidth(220)
        create_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        create_btn.clicked.connect(self.choose_new_project)
        btn_row.addWidget(create_btn)
        btn_row.addStretch()
        outer.addLayout(btn_row)

        outer.addSpacing(16)

        self._recents_header = SecondaryLabel("Recent projects")
        self._recents_header.setAlignment(Qt.AlignmentFlag.AlignCenter)
        rh_font = self._recents_header.font()
        rh_font.setBold(True)
        self._recents_header.setFont(rh_font)
        self._recents_header.hide()
        outer.addWidget(self._recents_header)

        self._recents_container = QWidget()
        self._recents_layout = QVBoxLayout(self._recents_container)
        self._recents_layout.setContentsMargins(0, 4, 0, 0)
        self._recents_layout.setSpacing(2)
        self._recents_layout.setAlignment(Qt.AlignmentFlag.AlignHCenter)
        outer.addWidget(self._recents_container)

        outer.addStretch(3)
        return pane

    def _build_studies_pane(self) -> QWidget:
        pane = QWidget()
        layout = QVBoxLayout(pane)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(T.SPACE_MD)

        head_row = QHBoxLayout()
        head_row.setSpacing(T.SPACE_SM)
        self._studies_title = QLabel("Studies")
        self._studies_title.setProperty("role", "section_heading")
        head_row.addWidget(self._studies_title)
        head_row.addStretch()
        self._add_study_btn = PrimaryButton("Add study")
        self._add_study_btn.setProperty("icon_name", "plus")
        self._add_study_btn.setToolTip("Create a folder for each dataset, named by accession.")
        self._add_study_btn.clicked.connect(self._on_add_study_clicked)
        head_row.addWidget(self._add_study_btn)
        project_menu = QMenu(self)
        project_menu.addAction("Refresh", self.refresh_requested.emit)
        project_menu.addAction("Open project folder", self.open_project_folder_requested.emit)
        self._project_more_btn = more_button(project_menu, "More project actions")
        head_row.addWidget(self._project_more_btn)
        layout.addLayout(head_row)

        filter_row = QHBoxLayout()
        filter_row.setSpacing(T.SPACE_SM)
        self._filter_buttons: dict[str, QPushButton] = {}
        for key, label, _test in _FILTERS:
            btn = QPushButton(label)
            btn.setProperty("role", "filter_chip")
            btn.setCheckable(True)
            btn.setChecked(key == "all")
            btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
            btn.clicked.connect(lambda _c=False, k=key: self._set_filter(k))
            filter_row.addWidget(btn)
            self._filter_buttons[key] = btn
        filter_row.addStretch()
        self._search_edit = QLineEdit()
        self._search_edit.setPlaceholderText("Search studies...")
        self._search_edit.setMinimumWidth(200)
        self._search_edit.setMaximumWidth(360)
        self._search_action = self._search_edit.addAction(
            make_icon("search", get_color('fg_tertiary'), 16),
            QLineEdit.ActionPosition.LeadingPosition)
        self._search_edit.textChanged.connect(self._apply_study_search)
        filter_row.addWidget(self._search_edit, 1)
        layout.addLayout(filter_row)

        # The table is for choosing; a row's menu acts on its study.
        self._study_table = QTableWidget(0, len(_COLUMNS))
        self._study_table.setHorizontalHeaderLabels(_COLUMNS)
        self._study_table.setSelectionBehavior(
            QAbstractItemView.SelectionBehavior.SelectRows)
        self._study_table.setSelectionMode(
            QAbstractItemView.SelectionMode.SingleSelection)
        self._study_table.setEditTriggers(
            QAbstractItemView.EditTrigger.NoEditTriggers)
        self._study_table.verticalHeader().setVisible(False)
        self._study_table.setShowGrid(False)
        self._study_table.itemSelectionChanged.connect(self._on_study_row_selected)
        self._study_table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self._study_table.customContextMenuRequested.connect(self._on_table_context_menu)
        self._study_table.cellDoubleClicked.connect(
            lambda row, _col: self.show_details(self._accession_at(row)))
        header = self._study_table.horizontalHeader()
        for i in range(len(_COLUMNS)):
            header.setSectionResizeMode(i, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(_COL_CONDITIONS, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(_COL_STATUS, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(_COL_STATUS, 130)      # the widest chip, "Not analysed"
        header.setSectionResizeMode(_COL_MENU, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(_COL_MENU, 52)
        layout.addWidget(self._study_table, 1)

        self._empty_studies_label = SecondaryLabel(
            "No studies yet. Use Add study to create a folder for each dataset.")
        self._empty_studies_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self._empty_studies_label)
        self._empty_studies_label.hide()

        layout.addWidget(self._build_atlas_strip())
        return pane

    def _build_atlas_strip(self) -> QWidget:
        frame, lay = card()
        self._atlas_strip = frame
        row = QHBoxLayout()
        row.setSpacing(T.SPACE_MD)
        self._atlas_icon = QLabel()
        self._atlas_icon.setFixedSize(22, 22)
        row.addWidget(self._atlas_icon)
        title = QLabel("Shared atlas")
        title.setProperty("role", "card_title")
        row.addWidget(title)
        self._atlas_chip = chip("Optional", "neutral")
        row.addWidget(self._atlas_chip)
        self._atlas_summary = QLabel("")
        self._atlas_summary.setProperty("role", "kv_value")
        row.addWidget(self._atlas_summary, 1)

        self._combine_btn = PrimaryButton("Create atlas")
        self._combine_btn.setToolTip(
            "Merge the project's studies into one dataset for shared clustering "
            "and annotation.")
        self._combine_btn.clicked.connect(self.combine_requested.emit)
        row.addWidget(self._combine_btn)

        menu = QMenu(self)
        self._rebuild_action = menu.addAction("Rebuild atlas...", self.combine_requested.emit)
        self._propagate_action = menu.addAction(
            "Propagate labels to the studies...",
            lambda: self.study_action_requested.emit(MASTER_ACCESSION, "propagate_labels"))
        menu.addSeparator()
        menu.addAction("Open in single-cell analysis",
                       lambda: self.open_in_requested.emit(MASTER_ACCESSION, "scrna"))
        menu.addAction("Open in differential expression",
                       lambda: self.open_in_requested.emit(MASTER_ACCESSION, "de"))
        menu.addAction("Open results and figures",
                       lambda: self.open_in_requested.emit(MASTER_ACCESSION, "figures"))
        self._atlas_menu = menu
        self._manage_btn = action_button("Manage", "settings")
        self._manage_btn.setMenu(menu)
        row.addWidget(self._manage_btn)
        lay.addLayout(row)
        return frame

    def _build_foot(self) -> QWidget:
        foot = QWidget()
        row = QHBoxLayout(foot)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(T.SPACE_MD)
        self._foot_icon = QLabel()
        self._foot_icon.setFixedSize(32, 32)
        row.addWidget(self._foot_icon)
        text = QVBoxLayout()
        text.setSpacing(0)
        self._foot_title = QLabel("")
        self._foot_title.setProperty("role", "foot_title")
        text.addWidget(self._foot_title)
        self._foot_detail = CaptionLabel("")
        text.addWidget(self._foot_detail)
        row.addLayout(text)
        self._foot = foot
        self._foot_ok = False
        return foot

    def _make_add_data_menu(self, accession: str) -> QMenu:
        add = QMenu("Add data", self)
        for label, route in (("Import h5ad...", 'h5ad'),
                             ("Import Seurat RDS / Robj...", 'rds'),
                             ("Import CSV / TSV...", 'csv'),
                             (None, None),
                             ("Download from GEO...", 'geo'),
                             ("Assemble from parts...", 'assemble')):
            if label is None:
                add.addSeparator()
                continue
            add.addAction(label, lambda r=route: self.import_requested.emit(accession, r))
        return add

    def row_menu(self, accession: str) -> QMenu:
        """What can be done to one study: its row's menu."""
        menu = QMenu(self)
        for label, mode in (("Open in single-cell analysis", "scrna"),
                            ("Open in differential expression", "de"),
                            ("Open results and figures", "figures"),
                            ("Samples and conditions...", "inspect")):
            menu.addAction(label, lambda m=mode: self.open_in_requested.emit(accession, m))
        menu.addSeparator()
        menu.addMenu(self._make_add_data_menu(accession))
        menu.addAction("Details...", lambda: self.show_details(accession))
        menu.addAction("Open folder",
                       lambda: self.study_action_requested.emit(accession, "open_folder"))
        menu.addSeparator()
        menu.addAction("Remove study...",
                       lambda: self.study_action_requested.emit(accession, "remove"))
        return menu

    # ------------------------------------------------------------------
    # AppWindow's view of the page
    # ------------------------------------------------------------------

    @property
    def selected_accession(self) -> str | None:
        """The study highlighted in the table."""
        return self._details_accession

    def compute_sidebar_status(self) -> tuple[str, str]:
        """``(text, state)`` for the status line."""
        return self._progress.status

    # ------------------------------------------------------------------
    # Public API: state switching + refresh
    # ------------------------------------------------------------------

    def show_empty(self) -> None:
        self._project_dir = None
        self._content_stack.setCurrentIndex(self._CONTENT_WELCOME)
        self._progress = project_progress(None)
        self._show_project_chrome(False)
        self._refresh_progress_views()
        self.progress_changed.emit()

    def show_project(self, project_dir: Path, active_accession: str | None) -> None:
        """Render ``project_dir`` with optional active study."""
        new_project = self._project_dir != Path(project_dir)
        self._project_dir = Path(project_dir)
        if new_project:
            self._overlap = None
        self._render_study_table(project_dir, active_accession)
        self._content_stack.setCurrentIndex(self._CONTENT_STUDIES)
        self._show_project_chrome(True)
        self.progress_changed.emit()
        if new_project:
            self._start_gene_overlap(project_dir)

    def update_active_study(self, active_accession: str | None) -> None:
        """Refresh the active-row markers (bold name, Status chip) and move
        the selection onto the active study. Skips the filesystem scan that
        ``show_project`` runs, so this is cheap to call on every click."""
        if self._project_dir is None:
            return
        self._active_accession = active_accession
        for row in range(self._study_table.rowCount()):
            accession = self._accession_at(row)
            item = self._study_table.item(row, 0)
            font = QFont()
            font.setBold(accession == active_accession)
            item.setFont(font)
            self._set_row_status(row, accession)
        if active_accession:
            self._select_study_row(active_accession)

    def show_details(self, accession: str | None) -> None:
        """A study's Details dialog; its buttons open the study."""
        if not accession or self._project_dir is None:
            return
        from kosmic.gui.project.details_dialog import StudyDetailsDialog
        kind, parent = self._row_kinds.get(accession, ("study", None))
        dlg = StudyDetailsDialog(self._project_dir / accession, kind, parent,
                                 active=accession == self._active_accession, parent=self)
        dlg.open_in.connect(lambda mode: self.open_in_requested.emit(accession, mode))
        dlg.exec()

    def refresh_theme(self):
        self._welcome_open_btn.setIcon(make_icon("folder", "#ffffff", 16))
        refresh_icons([self._add_study_btn, self._project_more_btn, self._manage_btn,
                       *self._row_menu_buttons()])
        self._atlas_icon.setPixmap(make_icon("layers", get_color('accent_primary'), 22)
                                   .pixmap(22, 22))
        self._search_action.setIcon(make_icon("search", get_color('fg_tertiary'), 16))
        self._refresh_foot_icon()

    def set_last_directory(self, directory: str) -> None:
        """Remember a directory to default the next file dialog to."""
        self._last_directory = directory or str(Path.home())

    def set_recent_projects(self, paths) -> None:
        """Render the welcome page's recent-projects list (the top bar's
        project menu lists them too)."""
        valid = [str(p) for p in paths if p and Path(p).is_dir()]
        layout = self._recents_layout
        while layout.count():
            item = layout.takeAt(0)
            w = item.widget()
            if w is not None:
                w.deleteLater()
        self._recents_header.setVisible(bool(valid))
        for path in valid:
            btn = QPushButton(Path(path).name)
            btn.setToolTip(path)
            btn.setFlat(True)
            btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
            btn.clicked.connect(
                lambda _c=False, p=path: self.recent_project_clicked.emit(p))
            layout.addWidget(btn)

    # ------------------------------------------------------------------
    # Readiness: header, atlas, foot
    # ------------------------------------------------------------------

    def _show_project_chrome(self, project_open: bool) -> None:
        """The welcome page stands alone; the rest belongs to a project."""
        self._page.page_header.setVisible(project_open)
        self._foot.setVisible(project_open)
        self._next_btn.setVisible(project_open and self._next_is_a_button())

    def _refresh_progress_views(self) -> None:
        p = self._progress
        self._next = next_action(p)
        ready = p.n_ready >= MIN_STUDIES

        if self._project_dir is not None:
            n = p.n_studies
            parts = [f"{n} {'study' if n == 1 else 'studies'}"]
            n_sub = sum(1 for k, _p in self._row_kinds.values() if k == "subset")
            if n_sub:
                parts.append(f"{n_sub} {'subset' if n_sub == 1 else 'subsets'}")
            if p.has_atlas:
                parts.append("Shared atlas available")
            self._page.set_page_header(self._project_dir.name, " · ".join(parts))
            self._page.page_header.setToolTip(str(self._project_dir))
        self._studies_title.setText(f"Studies ({p.n_rows})" if p.project_open else "Studies")

        if ready:
            self._set_foot(True, f"{p.n_ready} of {p.n_rows} studies ready for meta-analysis",
                           "They have DE results and pseudobulk counts.")
        elif self._next is not None:
            title, detail = _NEXT_TEXT.get(self._next.key, (self._next.label, ""))
            self._set_foot(False, title, detail)
        if self._next is not None:
            self._next_btn.setText(self._next.label)
        self._next_btn.setVisible(p.project_open and self._next_is_a_button())
        bar = self._page.action_bar
        if ready:
            bar.set_continue("meta-analysis", self._on_go_to_meta)
        else:
            bar.set_continue_visible(False)
        self._refresh_atlas_strip()

    def _refresh_atlas_strip(self) -> None:
        p = self._progress
        built = p.has_atlas
        self._combine_btn.setVisible(not built)
        self._combine_btn.setEnabled(p.n_studies >= MIN_STUDIES)
        self._manage_btn.setVisible(built)
        self._propagate_action.setEnabled(built and p.atlas.annotated)
        if not built:
            set_chip(self._atlas_chip, "Optional", "neutral")
            self._atlas_summary.setText(
                "Combine the studies to annotate cell types once, across all of them."
                if p.n_studies >= MIN_STUDIES
                else f"Needs at least {MIN_STUDIES} studies with processed data.")
            return
        parts = []
        dataset = study_overview(self._project_dir / MASTER_ACCESSION)["dataset"] or {}
        if dataset.get("n_cells"):
            parts.append(f"{dataset['n_cells']:,} nuclei")
        if self._overlap is not None:
            parts.append(f"{self._overlap['shared']:,} shared genes")
        if not p.atlas.annotated:
            set_chip(self._atlas_chip, "Built", "neutral")
            parts.append("not yet annotated")
        elif p.atlas.unlabelled:
            set_chip(self._atlas_chip, "Annotated", "neutral")
            k = len(p.atlas.unlabelled)
            parts.append(f"labels not yet on {k} {'study' if k == 1 else 'studies'}")
        else:
            set_chip(self._atlas_chip, "Labels propagated", "ready")
        self._atlas_summary.setText(" · ".join(parts))
        self._atlas_summary.setToolTip(self._overlap_tooltip())

    def _set_foot(self, ok: bool, title: str, detail: str) -> None:
        self._foot_ok = ok
        self._foot_title.setText(title)
        self._foot_detail.setText(detail)
        self._refresh_foot_icon()

    def _refresh_foot_icon(self) -> None:
        name, colour = (("circle-check", 'success') if self._foot_ok
                        else ("info", 'accent_primary'))
        self._foot_icon.setPixmap(make_icon(name, get_color(colour), 32).pixmap(32, 32))

    def _next_is_a_button(self) -> bool:
        """Continue to meta-analysis has its own place in the action bar."""
        return self._next is not None and self._next.key != "continue_meta"

    def _do_next_action(self) -> None:
        nxt = self._next
        if nxt is None:
            return
        if nxt.key == "add_study":
            self._on_add_study_clicked()
        elif nxt.key == "add_data":
            self._select_study_row(nxt.accession)
            self._make_add_data_menu(nxt.accession).exec(QCursor.pos())
        elif nxt.key in ("open_scrna", "open_atlas"):
            self.open_in_requested.emit(nxt.accession, "scrna")
        elif nxt.key == "propagate":
            self.study_action_requested.emit(MASTER_ACCESSION, "propagate_labels")
        elif nxt.key == "open_de":
            self.open_in_requested.emit(nxt.accession, "de")

    # ------------------------------------------------------------------
    # The table
    # ------------------------------------------------------------------

    def _accession_at(self, row: int) -> str | None:
        item = self._study_table.item(row, 0)
        return item.data(Qt.ItemDataRole.UserRole) if item is not None else None

    def _on_study_row_selected(self):
        rows = self._study_table.selectionModel().selectedRows()
        if rows:
            self._details_accession = self._accession_at(rows[0].row())

    def _on_table_context_menu(self, pos: QPoint) -> None:
        row = self._study_table.rowAt(pos.y())
        accession = self._accession_at(row) if row >= 0 else None
        if accession:
            self._study_table.selectRow(row)
            self.row_menu(accession).exec(self._study_table.viewport().mapToGlobal(pos))

    def _row_menu_buttons(self):
        for row in range(self._study_table.rowCount()):
            holder = self._study_table.cellWidget(row, _COL_MENU)
            if holder is not None:
                yield holder.findChild(QPushButton)

    def _set_filter(self, key: str) -> None:
        self._filter_key = key
        for k, btn in self._filter_buttons.items():
            btn.setChecked(k == key)
        self._apply_study_search()

    def _apply_study_search(self):
        """Row visibility = search match AND readiness-filter match."""
        needle = self._search_edit.text().strip().lower()
        test = next(t for k, _l, t in _FILTERS if k == self._filter_key)
        for row in range(self._study_table.rowCount()):
            item = self._study_table.item(row, 0)
            if item is None:
                continue
            status = self._row_status.get(self._accession_at(row)) or {}
            visible = (not needle or needle in item.text().lower()) and test(status)
            self._study_table.setRowHidden(row, not visible)

    def _set_row_status(self, row: int, accession: str) -> None:
        """The Status column: Active, Ready, or what the study still needs."""
        s = self._row_status.get(accession) or {}
        if accession == self._active_accession:
            text, state = "Active", "active"
        elif s.get("de_results") and s.get("pseudobulk"):
            text, state = "Ready", "ready"
        elif not s.get("processed"):
            text, state = "Needs data", "attention"
        else:
            text, state = "Not analysed", "neutral"
        holder = self._study_table.cellWidget(row, _COL_STATUS)
        if holder is None:
            holder = QWidget()
            hl = QHBoxLayout(holder)
            hl.setContentsMargins(T.SPACE_SM, 0, T.SPACE_SM, 0)
            hl.addWidget(chip())
            hl.addStretch()
            self._study_table.setCellWidget(row, _COL_STATUS, holder)
        set_chip(holder.findChild(QLabel), text, state)

    def _ordered_rows(self, project_dir: Path):
        """``[(accession, kind, parent)]``: each study followed by its
        subsets, the atlas left out (it has its own strip)."""
        kinds = {a: study_kind(project_dir / a) for a in list_studies(project_dir)}
        self._row_kinds = dict(kinds)
        children: dict[str, list[str]] = {}
        top: list[str] = []
        for a, (kind, parent) in kinds.items():
            if kind == "atlas":
                continue
            if kind == "subset" and parent in kinds and kinds[parent][0] != "atlas":
                children.setdefault(parent, []).append(a)
            else:
                top.append(a)
        ordered = []
        for a in top:
            ordered.append((a, *kinds[a]))
            ordered.extend((c, *kinds[c]) for c in children.get(a, []))
        return ordered

    def _render_study_table(self, project_dir: Path, active_accession: str | None) -> None:
        project_dir = Path(project_dir)
        ordered = self._ordered_rows(project_dir)
        self._active_accession = active_accession

        self._study_table.blockSignals(True)
        self._study_table.setRowCount(0)
        rows: dict[str, dict] = {}
        self._row_status = {}
        all_accessions = list_studies(project_dir)
        for accession, kind, parent in ordered:
            row = self._study_table.rowCount()
            self._study_table.insertRow(row)
            i = all_accessions.index(accession)

            text = f"{accession}   subset of {parent}" if kind == "subset" else accession
            study_item = QTableWidgetItem(text)
            study_item.setData(Qt.ItemDataRole.UserRole, accession)
            study_item.setIcon(dot_icon(DOT_COLORS[i % len(DOT_COLORS)]))
            font = QFont()
            font.setBold(accession == active_accession)
            study_item.setFont(font)
            if kind == "subset":
                study_item.setToolTip(f"Cell-type subset of {parent}")
                study_item.setForeground(QColor(get_color('fg_secondary')))
            self._study_table.setItem(row, 0, study_item)

            study_dir = project_dir / accession
            overview = study_overview(study_dir)
            status = overview["status"]
            self._row_status[accession] = dict(status)
            dataset = overview["dataset"] or {}
            semantics = overview["semantics"] or {}
            rows[accession] = {"kind": kind, "status": status,
                               "configured": bool(semantics)}

            for col_idx, key in ((1, 'n_cells'), (2, 'n_genes')):
                cell = QTableWidgetItem(f"{dataset[key]:,}" if dataset.get(key) else "")
                cell.setTextAlignment(Qt.AlignmentFlag.AlignRight
                                      | Qt.AlignmentFlag.AlignVCenter)
                self._study_table.setItem(row, col_idx, cell)
            for col_idx, (key, _label) in enumerate(_FLAG_COLUMNS, start=_COL_FLAGS):
                cell = QTableWidgetItem("✓" if status[key] else "")
                cell.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                if status[key]:
                    cell.setForeground(QColor(get_color('success')))
                self._study_table.setItem(row, col_idx, cell)
            self._study_table.setItem(row, _COL_CONDITIONS,
                                      QTableWidgetItem(conditions_text(semantics)))
            try:
                mtime = datetime.fromtimestamp(study_dir.stat().st_mtime)
                modified = mtime.strftime("%d %b %Y %H:%M")
            except OSError:
                modified = ""
            self._study_table.setItem(row, _COL_MODIFIED, QTableWidgetItem(modified))
            self._set_row_status(row, accession)

            holder = QWidget()
            hl = QHBoxLayout(holder)
            hl.setContentsMargins(T.SPACE_XS, 2, T.SPACE_XS, 2)
            btn = more_button(self.row_menu(accession), f"Actions for {accession}")
            btn.setFixedSize(T.CONTROL_HEIGHT, T.ROW_HEIGHT - 4)   # inside the row
            hl.addWidget(btn)
            self._study_table.setCellWidget(row, _COL_MENU, holder)

        self._study_table.blockSignals(False)
        self._empty_studies_label.setVisible(not ordered)
        refresh_icons(self._row_menu_buttons())

        # The atlas: in the progress, not in the table.
        if MASTER_ACCESSION in all_accessions:
            rows[MASTER_ACCESSION] = {
                "kind": "atlas",
                "status": study_overview(project_dir / MASTER_ACCESSION)["status"]}
        studies = [a for a, r in rows.items() if r["kind"] == "study"]
        atlas = read_atlas_facts(project_dir, studies)
        self._progress = project_progress(rows, atlas=atlas)

        counts = {k: sum(1 for s in self._row_status.values() if t(s))
                  for k, _l, t in _FILTERS}
        for key, label, _t in _FILTERS:
            self._filter_buttons[key].setText(f"{label} ({counts[key]})")
        self._apply_study_search()
        self._refresh_progress_views()

        listed = [a for a, *_ in ordered]
        target = active_accession if active_accession in listed else (
            listed[0] if listed else None)
        if target:
            self._select_study_row(target)
        else:
            self._details_accession = None

    # ------------------------------------------------------------------
    # Internals
    # ------------------------------------------------------------------

    def _start_gene_overlap(self, project_dir: Path) -> None:
        """Measure the genes the independent studies share, in the background."""
        studies = [a for a, (k, _p) in self._row_kinds.items() if k == "study"]
        self._overlap_worker = run_worker(
            _GeneOverlapWorker(project_dir, studies, parent=self),
            on_finished=self._on_gene_overlap,
            on_failed=lambda _msg: None,
        )

    def _on_gene_overlap(self, result: dict) -> None:
        """Keep the shared-gene count; two studies is the minimum for an
        intersection to mean anything."""
        counted = [s for s in result["studies"].values() if s["n_genes"] is not None]
        self._overlap = result if len(counted) >= 2 else None
        self._refresh_atlas_strip()

    def _overlap_tooltip(self) -> str:
        if self._overlap is None:
            return ""
        studies = self._overlap["studies"]
        lines = [f"{self._overlap['shared']:,} genes shared by "
                 f"{sum(1 for s in studies.values() if s['n_genes'] is not None)} studies"]
        pc = self._overlap.get("shared_protein_coding")
        if pc is not None:
            lines.append(f"{pc:,} of them protein-coding")
        gain = (self._overlap.get("harmonised") or {}).get("shared", 0) - self._overlap["shared"]
        if gain > 0:
            lines.append(f"{gain:,} more if gene names were harmonised")
        lines += [f"{name}: {s['n_genes']:,} genes"
                  for name, s in sorted(studies.items()) if s["n_genes"] is not None]
        unreadable = sorted(n for n, s in studies.items() if s["error"])
        if unreadable:
            lines.append(f"Not readable: {', '.join(unreadable)}")
        return "\n".join(lines)

    @staticmethod
    def _parse_accessions(raw: str) -> list[str]:
        """Parse pasted text into a clean accession list.

        Splits on newlines and commas; trims whitespace; rejects entries
        with path separators or that match a reserved name.
        """
        candidates: list[str] = []
        for chunk in raw.replace(",", "\n").splitlines():
            name = chunk.strip()
            if not name or name.startswith("."):
                continue
            if "/" in name or "\\" in name:
                continue
            if name == "meta_analysis":
                continue
            if name not in candidates:
                candidates.append(name)
        return candidates

    def _on_add_study_clicked(self):
        text, ok = QInputDialog.getMultiLineText(
            self, "Add Studies",
            "Accession IDs, one per line (e.g. GSE183852):")
        if not ok:
            return
        accessions = self._parse_accessions(text)
        if accessions:
            self.studies_add_requested.emit(accessions)

    def _on_go_to_meta(self):
        # Meta works across the project, but the AppWindow slot wants a
        # study to name; any row will do -- prefer the active one.
        accession = self._active_accession or next(
            (a for a, (k, _p) in self._row_kinds.items() if k != "atlas"), "")
        if accession:
            self.open_in_requested.emit(accession, "meta")

    def _select_study_row(self, accession: str) -> None:
        """Select a study's table row."""
        for row in range(self._study_table.rowCount()):
            if self._accession_at(row) == accession:
                self._study_table.selectRow(row)
                return

    def choose_project_to_open(self):
        folder = QFileDialog.getExistingDirectory(
            self, "Open KOSMIC Project", self._last_directory
        )
        if folder:
            self.open_requested.emit(folder)

    def choose_new_project(self):
        parent = QFileDialog.getExistingDirectory(
            self, "Choose Parent Folder for New Project", self._last_directory
        )
        if not parent:
            return
        name, ok = QInputDialog.getText(
            self, "New Project", "Project name:"
        )
        name = name.strip() if ok else ""
        if not name:
            return
        path = Path(parent) / name
        if path.exists() and any(path.iterdir()):
            reply = QMessageBox.question(
                self,
                "Folder Not Empty",
                f"'{path.name}' already exists and contains files. "
                "Use it as a KOSMIC project anyway?",
            )
            if reply != QMessageBox.StandardButton.Yes:
                return
        self.create_requested.emit(str(path))
