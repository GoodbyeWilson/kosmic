# Project Workspace.
#
# The entry point for the app: pick or create a project folder, add
# studies, get data into them, optionally build a shared atlas, and
# check everything is ready for analysis. One page (ADR-020 section 5):
# a header with the project's readiness, a stage indicator, the studies
# table with the shared atlas under it, and on the right the selected
# study's details and actions. The action bar offers the one recommended
# next action.
# With no project open the page is the welcome view (open, create, recent).
# Stage completion and the next action come from 'kosmic.project_workflow',
# which reads what is on disk.
#
# Pure UI; AppWindow is the only consumer of its signals.
from __future__ import annotations

from datetime import datetime
from pathlib import Path

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QColor, QCursor, QFont
from PyQt6.QtWidgets import (
    QAbstractItemView, QFileDialog, QFrame, QGridLayout, QHBoxLayout,
    QHeaderView, QInputDialog, QLabel, QLineEdit, QMenu, QMessageBox,
    QPushButton, QStackedWidget, QTableWidget, QTableWidgetItem, QVBoxLayout,
    QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.run_worker import run_worker
from kosmic.gui.shared.widgets.base_worker import BaseWorker
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import (
    CaptionLabel, InfoPanel, PrimaryButton, SecondaryButton, SecondaryLabel,
    SectionHeader, SidebarPage, StatusChip,
)
from kosmic.gui.shared.widgets.stage_indicator import StageIndicator
from kosmic.manifest import study_overview
from kosmic.paths import MASTER_ACCESSION, list_studies
from kosmic.project_workflow import (
    MIN_STUDIES, OPTIONAL_STAGES, STAGE_REVIEW, STAGES, ProjectProgress, next_action,
    project_progress, read_atlas_facts, study_kind,
)


_STATUS_COLUMNS = (
    ("raw_data",   "Raw"),
    ("processed",  "Processed"),
    ("de_results", "DE"),
    ("pseudobulk", "Pseudobulk"),
)

# The table's readiness filters: (key, label, row test on the status flags).
_FILTERS = (
    ("all", "All", lambda s: True),
    ("no_data", "Without data", lambda s: not s.get("processed")),
    ("not_ready", "Not analysed", lambda s: bool(s.get("processed"))
     and not (s.get("de_results") and s.get("pseudobulk"))),
    ("ready", "Ready", lambda s: bool(s.get("de_results") and s.get("pseudobulk"))),
)

# Deterministic per-row identity dots for the study table (cycled).
_DOT_COLORS = ('#9b59b6', '#2ecc71', '#3498db', '#f39c12',
               '#1abc9c', '#e84393', '#e74c3c', '#16a085')


def _dot_icon(color_hex: str):
    """Small filled-circle icon used as a study identity marker."""
    from PyQt6.QtGui import QIcon, QPainter, QPixmap
    pm = QPixmap(12, 12)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setBrush(QColor(color_hex))
    p.setPen(Qt.PenStyle.NoPen)
    p.drawEllipse(1, 1, 10, 10)
    p.end()
    return QIcon(pm)


class _GeneOverlapWorker(BaseWorker):
    """Measure how many gene names the project's studies have in common.

    Reads each study's ``var`` index only -- no expression data -- so this
    stays cheap even where the matrices run to tens of gigabytes. Runs off
    the GUI thread anyway because it touches every study's file.
    """

    def __init__(self, project_dir, parent=None):
        super().__init__(parent)
        self._project_dir = str(project_dir)

    def _run(self):
        from kosmic.scrna.inspect.gene_names import (
            load_locus_groups, load_symbol_lookup,
        )
        from kosmic.scrna.load.gene_overlap import (
            gene_overlap, project_datasets, project_species,
        )

        self.progress.emit("Reading gene names...")
        datasets = project_datasets(self._project_dir)
        # The symbol table of the project's species: the HGNC table would
        # rename mouse genes to unrelated human ones.
        species = project_species(datasets)
        lookup, _ = load_symbol_lookup(species)
        groups = load_locus_groups(species=species)
        protein_coding = {sym for sym, group in groups.items()
                          if group == "protein-coding gene"}
        return gene_overlap(
            datasets, lookup=lookup, protein_coding=protein_coding)


class _ProjectPage(SidebarPage):
    """Studies table (content) with the context panel on its right."""

    SIDEBAR_RIGHT = True
    SIDEBAR_WIDTH = 400
    SIDEBAR_MIN_WIDTH = 340
    INITIAL_SIZES = (380, 900)
    CONTENT_MARGINS = (0, 0, 0, 0)


class ProjectWorkspace(QWidget):
    """KOSMIC Project hub: one page over the studies table."""

    # No vertical workflow: the stage indicator on the page is the guide.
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
    import_requested = pyqtSignal(str, str)  # (accession, route) for the
    # study selected in the table; route in 'h5ad' | 'rds' | 'csv' | 'geo'
    # | 'assemble'. AppWindow makes that study active, copies the file into
    # raw_data/ and converts it into processed_data/ from here, so a study
    # is analysis-ready without a detour through another workspace.
    open_project_folder_requested = pyqtSignal()
    help_requested = pyqtSignal(str)        # a stage's help page
    progress_changed = pyqtSignal()         # stage completion / status recomputed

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
        page.set_page_header(
            "Project setup",
            "Add your studies, give each its data, and prepare them for "
            "analysis across studies.")
        self._stages = StageIndicator([name for name, _ in STAGES], OPTIONAL_STAGES)
        self._stages.stage_clicked.connect(
            lambda i: self.help_requested.emit(STAGES[i][1]))
        page.insert_below_header(self._stages)

        self._content_stack = QStackedWidget()
        self._content_stack.addWidget(self._build_welcome_pane())
        self._content_stack.addWidget(self._build_studies_pane())
        page.content_layout.addWidget(self._content_stack)

        page.sidebar_layout.addWidget(self._build_study_panel())
        page.sidebar_layout.addStretch()

        bar = page.action_bar
        self._folder_btn = SecondaryButton("Open project folder")
        self._folder_btn.setToolTip("Show the project folder in the file manager.")
        self._folder_btn.clicked.connect(self.open_project_folder_requested.emit)
        bar.add_secondary(self._folder_btn)
        self._next_btn = PrimaryButton("")
        self._next_btn.clicked.connect(self._do_next_action)
        bar.add_primary(self._next_btn)

        self._content_stack.setCurrentIndex(self._CONTENT_WELCOME)
        self._show_project_chrome(False)
        self.refresh_theme()

    # -- content: welcome -----------------------------------------------

    def _build_welcome_pane(self) -> QWidget:
        page = QWidget()
        outer = QVBoxLayout(page)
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
        return page

    # -- content: studies table -----------------------------------------

    def _build_studies_pane(self) -> QWidget:
        pane = QWidget()
        layout = QVBoxLayout(pane)
        layout.setContentsMargins(T.SPACE_LG, T.SPACE_LG, T.SPACE_LG, T.SPACE_LG)
        layout.setSpacing(T.SPACE_MD)

        head_row = QHBoxLayout()
        head_row.setSpacing(T.SPACE_SM)
        self._studies_title = QLabel("Studies")
        self._studies_title.setProperty("role", "section_title")
        head_row.addWidget(self._studies_title)
        self._studies_count = CaptionLabel("")
        head_row.addWidget(self._studies_count)
        head_row.addStretch()
        self._add_study_btn = SecondaryButton("Add study")
        self._add_study_btn.setToolTip("Create a folder for each dataset, named by accession.")
        self._add_study_btn.clicked.connect(self._on_add_study_clicked)
        head_row.addWidget(self._add_study_btn)
        layout.addLayout(head_row)

        filter_row = QHBoxLayout()
        filter_row.setSpacing(T.SPACE_SM)
        self._filter_buttons: dict[str, QPushButton] = {}
        for key, label, _test in _FILTERS:
            chip = QPushButton(label)
            chip.setProperty("role", "filter_chip")
            chip.setCheckable(True)
            chip.setChecked(key == "all")
            chip.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
            chip.clicked.connect(lambda _c=False, k=key: self._set_filter(k))
            filter_row.addWidget(chip)
            self._filter_buttons[key] = chip
        filter_row.addStretch()
        self._search_edit = QLineEdit()
        self._search_edit.setPlaceholderText("Search studies...")
        self._search_edit.setFixedWidth(220)
        self._search_edit.textChanged.connect(self._apply_study_search)
        filter_row.addWidget(self._search_edit)
        self._refresh_btn = SecondaryButton("Refresh")
        self._refresh_btn.setToolTip("Read the project folder again.")
        self._refresh_btn.clicked.connect(self.refresh_requested.emit)
        filter_row.addWidget(self._refresh_btn)
        layout.addLayout(filter_row)

        # Columns: Study | Active | Cells | Genes | asset flags |
        # Conditions | Modified. Everything you can do to a row lives in
        # the context panel on the right; the table itself is for choosing.
        # The blank-headed column carries the "Active" chip, kept out of the
        # Study column because its text drives search.
        self._EXTRA_COLUMNS = ("", "Cells", "Genes")
        self._TAIL_COLUMNS = ("Conditions", "Modified")
        n_cols = 1 + len(self._EXTRA_COLUMNS) + len(_STATUS_COLUMNS) \
            + len(self._TAIL_COLUMNS)
        self._study_table = QTableWidget(0, n_cols)
        self._study_table.setHorizontalHeaderLabels(
            ["Study"] + list(self._EXTRA_COLUMNS)
            + [label for _, label in _STATUS_COLUMNS]
            + list(self._TAIL_COLUMNS)
        )
        self._study_table.setSelectionBehavior(
            QAbstractItemView.SelectionBehavior.SelectRows)
        self._study_table.setSelectionMode(
            QAbstractItemView.SelectionMode.SingleSelection)
        self._study_table.setEditTriggers(
            QAbstractItemView.EditTrigger.NoEditTriggers)
        self._study_table.verticalHeader().setVisible(False)
        self._study_table.itemSelectionChanged.connect(self._on_study_row_selected)
        header = self._study_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for i in range(1, n_cols):
            header.setSectionResizeMode(i, QHeaderView.ResizeMode.ResizeToContents)
        layout.addWidget(self._study_table, 1)
        # The atlas belongs to the project, not to the selected study, so
        # it sits under the table rather than in the context panel.
        layout.addWidget(self._build_atlas_panel())

        self._empty_studies_label = SecondaryLabel(
            "No studies yet. Use Add study to create a folder for each dataset.")
        self._empty_studies_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self._empty_studies_label)
        self._empty_studies_label.hide()
        return pane

    # -- context panel: the selected study ---------------------------------

    def _build_study_panel(self) -> QWidget:
        panel = QFrame()
        panel.setObjectName("info_panel")
        self._details_panel = panel
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
        layout.setSpacing(T.SPACE_SM)

        head = QHBoxLayout()
        head.setSpacing(T.SPACE_SM)
        self._details_dot = QLabel()
        head.addWidget(self._details_dot)
        self._details_name = QLabel("")
        self._details_name.setObjectName("hero_dataset_name")
        head.addWidget(self._details_name)
        head.addStretch()
        self._details_active_badge = QLabel("Active")
        self._details_active_badge.setProperty("role", "active_badge")
        self._details_active_badge.hide()
        head.addWidget(self._details_active_badge)
        layout.addLayout(head)
        # What kind of folder this is: a study or a subset of one. They look
        # identical on disk, and a subset row beside its parent is the first
        # thing that confuses a new user.
        self._details_kind = CaptionLabel("")
        layout.addWidget(self._details_kind)

        actions = QGridLayout()
        actions.setSpacing(T.SPACE_SM)
        self._import_btn = SecondaryButton("Add data...")
        self._import_btn.setToolTip(
            "Add data to this study: import a local file, download from GEO, "
            "or assemble from parts.")
        import_menu = QMenu(self._import_btn)
        import_menu.addAction("Import h5ad...", lambda: self._emit_import('h5ad'))
        import_menu.addAction("Import Seurat RDS / Robj...", lambda: self._emit_import('rds'))
        import_menu.addAction("Import CSV / TSV...", lambda: self._emit_import('csv'))
        import_menu.addSeparator()
        import_menu.addAction("Download from GEO...", lambda: self._emit_import('geo'))
        import_menu.addAction("Assemble from parts...", lambda: self._emit_import('assemble'))
        self._import_btn.setMenu(import_menu)
        self._samples_btn = SecondaryButton("Samples and conditions...")
        self._samples_btn.setToolTip(
            "Open the study in scRNA Inspect, where its sample and condition "
            "columns and their roles are set.")
        self._samples_btn.clicked.connect(lambda: self._open_selected_in("inspect"))
        open_btns = []
        for label, mode in (("Open in scRNA", "scrna"), ("Open in DE", "de"),
                            ("Open in Meta", "meta"), ("Open in Figures", "figures")):
            btn = SecondaryButton(label)
            if mode == "figures":
                btn.setToolTip(
                    "Export this study's figures from its saved results. "
                    "Nothing is loaded and the active study does not change.")
            btn.clicked.connect(lambda _c=False, m=mode: self._open_selected_in(m))
            open_btns.append(btn)
        folder_btn = SecondaryButton("Open folder")
        folder_btn.setToolTip("Show this study's folder in the file manager.")
        folder_btn.clicked.connect(
            lambda: self.study_action_requested.emit(
                self._details_accession or "", "open_folder"))
        self._remove_btn = SecondaryButton("Remove...")
        self._remove_btn.setToolTip("Remove this study from the project.")
        self._remove_btn.clicked.connect(self._on_remove_clicked)
        actions.addWidget(self._import_btn, 0, 0)
        actions.addWidget(folder_btn, 0, 1)
        actions.addWidget(self._samples_btn, 1, 0, 1, 2)
        for i, btn in enumerate(open_btns):
            actions.addWidget(btn, 2 + i // 2, i % 2)
        actions.addWidget(self._remove_btn, 4, 0)
        layout.addLayout(actions)

        self._ov_panel = InfoPanel("STUDY OVERVIEW")
        self._ov_panel.add_row('dataset', "Dataset")
        self._ov_panel.add_row('modified', "Last modified")
        self._ov_panel.add_row('status', "Status")
        layout.addWidget(self._ov_panel)

        self._assets_panel = InfoPanel("DATA ASSETS")
        self._assets_panel.add_row('raw', "Raw data")
        self._assets_panel.add_row('processed', "Processed data")
        self._assets_panel.add_row('de', "DE results")
        self._assets_panel.add_row('pseudobulk', "Pseudobulk")
        layout.addWidget(self._assets_panel)

        self._mapping_panel = InfoPanel("SAMPLE & CONDITION MAPPING")
        self._mapping_panel.add_row('sample', "Sample column")
        self._mapping_panel.add_row('condition', "Condition column")
        self._mapping_panel.add_row('control', "Control")
        self._mapping_panel.add_row('disease', "Disease")
        self._mapping_panel.add_row('excluded', "Exclusions")
        layout.addWidget(self._mapping_panel)

        self._next_panel = InfoPanel("NEXT STEP")
        self._next_panel.add_row('verdict', "Status")
        self._next_panel.add_row('missing', "Missing")
        self._next_panel.add_row('action', "Do next")
        layout.addWidget(self._next_panel)

        panel.hide()
        return panel

    # -- the shared atlas, under the table ------------------------------------

    def _build_atlas_panel(self) -> QWidget:
        panel = QFrame()
        panel.setObjectName("info_panel")
        self._atlas_panel = panel
        lay = QVBoxLayout(panel)
        lay.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
        lay.setSpacing(T.SPACE_SM)

        head = QHBoxLayout()
        head.addWidget(SectionHeader("SHARED ATLAS"))
        head.addStretch()
        self._atlas_chip = StatusChip("Optional", state='info')
        head.addWidget(self._atlas_chip)
        lay.addLayout(head)

        self._atlas_caption = CaptionLabel(
            "Optional. Combine the studies into one atlas, cluster and "
            "annotate it once in scRNA, then copy those cell types back so "
            "they mean the same thing in every study.")
        self._atlas_caption.setWordWrap(True)
        lay.addWidget(self._atlas_caption)
        self._atlas_size = SecondaryLabel("")
        lay.addWidget(self._atlas_size)
        # Combining is an inner join on gene names, so the atlas carries
        # only what every study has. That figure is not predictable from
        # the per-study counts -- a study on an older annotation build can
        # share barely two thirds of its genes with the rest -- so show it
        # beside the button that acts on it.
        self._overlap_label = CaptionLabel("")
        self._overlap_label.setWordWrap(True)
        self._overlap_label.hide()
        lay.addWidget(self._overlap_label)

        btns = QHBoxLayout()
        btns.setSpacing(T.SPACE_SM)
        self._combine_btn = SecondaryButton("Create atlas...")
        self._combine_btn.setToolTip(
            "Merge the project's studies into one master dataset for shared "
            "clustering and annotation.")
        self._combine_btn.clicked.connect(self.combine_requested.emit)
        self._open_atlas_btn = SecondaryButton("Open atlas in scRNA")
        self._open_atlas_btn.clicked.connect(
            lambda: self.open_in_requested.emit(MASTER_ACCESSION, "scrna"))
        self._propagate_btn = SecondaryButton("Propagate labels...")
        self._propagate_btn.setToolTip(
            "Copy the atlas's cell-type annotation onto each study as "
            "cell_type_atlas.")
        self._propagate_btn.clicked.connect(
            lambda: self.study_action_requested.emit(
                MASTER_ACCESSION, "propagate_labels"))
        for btn in (self._combine_btn, self._open_atlas_btn, self._propagate_btn):
            btns.addWidget(btn)
        btns.addStretch()
        lay.addLayout(btns)
        return panel

    # ------------------------------------------------------------------
    # AppWindow's view of the page
    # ------------------------------------------------------------------

    @property
    def selected_accession(self) -> str | None:
        """The study highlighted in the table (shown in the context panel)."""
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
        self._render_study_table(project_dir, active_accession)
        self._content_stack.setCurrentIndex(self._CONTENT_STUDIES)
        self._show_project_chrome(True)
        self.progress_changed.emit()
        if new_project:
            self._start_gene_overlap(project_dir)

    def update_active_study(self, active_accession: str | None) -> None:
        """Refresh the active-row markers (bold font + details badge).

        Also moves the row selection onto the newly active study, so the
        context panel follows it. Selection stays a separate idea --
        clicking another row still inspects that study without changing
        which one is active -- but the two coincide until you deliberately
        look elsewhere.

        Skips the filesystem scan that ``show_project`` runs, so this is
        cheap to call on every study-click.
        """
        if self._project_dir is None:
            return

        self._active_accession = active_accession
        active_font = QFont()
        active_font.setBold(True)
        plain_font = QFont()
        plain_font.setBold(False)

        self._study_table.blockSignals(True)
        for row in range(self._study_table.rowCount()):
            item = self._study_table.item(row, 0)
            if item is None:
                continue
            accession = item.data(Qt.ItemDataRole.UserRole)
            item.setFont(active_font if accession == active_accession
                         else plain_font)
            self._study_table.setItem(
                row, 1, self._active_chip(accession == active_accession))
        self._study_table.blockSignals(False)

        if active_accession:
            self._select_study_row(active_accession)

        if self._details_accession:
            is_active = self._details_accession == active_accession
            self._details_active_badge.setVisible(is_active)
            self._ov_panel.set_value(
                'status', "Active" if is_active else "Inactive",
                ok=True if is_active else None)

    def refresh_theme(self):
        self._welcome_open_btn.setIcon(make_icon("folder", "#ffffff", 16))
        self._stages.refresh_theme()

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
    # Readiness: header chip, stages, atlas section, next action
    # ------------------------------------------------------------------

    def _show_project_chrome(self, project_open: bool) -> None:
        """The welcome page stands alone; the rest belongs to a project."""
        page = self._page
        page.page_header.setVisible(project_open)
        self._stages.setVisible(project_open)
        container = page._sidebar_scroll or page.sidebar
        container.setVisible(project_open)
        self._folder_btn.setVisible(project_open)
        self._next_btn.setVisible(project_open and self._next_is_a_button())

    def _refresh_progress_views(self) -> None:
        p = self._progress
        header = self._page.page_header
        text, _state = p.status
        if not p.project_open:
            header.set_status(None)
        elif p.complete[STAGE_REVIEW]:
            header.set_status('completed', f"{p.n_ready} of {p.n_rows} ready")
        else:
            header.set_status('attention' if p.missing_data else 'not_run', text)
        self._stages.set_done(p.complete)

        n = p.n_studies
        self._studies_count.setText(
            f"{n} independent {'study' if n == 1 else 'studies'}" if p.project_open else "")

        # Atlas section.
        self._combine_btn.setText("Rebuild atlas..." if p.has_atlas else "Create atlas...")
        self._combine_btn.setEnabled(p.n_studies >= MIN_STUDIES)
        self._open_atlas_btn.setEnabled(p.has_atlas)
        self._propagate_btn.setEnabled(p.has_atlas and p.atlas.annotated)
        if not p.has_atlas:
            self._atlas_chip.setText("Optional")
            self._atlas_chip.set_state('info')
            self._atlas_size.setText(
                "" if p.n_studies >= MIN_STUDIES
                else f"Needs at least {MIN_STUDIES} studies with processed data.")
        else:
            if not p.atlas.annotated:
                chip, state, line = ("Built", 'info',
                                     "Cluster and annotate it in scRNA.")
            elif p.atlas.unlabelled:
                k = len(p.atlas.unlabelled)
                chip, state, line = ("Annotated", 'info',
                                     f"Labels not yet on {k} "
                                     f"{'study' if k == 1 else 'studies'}.")
            else:
                chip, state, line = ("Labels propagated", 'success',
                                     "Every study carries the atlas's labels.")
            self._atlas_chip.setText(chip)
            self._atlas_chip.set_state(state)
            self._atlas_size.setText(self._atlas_size_text() + line)

        # Next action.
        self._next = next_action(p)
        if self._next is not None:
            self._next_btn.setText(self._next.label)
        self._next_btn.setVisible(p.project_open and self._next_is_a_button())
        bar = self._page.action_bar
        if p.complete[STAGE_REVIEW]:
            bar.set_continue("Meta-analysis", self._on_go_to_meta)
        else:
            bar.set_continue_visible(False)

    def _next_is_a_button(self) -> bool:
        """Continue to Meta-analysis has its own place in the action bar."""
        return self._next is not None and self._next.key != "continue_meta"

    def _atlas_size_text(self) -> str:
        if self._project_dir is None:
            return ""
        dataset = study_overview(self._project_dir / MASTER_ACCESSION)["dataset"] or {}
        n_cells, n_genes = dataset.get("n_cells"), dataset.get("n_genes")
        if n_cells and n_genes:
            return f"{n_cells:,} cells · {n_genes:,} genes. "
        return ""

    def _do_next_action(self) -> None:
        nxt = self._next
        if nxt is None:
            return
        if nxt.key == "add_study":
            self._on_add_study_clicked()
        elif nxt.key == "add_data":
            self._select_study_row(nxt.accession)
            self._import_btn.showMenu()
        elif nxt.key in ("open_scrna", "open_atlas"):
            self.open_in_requested.emit(nxt.accession, "scrna")
        elif nxt.key == "propagate":
            self.study_action_requested.emit(MASTER_ACCESSION, "propagate_labels")
        elif nxt.key == "open_de":
            self.open_in_requested.emit(nxt.accession, "de")
        elif nxt.key == "continue_meta":
            self._on_go_to_meta()

    # ------------------------------------------------------------------
    # Context panel
    # ------------------------------------------------------------------

    def _on_study_row_selected(self):
        rows = self._study_table.selectionModel().selectedRows()
        if not rows:
            return
        item = self._study_table.item(rows[0].row(), 0)
        if item is None:
            return
        self._render_study_details(item.data(Qt.ItemDataRole.UserRole))

    def _render_study_details(self, accession: str) -> None:
        project_dir = self._project_dir
        if project_dir is None or not accession:
            self._details_panel.hide()
            return
        study_dir = Path(project_dir) / accession
        overview = study_overview(study_dir)
        status = overview["status"]
        dataset = overview["dataset"] or {}
        semantics = overview["semantics"] or {}

        self._details_accession = accession
        accessions = list_studies(project_dir)
        idx = accessions.index(accession) if accession in accessions else 0
        self._details_dot.setPixmap(
            _dot_icon(_DOT_COLORS[idx % len(_DOT_COLORS)]).pixmap(12, 12))
        self._details_name.setText(accession)
        kind, parent = self._row_kinds.get(accession) or study_kind(study_dir)
        self._details_kind.setText(f"Subset of {parent}" if kind == "subset" else "Study")
        self._details_active_badge.setVisible(accession == self._active_accession)

        if dataset:
            self._ov_panel.set_value(
                'dataset',
                f"{dataset.get('n_cells', 0):,} cells × "
                f"{dataset.get('n_genes', 0):,} genes",
                tooltip=dataset.get('file', ''))
        else:
            self._ov_panel.set_value('dataset', "not recorded")
        try:
            mtime = datetime.fromtimestamp(study_dir.stat().st_mtime)
            self._ov_panel.set_value('modified', mtime.strftime("%d %b %Y %H:%M"))
        except OSError:
            self._ov_panel.set_value('modified', "?")
        is_active = accession == self._active_accession
        self._ov_panel.set_value(
            'status', "Active" if is_active else "Inactive",
            ok=True if is_active else None)

        asset_paths = {
            'raw': "raw_data/", 'processed': "processed_data/",
            'de': "results/de_analysis/", 'pseudobulk': "results/de_analysis/",
        }
        for key, flag in (('raw', status["raw_data"]),
                          ('processed', status["processed"]),
                          ('de', status["de_results"]),
                          ('pseudobulk', status["pseudobulk"])):
            self._assets_panel.set_value(
                key, "Available" if flag else "None",
                ok=True if flag else None,
                tooltip=str(study_dir / asset_paths[key]))

        role_map = semantics.get('role_map', {})
        controls = [v for v, r in role_map.items() if r == 'control']
        diseases = [v for v, r in role_map.items() if r == 'disease']
        excludes = [v for v, r in role_map.items() if r == 'exclude']

        def _sem(key, value):
            self._mapping_panel.set_value(
                key, str(value) if value else "not set",
                ok=True if value else None)

        _sem('sample', semantics.get('sample_column'))
        _sem('condition', semantics.get('condition_column'))
        _sem('control', ", ".join(controls))
        _sem('disease', ", ".join(diseases))
        self._mapping_panel.set_value(
            'excluded', ", ".join(excludes) if excludes else "None")

        self._render_next_step(status, semantics)
        self._details_panel.show()

    def _render_next_step(self, status: dict, semantics: dict) -> None:
        """The per-study version of the workflow: what this row needs next."""
        missing = [label for (key, label), flag in zip(
            _STATUS_COLUMNS,
            (status["raw_data"], status["processed"],
             status["de_results"], status["pseudobulk"])) if not flag]
        self._next_panel.set_value(
            'missing', ", ".join(missing) if missing else "None",
            ok=None if missing else True)

        if not status["raw_data"] and not status["processed"]:
            verdict, action, ok = "No data", "Add data", False
        elif not status["processed"]:
            verdict, action, ok = ("Raw only",
                                   "Convert: Open in scRNA, Load Data", False)
        elif not semantics:
            verdict, action, ok = ("Not configured",
                                   "Samples and conditions: set sample, "
                                   "condition and roles", False)
        elif not (status["de_results"] and status["pseudobulk"]):
            verdict, action, ok = ("Processed",
                                   "Open in DE and run differential "
                                   "expression", None)
        else:
            verdict, action, ok = ("Ready for meta-analysis",
                                   "Include in Meta-Analysis", True)
        self._next_panel.set_value('verdict', verdict, ok=ok)
        self._next_panel.set_value('action', action)

    def _set_filter(self, key: str) -> None:
        self._filter_key = key
        for k, chip in self._filter_buttons.items():
            chip.setChecked(k == key)
        self._apply_study_search()

    def _apply_study_search(self):
        """Row visibility = search match AND readiness-filter match."""
        needle = self._search_edit.text().strip().lower()
        test = next(t for k, _l, t in _FILTERS if k == self._filter_key)
        for row in range(self._study_table.rowCount()):
            item = self._study_table.item(row, 0)
            if item is None:
                continue
            accession = item.data(Qt.ItemDataRole.UserRole)
            status = self._row_status.get(accession) or {}
            visible = (not needle or needle in item.text().lower()) and test(status)
            self._study_table.setRowHidden(row, not visible)

    # ------------------------------------------------------------------
    # Internals
    # ------------------------------------------------------------------

    def _start_gene_overlap(self, project_dir: Path) -> None:
        """Measure the shared gene set in the background."""
        self._overlap_label.setText("Counting shared genes...")
        self._overlap_label.show()
        self._overlap_worker = run_worker(
            _GeneOverlapWorker(project_dir, parent=self),
            on_finished=self._on_gene_overlap,
            on_failed=lambda _msg: self._overlap_label.hide(),
        )

    def _on_gene_overlap(self, result: dict) -> None:
        """Show the shared gene count, and what harmonising would add.

        Two studies is the minimum for an intersection to mean anything;
        below that the panel would just restate the study's own gene count,
        so it stays hidden.
        """
        counted = [s for s in result["studies"].values()
                   if s["n_genes"] is not None]
        if len(counted) < 2:
            self._overlap_label.hide()
            return

        lines = [f"{result['shared']:,} genes shared across "
                 f"{len(counted)} studies"]
        pc = result.get("shared_protein_coding")
        if pc is not None:
            lines.append(f"{pc:,} protein-coding")

        harmonised = result.get("harmonised") or {}
        gain = harmonised.get("shared", 0) - result["shared"]
        if gain > 0:
            lines.append(f"+{gain:,} more if gene names are harmonised")

        unreadable = [name for name, s in result["studies"].items()
                      if s["error"]]
        if unreadable:
            lines.append(f"({len(unreadable)} not readable: "
                         f"{', '.join(sorted(unreadable))})")

        self._overlap_label.setText("\n".join(lines))
        self._overlap_label.setToolTip("\n".join(
            f"{name}: {s['n_genes']:,} genes"
            + (f", {s['n_protein_coding']:,} protein-coding"
               if s["n_protein_coding"] is not None else "")
            for name, s in sorted(result["studies"].items())
            if s["n_genes"] is not None))
        self._overlap_label.show()

    def _ordered_rows(self, project_dir: Path):
        """``[(accession, kind, parent)]``: each study followed by its
        subsets, the atlas left out (it has its own section)."""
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

    def _render_study_table(
        self, project_dir: Path, active_accession: str | None
    ) -> None:
        project_dir = Path(project_dir)
        ordered = self._ordered_rows(project_dir)
        self._active_accession = active_accession

        self._study_table.blockSignals(True)
        self._study_table.setRowCount(0)

        active_font = QFont()
        active_font.setBold(True)

        rows: dict[str, dict] = {}
        self._row_status = {}
        all_accessions = list_studies(project_dir)
        for accession, kind, parent in ordered:
            row = self._study_table.rowCount()
            self._study_table.insertRow(row)
            is_active = accession == active_accession
            i = all_accessions.index(accession)

            text = (f"{accession}   subset of {parent}" if kind == "subset"
                    else accession)
            study_item = QTableWidgetItem(text)
            study_item.setData(Qt.ItemDataRole.UserRole, accession)
            study_item.setIcon(_dot_icon(_DOT_COLORS[i % len(_DOT_COLORS)]))
            if kind == "subset":
                study_item.setToolTip(f"Cell-type subset of {parent}")
                study_item.setForeground(QColor(get_color('fg_secondary')))
            if is_active:
                study_item.setFont(active_font)
            self._study_table.setItem(row, 0, study_item)

            study_dir = project_dir / accession
            overview = study_overview(study_dir)
            status = overview["status"]
            self._row_status[accession] = dict(status)
            dataset = overview["dataset"] or {}
            semantics = overview["semantics"] or {}
            rows[accession] = {"kind": kind, "status": status,
                               "configured": bool(semantics)}

            self._study_table.setItem(row, 1, self._active_chip(is_active))

            cells = (f"{dataset.get('n_cells', 0):,}"
                     if dataset.get('n_cells') else "")
            genes = (f"{dataset.get('n_genes', 0):,}"
                     if dataset.get('n_genes') else "")
            for col_idx, value in ((2, cells), (3, genes)):
                cell = QTableWidgetItem(value)
                cell.setTextAlignment(Qt.AlignmentFlag.AlignRight
                                      | Qt.AlignmentFlag.AlignVCenter)
                self._study_table.setItem(row, col_idx, cell)

            offset = 1 + len(self._EXTRA_COLUMNS)
            for col_idx, (key, _label) in enumerate(_STATUS_COLUMNS, start=offset):
                cell = QTableWidgetItem("✓" if status[key] else "")
                cell.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self._study_table.setItem(row, col_idx, cell)

            role_map = semantics.get('role_map', {})
            roles = sorted({r for r in role_map.values() if r != 'exclude'})
            conditions = (f"{len(roles)} ({', '.join(roles)})" if roles else "")
            try:
                mtime = datetime.fromtimestamp(study_dir.stat().st_mtime)
                modified = mtime.strftime("%d %b %Y %H:%M")
            except OSError:
                modified = ""
            tail_start = offset + len(_STATUS_COLUMNS)
            self._study_table.setItem(row, tail_start, QTableWidgetItem(conditions))
            self._study_table.setItem(row, tail_start + 1, QTableWidgetItem(modified))

        self._study_table.blockSignals(False)
        self._empty_studies_label.setVisible(not ordered)

        # The atlas: in the progress, not in the table.
        master = project_dir / MASTER_ACCESSION
        if MASTER_ACCESSION in all_accessions:
            rows[MASTER_ACCESSION] = {"kind": "atlas",
                                      "status": study_overview(master)["status"]}
        studies = [a for a, r in rows.items() if r["kind"] == "study"]
        atlas = read_atlas_facts(project_dir, studies)
        self._progress = project_progress(rows, atlas=atlas)

        counts = {k: sum(1 for s in self._row_status.values() if t(s))
                  for k, _l, t in _FILTERS}
        for key, label, _t in _FILTERS:
            self._filter_buttons[key].setText(f"{label} ({counts[key]})")
        self._apply_study_search()
        self._refresh_progress_views()

        # Select the active (or first) row so the context panel shows it.
        listed = [a for a, *_ in ordered]
        target = active_accession if active_accession in listed else (
            listed[0] if listed else None)
        if target:
            self._select_study_row(target)
        else:
            self._details_accession = None
            self._details_panel.hide()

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

    def _open_selected_in(self, mode: str) -> None:
        if self._details_accession:
            self.open_in_requested.emit(self._details_accession, mode)

    def _emit_import(self, route: str) -> None:
        if self._details_accession:
            self.import_requested.emit(self._details_accession, route)

    def _on_remove_clicked(self):
        if self._details_accession:
            self.study_action_requested.emit(self._details_accession, "remove")

    def _on_go_to_meta(self):
        # Meta works across the project, but the AppWindow slot wants a
        # study to name; any row will do -- prefer the active one.
        accession = self._active_accession or next(
            (a for a, (k, _p) in self._row_kinds.items() if k != "atlas"), "")
        if accession:
            self.open_in_requested.emit(accession, "meta")

    @staticmethod
    def _active_chip(is_active: bool) -> QTableWidgetItem:
        """The 'Active' chip shown beside the study name."""
        item = QTableWidgetItem("Active" if is_active else "")
        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        if is_active:
            font = QFont()
            font.setBold(True)
            item.setFont(font)
            item.setForeground(QColor(get_color('accent_primary')))
        return item

    def _select_study_row(self, accession: str) -> None:
        """Select a study's table row (shows it in the context panel)."""
        for row in range(self._study_table.rowCount()):
            item = self._study_table.item(row, 0)
            if item is not None and item.data(Qt.ItemDataRole.UserRole) == accession:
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
