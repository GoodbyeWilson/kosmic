# Project Workspace.
#
# The entry point for the app: pick or create a project folder, add
# studies, get data into them, optionally build a shared atlas, and
# check everything is ready for analysis. One page (ADR-020 section 5):
#
#   header           "Project setup"
#   workflow         Project -> Studies -> Data -> Shared atlas ->
#                    Study analysis -> Review: click a step for its
#                    guidance and actions, shown just under the steps
#   studies table    the full height of the page
#   right column     the selected study's card, then the shared atlas
#   foot             what to do next, and Continue to meta-analysis
#
# With no project open the page is the welcome view (open, create, recent).
# Stage completion and the next action come from 'kosmic.project_workflow',
# which reads what is on disk.
#
# Pure UI; AppWindow is the only consumer of its signals.
from __future__ import annotations

from datetime import datetime
from pathlib import Path

from PyQt6.QtCore import QSize, Qt, pyqtSignal
from PyQt6.QtGui import QColor, QCursor, QFont
from PyQt6.QtWidgets import (
    QAbstractItemView, QFileDialog, QFrame, QGridLayout, QHBoxLayout,
    QHeaderView, QInputDialog, QLabel, QLineEdit, QMenu, QMessageBox,
    QPushButton, QSizePolicy, QStackedWidget, QTableWidget, QTableWidgetItem,
    QTabWidget, QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.run_worker import run_worker
from kosmic.gui.shared.widgets.base_worker import BaseWorker
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import (
    CaptionLabel, PrimaryButton, SecondaryButton, SecondaryLabel, SidebarPage,
)
from kosmic.gui.shared.widgets.stage_indicator import StageIndicator
from kosmic.manifest import study_overview
from kosmic.paths import MASTER_ACCESSION, list_studies
from kosmic.project_workflow import (
    MIN_STUDIES, STAGE_ATLAS, STAGE_REVIEW, STAGES, ProjectProgress, next_action,
    project_progress, read_atlas_facts, study_kind,
)

_FLAG_COLUMNS = (
    ("raw_data",   "Raw"),
    ("processed",  "Processed"),
    ("de_results", "DE"),
    ("pseudobulk", "Pseudobulk"),
)
_COLUMNS = (["Study", "Cells", "Genes"] + [label for _, label in _FLAG_COLUMNS]
            + ["Conditions", "Last modified", "Status"])
_COL_FLAGS = 3
_COL_CONDITIONS = _COL_FLAGS + len(_FLAG_COLUMNS)
_COL_MODIFIED = _COL_CONDITIONS + 1
_COL_STATUS = _COL_MODIFIED + 1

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

# What the foot says for each next action: (title, detail).
_NEXT_TEXT = {
    "add_study": ("Add your studies",
                  "A meta-analysis needs at least two studies, one folder each."),
    "add_data": ("Add data",
                 "Import or download the dataset for each study."),
    "open_scrna": ("Set samples and conditions",
                   "In scRNA Inspect, say which column holds the samples and which "
                   "the conditions."),
    "open_atlas": ("Annotate the shared atlas",
                   "Cluster and annotate the atlas in scRNA, then propagate its labels."),
    "propagate": ("Propagate the atlas labels",
                  "Copy the atlas's cell types onto each study before running DE."),
    "open_de": ("Run differential expression",
                "Each study needs DE results and pseudobulk counts to be pooled."),
}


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


def _repolish(widget: QWidget) -> None:
    widget.style().unpolish(widget)
    widget.style().polish(widget)


def _chip(text: str = "", state: str = "neutral") -> QLabel:
    """A small filled status chip: 'active', 'ready', 'attention', 'neutral'."""
    chip = QLabel(text)
    chip.setProperty("role", "cell_chip")
    chip.setProperty("state", state)
    chip.setAlignment(Qt.AlignmentFlag.AlignCenter)
    chip.ensurePolished()
    chip.setMinimumWidth(chip.sizeHint().width())
    return chip


def _set_chip(chip: QLabel, text: str, state: str) -> None:
    chip.setText(text)
    chip.setProperty("state", state)
    _repolish(chip)
    chip.ensurePolished()
    chip.setMinimumWidth(chip.sizeHint().width())   # never clipped


def _card() -> tuple[QFrame, QVBoxLayout]:
    frame = QFrame()
    frame.setObjectName("info_panel")
    lay = QVBoxLayout(frame)
    lay.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_LG)
    lay.setSpacing(T.SPACE_MD)
    return frame, lay


def _card_title(text: str, icon: str | None = None) -> tuple[QHBoxLayout, QLabel]:
    row = QHBoxLayout()
    row.setSpacing(T.SPACE_SM)
    icon_label = QLabel()
    icon_label.setFixedSize(22, 22)
    icon_label.setProperty("icon_name", icon or "")
    if icon:
        row.addWidget(icon_label)
    title = QLabel(text)
    title.setProperty("role", "card_title")
    row.addWidget(title)
    return row, icon_label


def _action_button(text: str, icon: str) -> QPushButton:
    """A left-aligned button with an icon: one of a card's actions."""
    btn = SecondaryButton(text)
    btn.setProperty("action_row", True)
    btn.setProperty("icon_name", icon)
    btn.setIconSize(QSize(16, 16))
    btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
    return btn


def _more_button(menu: QMenu, tooltip: str) -> QPushButton:
    """An icon-only "..." button that opens 'menu'."""
    btn = SecondaryButton("")
    btn.setProperty("icon_only", True)
    btn.setProperty("icon_name", "ellipsis")
    btn.setIconSize(QSize(18, 18))
    btn.setFixedWidth(T.CONTROL_HEIGHT + T.SPACE_SM)
    btn.setToolTip(tooltip)
    btn.setMenu(menu)
    return btn


class _KeyValues(QWidget):
    """Rows of 'key   value' with an optional tick, for a card."""

    def __init__(self, rows: list[tuple[str, str]]):
        super().__init__()
        grid = QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(T.SPACE_LG)
        grid.setVerticalSpacing(T.SPACE_SM)
        self._values: dict[str, QLabel] = {}
        self._icons: dict[str, QLabel] = {}
        for i, (key, label) in enumerate(rows):
            k = QLabel(label)
            k.setProperty("role", "kv_key")
            grid.addWidget(k, i, 0)
            v = QLabel("")
            v.setProperty("role", "kv_value")
            v.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            grid.addWidget(v, i, 1)
            ic = QLabel()
            ic.setFixedSize(16, 16)
            grid.addWidget(ic, i, 2)
            self._values[key], self._icons[key] = v, ic
        grid.setColumnStretch(1, 1)

    def set(self, key: str, value: str, ok: bool | None = None, tooltip: str = "") -> None:
        self._values[key].setText(value)
        self._values[key].setToolTip(tooltip)
        icon = self._icons[key]
        if ok is None:
            icon.clear()
        else:
            icon.setPixmap(make_icon("circle-check" if ok else "circle",
                                     get_color('success' if ok else 'fg_tertiary'), 16)
                           .pixmap(16, 16))


class _Checklist(QWidget):
    """A short list of things done (ticked) or still to do."""

    def __init__(self, items: list[tuple[str, str]]):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(T.SPACE_SM)
        self._rows: dict[str, tuple[QLabel, QLabel]] = {}
        for key, text in items:
            row = QHBoxLayout()
            row.setSpacing(T.SPACE_SM)
            icon = QLabel()
            icon.setFixedSize(18, 18)
            row.addWidget(icon)
            label = QLabel(text)
            label.setProperty("role", "checklist_item")
            row.addWidget(label, 1)
            lay.addLayout(row)
            self._rows[key] = (icon, label)

    def set(self, key: str, done: bool) -> None:
        icon, label = self._rows[key]
        icon.setPixmap(make_icon("circle-check" if done else "circle",
                                 get_color('success' if done else 'fg_tertiary'), 18)
                       .pixmap(18, 18))
        label.setProperty("done", done)
        _repolish(label)


class _GeneOverlapWorker(BaseWorker):
    """Measure how many gene names the project's studies have in common.

    Reads each study's ``var`` index only -- no expression data -- so this
    stays cheap even where the matrices run to tens of gigabytes. Runs off
    the GUI thread anyway because it touches every study's file. Only the
    independent studies are passed in: the atlas and the subsets are made
    from them and would not change the intersection.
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


class _ProjectPage(SidebarPage):
    """Studies (content) with the atlas and summary cards on the right."""

    SIDEBAR_RIGHT = True
    SIDEBAR_WIDTH = 460
    SIDEBAR_MIN_WIDTH = 420
    INITIAL_SIZES = (440, 1000)
    CONTENT_MARGINS = (0, 0, 0, 0)
    SIDEBAR_MARGINS = (0, T.SPACE_LG, T.SPACE_LG, T.SPACE_LG)
    SIDEBAR_SPACING = T.SPACE_LG


class ProjectWorkspace(QWidget):
    """KOSMIC Project hub: one page over the studies table."""

    # No vertical workflow: the stage cards on the page are the guide.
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
        self._overlap: dict | None = None
        self._build_ui()

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------

    def _build_ui(self):
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        self._add_data_menu = self._make_add_data_menu()
        page = self._page = _ProjectPage(self)
        outer.addWidget(page)
        page.set_page_header(
            "Project setup",
            "Manage studies, prepare their data and run analysis across studies.")
        self._stages = StageIndicator([name for name, _ in STAGES])
        self._stages.stage_clicked.connect(self._show_step)
        stage_wrap = QWidget()
        sw = QVBoxLayout(stage_wrap)
        sw.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, 0)
        sw.setSpacing(T.SPACE_SM)
        sw.addWidget(self._stages)
        sw.addWidget(self._build_guidance())
        stage_wrap.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        self._stage_wrap = stage_wrap
        page.insert_below_header(stage_wrap)

        self._content_stack = QStackedWidget()
        self._content_stack.addWidget(self._build_welcome_pane())
        self._content_stack.addWidget(self._build_studies_pane())
        page.content_layout.addWidget(self._content_stack)

        page.sidebar_layout.addWidget(self._build_study_card())
        page.sidebar_layout.addWidget(self._build_atlas_card())
        page.sidebar_layout.addStretch()

        bar = page.action_bar
        self._foot = self._build_foot()
        bar.add_secondary(self._foot)
        self._next_btn = PrimaryButton("")
        self._next_btn.clicked.connect(self._do_next_action)
        bar.add_primary(self._next_btn)

        self._content_stack.setCurrentIndex(self._CONTENT_WELCOME)
        self._show_project_chrome(False)
        self.refresh_theme()

    # -- welcome --------------------------------------------------------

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

    # -- studies: table and the selected study ----------------------------

    def _build_studies_pane(self) -> QWidget:
        pane = QWidget()
        layout = QVBoxLayout(pane)
        layout.setContentsMargins(T.SPACE_LG, T.SPACE_LG, T.SPACE_LG, T.SPACE_LG)
        layout.setSpacing(T.SPACE_MD)

        head_row = QHBoxLayout()
        head_row.setSpacing(T.SPACE_SM)
        self._studies_title = QLabel("Studies")
        self._studies_title.setProperty("role", "section_heading")
        head_row.addWidget(self._studies_title)
        head_row.addStretch()
        project_menu = QMenu(self)
        project_menu.addAction("Refresh", self.refresh_requested.emit)
        project_menu.addAction("Open project folder", self.open_project_folder_requested.emit)
        self._project_more_btn = _more_button(project_menu, "More project actions")
        head_row.addWidget(self._project_more_btn)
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
        self._search_edit.setMinimumWidth(200)
        self._search_edit.setMaximumWidth(360)
        self._search_action = self._search_edit.addAction(
            make_icon("search", get_color('fg_tertiary'), 16),
            QLineEdit.ActionPosition.LeadingPosition)
        self._search_edit.textChanged.connect(self._apply_study_search)
        filter_row.addWidget(self._search_edit, 1)
        layout.addLayout(filter_row)

        # Everything you can do to a study lives in its card below; the table
        # is for choosing.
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
        header = self._study_table.horizontalHeader()
        # Every column fits its contents; Conditions takes what is left.
        for i in range(len(_COLUMNS)):
            header.setSectionResizeMode(i, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(_COL_CONDITIONS, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(_COL_STATUS, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(_COL_STATUS, 130)      # the widest chip, "Not analysed"
        layout.addWidget(self._study_table, 1)

        self._empty_studies_label = SecondaryLabel(
            "No studies yet. Use Add study to create a folder for each dataset.")
        self._empty_studies_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self._empty_studies_label)
        self._empty_studies_label.hide()

        return pane

    def _build_study_card(self) -> QWidget:
        """The selected study: what it is, where it stands, and the
        workspaces to open it in."""
        card, lay = _card()
        self._details_panel = card

        head = QHBoxLayout()
        head.setSpacing(T.SPACE_SM)
        self._details_dot = QLabel()
        head.addWidget(self._details_dot)
        self._details_name = QLabel("")
        self._details_name.setProperty("role", "card_heading")
        head.addWidget(self._details_name)
        self._details_active_badge = _chip("Active", "active")
        head.addWidget(self._details_active_badge)
        # What kind of folder this is: a study or a subset of one. They look
        # identical on disk, and a subset beside its parent is the first
        # thing that confuses a new user.
        self._details_kind = CaptionLabel("")
        head.addWidget(self._details_kind)
        head.addStretch()
        lay.addLayout(head)

        self._details_tabs = QTabWidget()
        self._ov_panel = _KeyValues([('dataset', "Dataset"), ('conditions', "Conditions"),
                                     ('modified', "Last modified"), ('status', "Status")])
        self._assets_panel = _KeyValues([('raw', "Raw data"), ('processed', "Processed data"),
                                         ('de', "DE results"), ('pseudobulk', "Pseudobulk")])
        self._mapping_panel = _KeyValues([('sample', "Sample column"),
                                          ('condition', "Condition column"),
                                          ('control', "Control"), ('disease', "Disease"),
                                          ('excluded', "Exclusions")])
        for widget, name in ((self._ov_panel, "Overview"), (self._assets_panel, "Data"),
                             (self._mapping_panel, "Mapping")):
            wrap = QWidget()
            wl = QVBoxLayout(wrap)
            wl.setContentsMargins(0, T.SPACE_SM, 0, 0)
            wl.addWidget(widget)
            wl.addStretch()
            self._details_tabs.addTab(wrap, name)
        lay.addWidget(self._details_tabs)

        steps_title = QLabel("Next steps for this study")
        steps_title.setProperty("role", "card_subtitle")
        lay.addWidget(steps_title)
        self._study_steps = _Checklist([
            ("data", "Add data"),
            ("mapping", "Set samples and conditions"),
            ("prepared", "Prepare data (QC, DE, pseudobulk)"),
            ("meta", "Include in meta-analysis"),
        ])
        lay.addWidget(self._study_steps)

        open_title = QLabel("Open this study in")
        open_title.setProperty("role", "card_subtitle")
        lay.addWidget(open_title)
        actions = QGridLayout()
        actions.setSpacing(T.SPACE_SM)
        self._open_buttons = {}
        for i, (label, mode, icon, tip) in enumerate((
                ("Single-cell analysis", "scrna", "umap", ""),
                ("Differential expression", "de", "volcano", ""),
                ("Results and figures", "figures", "image",
                 "Export this study's figures from its saved results. Nothing is "
                 "loaded and the active study does not change."),
                ("Samples and conditions", "inspect", "settings",
                 "Open the study in scRNA Inspect, where its sample and condition "
                 "columns and their roles are set."))):
            btn = _action_button(label, icon)
            btn.setToolTip(tip)
            btn.clicked.connect(lambda _c=False, m=mode: self._open_selected_in(m))
            actions.addWidget(btn, i // 2, i % 2)
            self._open_buttons[mode] = btn
        self._samples_btn = self._open_buttons["inspect"]

        more = QMenu(self)
        more.addMenu(self._make_add_data_menu()).setText("Add data")
        more.addAction("Open in meta-analysis", lambda: self._open_selected_in("meta"))
        more.addAction("Open folder", lambda: self.study_action_requested.emit(
            self._details_accession or "", "open_folder"))
        more.addSeparator()
        more.addAction("Remove study...", self._on_remove_clicked)
        self._study_more_btn = _action_button("More", "ellipsis")
        self._study_more_btn.setMenu(more)
        actions.addWidget(self._study_more_btn, 2, 0, 1, 2)
        lay.addLayout(actions)
        card.hide()
        return card

    def _make_add_data_menu(self) -> QMenu:
        add = QMenu("Add data", self)
        add.addAction("Import h5ad...", lambda: self._emit_import('h5ad'))
        add.addAction("Import Seurat RDS / Robj...", lambda: self._emit_import('rds'))
        add.addAction("Import CSV / TSV...", lambda: self._emit_import('csv'))
        add.addSeparator()
        add.addAction("Download from GEO...", lambda: self._emit_import('geo'))
        add.addAction("Assemble from parts...", lambda: self._emit_import('assemble'))
        return add


    # -- right column -------------------------------------------------------

    def _build_atlas_card(self) -> QWidget:
        card, lay = _card()
        self._atlas_panel = card
        head, self._atlas_icon = _card_title("Shared atlas", "layers")
        self._atlas_chip = _chip("Optional", "neutral")
        head.addWidget(self._atlas_chip)
        head.addStretch()
        menu = QMenu(self)
        menu.addAction("Open in single-cell analysis",
                       lambda: self.open_in_requested.emit(MASTER_ACCESSION, "scrna"))
        menu.addAction("Open in differential expression",
                       lambda: self.open_in_requested.emit(MASTER_ACCESSION, "de"))
        menu.addAction("Open results and figures",
                       lambda: self.open_in_requested.emit(MASTER_ACCESSION, "figures"))
        self._atlas_menu = menu
        self._atlas_more_btn = _more_button(menu, "Open the atlas")
        head.addWidget(self._atlas_more_btn)
        lay.addLayout(head)

        self._atlas_caption = CaptionLabel(
            "Optional. Combine the studies to annotate cell types once, across "
            "all of them.")
        self._atlas_caption.setWordWrap(True)
        lay.addWidget(self._atlas_caption)
        self._atlas_values = _KeyValues([('nuclei', "Nuclei"), ('genes', "Shared genes"),
                                         ('coding', "Protein-coding genes"),
                                         ('labels', "Labels on studies")])
        lay.addWidget(self._atlas_values)
        # Combining is an inner join on gene names, so the atlas carries only
        # what every study has; harmonising names first can widen it.
        self._harmonise_note = CaptionLabel("")
        self._harmonise_note.setWordWrap(True)
        self._harmonise_note.hide()
        lay.addWidget(self._harmonise_note)

        return card

    def _build_guidance(self) -> QWidget:
        """The selected step: what it is for, where the project stands on
        it, and its actions."""
        card, lay = _card()
        self._guidance = card
        head = QHBoxLayout()
        head.setSpacing(T.SPACE_MD)
        text = QVBoxLayout()
        text.setSpacing(0)
        self._step_kicker = QLabel("")
        self._step_kicker.setProperty("role", "step_kicker")
        text.addWidget(self._step_kicker)
        self._step_title = QLabel("")
        self._step_title.setProperty("role", "card_heading")
        text.addWidget(self._step_title)
        head.addLayout(text)
        head.addStretch()
        self._step_help_btn = QPushButton("Help on this step")
        self._step_help_btn.setProperty("role", "link_accent")
        self._step_help_btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self._step_help_btn.clicked.connect(
            lambda: self.help_requested.emit(STAGES[self._stages.selected()][1]))
        head.addWidget(self._step_help_btn, 0, Qt.AlignmentFlag.AlignTop)
        lay.addLayout(head)

        self._step_pages = QStackedWidget()
        self._step_status: list[QLabel] = []
        add_menu = self._add_data_menu

        def open_project_btn():
            b = _action_button("Open project...", "folder-open")
            b.clicked.connect(self.choose_project_to_open)
            return b

        def new_project_btn():
            b = _action_button("New project...", "plus")
            b.clicked.connect(self.choose_new_project)
            return b

        folder = _action_button("Open project folder", "folder")
        folder.clicked.connect(self.open_project_folder_requested.emit)

        self._add_study_btn = PrimaryButton("Add study")
        self._add_study_btn.setProperty("icon_name", "plus")
        self._add_study_btn.setToolTip("Create a folder for each dataset, named by accession.")
        self._add_study_btn.clicked.connect(self._on_add_study_clicked)
        remove = _action_button("Remove selected study...", "x")
        remove.clicked.connect(self._on_remove_clicked)

        self._step_import_btn = PrimaryButton("Import data")
        self._step_import_btn.setMenu(add_menu)
        self._step_import_btn.setToolTip(
            "Import a local file, download from GEO, or assemble from parts, into "
            "the study selected in the table.")
        no_data = _action_button("Show studies without data", "filter-funnel")
        no_data.clicked.connect(lambda: self._set_filter("no_data"))

        self._combine_btn = PrimaryButton("Create atlas")
        self._combine_btn.setProperty("icon_name", "refresh-cw")
        self._combine_btn.setToolTip(
            "Merge the project's studies into one dataset for shared clustering "
            "and annotation.")
        self._combine_btn.clicked.connect(self.combine_requested.emit)
        open_atlas = _action_button("Open atlas in single-cell analysis", "umap")
        open_atlas.clicked.connect(
            lambda: self.open_in_requested.emit(MASTER_ACCESSION, "scrna"))
        self._step_open_atlas_btn = open_atlas
        self._propagate_btn = _action_button("Propagate labels", "tag")
        self._propagate_btn.setToolTip(
            "Copy the atlas's cell-type annotation onto each study as "
            "cell_type_atlas.")
        self._propagate_btn.clicked.connect(
            lambda: self.study_action_requested.emit(MASTER_ACCESSION, "propagate_labels"))

        self._step_scrna_btn = PrimaryButton("Open in single-cell analysis")
        self._step_scrna_btn.clicked.connect(lambda: self._open_selected_in("scrna"))
        self._step_de_btn = _action_button("Open in differential expression", "volcano")
        self._step_de_btn.clicked.connect(lambda: self._open_selected_in("de"))
        not_analysed = _action_button("Show studies not analysed", "filter-funnel")
        not_analysed.clicked.connect(lambda: self._set_filter("not_ready"))

        show_ready = _action_button("Show ready studies", "filter-funnel")
        show_ready.clicked.connect(lambda: self._set_filter("ready"))
        self._step_meta_btn = PrimaryButton("Continue to meta-analysis")
        self._step_meta_btn.clicked.connect(self._on_go_to_meta)

        pages = (
            ("A project is a folder with one subfolder per study. Everything KOSMIC "
             "makes for this analysis is kept inside it. KOSMIC reopens the last "
             "project you used.",
             [open_project_btn(), new_project_btn(), folder]),
            ("Add each dataset you want to compare as a study, named by its public "
             "accession (for example GSE183852). This creates the study's folder; "
             "its data comes next. A meta-analysis needs at least two studies.",
             [self._add_study_btn, remove]),
            ("Select a study in the table, then import or download its data. KOSMIC "
             "keeps the original file in raw_data/ and converts it into the working "
             "dataset in processed_data/.",
             [self._step_import_btn, no_data]),
            ("Optional. Combine the studies into one atlas, cluster and annotate it "
             "once in single-cell analysis, then propagate its labels back so a cell "
             "type means the same thing in every study. Skip it if every study is "
             "already annotated to a scheme you trust.",
             [self._combine_btn, open_atlas, self._propagate_btn]),
            ("Each study is processed on its own. In single-cell analysis, set its "
             "samples and conditions and run QC; then in differential expression run "
             "DE, which also writes the pseudobulk counts the meta-analysis pools.",
             [self._step_scrna_btn, self._step_de_btn, not_analysed]),
            ("Meta-analysis pools the studies and subsets that have DE results and "
             "pseudobulk counts. Check which are ready, then continue: in "
             "Meta-analysis you choose which to pool.",
             [show_ready, self._step_meta_btn]),
        )
        self._step_icon_buttons = [b for _t, btns in pages for b in btns
                                   if b.property("icon_name")]
        for text, buttons in pages:
            page = QWidget()
            pl = QVBoxLayout(page)
            pl.setContentsMargins(0, 0, 0, 0)
            pl.setSpacing(T.SPACE_SM)
            body = SecondaryLabel(text)
            body.setWordWrap(True)
            pl.addWidget(body)
            status = QLabel("")
            status.setProperty("role", "step_status")
            status.setWordWrap(True)
            pl.addWidget(status)
            self._step_status.append(status)
            row = QHBoxLayout()
            row.setSpacing(T.SPACE_SM)
            for b in buttons:
                row.addWidget(b)
            row.addStretch()
            pl.addLayout(row)
            self._step_pages.addWidget(page)
        lay.addWidget(self._step_pages)
        return card

    def _show_step(self, index: int) -> None:
        """Show a workflow step's guidance and actions."""
        self._stages.select(index)
        self._step_pages.setCurrentIndex(index)
        name = STAGES[index][0]
        self._step_kicker.setText(f"STEP {index + 1} OF {len(STAGES)}")
        self._step_title.setText(name + (" (optional)" if index == STAGE_ATLAS else ""))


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
        self._foot_detail = QLabel("")
        self._foot_detail.setProperty("role", "stage_detail")
        text.addWidget(self._foot_detail)
        row.addLayout(text)
        self._foot_ok = False
        return foot

    # ------------------------------------------------------------------
    # AppWindow's view of the page
    # ------------------------------------------------------------------

    @property
    def selected_accession(self) -> str | None:
        """The study highlighted in the table (shown in its card)."""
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
        if new_project:
            current = self._progress.current_stage
            self._show_step(STAGE_REVIEW if current is None else current)
        self.progress_changed.emit()
        if new_project:
            self._start_gene_overlap(project_dir)

    def update_active_study(self, active_accession: str | None) -> None:
        """Refresh the active-row markers (bold font, Status chip, card badge).

        Also moves the row selection onto the newly active study, so the
        card follows it. Selection stays a separate idea -- clicking another
        row still inspects that study without changing which one is active --
        but the two coincide until you deliberately look elsewhere.

        Skips the filesystem scan that ``show_project`` runs, so this is
        cheap to call on every study-click.
        """
        if self._project_dir is None:
            return
        self._active_accession = active_accession
        for row in range(self._study_table.rowCount()):
            item = self._study_table.item(row, 0)
            if item is None:
                continue
            accession = item.data(Qt.ItemDataRole.UserRole)
            font = QFont()
            font.setBold(accession == active_accession)
            item.setFont(font)
            self._set_row_status(row, accession)
        if active_accession:
            self._select_study_row(active_accession)
        if self._details_accession:
            self._details_active_badge.setVisible(
                self._details_accession == active_accession)

    def refresh_theme(self):
        self._welcome_open_btn.setIcon(make_icon("folder", "#ffffff", 16))
        fg = get_color('fg_primary')
        for btn in (*self._open_buttons.values(), self._study_more_btn,
                    self._project_more_btn, self._atlas_more_btn,
                    *self._step_icon_buttons):
            if btn.property("icon_name"):
                colour = "#ffffff" if btn.objectName() == "primary_button" else fg
                btn.setIcon(make_icon(btn.property("icon_name"), colour, 16))
        self._atlas_icon.setPixmap(make_icon("layers", get_color('accent_primary'), 22)
                                   .pixmap(22, 22))
        self._search_action.setIcon(make_icon("search", get_color('fg_tertiary'), 16))
        self._stages.refresh_theme()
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
    # Readiness: stages, atlas, summary, foot
    # ------------------------------------------------------------------

    def _show_project_chrome(self, project_open: bool) -> None:
        """The welcome page stands alone; the rest belongs to a project."""
        page = self._page
        page.page_header.setVisible(project_open)
        self._stage_wrap.setVisible(project_open)
        container = page._sidebar_scroll or page.sidebar
        container.setVisible(project_open)
        self._foot.setVisible(project_open)
        self._next_btn.setVisible(project_open and self._next_is_a_button())

    def _refresh_progress_views(self) -> None:
        p = self._progress
        self._next = next_action(p)
        ready = p.complete[STAGE_REVIEW]

        self._stages.set_state(p.complete, p.current_stage)
        if ready:
            all_prepared = p.n_ready == p.n_rows
            self._stages.set_summary(
                "Ready", f"All {p.n_rows} studies prepared" if all_prepared
                else f"{p.n_ready} of {p.n_rows} studies prepared", True)
        elif self._next is not None:
            self._stages.set_summary("Next step", self._next.label, False)

        self._studies_title.setText(f"Studies ({p.n_rows})" if p.project_open else "Studies")

        # Foot: where the project stands, and the action that moves it on.
        if ready:
            self._set_foot(True, "Project ready for meta-analysis",
                           f"{p.n_ready} of {p.n_rows} studies have the required "
                           f"results (DE and pseudobulk).")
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

        self._refresh_atlas_card()
        self._refresh_step_status()

    def _refresh_step_status(self) -> None:
        """Each step's line on where the project stands, and its buttons
        enabled to match."""
        p = self._progress
        if not p.project_open:
            return
        kinds = [k for k, _ in self._row_kinds.values()]
        n_sub = kinds.count("subset")
        project = self._project_dir

        def names(items):
            return ", ".join(items[:6]) + (f" and {len(items) - 6} more" if len(items) > 6 else "")

        lines = [
            f"Open: {project.name}  ({project})" if project else "",
            f"{p.n_studies} independent {'study' if p.n_studies == 1 else 'studies'}"
            + (f" and {n_sub} {'subset' if n_sub == 1 else 'subsets'}" if n_sub else "")
            + ("" if p.n_studies >= MIN_STUDIES else f". Add at least {MIN_STUDIES}."),
            (f"Without data: {names(p.missing_data)}." if p.missing_data
             else "Every study has data." if p.n_studies else "No studies yet."),
            self._atlas_status_line(),
            (f"Not yet analysed: {names(p.not_analysed)}." if p.not_analysed
             else "Every study has DE results and pseudobulk counts."
             if p.n_studies and not p.missing_data else "Studies need data first."),
            f"{p.n_ready} of {p.n_rows} ready for meta-analysis"
            + ("." if p.n_ready >= MIN_STUDIES else f"; at least {MIN_STUDIES} are needed."),
        ]
        for label, line, done in zip(self._step_status, lines, p.complete):
            label.setText(line)
            label.setProperty("done", bool(done))
            _repolish(label)
        self._step_meta_btn.setEnabled(p.complete[STAGE_REVIEW])
        self._step_open_atlas_btn.setEnabled(p.has_atlas)

    def _atlas_status_line(self) -> str:
        p = self._progress
        if not p.has_atlas:
            return ("No shared atlas." if p.n_studies >= MIN_STUDIES
                    else f"Needs at least {MIN_STUDIES} studies with processed data.")
        if not p.atlas.annotated:
            return "Atlas built. Cluster and annotate it in single-cell analysis."
        if p.atlas.unlabelled:
            return f"Atlas annotated. Labels not yet on: {', '.join(p.atlas.unlabelled)}."
        return "Atlas annotated, and every study carries its labels."

    def _refresh_atlas_card(self) -> None:
        p = self._progress
        built = p.has_atlas
        self._atlas_caption.setVisible(not built)
        self._atlas_values.setVisible(built)
        self._atlas_more_btn.setEnabled(built)
        self._combine_btn.setText("Rebuild atlas" if built else "Create atlas")
        self._combine_btn.setEnabled(p.n_studies >= MIN_STUDIES)
        self._propagate_btn.setEnabled(built and p.atlas.annotated)
        if not built:
            _set_chip(self._atlas_chip, "Optional", "neutral")
            if p.n_studies < MIN_STUDIES:
                self._atlas_caption.setText(
                    f"Optional. Needs at least {MIN_STUDIES} studies with "
                    f"processed data.")
            return
        if not p.atlas.annotated:
            _set_chip(self._atlas_chip, "Built", "neutral")
            labels, ok = "Annotate the atlas first", None
        else:
            labelled = p.n_studies - len(p.atlas.unlabelled)
            done = not p.atlas.unlabelled
            _set_chip(self._atlas_chip, "Labels propagated" if done else "Annotated",
                      "ready" if done else "neutral")
            labels, ok = f"{labelled} of {p.n_studies}", done
        dataset = (study_overview(self._project_dir / MASTER_ACCESSION)["dataset"] or {}
                   if self._project_dir else {})
        n_cells = dataset.get("n_cells")
        self._atlas_values.set('nuclei', f"{n_cells:,}" if n_cells else "not recorded")
        shared, coding = self._overlap_counts()
        self._atlas_values.set('genes', shared, tooltip=self._overlap_tooltip())
        self._atlas_values.set('coding', coding)
        self._atlas_values.set('labels', labels, ok=ok)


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
            self._add_data_menu.exec(QCursor.pos())
        elif nxt.key in ("open_scrna", "open_atlas"):
            self.open_in_requested.emit(nxt.accession, "scrna")
        elif nxt.key == "propagate":
            self.study_action_requested.emit(MASTER_ACCESSION, "propagate_labels")
        elif nxt.key == "open_de":
            self.open_in_requested.emit(nxt.accession, "de")
        elif nxt.key == "continue_meta":
            self._on_go_to_meta()

    # ------------------------------------------------------------------
    # The selected study's card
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
        self._step_import_btn.setText(f"Import data into {accession}")
        self._step_scrna_btn.setText(f"Open {accession} in single-cell analysis")
        self._step_de_btn.setText(f"Open {accession} in differential expression")
        accessions = list_studies(project_dir)
        idx = accessions.index(accession) if accession in accessions else 0
        self._details_dot.setPixmap(
            _dot_icon(_DOT_COLORS[idx % len(_DOT_COLORS)]).pixmap(12, 12))
        self._details_name.setText(accession)
        kind, parent = self._row_kinds.get(accession) or study_kind(study_dir)
        self._details_kind.setText(f"Subset of {parent}" if kind == "subset" else "")
        self._details_active_badge.setVisible(accession == self._active_accession)

        ready = bool(status["de_results"] and status["pseudobulk"])
        if dataset:
            self._ov_panel.set(
                'dataset', f"{dataset.get('n_cells', 0):,} cells × "
                f"{dataset.get('n_genes', 0):,} genes", tooltip=dataset.get('file', ''))
        else:
            self._ov_panel.set('dataset', "not recorded")
        self._ov_panel.set('conditions', self._conditions_text(semantics) or "not set")
        try:
            mtime = datetime.fromtimestamp(study_dir.stat().st_mtime)
            self._ov_panel.set('modified', mtime.strftime("%d %b %Y %H:%M"))
        except OSError:
            self._ov_panel.set('modified', "?")
        self._ov_panel.set('status', self._verdict(status, semantics),
                           ok=True if ready else None)

        asset_paths = {'raw': "raw_data/", 'processed': "processed_data/",
                       'de': "results/de_analysis/", 'pseudobulk': "results/de_analysis/"}
        for key, flag in (('raw', status["raw_data"]), ('processed', status["processed"]),
                          ('de', status["de_results"]), ('pseudobulk', status["pseudobulk"])):
            self._assets_panel.set(key, "Available" if flag else "None",
                                   ok=bool(flag), tooltip=str(study_dir / asset_paths[key]))

        role_map = semantics.get('role_map', {})
        controls = [v for v, r in role_map.items() if r == 'control']
        diseases = [v for v, r in role_map.items() if r == 'disease']
        excludes = [v for v, r in role_map.items() if r == 'exclude']
        for key, value in (('sample', semantics.get('sample_column')),
                           ('condition', semantics.get('condition_column')),
                           ('control', ", ".join(controls)),
                           ('disease', ", ".join(diseases))):
            self._mapping_panel.set(key, str(value) if value else "not set", ok=bool(value))
        self._mapping_panel.set('excluded', ", ".join(excludes) if excludes else "None")

        self._study_steps.set("data", bool(status["raw_data"] or status["processed"]))
        self._study_steps.set("mapping", bool(semantics))
        self._study_steps.set("prepared", ready)
        self._study_steps.set("meta", ready)
        self._details_panel.show()

    @staticmethod
    def _verdict(status: dict, semantics: dict) -> str:
        if not status["raw_data"] and not status["processed"]:
            return "No data"
        if not status["processed"]:
            return "Raw only: convert in scRNA Load Data"
        if not semantics:
            return "Samples and conditions not set"
        if not (status["de_results"] and status["pseudobulk"]):
            return "Needs DE and pseudobulk"
        return "Ready for meta-analysis"

    @staticmethod
    def _conditions_text(semantics: dict) -> str:
        roles = sorted({r for r in (semantics.get('role_map') or {}).values()
                        if r != 'exclude'})
        return f"{len(roles)} ({', '.join(roles)})" if roles else ""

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
        """Measure the genes the independent studies share, in the background."""
        studies = [a for a, (k, _p) in self._row_kinds.items() if k == "study"]
        self._overlap_worker = run_worker(
            _GeneOverlapWorker(project_dir, studies, parent=self),
            on_finished=self._on_gene_overlap,
            on_failed=lambda _msg: None,
        )

    def _on_gene_overlap(self, result: dict) -> None:
        """Keep the shared-gene counts; two studies is the minimum for an
        intersection to mean anything."""
        counted = [s for s in result["studies"].values() if s["n_genes"] is not None]
        self._overlap = result if len(counted) >= 2 else None
        harmonised = (result.get("harmonised") or {}).get("shared", 0)
        gain = harmonised - result["shared"] if self._overlap else 0
        self._harmonise_note.setText(
            f"{gain:,} more genes would be shared if gene names were harmonised."
            if gain > 0 else "")
        self._harmonise_note.setVisible(gain > 0)
        self._refresh_atlas_card()

    def _overlap_counts(self) -> tuple[str, str]:
        if self._overlap is None:
            return "–", "–"
        pc = self._overlap.get("shared_protein_coding")
        return f"{self._overlap['shared']:,}", (f"{pc:,}" if pc is not None else "–")

    def _overlap_tooltip(self) -> str:
        if self._overlap is None:
            return ""
        lines = [f"Shared across {sum(1 for s in self._overlap['studies'].values() if s['n_genes'] is not None)} studies:"]
        lines += [f"{name}: {s['n_genes']:,} genes"
                  for name, s in sorted(self._overlap["studies"].items())
                  if s["n_genes"] is not None]
        unreadable = sorted(n for n, s in self._overlap["studies"].items() if s["error"])
        if unreadable:
            lines.append(f"Not readable: {', '.join(unreadable)}")
        return "\n".join(lines)

    def _ordered_rows(self, project_dir: Path):
        """``[(accession, kind, parent)]``: each study followed by its
        subsets, the atlas left out (it has its own card)."""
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
            hl.addWidget(_chip())
            hl.addStretch()
            self._study_table.setCellWidget(row, _COL_STATUS, holder)
        _set_chip(holder.findChild(QLabel), text, state)

    def _render_study_table(
        self, project_dir: Path, active_accession: str | None
    ) -> None:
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
            study_item.setIcon(_dot_icon(_DOT_COLORS[i % len(_DOT_COLORS)]))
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
                                      QTableWidgetItem(self._conditions_text(semantics)))
            try:
                mtime = datetime.fromtimestamp(study_dir.stat().st_mtime)
                modified = mtime.strftime("%d %b %Y %H:%M")
            except OSError:
                modified = ""
            self._study_table.setItem(row, _COL_MODIFIED, QTableWidgetItem(modified))
            self._set_row_status(row, accession)

        self._study_table.blockSignals(False)
        self._empty_studies_label.setVisible(not ordered)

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

        # Select the active (or first) row so its card shows.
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

    def _select_study_row(self, accession: str) -> None:
        """Select a study's table row (shows its card)."""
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
