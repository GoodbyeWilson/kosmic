# FigureExportWorkspace -- sibling to scRNA / DE / Meta. Holds references
# to the scRNA, DE and Meta-Analysis workspaces; the scRNA and DE figure
# pages read them through the study source (below), the Meta figures
# through the Meta workspace's figure_inputs(). Callers bump 'data_version'
# when underlying state changes so cached pixmaps invalidate.
#
# The figure list shows one section at a time -- the figures of the scRNA,
# DE or Meta-Analysis workspace, chosen with a switch above it -- and greys
# the figures whose data is not available, naming the step to run in the
# tooltip. main.py opens the section of the workspace the user came from.
#
# The scRNA and DE figures show one study, named above the switch, through
# 'self.source' (ADR-014): a workspace's data when it holds the study, else
# the study's folder. main.py sets it to the active study, or to the study
# of the Project page's 'Open in Figures'. When
# the study has more than one DE run (one per cell type and method, say),
# the DE section shows a Run selector above the list.
#
# The Meta figures draw 'meta_inputs()': the Meta-Analysis workspace's run
# when it holds one, else a run saved in the project's meta_analysis/
# folder (kosmic.meta_analysis.saved), chosen with the same Run selector in
# the Meta section.
from __future__ import annotations

from pathlib import Path
from typing import Optional

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QBrush, QColor
from PyQt6.QtWidgets import (
    QButtonGroup, QCheckBox, QComboBox, QFrame, QHBoxLayout, QLabel, QListWidget,
    QListWidgetItem, QPushButton, QStackedWidget, QVBoxLayout, QWidget,
)

from kosmic.gui.figure_export.pages._base import FigurePage
from kosmic.gui.figure_export.shared.study_source import StudySource
from kosmic.gui.shared import borderless
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import SecondaryLabel
from kosmic.gui.figure_export.pages.cell_types import (
    CompositionPage, MarkerDotPlotPage, MarkerScoreUMAPPage,
)
from kosmic.gui.figure_export.pages.dataset_summary import DatasetSummaryPage
from kosmic.gui.figure_export.pages.elbow import PCAElbowPage
from kosmic.gui.figure_export.pages.fgsea import FgseaPage
from kosmic.gui.figure_export.pages.label_agreement import LabelAgreementPage
from kosmic.gui.figure_export.pages.gene_heatmap import GeneHeatmapPage
from kosmic.gui.figure_export.pages.leading_edge import LeadingEdgeHeatmapPage
from kosmic.gui.figure_export.pages.library_gsea import LibraryGseaPage
from kosmic.gui.figure_export.pages.library_gsea_mountain import LibraryGseaMountainPage
from kosmic.gui.figure_export.pages.methods_comparison import (
    GenesCalledByCellTypePage, MethodsVennPage,
)
from kosmic.gui.figure_export.pages.upset import MethodsUpSetPage, StudyUpSetPage
from kosmic.gui.figure_export.pages.meta_figures import (
    DirectionAgreementByCellTypePage, DirectionAgreementPage, LeaveOneOutPage,
    MetaVolcanoPage, ReplicatedGenesPage, StudyDECountsPage, StudyForestPage,
    VoteLevelsByCellTypePage, VoteLevelsPage,
)
from kosmic.gui.figure_export.pages.patient_dotplot import PatientDotplotPage
from kosmic.gui.figure_export.pages.pathway_bubble import PathwayBubblePage
from kosmic.gui.figure_export.pages.qc_violins import CellFilteringPage, QCViolinsPage
from kosmic.gui.figure_export.pages.topde_summary import TopDESummaryPage
from kosmic.gui.figure_export.pages.umap import UMAPPage
from kosmic.gui.figure_export.pages.variable_genes import VariableGenesPage
from kosmic.gui.figure_export.pages.volcano import VolcanoPage


# (group_label, page_class)
_PAGE_REGISTRY: list[tuple[str, type[FigurePage]]] = [
    # Embeddings
    ("Embeddings", UMAPPage),
    # Cell types
    ("Cell Types", MarkerDotPlotPage),
    ("Cell Types", MarkerScoreUMAPPage),
    ("Cell Types", CompositionPage),
    ("Cell Types", LabelAgreementPage),
    # Single-cell QC
    ("Single-cell QC", QCViolinsPage),
    ("Single-cell QC", CellFilteringPage),
    ("Single-cell QC", VariableGenesPage),
    # Clustering
    ("Clustering", PCAElbowPage),
    # Differential Expression
    ("Differential Expression", VolcanoPage),
    ("Differential Expression", GeneHeatmapPage),
    ("Differential Expression", TopDESummaryPage),
    ("Differential Expression", DatasetSummaryPage),
    # Pathway Activity
    ("Pathway Activity", PathwayBubblePage),
    ("Pathway Activity", PatientDotplotPage),
    # Enrichment
    ("Enrichment", FgseaPage),
    ("Enrichment", LibraryGseaPage),
    ("Enrichment", LibraryGseaMountainPage),
    ("Enrichment", LeadingEdgeHeatmapPage),
    # Meta-Analysis (ADR-010)
    ("Meta-Analysis", MetaVolcanoPage),
    ("Meta-Analysis", StudyForestPage),
    ("Meta-Analysis", LeaveOneOutPage),
    ("Meta-Analysis", StudyUpSetPage),
    ("Meta-Analysis", VoteLevelsPage),
    ("Meta-Analysis", VoteLevelsByCellTypePage),
    ("Meta-Analysis", DirectionAgreementPage),
    ("Meta-Analysis", DirectionAgreementByCellTypePage),
    ("Meta-Analysis", StudyDECountsPage),
    ("Meta-Analysis", ReplicatedGenesPage),
    # The same enrichment figures, drawing the pooled run
    ("Pooled Enrichment", LibraryGseaPage),
    ("Pooled Enrichment", LibraryGseaMountainPage),
    ("Pooled Enrichment", LeadingEdgeHeatmapPage),
    # Methods Comparison (ADR-017, ADR-021): drawn from saved tables
    ("Methods Comparison", MethodsVennPage),
    ("Methods Comparison", MethodsUpSetPage),
    ("Methods Comparison", GenesCalledByCellTypePage),
]

# Sections of the figure list: (key, switch label, groups). Each group is
# in one section. The enrichment figures are listed in both DE (a study's
# run) and Meta (the pooled run); the section decides which they draw.
_SECTIONS: list[tuple[str, str, tuple[str, ...]]] = [
    ("scrna", "scRNA", ("Embeddings", "Cell Types", "Single-cell QC", "Clustering")),
    ("de", "DE", ("Differential Expression", "Pathway Activity", "Enrichment")),
    ("meta", "Meta", ("Meta-Analysis", "Pooled Enrichment")),
    ("compare", "Comparison", ("Methods Comparison",)),
]
_SECTION_OF_GROUP = {g: key for key, _label, groups in _SECTIONS for g in groups}


class FigureExportWorkspace(QWidget):
    """Top-level Figure Export workspace."""

    status_message = pyqtSignal(str)
    log_message = pyqtSignal(str)

    def __init__(self, scrna_workspace=None, de_workspace=None, meta_workspace=None):
        super().__init__()
        self.scrna_ws = scrna_workspace
        self.de_ws = de_workspace
        # Read through its figure_inputs() (ADR-010).
        self.meta_ws = meta_workspace
        self._data_version = 0
        self._pages: list[FigurePage] = []
        # (section, group, page) for every figure, in registry order.
        self._entries: list[tuple[str, str, FigurePage]] = []
        self._section = _SECTIONS[0][0]
        # The study the scRNA and DE figures show, and where their data
        # comes from: a workspace that holds it, else its folder (ADR-014).
        self.source = StudySource(lambda: self.scrna_ws, lambda: self.de_ws, parent=self)
        self.source.changed.connect(self._on_source_changed)
        # The project whose saved meta-analysis runs the Meta figures can
        # draw, the saved run chosen (None: the Meta workspace's, else the
        # first saved), the runs found when the list was last filled, and
        # (run, files signature, inputs) of the saved run last read.
        self._project: Optional[Path] = None
        self._meta_run = None
        self._meta_runs: Optional[list] = None
        self._meta_saved: Optional[tuple] = None
        self._meta_cell_types = 0              # entries in the Cell type list
        # The Methods Comparison workspace (read through figure_inputs(),
        # ADR-021), the saved tables chosen (a folder; None: the
        # workspace's, else the first saved) and {folder: (mtime, tables)}
        # of the saved tables read.
        self.comparison_ws = None
        self._comparison_folder: Optional[Path] = None
        self._comparison_saved: dict = {}
        self._comparison_choices: list = []       # entries in the Cell type list

        self._setup_ui()

    # -- Setters --------------------------------------------------------

    def set_scrna_workspace(self, ws):
        self.scrna_ws = ws
        self.bump_data_version()

    def set_de_workspace(self, ws):
        self.de_ws = ws
        self.bump_data_version()

    def set_meta_workspace(self, ws):
        self.meta_ws = ws
        self.bump_data_version()

    def set_comparison_workspace(self, ws):
        self.comparison_ws = ws
        self.bump_data_version()

    def set_study(self, study_dir) -> None:
        """Show the scRNA and DE figures of 'study_dir' (a study folder)."""
        self.source.set_study(study_dir)

    def set_project(self, folder) -> None:
        """The project whose saved meta-analysis runs the Meta figures can
        draw."""
        new = Path(folder) if folder else None
        if new == self._project:
            return
        self._project = new
        self._meta_run, self._meta_runs, self._meta_saved = None, None, None
        self._comparison_folder, self._comparison_saved = None, {}
        self.bump_data_version()

    # -- The Meta figures' run ----------------------------------------------

    def _held_meta_inputs(self) -> Optional[dict]:
        """The Meta-Analysis workspace's figure_inputs() when it holds a
        pooling run, else None."""
        inputs = self.meta_ws.figure_inputs() if self.meta_ws is not None else None
        if inputs and inputs.get('gene_results') is not None:
            return inputs
        return None

    def _project_folder(self) -> Optional[Path]:
        if self._project is not None:
            return self._project
        study = self.source.study()
        return study.parent if study is not None else None

    def meta_runs(self) -> list:
        """The project's saved meta-analysis runs (kosmic.meta_analysis.saved)."""
        if self._meta_runs is None:
            from kosmic.meta_analysis.saved import list_meta_runs
            project = self._project_folder()
            self._meta_runs = list_meta_runs(project) if project is not None else []
        return self._meta_runs

    def meta_inputs(self):
        """What the Meta figures draw: the Meta-Analysis workspace's run
        unless a saved run was chosen, else the first saved run, read from
        the project folder (a mapping with the same keys)."""
        held = self._held_meta_inputs()
        if self._meta_run is None and held is not None:
            return held
        runs = self.meta_runs()
        run = self._meta_run if self._meta_run is not None else (runs[0] if runs else None)
        if run is None:
            return self.meta_ws.figure_inputs() if self.meta_ws is not None else None
        try:
            sig = tuple(sorted((p.name, p.stat().st_mtime_ns) for p in run.folder.iterdir()))
        except OSError:
            sig = None
        if self._meta_saved is None or self._meta_saved[:2] != (run, sig):
            from kosmic.meta_analysis.saved import figure_inputs
            self._meta_saved = (run, sig, figure_inputs(run))
        return self._meta_saved[2]

    # -- The Methods Comparison figures' tables -------------------------------

    def _held_comparison(self) -> Optional[Path]:
        """The folder of the tables the Methods Comparison workspace shows, or None."""
        ws = self.comparison_ws
        inputs = ws.figure_inputs() if ws is not None else None
        tables = (inputs or {}).get('tables')
        return tables.folder if tables is not None else None

    def comparison_runs(self) -> list:
        """``[(label, folder)]`` of the cell types the project's saved
        comparisons hold (``kosmic.comparison.saving.saved_tables``), per
        counts source; the counts are named when the project has more than
        one. A figure of every cell type reads the counts folder through
        ``comparison_inputs()['all']``."""
        from kosmic.comparison.saving import cell_type_folder, saved_tables
        from kosmic.meta_analysis.io import counts_text
        project = self._project_folder()
        if project is None:
            return []
        saved = saved_tables(project)
        several = len({counts for counts, _name in saved}) > 1
        out = []
        for counts, name in saved:
            label = name.replace('_', ' ')
            if several:
                label = f"{label} ({counts_text(counts)})"
            out.append((label, cell_type_folder(project, counts, name)))
        return out

    def _load_comparison(self, folder: Path):
        """The tables saved in ``folder``, read again when they change."""
        from kosmic.comparison.saving import PARAMS_FILE, load_tables
        try:
            mtime = (folder / PARAMS_FILE).stat().st_mtime_ns
        except OSError:
            return None
        cached = self._comparison_saved.get(folder)
        if cached is None or cached[0] != mtime:
            cached = (mtime, load_tables(folder))
            self._comparison_saved[folder] = cached
        return cached[1]

    def _comparison_chosen(self) -> Optional[Path]:
        """The folder chosen, else the workspace's, else the first saved."""
        if self._comparison_folder is not None:
            return self._comparison_folder
        held = self._held_comparison()
        if held is not None:
            return held
        runs = self.comparison_runs()
        return runs[0][1] if runs else None

    def comparison_inputs(self) -> Optional[dict]:
        """What the Methods Comparison figures draw: ``tables``, the saved
        tables of the cell type chosen; ``all``, the saved comparison of
        every cell type on the same counts; ``project_folder``."""
        folder = self._comparison_chosen()
        if folder is None:
            return None
        tables = self._load_comparison(folder)
        if tables is None:
            return None
        return {'tables': tables,
                'all': self._load_comparison(folder.parent.parent),
                'project_folder': self._project_folder()}

    def _set_comparison_folder(self, folder) -> None:
        if folder == self._comparison_folder:
            return
        self._comparison_folder = folder
        self._on_source_changed()

    def _set_meta_run(self, run) -> None:
        if run == self._meta_run:
            return
        self._meta_run = run
        self._on_source_changed()

    def _on_source_changed(self):
        # New data for the same figures: previews cached against the old
        # objects must not be reused (a new object can reuse an old id).
        self.bump_data_version()
        if hasattr(self, '_list'):
            self._show_study()
            self._rebuild_list()
            page = self._stack.currentWidget()
            if self.isVisible() and isinstance(page, FigurePage):
                page.on_activated()

    def bump_data_version(self):
        """Call after upstream workspace state changes; invalidates page caches."""
        self._data_version += 1
        for p in self._pages:
            p.invalidate()

    def data_version(self) -> int:
        return self._data_version

    # -- UI -------------------------------------------------------------

    def _setup_ui(self):
        layout = borderless(QHBoxLayout, self)

        # Left pane: section switch, availability filter, figure list.
        nav = QWidget()
        nav.setFixedWidth(220)
        nav_lay = QVBoxLayout(nav)
        nav_lay.setContentsMargins(8, 8, 8, 0)
        nav_lay.setSpacing(6)

        self._study_label = SecondaryLabel("")
        self._study_label.setWordWrap(True)
        nav_lay.addWidget(self._study_label)
        self._show_study()

        # Three chips to a row: four do not fit the 220 px pane. Each row
        # is its own layout, so a long label does not widen a column.
        switch = QVBoxLayout()
        switch.setSpacing(6)
        rows: list[QHBoxLayout] = []
        self._section_group = QButtonGroup(self)
        self._section_group.setExclusive(True)
        self._section_buttons: dict[str, QPushButton] = {}
        for i, (key, label, _groups) in enumerate(_SECTIONS):
            btn = QPushButton(label)
            btn.setProperty("role", "filter_chip")
            btn.setCheckable(True)
            btn.setChecked(key == self._section)
            btn.clicked.connect(lambda _c=False, k=key: self.show_section(k))
            self._section_group.addButton(btn)
            self._section_buttons[key] = btn
            if i % 3 == 0:
                rows.append(QHBoxLayout())
                rows[-1].setSpacing(6)
                switch.addLayout(rows[-1])
            rows[-1].addWidget(btn)
        for row in rows:
            row.addStretch(1)
        nav_lay.addLayout(switch)

        # The run the DE or Meta figures draw (two runs or more). For the
        # Meta figures this row chooses the cell type, and a second row the
        # analysis (the methods and calibration) of that cell type.
        self._run_row = QWidget()
        run_lay = borderless(QHBoxLayout, self._run_row)
        run_lay.setSpacing(6)
        self._run_label = QLabel("Run:")
        run_lay.addWidget(self._run_label)
        self._run_combo = QComboBox()
        self._run_combo.currentIndexChanged.connect(self._on_run_chosen)
        run_lay.addWidget(self._run_combo, 1)
        self._run_row.setVisible(False)
        nav_lay.addWidget(self._run_row)

        self._analysis_row = QWidget()
        analysis_lay = borderless(QHBoxLayout, self._analysis_row)
        analysis_lay.setSpacing(6)
        analysis_lay.addWidget(QLabel("Analysis:"))
        self._analysis_combo = QComboBox()
        self._analysis_combo.setToolTip(
            "The pooling methods and calibration of the saved run, for the\n"
            "cell type chosen above.")
        self._analysis_combo.currentIndexChanged.connect(self._on_analysis_chosen)
        analysis_lay.addWidget(self._analysis_combo, 1)
        self._analysis_row.setVisible(False)
        nav_lay.addWidget(self._analysis_row)

        self._available_only = QCheckBox("Show available only")
        self._available_only.setToolTip(
            "Hide the figures whose data is not loaded or not yet computed.")
        self._available_only.toggled.connect(self._rebuild_list)
        nav_lay.addWidget(self._available_only)

        self._list = QListWidget()
        self._list.setObjectName("figure_export_nav")
        self._list.setFrameShape(QFrame.Shape.NoFrame)
        self._list.itemSelectionChanged.connect(self._on_selection_changed)
        nav_lay.addWidget(self._list, 1)

        self._stack = QStackedWidget()
        for group_label, page_cls in _PAGE_REGISTRY:
            page = page_cls(workspace=self)
            page.log_message.connect(self.log_message.emit)
            page.study_section = _SECTION_OF_GROUP[group_label]
            self._stack.addWidget(page)
            self._pages.append(page)
            self._entries.append((page.study_section, group_label, page))

        layout.addWidget(nav)
        layout.addWidget(self._stack, stretch=1)
        self._rebuild_list()

    # -- Sections and availability ---------------------------------------

    def show_section(self, key: Optional[str]) -> None:
        """Show the figures of one section ('scrna', 'de' or 'meta'); None
        or an unknown key keeps the current one."""
        if key not in self._section_buttons:
            return
        self._section_buttons[key].setChecked(True)
        if key != self._section:
            self._section = key
            self._rebuild_list()

    def _show_study(self) -> None:
        """Name the study the scRNA and DE figures show."""
        study = self.source.study()
        self._study_label.setText(f"Study: {study.name}" if study else "No study selected")
        self._study_label.setToolTip(str(study) if study else "")

    def _sync_runs(self) -> None:
        """Fill the Run selector for the section shown. DE: the DE
        workspace's run (when it holds one for this study), then each run
        saved in the study's folder; shown when there is a choice. Meta:
        see _sync_meta_runs. Comparison: see _sync_comparison."""
        if self._section == 'compare':
            self._sync_comparison()
            return
        if self._section == 'meta':
            self._sync_meta_runs()
            return
        choices: list[tuple[str, object]] = []
        live = self.source._live_de()
        if live is not None and getattr(live, 'de_results', None) is not None:
            from kosmic.gui.figure_export.shared.study_source import live_run_label
            choices.append((live_run_label(live), None))
        choices += [(run.label, run) for run in self.source.de_runs()]
        chosen = self.source.de_run()
        tip = ("The DE run the DE figures draw: the one in the DE workspace, or\n"
               "one saved in the study's folder (one per cell type and method).")
        self._run_combo.setToolTip(tip)
        self._run_combo.blockSignals(True)
        self._run_combo.clear()
        for label, run in choices:
            self._run_combo.addItem(label, run)
        index = next((i for i, (_l, run) in enumerate(choices) if run == chosen), 0)
        self._run_combo.setCurrentIndex(index)
        self._run_combo.blockSignals(False)
        self._run_label.setText("Run:")
        self._analysis_row.setVisible(False)
        self._run_row.setVisible(self._section == 'de' and len(choices) > 1)

    def _sync_comparison(self) -> None:
        """The Comparison figures' tables, as one choice: each cell type
        with saved comparison tables. The folder chosen
        stays chosen; else the Methods Comparison workspace's, else the
        first."""
        self._comparison_choices = self.comparison_runs()
        chosen = self._comparison_chosen()
        self._run_label.setText("Cell type:")
        self._run_combo.setToolTip(
            "The cell type whose saved comparison the figure draws.\n"
            "Run Methods Comparison to save the comparisons.")
        self._run_combo.blockSignals(True)
        self._run_combo.clear()
        for label, folder in self._comparison_choices:
            self._run_combo.addItem(label, folder)
        self._run_combo.setCurrentIndex(next(
            (i for i, (_l, f) in enumerate(self._comparison_choices) if f == chosen), 0))
        self._run_combo.blockSignals(False)
        self._analysis_row.setVisible(False)
        self._show_comparison_row()

    def _show_comparison_row(self) -> None:
        """Show the Comparison figures' Cell type list when a comparison is
        saved, except for a page that draws every cell type
        (``USES_CELL_TYPE`` False)."""
        if self._section != 'compare':
            return
        uses = getattr(self._stack.currentWidget(), 'USES_CELL_TYPE', True)
        self._run_row.setVisible(uses and bool(self._comparison_choices))

    def _sync_meta_runs(self) -> None:
        """The Meta figures' run, as two choices: the cell type (the
        Meta-Analysis workspace's run when it holds one, then each selection
        with a saved run) and, for a saved cell type, the analysis (each
        saved run of it: methods and calibration, newest first)."""
        from kosmic.meta_analysis.io import selection_label
        self._meta_runs = None                           # look again
        runs = self.meta_runs()
        held = self._held_meta_inputs() is not None
        choices: list[tuple[str, object]] = []
        if held:
            choices.append(("Run in the Meta-Analysis workspace", None))
        selections = list(dict.fromkeys(run.selection for run in runs))
        choices += [(selection_label(sel), sel) for sel in selections]
        run = self._meta_run if self._meta_run is not None else (
            None if held or not runs else runs[0])
        chosen = run.selection if run is not None else None

        self._run_label.setText("Cell type:")
        self._run_combo.setToolTip(
            "The meta-analysis the Meta figures draw: the run in the\n"
            "Meta-Analysis workspace, or a cell type with a run saved in the project.")
        self._run_combo.blockSignals(True)
        self._run_combo.clear()
        for label, sel in choices:
            self._run_combo.addItem(label, sel)
        self._run_combo.setCurrentIndex(
            next((i for i, (_l, sel) in enumerate(choices) if sel == chosen), 0))
        self._run_combo.blockSignals(False)

        analyses = [r for r in runs if r.selection == chosen] if chosen is not None else []
        self._analysis_combo.blockSignals(True)
        self._analysis_combo.clear()
        for r in analyses:
            self._analysis_combo.addItem(r.analysis_label, r)
        self._analysis_combo.setCurrentIndex(max(analyses.index(run), 0)
                                             if run in analyses else 0)
        self._analysis_combo.blockSignals(False)
        self._meta_cell_types = len(choices)
        self._show_meta_rows()

    def _show_meta_rows(self) -> None:
        """Show the Meta figures' Cell type and Analysis rows for the page in
        front. A page whose figure does not depend on the analysis
        (``USES_ANALYSIS`` False) hides the Analysis list; the analysis
        chosen is kept for the other pages."""
        if self._section != 'meta':
            return
        uses = getattr(self._stack.currentWidget(), 'USES_ANALYSIS', True)
        analyses = self._analysis_combo.count()
        self._run_row.setVisible(self._meta_cell_types > 1 or (uses and analyses > 1))
        self._analysis_row.setVisible(uses and analyses > 0)

    def _on_run_chosen(self, index: int) -> None:
        if index < 0:
            return
        run = self._run_combo.itemData(index)
        if self._section == 'compare':
            self._set_comparison_folder(run)
        elif self._section == 'meta':
            # A cell type: the same analysis as before when it has one,
            # else its newest run.
            if run is None:
                self._set_meta_run(None)
                return
            same = [r for r in self.meta_runs() if r.selection == run]
            name = self._meta_run.gene_path.name if self._meta_run is not None else None
            self._set_meta_run(next((r for r in same if r.gene_path.name == name), same[0]))
        else:
            self.source.set_de_run(run)

    def _on_analysis_chosen(self, index: int) -> None:
        if index >= 0 and self._section == 'meta':
            self._set_meta_run(self._analysis_combo.itemData(index))

    @staticmethod
    def _available(page: FigurePage) -> bool:
        try:
            return bool(page.dependencies_met())
        except Exception:  # noqa: BLE001 -- a failing check means unavailable
            return False

    def _rebuild_list(self) -> None:
        """Fill the list with the current section's figures: unavailable ones
        greyed with the step to run as tooltip, or left out when 'Show
        available only' is ticked. Keeps the open figure selected when it
        is still listed, else opens the first available one."""
        self._sync_runs()
        current = self._stack.currentWidget()
        hide_unavailable = self._available_only.isChecked()
        grey = QBrush(QColor(get_color('fg_tertiary')))

        self._list.blockSignals(True)
        self._list.clear()
        rows: list[tuple[QListWidgetItem, FigurePage, bool]] = []
        group = None
        for section, group_label, page in self._entries:
            if section != self._section:
                continue
            available = self._available(page)
            if hide_unavailable and not available:
                continue
            if group_label != group:
                hdr = QListWidgetItem(group_label.upper())
                hdr.setFlags(Qt.ItemFlag.NoItemFlags)
                font = hdr.font()
                font.setBold(True)
                font.setPointSize(max(8, font.pointSize() - 1))
                hdr.setFont(font)
                self._list.addItem(hdr)
                group = group_label
            row = QListWidgetItem(f"  {page.TITLE}")
            row.setData(Qt.ItemDataRole.UserRole, self._stack.indexOf(page))
            if not available:
                row.setForeground(grey)
                row.setToolTip(page.unavailable_reason())
            self._list.addItem(row)
            rows.append((row, page, available))

        pick = (next((r for r, p, _a in rows if p is current), None)
                or next((r for r, _p, a in rows if a), None)
                or (rows[0][0] if rows else None))
        if pick is not None:
            self._list.setCurrentItem(pick)
        self._list.blockSignals(False)
        if pick is not None and self._stack.widget(
                int(pick.data(Qt.ItemDataRole.UserRole))) is not current:
            self._on_selection_changed()

    def _on_selection_changed(self):
        item = self._list.currentItem()
        if item is None:
            return
        idx = item.data(Qt.ItemDataRole.UserRole)
        if idx is None:
            return
        self._stack.setCurrentIndex(int(idx))
        self._show_meta_rows()
        self._show_comparison_row()
        page = self._stack.currentWidget()
        if isinstance(page, FigurePage):
            page.on_activated()

    # -- Theming --------------------------------------------------------

    def refresh_theme(self):
        for p in self._pages:
            p.refresh_theme()
        self._rebuild_list()           # the grey of unavailable figures

    # -- Activation hook -- called when this workspace becomes visible --

    def on_activated(self):
        """Called by main.py when the user switches to this workspace.
        Availability may have changed since the list was last filled."""
        self._rebuild_list()
        page = self._stack.currentWidget()
        if isinstance(page, FigurePage):
            page.on_activated()
