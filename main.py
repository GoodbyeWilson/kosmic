##################################################
## KOSMIC -- Kirk's Open-source Single-cell Meta-analysis Integration and Comparison
##
## PyQt6 application; one window, five workspaces (Project, scRNA
## Analysis, Differential Expression, Meta-Analysis, Figures) plus
## Home. See CODEBASE.md for the layout and CONTRIBUTING.md for the
## rules. Finished work is recorded in git and CODEBASE.md, not here.
##################################################

# TODO (open items only; add and remove as things land)
#  1. Release prerequisites: OSI licence (pyproject.toml), CITATION.cff,
#     Zenodo-archived release, the tutorial studies table in README.md.
#  2. Help pages still unwritten: meta/enrichment, meta/methods,
#     meta/validation (tests/test_help_content.py KNOWN_MISSING); the
#     DE, Meta and Figures sections need the same concept-first pass
#     the Project and scRNA sections had.
#  3. Unit tests for the large GUI pages (gene_de_page, cluster_tab,
#     gene_ma_page) beyond construct-and-show.
#  4. GWAS overlap: replace nearest-gene with MAGMA; the Validation
#     step's GWAS tab is a placeholder until then (dev/bench/gwas_overlap.py).
#  5. Meta vs mega comparison view. The arms' gene universes differ
#     (each applies its own detection filter), so intersect before
#     counting. Decides the paper's venue.
#  6. ADR-001 Phase B: per-module study selection replacing the global
#     active study (docs/ADR-001-project-source-of-truth.md).
#  7. (Removed: the pathway-level CC permutation, never wired into the
#     pathway meta-analysis page.)
#  8. DE detection default (config de.detection_min_pct = 0.05) is high
#     for snRNA-seq; consider 0.01. The Filters card exposes six
#     controls where only min-cells-per-donor is worth varying.
#  9. Gene Groups tab: import / Enrichr picker and harmonisation of the
#     chosen set; module-score UMAP overlay.
# 10. Nothing surfaces gene-merge asymmetry outside the Combine dialog;
#     a Project-page line would help.
# 11. Run the remaining DCM studies (chaffin, koenig, reichart) through
#     DE to reach k = 5 for the meta-analysis.
# 12. ADR-018 / ADR-019 follow-ups. (a) Repeat each DCM study's DE run for
#     the cell types not yet done so its pseudobulk file carries the run's
#     covariates; the exact and fast CC permutations refuse a study
#     without them (the cardiomyocyte files have them). (b) MetaExportWorker
#     (gui/de_analysis/workers.py) calls create_pseudobulk without a counts
#     layer, unlike the batch runner: check the whole-study export sums
#     the counts the DE tested.

# System Imports
import os
# Set BLAS thread caps before anything that might pull numpy.
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')

import contextlib
import sys
from pathlib import Path
from typing import ClassVar

try:
    import psutil
except ImportError:
    psutil = None

# Force Agg backend for matplotlib for macOS compatibility
import matplotlib
matplotlib.use('Agg')

from kosmic.paths import scaffold_project, scaffold_study

# PyQt Imports
from PyQt6.QtCore import Qt, QEvent, QTimer, QSettings, pyqtSignal
from PyQt6.QtGui import QGuiApplication, QAction
from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QLabel, QToolButton,
    QStackedWidget, QSplitter,
)

# KOSMIC!!
from kosmic.gui.shared import borderless, dialogs
from kosmic.gui.shared.theme import apply_theme, get_current_mode, ThemeMode
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.splash import SplashScreen
from kosmic.gui.shared.workflow_sidebar import WorkflowSidebar
from kosmic.gui.shared.top_bar import TopBar
from kosmic.gui.shared.output_panel import OutputPanel
from kosmic.gui.shared.workflow import StepStatusPanel

# Used for accurate scaling across monitors with different DPI.
QGuiApplication.setHighDpiScaleFactorRoundingPolicy(
    Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
)

# Stack page indices. Visual order in the top bar is independent
# (defined by TopBar._MODE_ITEMS); the bar emits a mode key and
# _MODE_DISPATCH maps it to one of these.
PAGE_SCRNA = 0
PAGE_DE = 1
PAGE_FIGURES = 2
PAGE_META = 3
PAGE_PROJECT = 4
PAGE_HOME = 5
PAGE_COMPARISON = 6


def _same_path(a, b) -> bool:
    """Two paths naming the same folder (case and slashes aside)."""
    return os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


# Our main app. All other files moved out of here to clean up
class AppWindow(QMainWindow):
    """Main application window: top bar of workspaces over the stacked workspaces."""

    # Project state signals: workspaces subscribe to react to user picks.
    project_changed = pyqtSignal(object)        # Path or None
    study_changed = pyqtSignal(object)          # Path or None
    study_list_changed = pyqtSignal()

    def __init__(self, splash_status_cb=None):
        super().__init__()
        self._splash_status_cb = splash_status_cb
        self.settings = QSettings("KOSMIC", "KOSMIC")
        self._is_dark = get_current_mode() == ThemeMode.DARK
        self._scrna_workspace = None
        self._de_workspace = None
        self._figures_workspace = None
        self._meta_workspace = None
        self._comparison_workspace = None
        self._project_workspace = None
        self._home_workspace = None
        self._import_queue = None

        self.current_project_dir: Path | None = None
        self.current_accession: str | None = None

        # The top bar replaces the Windows title bar (see _install_frame).
        # The flag must be set before the window has children.
        from kosmic.gui.shared import window_frame
        self._own_title_bar = window_frame.supported()
        if self._own_title_bar:
            self.setWindowFlags(self.windowFlags() | Qt.WindowType.FramelessWindowHint)

        self._setup_ui()
        self._build_menus()
        self._install_frame()
        self._load_geometry()

    @property
    def current_study_path(self) -> Path | None:
        """Active study folder, or None if no project / study is set."""
        if self.current_project_dir is None or self.current_accession is None:
            return None
        return self.current_project_dir / self.current_accession

    def set_project_directory(self, path) -> None:
        """Activate ``path`` as the project. Scaffolds meta_analysis/; clears study selection."""
        new_path = Path(path) if path else None
        if new_path == self.current_project_dir:
            return
        self.current_project_dir = new_path
        self.current_accession = None
        if new_path is not None:
            scaffold_project(new_path)
            self.settings.setValue("last_project_dir", str(new_path))
            self._push_recent_project(new_path)
        self._top_bar.set_project_name(
            new_path.name if new_path else None, str(new_path) if new_path else None)
        self._refresh_home_recents()
        self.project_changed.emit(new_path)
        self.study_changed.emit(None)

    _RECENT_PROJECTS_LIMIT = 8

    def _push_recent_project(self, path: Path) -> None:
        """Move ``path`` to the front of the recent-projects list."""
        recents = self._load_recent_projects()
        s = str(path)
        recents = [p for p in recents if p != s]
        recents.insert(0, s)
        recents = recents[: self._RECENT_PROJECTS_LIMIT]
        self.settings.setValue("kosmic/recent_projects", recents)

    def _load_recent_projects(self) -> list[str]:
        raw = self.settings.value("kosmic/recent_projects", []) or []
        if isinstance(raw, str):
            return [raw] if raw else []
        return [str(p) for p in raw if p]

    def add_study(self, accession: str) -> None:
        """Scaffold ``accession`` as a study folder under the current project."""
        if self.current_project_dir is None:
            raise RuntimeError("No project directory set")
        if not accession:
            raise ValueError("Empty accession")
        scaffold_study(self.current_project_dir / accession)
        self.study_list_changed.emit()

    def set_active_study(self, accession) -> None:
        """Activate ``accession`` as the study read by per-study workspaces."""
        new = accession if accession else None
        if new == self.current_accession:
            return
        # Opening another study releases the one single-cell analysis holds;
        # a QC job still running on it would lose its result. (A study
        # being removed, new None, is not asked about.)
        scrna = self._scrna_workspace
        if (new is not None and scrna is not None
                and not scrna.confirm_discarding_jobs(
                    f"Open {new} anyway", "its result is discarded")):
            return
        self.current_accession = new
        self.study_changed.emit(self.current_study_path)

    def _setup_ui(self):
        self.setWindowTitle("KOSMIC — Kirk's Open-source Single-cell Meta-analysis Integration Consensus")
        self.setMinimumSize(1000, 700)

        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)
        main_layout.setSpacing(0)

        self._top_bar = TopBar()
        self._top_bar.mode_selected.connect(self._on_mode_selected)
        self._top_bar.home_clicked.connect(
            lambda: self._on_mode_selected("home"))
        main_layout.addWidget(self._top_bar)

        self._sidebar = WorkflowSidebar()
        self.project_changed.connect(self._refresh_sidebar_context)
        self.study_changed.connect(self._refresh_sidebar_context)

        self._stack = QStackedWidget()
        self._stack.setMinimumHeight(200)

        # The status line, shown in the status bar (built below); made here
        # because the workspaces built next report to it.
        self._status_panel = StepStatusPanel()

        # The output log is a window of its own, opened from the status
        # bar's Output button; a failure it records is pointed to there.
        self._output_panel = OutputPanel(self)
        saved_output = self.settings.value("output_window")
        if saved_output:
            self._output_panel.restoreGeometry(saved_output)
        self._output_panel.problem_logged.connect(self._on_output_problem)

        self._splitter = QSplitter(Qt.Orientation.Horizontal)
        self._splitter.addWidget(self._sidebar)
        self._splitter.addWidget(self._stack)
        self._splitter.setStretchFactor(0, 0)
        self._splitter.setStretchFactor(1, 1)
        self._splitter.setCollapsible(0, False)
        self._splitter.setCollapsible(1, False)
        self._splitter.setHandleWidth(2)

        saved_sizes = self.settings.value("explorer_splitter")
        if saved_sizes:
            self._splitter.setSizes([int(s) for s in saved_sizes])
        else:
            self._splitter.setSizes([280, 800])

        main_layout.addWidget(self._splitter)

        # Reserve a stack slot per workspace at its fixed page index.
        # Workspaces are built eagerly below and swap in immediately --
        # users never see these blank slots.
        self._placeholders: dict = {}
        for mode_key, (page_index, *_) in self._MODE_DISPATCH.items():
            slot = QWidget()
            self._placeholders[mode_key] = slot
            self._stack.insertWidget(page_index, slot)

        # Build every workspace eagerly during startup. Each top-bar
        # click is then just a stack-page swap (no per-click build hang).
        # The splash's set_status callback (if any) shows progress.
        for mode_key, (_, label, loader, _) in self._MODE_DISPATCH.items():
            self._splash_status(f"Building {label}...")
            getattr(self, loader)()

        # Always open on Home. The last project is still reopened, and
        # Home marks it in the recent list, one click from its Overview.
        self._top_bar.set_active("home")
        self._activate_home()
        self._output_panel.log("Home")

        # Auto-restore the last opened project, if it still exists.
        last_project = self.settings.value("last_project_dir", "") or ""
        if last_project and os.path.isdir(str(last_project)):
            self.set_project_directory(str(last_project))

        self._status_bar = self.statusBar()
        self._status_bar.addWidget(self._status_panel, 1)
        self._output_btn = QToolButton()
        self._output_btn.setText("Output")
        self._output_btn.setProperty("role", "status_button")
        self._output_btn.setToolTip("Show the output log (Ctrl+`)")
        self._output_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self._output_btn.clicked.connect(self._output_panel.toggle_window)
        self._output_panel.visibility_changed.connect(self._on_output_shown)
        self._status_bar.addPermanentWidget(self._output_btn)
        self._resource_label = QLabel("CPU: —  RAM: —")
        self._resource_label.setProperty("role", "status_metric")
        self._status_bar.addPermanentWidget(self._resource_label)

        # Prime psutil's CPU counter so the first real tick has a baseline
        # to diff against (otherwise cpu_percent always reads 0).
        if psutil is not None:
            psutil.cpu_percent(interval=None)
        self._resource_timer = QTimer(self)
        self._resource_timer.timeout.connect(self._update_resource_usage)
        self._resource_timer.start(2000)
        self._update_resource_usage()


        # Help panel docks to the right; hidden until F1 / Help menu is hit.
        from kosmic.gui.help.help_browser import HelpManager
        HelpManager.instance().attach_main_window(self)

    def _splash_status(self, message: str) -> None:
        """Forward a startup-progress message to the splash if one is attached."""
        cb = getattr(self, '_splash_status_cb', None)
        if cb is not None:
            cb(message)

    def _build_menus(self):
        """Fill the top bar's project, settings and help menus. The
        shortcuts are window actions, so they work without a menu bar."""
        from kosmic.gui.help.about_dialogs import show_about
        bar = self._top_bar

        def action(text, slot, shortcut=None, tip=None):
            act = QAction(text, self)
            if shortcut:
                act.setShortcut(shortcut)
                act.setShortcutContext(Qt.ShortcutContext.ApplicationShortcut)
                self.addAction(act)
            if tip:
                act.setToolTip(tip)
            act.triggered.connect(slot)
            return act

        self._open_project_action = action(
            "Open project...", self._open_project, "Ctrl+O")
        self._new_project_action = action("New project...", self._new_project)
        bar.project_menu.aboutToShow.connect(self._fill_project_menu)
        self._fill_project_menu()

        bar.settings_menu.addAction(action(
            "Plot settings...", self._open_plot_settings, "Ctrl+,"))
        self._dark_theme_action = action("Dark theme", self._toggle_theme)
        self._dark_theme_action.setCheckable(True)
        self._dark_theme_action.setChecked(self._is_dark)
        bar.settings_menu.addAction(self._dark_theme_action)

        bar.help_menu.addAction(action(
            "Help on this page", self._show_help, "F1",
            "Open the documentation for this screen."))
        bar.help_menu.addAction(action(
            "Offline help browser", self._show_offline_help,
            tip="The same pages, bundled with the app, for when there is no "
                "internet connection."))
        bar.help_menu.addAction(action(
            "Output log", lambda: self._output_panel.show_window(), "Ctrl+`",
            "What KOSMIC has done this session, and any errors."))
        bar.help_menu.addSeparator()
        bar.help_menu.addAction(action("About KOSMIC", lambda: show_about(self)))
        bar.help_menu.setToolTipsVisible(True)

        self.addAction(action("Exit", self.close, "Ctrl+Q"))

    _MENU_RECENTS = 5

    def _fill_project_menu(self):
        """Recent projects, then Open and New. Only folders that still exist,
        not the open project, at most five; a name shared by two folders
        gets its parent folder so they can be told apart."""
        menu = self._top_bar.project_menu
        menu.clear()
        current = self.current_project_dir
        recents = []
        for raw in self._load_recent_projects():
            path = Path(raw)
            if not path.is_dir() or (current is not None and _same_path(path, current)):
                continue
            if any(_same_path(path, p) for p in recents):
                continue
            recents.append(path)
        recents = recents[: self._MENU_RECENTS]
        if recents:
            header = menu.addAction("Recent")
            header.setEnabled(False)
            names = [p.name for p in recents]
            for path in recents:
                label = path.name
                if names.count(label) > 1:
                    label = f"{label}  ({path.parent})"
                act = menu.addAction(label)
                act.setToolTip(str(path))
                act.triggered.connect(
                    lambda _=False, p=str(path): self._on_project_open_requested(p))
            menu.addSeparator()
        menu.addAction(self._open_project_action)
        menu.addAction(self._new_project_action)
        menu.addSeparator()
        menu.addAction("All projects...", self.show_home)
        menu.setToolTipsVisible(True)

    def _show_help(self):
        """F1: the documentation page for the screen in front."""
        from kosmic.gui.help.help_browser import HelpManager
        HelpManager.instance().open(self._resolve_help_id())

    def _show_offline_help(self):
        from kosmic.gui.help.help_browser import HelpManager
        HelpManager.instance().show_full(self._resolve_help_id())

    def _resolve_help_id(self) -> str:
        """Find the help_id of the page currently in front.

        Prefers the focused widget, since that pins down which inner tab
        the user is actually in -- but only when focus is still inside the
        current stack page. After switching workspace or tab the focus
        widget is often left behind on the page you came from, which would
        resolve the wrong topic.

        Falls back to the visible page itself, then to the active
        workspace's overview, then to the index.
        """
        from PyQt6.QtWidgets import QApplication

        page = self._stack.currentWidget()

        def _walk(widget):
            while widget is not None:
                help_id = getattr(widget, "help_id", None)
                if help_id:
                    return help_id
                widget = widget.parent()
            return None

        focused = QApplication.focusWidget()
        if focused is not None and page is not None and page.isAncestorOf(focused):
            found = _walk(focused)
            if found:
                return found

        found = _walk(self._current_page_widget())
        if found:
            return found

        # Fall back to a workspace overview based on the current stack page.
        idx = self._stack.currentIndex()
        return {
            PAGE_SCRNA:   "scrna/index",
            PAGE_DE:      "de/index",
            PAGE_FIGURES: "figures/index",
            PAGE_META:    "meta/index",
            PAGE_COMPARISON: "comparison/index",
        }.get(idx, "index")

    def _current_page_widget(self):
        """The innermost visible widget of the page in front.

        Descends through the workspaces' own stacks / tab widgets so a
        per-tab help_id is found rather than the workspace's overview.
        """
        from PyQt6.QtWidgets import QStackedWidget, QTabWidget

        widget = self._stack.currentWidget()
        for _ in range(6):                    # depth guard, not a loop count
            nested = None
            for attr in ('stack', '_stack', 'tabs', '_tabs'):
                candidate = getattr(widget, attr, None)
                if isinstance(candidate, (QStackedWidget, QTabWidget)):
                    nested = candidate.currentWidget()
                    break
            if nested is None:
                return widget
            widget = nested
        return widget

    def _open_plot_settings(self):
        current = self._stack.currentIndex()

        if current == PAGE_META and self._meta_workspace is not None:
            from kosmic.gui.meta_analysis.dialogs.ma_plot_settings import (
                MAPlotSettingsDialog)
            if (not hasattr(self, '_ma_plot_dlg')
                    or self._ma_plot_dlg is None):
                self._ma_plot_dlg = MAPlotSettingsDialog(
                    self._meta_workspace.gene_ma_page, parent=self)
                self._ma_plot_dlg.finished.connect(
                    lambda: setattr(self, '_ma_plot_dlg', None))
            self._ma_plot_dlg.show()
            self._ma_plot_dlg.raise_()
            self._ma_plot_dlg.activateWindow()
            return

        if self._de_workspace is None:
            dialogs.info(self, "Plot Settings",
                         "Load the DE workspace first.")
            return
        from kosmic.gui.de_analysis.plot_settings import PlotSettingsDialog
        if not hasattr(self, '_plot_settings_dlg') or self._plot_settings_dlg is None:
            self._plot_settings_dlg = PlotSettingsDialog(self._de_workspace, parent=self)
            self._plot_settings_dlg.finished.connect(
                lambda: setattr(self, '_plot_settings_dlg', None))
        else:
            self._plot_settings_dlg._auto_select_tab()
        self._plot_settings_dlg.show()
        self._plot_settings_dlg.raise_()
        self._plot_settings_dlg.activateWindow()

    # Mode registry: stack page index, log label, loader method name,
    # activator method name.
    _MODE_DISPATCH: ClassVar[dict[str, tuple]] = {
        "home":    (PAGE_HOME,    "Home",
                    "_load_home_mode", "_activate_home"),
        "project": (PAGE_PROJECT, "Project",
                    "_load_project_mode", "_activate_project"),
        "scrna":   (PAGE_SCRNA,   "sc/snRNA-seq Analysis",
                    "_load_scrna_mode", "_activate_scrna"),
        "de":      (PAGE_DE,      "Differential Expression",
                    "_load_de_mode", "_activate_de"),
        "figures": (PAGE_FIGURES, "Figure Export",
                    "_load_figures_mode", "_activate_figures"),
        "meta":    (PAGE_META,    "Meta-Analysis",
                    "_load_meta_mode", "_activate_meta"),
        "compare": (PAGE_COMPARISON, "Methods Comparison",
                    "_load_comparison_mode", "_activate_comparison"),
    }

    # Workbenches that require state set on the Project page first.
    _REQUIRES_PROJECT = {"meta", "compare"}              # needs project dir
    _REQUIRES_ACTIVE_STUDY = {"scrna", "de", "figures"}  # needs active study

    def _on_mode_selected(self, mode: str, adopt_selection: bool = True):
        """Open workspace 'mode'. 'adopt_selection' off: a study was just
        opened by name ('Open in...', the atlas's menu), so the study
        highlighted in the Project table does not replace it. The atlas is
        not a row there, so adopting the selection opened the study
        highlighted last instead of the atlas."""
        spec = self._MODE_DISPATCH.get(mode)
        if spec is None:
            return

        # Gate workbenches that need project / study state.
        if mode in self._REQUIRES_PROJECT and self.current_project_dir is None:
            dialogs.warning(
                self, "Open a project first",
                "This workspace needs a project folder. Open or create one "
                "from the Project overview, then try again.")
            self._top_bar.set_active("project")
            self._on_mode_selected("project")
            return
        figures_on_study = (mode == "figures"
                            and getattr(self, '_figures_study_request', None) is not None)
        if mode in self._REQUIRES_ACTIVE_STUDY and not figures_on_study:
            # The study highlighted in the Project table is the one
            # per-study workspaces open on; nobody has to 'set' it.
            # Leaving the Project page adopts the selection (same as
            # its 'Open in...' buttons); switching between other
            # workspaces keeps whatever study they already hold.
            ws = self._project_workspace
            selected = ws.selected_accession if ws is not None else None
            on_project = self._stack.currentIndex() == PAGE_PROJECT
            if (adopt_selection and selected
                    and (on_project or self.current_study_path is None)):
                self.set_active_study(selected)
            elif self.current_study_path is None:
                dialogs.warning(
                    self, "Add a study first",
                    "This workspace works on one study at a time. Add a "
                    "study on the Project overview and select it in the table, "
                    "then open this workspace.")
                self._top_bar.set_active("project")
                self._on_mode_selected("project")
                return

        page_index, label, _loader, activator = spec

        self._top_bar.set_active(mode)
        with contextlib.suppress(TypeError):
            self._sidebar.step_clicked.disconnect()

        # All workspaces are built eagerly during startup, so this is
        # now just a stack-page swap + the workspace's own activation.
        # Figure Export opens on the figures of the page left behind.
        self._page_before_switch = self._stack.currentIndex()
        self._stack.setCurrentIndex(page_index)
        getattr(self, activator)()
        self._output_panel.log(label)

    def _activate_scrna(self):
        ws = self._scrna_workspace
        if not self._activate_workspace_common(
                PAGE_SCRNA, ws, ws.WORKFLOW_STEPS,
                on_step_clicked=ws.on_sidebar_step):
            return
        # A study activated while another workspace was on screen is not
        # loaded until now (download_tab._run_auto_detect defers it), so
        # one dataset is in memory at a time. Re-detect with the workspace
        # visible and the deferred load starts.
        if ws.current_adata is None and ws.current_project_dir:
            ws.download_tab.allow_load_prompt()
            ws.download_tab.on_tab_activated()
        active_tab = ws.stack.currentIndex()
        self._sidebar.set_active_step(active_tab)
        self._update_sidebar_status(active_tab)

    def _activate_de(self):
        ws = self._de_workspace

        if ws is not None:
            ws.setup_page.allow_load_prompt()
        # Cross-push latest adata / project dir from scRNA.
        if ws and self._scrna_workspace is not None:
            scrna = self._scrna_workspace
            self._sync_scrna_to_de(ws, scrna)
            if scrna.current_project_dir:
                ws.set_project_directory(str(scrna.current_project_dir))

        steps = ws.STEPS if ws else []

        if not self._activate_workspace_common(
                PAGE_DE, ws, steps,
                on_step_clicked=ws.on_sidebar_step if ws else None):
            return

        self._sync_de_sidebar_to_stack()
        # Now that the workspace is on screen, let the Dataset page load
        # the study if scRNA did not hand one over. set_project_directory
        # above deliberately does not do this while DE is hidden.
        if ws.current_adata is None:
            ws.switch_tab(0)
        if ws.project_dir:
            self._status_panel.update_status(
                f"<b>Project:</b> {ws.project_dir.name}")
        else:
            self._status_panel.update_status("Set a project directory to begin")
        if ws.progress_bar:
            ws.progress_bar.setValue(0)

    def _activate_figures(self):
        # No need for workflow steps in Figure Export.
        ws = self._figures_workspace
        if not self._activate_workspace_common(PAGE_FIGURES, ws, []):
            return
        ws.set_scrna_workspace(self._scrna_workspace)
        ws.set_de_workspace(self._de_workspace)
        ws.set_meta_workspace(self._meta_workspace)
        ws.set_comparison_workspace(self._comparison_workspace)
        # The scRNA and DE figures show the active study, or the study
        # 'Open in Figures' named, read from the workspace that holds it or
        # else from its folder (ADR-014).
        requested = getattr(self, '_figures_study_request', None)
        self._figures_study_request = None
        ws.set_project(self.current_project_dir)
        ws.set_study(requested or self.current_study_path)
        # Coming from scRNA, DE, Meta or Methods Comparison opens that
        # section of the figure list ('Open in Figures' the scRNA one);
        # from elsewhere the last section shown stays.
        ws.show_section("scrna" if requested else
                        {PAGE_SCRNA: "scrna", PAGE_DE: "de", PAGE_META: "meta",
                         PAGE_COMPARISON: "compare"}
                        .get(getattr(self, '_page_before_switch', None)))
        ws.on_activated()

    def _activate_meta(self):
        ws = self._meta_workspace
        steps = ws.STEPS if ws else []
        if not self._activate_workspace_common(
                PAGE_META, ws, steps,
                on_step_clicked=self._on_meta_step_clicked):
            return
        self._sidebar.set_active_step(ws.current_stack_page())
        ws.on_activated()

    def _activate_comparison(self):
        ws = self._comparison_workspace
        if not self._activate_workspace_common(PAGE_COMPARISON, ws, []):
            return
        ws.on_activated()

    def _sync_scrna_to_de(self, ws, scrna) -> None:
        """Push scRNA's adata into DE, gated on readiness and staleness.

        Only pushes once scRNA's data actually passes 'de_readiness'
        (normalised + Control/Disease roles assigned) -- switching to DE
        mid-pipeline shows a clear reason instead of silently accepting
        raw/unlabelled data. Re-pushes only when scRNA's '_adata_version'
        has advanced since the last sync, and never overwrites a dataset
        the user loaded into DE manually (see 'DEWorkspace._manual_load').
        """
        if ws is None or scrna is None or scrna.current_adata is None:
            return
        if getattr(ws, '_manual_load', False):
            return
        if getattr(ws, '_last_scrna_adata_version', None) == scrna._adata_version:
            return

        from kosmic.scrna.inspect.roles import de_readiness
        ready, reason = de_readiness(scrna.current_adata)
        if not ready:
            ws.show_scrna_not_ready(reason)
            return

        # The processed file is the source of truth (ADR-001) and every
        # step has saved to it, so DE reads its own counts-only copy from
        # disk (obs, var, counts: half the study) and scRNA releases the
        # full object -- one dataset in memory. Sharing scRNA's object
        # kept both matrices resident: the atlas sat at 27 GB in DE where
        # 14 GB is what it needs. Without a file, share as before.
        path = getattr(scrna, 'current_h5ad_path', None)
        ws._last_scrna_adata_version = scrna._adata_version
        if path and Path(path).exists() and hasattr(ws, 'setup_page'):
            self._output_panel.log(
                f"DE: reading the counts of {Path(path).name} from disk; the scRNA "
                f"workspace releases its copy. Switching back to scRNA reloads it.")
            ws.setup_page._start_load(str(path))
            return
        ws.h5ad_path = path
        ws.set_adata(scrna.current_adata)

    def _sync_de_sidebar_to_stack(self):
        ws = self._de_workspace
        if ws is None:
            return
        stack_page = ws.stack.currentIndex()
        page_map = ws.get_page_map()
        for step_idx, mapped_page in enumerate(page_map):
            if mapped_page == stack_page:
                self._sidebar.set_active_step(step_idx)
                return
        self._sidebar.set_active_step(0)

    def _update_de_sidebar_status(self, tab_index: int):
        ws = self._de_workspace
        if ws is None:
            return
        text, state = ws.compute_sidebar_status(tab_index)
        self._status_panel.update_status(text, state)

    def _on_de_dataset_loaded(self, path: str):
        self._refresh_sidebar_context()
        # Same study or not: DE reads its own counts-only copy from disk,
        # so whatever scRNA holds is redundant from here on. (The same
        # file was the case that reached 48 GB: the atlas in scRNA plus
        # its counts in DE.)
        scrna = self._scrna_workspace
        if scrna is None or scrna.current_adata is None:
            return
        held = scrna.current_h5ad_path or "its dataset"
        scrna.release_note = f"It was freed when differential expression loaded {Path(path).name}"
        scrna.release_dataset(
            f"Released {Path(held).name} from memory: DE is loading {Path(path).name}.")
        self._output_panel.log(
            f"Released {Path(held).name} from the scRNA workspace: DE is loading "
            f"{Path(path).name}. One dataset is kept in memory at a time.")

    _WORKSPACE_NAMES = {"scrna": "single-cell analysis", "de": "differential expression"}

    def _held_elsewhere(self, loader: str):
        """(workspace, the file it holds) when a load in 'loader' would free
        another workspace's dataset (_on_de_dataset_loaded and
        _on_scrna_dataset_loaded do the freeing), else None."""
        if loader == "de":
            scrna = self._scrna_workspace
            if scrna is not None and scrna.current_adata is not None:
                return "scrna", scrna.current_h5ad_path
        else:
            de = self._de_workspace
            if (de is not None and de.current_adata is not None
                    and getattr(de, '_manual_load', False)):
                return "de", getattr(de, 'h5ad_path', None)
        return None

    def _confirm_release(self, loader: str, path: str) -> bool:
        """Ask before a load in 'loader' frees the other workspace's dataset.
        "Stay" goes back to the other workspace (to Inspect when it has
        unsaved setup changes) and returns False."""
        held = self._held_elsewhere(loader)
        if held is None:
            return True
        holder, held_path = held
        here, there = self._WORKSPACE_NAMES[loader], self._WORKSPACE_NAMES[holder]
        held_name = Path(held_path).name if held_path else "its dataset"
        try:
            big = Path(held_path).stat().st_size > 2 * 1024 ** 3 if held_path else False
        except OSError:
            big = False
        text = (f"{there.capitalize()} has {held_name} loaded. KOSMIC keeps one "
                f"dataset in memory at a time, so loading {Path(path).name} in "
                f"{here} frees that copy, and going back to {there} reloads it "
                f"from disk{', which takes a few minutes for a file this size' if big else ''}. "
                "Results that were saved are kept.")
        if holder == "scrna":
            running = self._scrna_workspace.running_jobs_note(
                f"loading in {here} discards its result")
            if running:
                text += f"\n\n{running}"
        unsaved = (holder == "scrna"
                   and self._scrna_workspace.inspect_tab._setup_is_dirty())
        if unsaved:
            text += ("\n\nInspect has sample and condition changes that are not "
                     "saved; loading here loses them. To keep them, stay and "
                     "click Save in Inspect.")
        load = f"Load in {here}"
        stay = "Go to Inspect" if unsaved else f"Stay in {there}"
        choice = dialogs.choose(self, f"Free the {there} copy?", text,
                                [load, stay], escape=stay)
        if choice == load:
            return True
        # Go back once the current switch has finished.
        def go_back():
            self._top_bar.set_active(holder)
            self._on_mode_selected(holder)
            if unsaved:
                self._scrna_workspace.switch_tab(2)          # Inspect
        QTimer.singleShot(0, go_back)
        return False

    def _on_scrna_dataset_loaded(self, path: str):
        self._refresh_sidebar_context()
        de = self._de_workspace
        if de is None or de.current_adata is None or not getattr(de, '_manual_load', False):
            return
        held = getattr(de, 'h5ad_path', None) or "its dataset"
        de.release_note = f"It was freed when single-cell analysis loaded {Path(path).name}"
        de.release_dataset()
        self._output_panel.log(
            f"Released {Path(held).name} from the DE workspace: scRNA loaded "
            f"{Path(path).name}. One dataset is kept in memory at a time.")

    def _on_de_open_scrna_requested(self):
        """DE's Setup page asked to jump to scRNA -> Inspect (to assign
        condition roles, or to finish an earlier pipeline step)."""
        self._on_mode_selected("scrna")
        if self._scrna_workspace is not None:
            self._scrna_workspace.switch_tab(2)  # Inspect tab

    def _on_meta_step_clicked(self, index: int):
        if self._meta_workspace is not None:
            self._meta_workspace.switch_page(index)
            self._sidebar.set_active_step(index)

    def _connect_workspace_signals(
        self,
        workspace,
        *,
        wire_log_message: bool = True,
        wire_step_completed: bool = True,
        progress_bar=None,
    ) -> None:
        """Wire workspace signals (status_message, log_message,
        step_completed) to the output panel and the workflow sidebar.
        Optional kwargs let a workspace skip a signal it doesn't emit."""
        workspace.status_message.connect(self._output_panel.log)
        if wire_log_message and hasattr(workspace, 'log_message'):
            workspace.log_message.connect(self._output_panel.log)
        if wire_step_completed and hasattr(workspace, 'step_completed'):
            workspace.step_completed.connect(
                self._sidebar.set_step_complete)
        if progress_bar is not None:
            workspace.progress_bar = progress_bar

    def _swap_placeholder_into_stack(self, mode_key: str, widget) -> None:
        page_index = self._MODE_DISPATCH[mode_key][0]
        placeholder = self._placeholders.pop(mode_key)
        self._stack.removeWidget(placeholder)
        placeholder.deleteLater()
        self._stack.insertWidget(page_index, widget)

    @staticmethod
    def _build_error_page(message: str) -> QWidget:
        """Centred, word-wrapped fallback for failed workspace imports."""
        page = QWidget()
        layout = QVBoxLayout(page)
        label = QLabel(message)
        label.setWordWrap(True)
        label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(label)
        return page

    # Pages that work on one study; the others work on the whole project.
    _STUDY_PAGES = (PAGE_SCRNA, PAGE_DE, PAGE_FIGURES)

    def _refresh_sidebar_context(self, *_):
        """The sidebar's dataset context and folder link follow what the
        page works on: the active study, or the project."""
        page = self._stack.currentIndex()
        if page == PAGE_HOME:
            self._sidebar.set_folder(None)
            self._sidebar.set_context(None)
        elif page in self._STUDY_PAGES:
            self._sidebar.set_folder(self.current_study_path, "Open study folder")
            self._sidebar.set_context(*self._study_context())
        else:
            self._sidebar.set_folder(self.current_project_dir, "Open project folder")
            self._sidebar.set_context(*self._project_context())

    def _study_context(self) -> tuple[str | None, str]:
        """("Chaffin", "346,908 cells · 36,492 genes"): the size of the
        dataset the page has loaded, else the one the study's manifest
        records (left out when nothing is recorded). The manifest's is the
        imported file's, so after QC it differs from the working dataset."""
        study = self.current_study_path
        if study is None:
            return "No study selected", "Choose one on the Project overview"
        loaded = self._loaded_size(study)
        if loaded is not None:
            n_cells, n_genes = loaded
        else:
            from kosmic.manifest import study_overview
            try:
                dataset = study_overview(study)["dataset"] or {}
            except Exception:
                dataset = {}
            n_cells, n_genes = dataset.get("n_cells"), dataset.get("n_genes")
        detail = (f"{n_cells:,} cells \u00b7 {n_genes:,} genes"
                  if n_cells and n_genes else "")
        return study.name, detail

    def _loaded_size(self, study: Path) -> tuple[int, int] | None:
        """(cells, genes) of the dataset the current page's workspace holds
        for 'study', or None."""
        page = self._stack.currentIndex()
        if page == PAGE_SCRNA and self._scrna_workspace is not None:
            ws, folder = self._scrna_workspace, self._scrna_workspace.current_project_dir
        elif page == PAGE_DE and self._de_workspace is not None:
            ws, folder = self._de_workspace, self._de_workspace.project_dir
        else:
            return None
        adata = ws.current_adata
        if adata is None or folder is None or Path(folder) != Path(study):
            return None
        return adata.n_obs, adata.n_vars

    def _project_context(self) -> tuple[str | None, str]:
        """("New_QC_DecontX", "5 studies"): independent studies only, not
        the atlas or subsets."""
        project = self.current_project_dir
        if project is None:
            return None, ""
        from kosmic.paths import list_studies
        from kosmic.project_workflow import study_kind
        n = sum(1 for a in list_studies(project)
                if study_kind(project / a)[0] == "study")
        return project.name, f"{n} {'study' if n == 1 else 'studies'}"

    def _activate_workspace_common(
        self,
        page_index: int,
        workspace,
        steps: list,
        on_step_clicked=None,
    ) -> bool:
        """Switch to ``page_index``, install ``steps`` in the sidebar,
        wire ``on_step_clicked``, and replay completed-step state.
        Returns False (and the caller bails) if the workspace isn't
        built yet."""
        self._stack.setCurrentIndex(page_index)
        self._sidebar.set_workflow_steps(
            steps, getattr(workspace, 'WORKFLOW_GROUPS', None))
        # A workspace without steps (Methods comparison, Figures) has no
        # sidebar: it would be an empty column.
        self._sidebar.setVisible(bool(steps))
        self._refresh_sidebar_context()
        if on_step_clicked is not None:
            self._sidebar.step_clicked.connect(on_step_clicked)
        if workspace is None:
            return False
        # Step-less workspaces (e.g. Figure Export) have no completed-step
        # state to replay; skip rather than crash the activation.
        if hasattr(workspace, 'iter_completed_steps'):
            for i, done in workspace.iter_completed_steps():
                if done:
                    self._sidebar.set_step_complete(i)
        return True

    def _load_scrna_mode(self):
        from kosmic.gui.scrna.workspace import ScRNAWorkspace

        workspace = ScRNAWorkspace()
        self._scrna_workspace = workspace
        self._connect_workspace_signals(workspace, wire_log_message=False)
        workspace.step_completed.connect(self._refresh_sidebar_status)
        workspace.steps_reset.connect(self._on_steps_reset)
        workspace.tab_changed.connect(self._on_scrna_tab_changed)
        workspace.dataset_loaded.connect(self._on_scrna_dataset_loaded)
        workspace.confirm_load = lambda path: self._confirm_release("scrna", path)

        workspace.download_tab.data_status_changed.connect(
            self._output_panel.log)
        panel = self._status_panel
        for tab in (workspace.download_tab, workspace.gene_names_tab,
                    workspace.qc_tab, workspace.cluster_tab,
                    workspace.annotate_tab):
            tab.progress_bar = panel.progress_bar
            tab.log_message.connect(self._output_panel.log)
        workspace.download_tab.set_status_label(panel.progress_label)
        workspace.inspect_tab.log_message.connect(self._output_panel.log)

        self._swap_placeholder_into_stack("scrna", workspace)

        # Project workspace already loaded and may have auto-reopened a
        # project; catch this workspace up to the active study.
        if self.current_study_path is not None:
            self._sync_scrna_to_active_study(self.current_study_path)
        elif self.current_project_dir is not None:
            workspace.set_project_directory(str(self.current_project_dir))

    def _load_de_mode(self):
        try:
            from kosmic.gui.de_analysis.workspace import DEWorkspace
            workspace = DEWorkspace()
            self._connect_workspace_signals(
                workspace, progress_bar=self._status_panel.progress_bar)
            workspace.tab_changed.connect(self._sidebar.set_active_step)
            workspace.tab_changed.connect(self._update_de_sidebar_status)
            workspace.step_completed.connect(
                lambda _: self._update_de_sidebar_status(0))
            workspace.study_change_requested.connect(self.set_active_study)
            workspace.open_scrna_requested.connect(self._on_de_open_scrna_requested)
            workspace.dataset_loading.connect(self._on_de_dataset_loaded)
            workspace.confirm_load = lambda path: self._confirm_release("de", path)
            workspace.dataset_loaded.connect(self._on_de_dataset_loaded)
            self._de_workspace = workspace

            # Catch up if a study was activated before DE lazy-loaded.
            # The AppWindow contract is the source of truth; the cross-
            # push from scRNA only adds the in-memory adata if scRNA had
            # already loaded one and it's ready to hand off (see
            # '_sync_scrna_to_de').
            if self.current_study_path is not None:
                workspace.set_project_directory(str(self.current_study_path))
            self._sync_scrna_to_de(workspace, self._scrna_workspace)

        except Exception as e:
            workspace = self._build_error_page(
                f"Differential Expression module could not be loaded:\n{e}")

        self._swap_placeholder_into_stack("de", workspace)

    def _load_figures_mode(self):
        try:
            from kosmic.gui.figure_export import FigureExportWorkspace
            workspace = FigureExportWorkspace(
                scrna_workspace=self._scrna_workspace,
                de_workspace=self._de_workspace,
                meta_workspace=self._meta_workspace,
            )
            # No workflow steps; reads project dir from upstream workspaces.
            self._connect_workspace_signals(
                workspace, wire_step_completed=False)
            self._figures_workspace = workspace
        except Exception as e:
            workspace = self._build_error_page(
                f"Figure Export module could not be loaded:\n{e}")

        self._swap_placeholder_into_stack("figures", workspace)

    def _open_combine_dialog(self) -> None:
        """Open the Combine modal from the Project workspace."""
        from kosmic.gui.combine import CombineDialog
        dlg = CombineDialog(self, parent=self)
        dlg.log_message.connect(self._output_panel.log)
        dlg.master_built.connect(self._on_master_built)
        dlg.open_master_requested.connect(self._on_open_master_in_scrna)
        dlg.exec()

    @staticmethod
    def _master_study_names(master_path) -> set:
        """Accessions whose cells are actually in the master.

        Read from the master's own 'study' column, which concat_studies
        writes. Returns an empty set when it cannot be read, so the
        caller falls back to offering every study rather than refusing.
        """
        try:
            from kosmic.scrna.load.h5ad_meta import read_obs
            obs = read_obs(master_path)
            if 'study' not in obs.columns:
                return set()
            return {str(v) for v in obs['study'].unique()}
        except Exception:
            return set()

    def _open_propagate_dialog(self) -> None:
        """Run label propagation from the master to each per-study h5ad."""
        from kosmic.gui.combine import _PropagateWorker
        from kosmic.paths import master_h5ad_path, processed_data_dir, list_studies, MASTER_ACCESSION

        if self.current_project_dir is None:
            return
        master = master_h5ad_path(self.current_project_dir)
        if not master.exists():
            dialogs.warning(self, "No master found",
                            "Build the master first via Combine studies...")
            return

        # Only the studies actually in the master. It used to offer every
        # study in the project, so a five-study folder with a two-study
        # master proposed writing those labels onto three studies whose
        # cells were never in it -- which, with no barcodes in common,
        # falls through to sc.tl.ingest and projects labels by kNN onto a
        # cohort the master has never seen.
        members = self._master_study_names(master)
        study_paths = []
        for accession in list_studies(self.current_project_dir):
            if accession == MASTER_ACCESSION:
                continue
            if members and accession not in members:
                continue
            pdir = processed_data_dir(self.current_project_dir / accession)
            if not pdir.is_dir():
                continue
            h5ads = sorted(pdir.glob("*.h5ad"),
                           key=lambda p: p.stat().st_mtime, reverse=True)
            if h5ads:
                study_paths.append(h5ads[0])

        if not study_paths:
            dialogs.warning(
                self, "No studies",
                "No per-study h5ads found for the studies in this master."
                if members else "No per-study h5ads found.")
            return

        from kosmic.combine import propagation_columns
        label_cols = propagation_columns(master)
        new_cols = ", ".join(f"'{c}_atlas'" for c in label_cols)
        if not dialogs.confirm(
                self, "Propagate labels",
                "Write the master's cell types onto "
                + ", ".join(sorted(p.parent.parent.name for p in study_paths))
                + "?" + chr(10) + chr(10)
                + f"They land in new columns -- {new_cols}. Each study keeps "
                "its own 'cell_type' and 'leiden' from when it was processed "
                "on its own, so you can compare the two." + chr(10) + chr(10)
                + "The study files are rewritten to add the columns."):
            return

        self._output_panel.log("Propagating master labels to studies...")
        worker = _PropagateWorker(
            master, study_paths,
            label_cols=label_cols,
            parent=self,
        )
        from kosmic.gui.shared import run_worker as run_worker_helper
        # Hold a ref so Qt doesn't GC it mid-run.
        self._propagate_worker = worker
        run_worker_helper(
            worker,
            on_finished=lambda res: self._output_panel.log(
                f"Propagated to {len(res)} studies "
                f"({sum(n for _, n in res):,} cells)."),
            on_failed=lambda msg: self._output_panel.log(
                f"Propagation failed: {msg}"),
            on_progress=self._output_panel.log,
        )

    def _on_master_built(self, master_path: str) -> None:
        """A new master.h5ad just landed -- refresh the project study table."""
        self.study_list_changed.emit()
        self._output_panel.log(f"Master ready: {master_path}")

    def _on_open_master_in_scrna(self) -> None:
        """Set _master as the active study and jump to the scRNA workspace."""
        from kosmic.paths import MASTER_ACCESSION
        self.set_active_study(MASTER_ACCESSION)
        self._on_mode_selected("scrna", adopt_selection=False)

    def _load_meta_mode(self):
        try:
            from kosmic.gui.meta_analysis.workspace import MetaAnalysisWorkspace
            workspace = MetaAnalysisWorkspace()
            self._connect_workspace_signals(
                workspace, progress_bar=self._status_panel.progress_bar)
            workspace.data_status.connect(self._status_panel.update_status)
            workspace.tab_changed.connect(self._sidebar.set_active_step)
            self._meta_workspace = workspace
            self.project_changed.connect(self._sync_meta_to_active_project)
            # Pull the current project directory if one is already loaded.
            if self.current_project_dir is not None:
                workspace.set_project_directory_external(str(self.current_project_dir))
            page = QWidget()
            borderless(QVBoxLayout, page).addWidget(workspace)
        except Exception as e:
            page = self._build_error_page(
                f"Meta-Analysis module could not be loaded:\n{e}")

        self._swap_placeholder_into_stack("meta", page)

    def _load_comparison_mode(self):
        try:
            from kosmic.gui.comparison.workspace import ComparisonWorkspace
            workspace = ComparisonWorkspace()
            self._connect_workspace_signals(
                workspace, progress_bar=self._status_panel.progress_bar)
            self._comparison_workspace = workspace
            self.project_changed.connect(self._sync_comparison_to_active_project)
            if self.current_project_dir is not None:
                workspace.set_project_directory_external(str(self.current_project_dir))
            page = QWidget()
            borderless(QVBoxLayout, page).addWidget(workspace)
        except Exception as e:
            page = self._build_error_page(
                f"Methods Comparison module could not be loaded:\n{e}")

        self._swap_placeholder_into_stack("compare", page)

    def _sync_comparison_to_active_project(self, project_path):
        """Retarget the Methods Comparison workspace when the project changes."""
        if project_path is None or self._comparison_workspace is None:
            return
        self._comparison_workspace.set_project_directory_external(str(project_path))

    def _sync_meta_to_active_project(self, project_path):
        """Retarget the Meta workspace whenever the active project changes."""
        if project_path is None or self._meta_workspace is None:
            return
        self._meta_workspace.set_project_directory_external(str(project_path))

    def _load_home_mode(self):
        try:
            from kosmic.gui.home import HomeWorkspace
            workspace = HomeWorkspace()
            workspace.help_clicked.connect(self._open_help)
            workspace.new_project_clicked.connect(self.open_new_project_wizard)
            workspace.open_project_clicked.connect(self._open_project)
            workspace.recent_project_clicked.connect(self.open_project_and_show)
            self._home_workspace = workspace
            self._refresh_home_recents()
        except Exception as e:
            workspace = self._build_error_page(
                f"Home workspace could not be loaded:\n{e}")
        self._swap_placeholder_into_stack("home", workspace)

    def show_home(self):
        """Home: new, open and recent projects."""
        self._top_bar.set_active("home")
        self._on_mode_selected("home")

    def _refresh_home_recents(self):
        home = self._home_workspace
        if home is not None:
            current = self.current_project_dir
            home.set_recent_projects(self._load_recent_projects(),
                                     str(current) if current else None)

    def open_project_and_show(self, folder: str):
        """Open a project (from Home) and show its Overview."""
        self._on_project_open_requested(folder)
        if self.current_project_dir is not None:
            self._top_bar.set_active("project")
            self._on_mode_selected("project")

    def _activate_home(self):
        self._stack.setCurrentIndex(PAGE_HOME)
        self._status_panel.update_status("")
        self._sidebar.set_workflow_steps([])
        self._sidebar.setVisible(False)
        self._refresh_sidebar_context()

    def _open_help(self):
        """Slot for the Home page's 'Open help' link."""
        from kosmic.gui.help.help_browser import HelpManager
        HelpManager.instance().open()

    def _load_project_mode(self):
        try:
            from kosmic.gui.project import ProjectWorkspace
            last = self.settings.value("last_directory", "") or ""
            workspace = ProjectWorkspace(last_directory=str(last))
            workspace.open_requested.connect(self._on_project_open_requested)
            workspace.new_project_requested.connect(self.open_new_project_wizard)
            workspace.home_requested.connect(self.show_home)
            workspace.studies_add_requested.connect(self._on_studies_add_requested)
            workspace.refresh_requested.connect(self._refresh_project_workspace)
            workspace.combine_requested.connect(self._open_combine_dialog)
            workspace.study_action_requested.connect(self._on_study_action)
            workspace.open_in_requested.connect(self._on_open_study_in)
            workspace.import_requested.connect(self._on_project_import_requested)
            workspace.progress_changed.connect(self._sync_project_sidebar)
            workspace.open_project_folder_requested.connect(
                lambda: self.current_project_dir is not None
                and self._reveal_in_finder(self.current_project_dir))
            self.project_changed.connect(self._refresh_project_workspace)
            self.study_list_changed.connect(self._refresh_project_workspace)
            # Study selection only needs to update the active-row marker,
            # not re-scan the filesystem to recompute every status badge.
            self.study_changed.connect(self._on_active_study_changed_project)
            self.study_changed.connect(self._sync_scrna_to_active_study)
            self.study_changed.connect(self._sync_de_to_active_study)
            self._project_workspace = workspace
            self._refresh_project_workspace()
            # Auto-reopen the last project on first load (subsequent
            # mode switches see current_project_dir set, no-op).
            if self.current_project_dir is None:
                last_project = self.settings.value("last_project_dir", "") or ""
                if last_project and Path(last_project).is_dir():
                    self._on_project_open_requested(last_project)
        except Exception as e:
            workspace = self._build_error_page(
                f"Project workspace could not be loaded:\n{e}")

        self._swap_placeholder_into_stack("project", workspace)

    def _activate_project(self):
        ws = self._project_workspace
        # No workflow steps: the page's stage indicator is the guide, so
        # the workflow sidebar is hidden here.
        if not self._activate_workspace_common(PAGE_PROJECT, ws, []):
            return
        self._status_panel.update_status(*ws.compute_sidebar_status())
        if self.current_project_dir is not None:
            ws.set_last_directory(str(self.current_project_dir.parent))

    def _sync_project_sidebar(self) -> None:
        """The status line after the project page re-scans the folder.
        Only while the Project page is showing; other workspaces own it
        the rest of the time."""
        ws = self._project_workspace
        if ws is None or self._stack.currentIndex() != PAGE_PROJECT:
            return
        self._status_panel.update_status(*ws.compute_sidebar_status())

    def _refresh_project_workspace(self, *args):
        ws = self._project_workspace
        if ws is None:
            return
        if self.current_project_dir is None:
            ws.show_empty()
        else:
            ws.show_project(self.current_project_dir, self.current_accession)

    def _on_active_study_changed_project(self, *args):
        """Update the Project tab when the active study toggles.

        Cheap update path: only the row markers (bold name + Active
        badge) change. Full re-renders still happen on project /
        study-list changes.
        """
        ws = self._project_workspace
        if ws is None:
            return
        ws.update_active_study(self.current_accession)
        # Confirmation feedback so the user sees something happened.
        if self.current_accession:
            msg = f"Active study: {self.current_accession}"
        else:
            msg = "No active study."
        self._output_panel.log(msg)


    def _on_project_import_requested(self, accession: str, kind: str) -> None:
        """Project 'Add Data...' menu: run the intake route for the study
        selected in the table (ADR-001 Phase E). The study becomes active
        first, since the conversion that follows and the scRNA sync both
        act on the active study."""
        if accession:
            self.set_active_study(accession)
        if self.current_study_path is None:
            dialogs.warning(
                self, "Pick a study first",
                "Data is registered to a study. Select one in the study "
                "table, then import.")
            return

        if kind in ('geo', 'assemble'):
            from kosmic.gui.intake.dialog import AddDataDialog
            dlg = AddDataDialog(
                self.current_study_path,
                log_cb=self._output_panel.log,
                on_data_changed=lambda: None,  # refreshed after close
                parent=self,
                start=kind,
            )
            dlg.exec()
            if dlg.data_changed:
                self._refresh_project_workspace()
                # If scRNA is loaded on this study, let its Dataset
                # screen re-detect (shows the Convert banner for raw).
                scrna = self._scrna_workspace
                if scrna is not None:
                    scrna.download_tab.on_tab_activated()
            return

        # Local file imports complete on the Project page: pick, copy into
        # raw_data/, then convert straight into processed_data/ so the study
        # is analysis-ready without a detour through another workspace.
        from kosmic.gui.intake.local_import import import_local_file
        copied = import_local_file(
            self, self.current_study_path, kind, self._output_panel.log)
        if copied is None:
            return
        self._refresh_project_workspace()
        self._start_study_import(copied, kind)

    def _choose_counts_matrix(self, raw_path):
        """Return '(slot, described)' for an h5ad, asking when it is a real
        choice; see kosmic.gui.intake.counts_choice."""
        from kosmic.gui.intake.counts_choice import choose_counts_matrix
        return choose_counts_matrix(self, raw_path, self._output_panel.log)

    def _start_study_import(self, raw_path, kind: str) -> None:
        """Convert a just-imported raw file into the active study's
        processed_data/, in the background (ImportQueue). For h5ad the import
        also picks the raw-counts matrix -- depositors disagree about which
        slot holds it, and a normalised matrix reaches DE without erroring --
        so when a file holds more than one valid counts matrix, ask: that is
        a scientific choice, recorded with the import."""
        from kosmic.gui.intake.import_queue import ImportQueue
        if kind not in ImportQueue.KINDS or self.current_study_path is None:
            return
        slot, described = None, []
        if kind == 'h5ad':
            slot, described = self._choose_counts_matrix(raw_path)
            if slot is False:            # user cancelled the choice
                return
        study = self.current_study_path
        self.import_queue.enqueue(study.name, study, raw_path, kind,
                                  slot=slot, described=described, notify=True)

    @property
    def import_queue(self):
        """The background conversions of imported files, one at a time."""
        if self._import_queue is None:
            from kosmic.gui.intake.import_queue import ImportQueue
            queue = self._import_queue = ImportQueue(self)
            queue.log.connect(self._output_panel.log)
            queue.finished.connect(self._on_import_finished)
            queue.failed.connect(self._on_import_failed)
        return self._import_queue

    def _on_import_finished(self, accession: str, message: str, notify: bool) -> None:
        self._refresh_project_workspace()
        scrna = self._scrna_workspace
        if scrna is not None and accession == self.current_accession:
            scrna.download_tab.on_tab_activated()
        if notify:
            dialogs.info(
                self, "Import Complete",
                f"{message}\n\nRegistered to '{accession}'. Open it in "
                "scRNA to set sample/condition columns and run QC.")

    def _on_import_failed(self, accession: str, message: str, notify: bool) -> None:
        self._refresh_project_workspace()
        if notify:
            dialogs.warning(self, "Import Failed", f"{accession}: {message}")

    def _on_open_study_in(self, accession: str, mode: str) -> None:
        """Project details panel: activate a study and open it in a workspace.

        'figures' opens Figure Export on the study without making it the
        active study: its figures are read from the study's folder unless a
        workspace already holds it, so nothing is loaded or released
        (ADR-014). Opening Figures from the top bar later shows the
        active study again.
        """
        if not accession:
            return
        inspect = mode == "inspect"
        if inspect:
            mode = "scrna"
        if mode in ("scrna", "de"):
            self.set_active_study(accession)
        if mode == "figures":
            if self.current_project_dir is None:
                return
            self._figures_study_request = self.current_project_dir / accession
        self._top_bar.set_active(mode)
        self._on_mode_selected(mode, adopt_selection=mode not in ("scrna", "de"))
        if inspect and self._scrna_workspace is not None:
            self._scrna_workspace.switch_tab(2)   # Inspect

    def _on_study_action(self, accession: str, action: str) -> None:
        """A study action from the Project page: 'open_folder', 'remove' or
        'propagate_labels'."""
        if self.current_project_dir is None:
            return
        study_path = self.current_project_dir / accession

        if action == "open_folder":
            self._reveal_in_finder(study_path)
            return

        if action == "propagate_labels":
            self._open_propagate_dialog()
            return

        if action == "remove":
            if not dialogs.confirm(
                self, f"Remove '{accession}'",
                f"Delete the study folder and all its contents?\n\n"
                f"{study_path}\n\nThis cannot be undone."
            ):
                return
            try:
                import shutil
                shutil.rmtree(study_path)
            except Exception as exc:
                dialogs.warning(self, "Remove Failed",
                                f"Could not remove '{accession}':\n{exc}")
                return
            if self.current_accession == accession:
                self.set_active_study(None)
            self.study_list_changed.emit()

    def _reveal_in_finder(self, path) -> None:
        """Open the OS file manager at ``path``."""
        import subprocess
        if sys.platform == "darwin":
            subprocess.Popen(["open", str(path)])
        elif sys.platform == "win32":
            subprocess.Popen(["explorer", str(path)])
        else:
            subprocess.Popen(["xdg-open", str(path)])

    def _on_studies_add_requested(self, accessions):
        """Scaffold a batch of accession folders under the current project."""
        if self.current_project_dir is None:
            return
        added: list[str] = []
        skipped: list[str] = []
        for accession in accessions:
            target = self.current_project_dir / accession
            already_existed = target.is_dir()
            try:
                self.add_study(accession)
            except Exception as exc:
                self._output_panel.log(f"Skipped '{accession}': {exc}")
                skipped.append(accession)
                continue
            if already_existed:
                skipped.append(accession)
            else:
                added.append(accession)
        if added:
            self._output_panel.log(
                f"Scaffolded {len(added)} new "
                f"{'study' if len(added) == 1 else 'studies'}: {', '.join(added)}"
            )
        if skipped:
            self._output_panel.log(
                f"Already existed (left as-is): {', '.join(skipped)}"
            )

    def _sync_scrna_to_active_study(self, study_path):
        """Retarget the scRNA workspace whenever the active study changes.

        The cascade through ``ScRNAWorkspace.set_project_directory`` ends
        in ``download_tab._run_auto_detect``, which auto-loads the most
        recent h5ad via its own background ``_H5adLoadWorker`` -- but only
        while the scRNA workspace is on screen. Activated from elsewhere
        (the Project page, DE's study combo), the load waits for
        ``_activate_scrna``; otherwise the full study sat in memory behind
        the workspace the user was actually using.
        """
        if study_path is None or self._scrna_workspace is None:
            return
        self._scrna_workspace.set_project_directory(str(study_path))

    def _sync_de_to_active_study(self, study_path):
        """Retarget the DE workspace whenever the active study changes.

        Retargeting loads nothing while DE is not on screen; DE loads the
        study's counts when it is opened (``_activate_de``).
        """
        if study_path is None or self._de_workspace is None:
            return
        self._de_workspace.set_project_directory(str(study_path))

    def _on_project_open_requested(self, folder: str):
        self.set_project_directory(folder)
        self.settings.setValue("last_directory", folder)
        self._output_panel.log(f"Project: {folder}")

    def _on_project_create_requested(self, folder: str):
        self.set_project_directory(folder)
        self.settings.setValue("last_directory", str(Path(folder).parent))
        self._output_panel.log(f"Created project: {folder}")


    def _refresh_sidebar_status(self, _step_index=None):
        if self._scrna_workspace:
            active_tab = self._scrna_workspace.stack.currentIndex()
            self._update_sidebar_status(active_tab)

    def _on_steps_reset(self):
        # Clear every step -- raw reload restarts the pipeline from the top.
        n_steps = len(self._scrna_workspace.WORKFLOW_STEPS)
        for i in range(n_steps):
            self._sidebar.set_step_complete(i, False)

    def _on_scrna_tab_changed(self, tab_index: int):
        self._sidebar.set_active_step(tab_index)
        self._update_sidebar_status(tab_index)

    def _update_sidebar_status(self, tab_index: int):
        ws = self._scrna_workspace
        if ws is None:
            return
        text, state = ws.compute_sidebar_status(tab_index)
        self._status_panel.update_status(text, state)

    def _open_project(self):
        if self._project_workspace is not None:
            self._project_workspace.choose_project_to_open()

    def _new_project(self):
        self.open_new_project_wizard()

    def open_new_project_wizard(self):
        """The New project wizard: it makes the project, its study folders
        and their imports through the same handlers as the Project page, then
        the Project page shows the result."""
        from kosmic.gui.project.new_project_wizard import NewProjectWizard
        last = self.settings.value("last_directory", "") or ""
        wizard = NewProjectWizard(last_directory=str(last), parent=self)
        wizard.project_created.connect(self._on_project_create_requested)
        wizard.studies_added.connect(self._on_studies_add_requested)
        wizard.import_requested.connect(
            lambda accession, route: self._import_for_wizard(wizard, accession, route))
        queue = self.import_queue
        queue.state_changed.connect(wizard.set_import_state)
        try:
            wizard.exec()
        finally:
            queue.state_changed.disconnect(wizard.set_import_state)
        if self.current_project_dir is not None:
            self._top_bar.set_active("project")
            self._on_mode_selected("project")

    def _import_for_wizard(self, wizard, accession: str, route: str) -> None:
        """Import a study's data from the wizard: GEO and assemble open their
        dialog; a local file is copied, then converted in the background with
        no message at the end (the wizard shows the state)."""
        if self.current_project_dir is None:
            return
        study_dir = self.current_project_dir / accession
        if route in ('geo', 'assemble'):
            from kosmic.gui.intake.dialog import AddDataDialog
            dlg = AddDataDialog(study_dir, log_cb=self._output_panel.log,
                                on_data_changed=lambda: None, parent=wizard, start=route)
            dlg.exec()
            wizard.refresh_study(accession)
            self._refresh_project_workspace()
            return
        from kosmic.gui.intake.local_import import import_local_file
        copied = import_local_file(wizard, study_dir, route, self._output_panel.log)
        if copied is None:
            return
        slot, described = None, []
        if route == 'h5ad':
            from kosmic.gui.intake.counts_choice import choose_counts_matrix
            slot, described = choose_counts_matrix(wizard, copied, self._output_panel.log)
            if slot is False:
                return
        self.import_queue.enqueue(accession, study_dir, copied, route, slot=slot,
                                  described=described, notify=False)

    def _toggle_theme(self):
        self._is_dark = not self._is_dark
        self._dark_theme_action.setChecked(self._is_dark)
        if self._is_dark:
            apply_theme(QApplication.instance(), ThemeMode.DARK)
        else:
            apply_theme(QApplication.instance(), ThemeMode.LIGHT)
        self._top_bar.refresh_theme()
        self._sidebar.refresh_theme()
        self._status_panel.refresh_theme()
        self._output_panel.refresh_theme()
        from kosmic.gui.help.help_browser import HelpManager
        HelpManager.instance().refresh_theme()
        if self._scrna_workspace is not None:
            ws = self._scrna_workspace
            ws.refresh_theme()
            for tab in (ws.qc_tab, ws.cluster_tab, ws.gene_names_tab,
                        ws.inspect_tab, ws.annotate_tab):
                tab.refresh_theme()
        if self._de_workspace is not None:
            self._de_workspace.refresh_theme()
        if self._figures_workspace is not None:
            self._figures_workspace.refresh_theme()
        if self._meta_workspace is not None:
            self._meta_workspace.refresh_theme()

    def keyPressEvent(self, event):
        # Ctrl+1..6 switch scRNA tabs when that workspace is active.
        # TODO: Do we want this active on every page? Probably better to remove
        if event.modifiers() == Qt.KeyboardModifier.ControlModifier:
            tab_keys = {
                Qt.Key.Key_1: 0, Qt.Key.Key_2: 1, Qt.Key.Key_3: 2,
                Qt.Key.Key_4: 3, Qt.Key.Key_5: 4, Qt.Key.Key_6: 5,
            }
            if event.key() in tab_keys and self._scrna_workspace is not None:
                if self._stack.currentIndex() == PAGE_SCRNA:
                    tab_index = tab_keys[event.key()]
                    self._scrna_workspace.switch_tab(tab_index)
                    return

        super().keyPressEvent(event)

    def _load_geometry(self):
        geometry = self.settings.value("geometry")
        if not geometry:
            return
        self.restoreGeometry(geometry)
        # Snap back to the primary screen.
        if QApplication.screenAt(self.geometry().center()) is None:
            avail = QApplication.primaryScreen().availableGeometry()
            self.resize(min(self.width(), avail.width()),
                        min(self.height(), avail.height()))
            self.move(avail.center() - self.rect().center())

    def _update_resource_usage(self):
        if psutil is None:
            self._resource_label.setText("CPU/RAM: psutil not installed")
            return
        # System-wide CPU usage
        cpu = psutil.cpu_percent(interval=None)
        vm = psutil.virtual_memory()
        used_gb = (vm.total - vm.available) / (1024 ** 3)
        total_gb = vm.total / (1024 ** 3)
        self._resource_label.setText(
            f"CPU: {cpu:4.1f}%  RAM: {used_gb:.1f}/{total_gb:.0f} GB"
        )

    def _on_output_problem(self, first_line: str):
        """A failure was logged: say so on the status line and mark the
        Output button, unless the log is already open."""
        if self._output_panel.isVisible():
            return
        self._status_panel.update_status(f"{first_line} (see Output)", "error")
        self._set_output_attention(True)

    def _on_output_shown(self, shown: bool):
        if shown:
            self._set_output_attention(False)

    def _set_output_attention(self, on: bool):
        btn = getattr(self, '_output_btn', None)
        if btn is None:
            return
        btn.setProperty("attention", on)
        btn.style().unpolish(btn)
        btn.style().polish(btn)

    def _install_frame(self):
        """On Windows the top bar is the title bar: one bar, with the
        window buttons at its right. Elsewhere the system title bar stays."""
        from kosmic.gui.shared import window_frame
        bar = self._top_bar
        bar.minimise_clicked.connect(self.showMinimized)
        bar.maximise_clicked.connect(
            lambda: self.showNormal() if self.isMaximized() else self.showMaximized())
        bar.close_clicked.connect(self.close)
        self._frame = None
        if self._own_title_bar:
            self._frame = window_frame.WindowsFrame(self, bar)
            bar.show_window_buttons(True)

    def nativeEvent(self, event_type, message):
        frame = getattr(self, '_frame', None)
        if frame is not None:
            handled = frame.native_event(message)
            if handled is not None:
                return handled
        # Not super().nativeEvent(): under PyQt6 6.12 that crashes the
        # process (access violation). QWidget's own returns False anyway.
        return False, 0

    def changeEvent(self, event):
        if event.type() == QEvent.Type.WindowStateChange:
            self._top_bar.set_maximised(self.isMaximized())
        super().changeEvent(event)

    def closeEvent(self, event):
        # An unapplied subclustering is applied, discarded or kept open.
        scrna = self._scrna_workspace
        if scrna is not None and not scrna.cluster_tab.settle_focus(allow_cancel=True):
            event.ignore()
            return
        # A QC job still running is lost on quitting; ask first.
        if scrna is not None and not scrna.confirm_discarding_jobs(
                "Quit anyway", "its result is lost"):
            event.ignore()
            return
        self._resource_timer.stop()
        self.settings.setValue("geometry", self.saveGeometry())
        self.settings.setValue("explorer_splitter", self._splitter.sizes())
        self.settings.setValue("output_window", self._output_panel.saveGeometry())
        event.accept()
        # Closing the main window is closing KOSMIC. Qt only quits when
        # the last window closes, and a message box ("Annotations saved
        # to ...") or a dialog left open behind the window is a window,
        # so the process stayed alive, invisible, holding the dataset.
        app = QApplication.instance()
        if app is not None:
            app.closeAllWindows()
            QTimer.singleShot(0, app.quit)


def main():
    app = QApplication(sys.argv)
    from kosmic.gui.shared.style import KosmicStyle
    app.setStyle(KosmicStyle())
    apply_theme(app, ThemeMode.DARK)
    app.setApplicationName("KOSMIC")
    app.setApplicationVersion("0.1.0")
    app.setWindowIcon(make_icon("dna", "#007acc", 64))

    splash = SplashScreen()
    splash.show()
    app.processEvents()

    def status_cb(msg: str) -> None:
        splash.set_status(msg)
        app.processEvents()

    # Import anndata here, on the main thread, before any workspace is
    # built. Reopening the last project starts background workers that
    # import it too; if one does while a workspace imports it on this
    # thread, the second import finds a half-initialised module and
    # startup fails ("cannot import name ... partially initialized module").
    status_cb("Loading libraries...")
    import anndata  # noqa: F401

    window = AppWindow(splash_status_cb=status_cb)

    splash.set_status("Ready")
    app.processEvents()
    splash.dismiss_when_ready(window.show)

    sys.exit(app.exec())


if __name__ == "__main__":
    main()
