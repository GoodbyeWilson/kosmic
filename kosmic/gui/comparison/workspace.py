# Methods Comparison workspace (ADR-017, ADR-021), embedded in AppWindow's
# stack.
#
# Operates on the project, like Meta-Analysis: it compares merged
# pseudobulk on the shared atlas with every saved meta-analysis method, for
# one cell type or every cell type on a counts source, and saves the
# comparison tables. Figures reads the tables it shows through
# 'figure_inputs()', or else the tables saved under 'methods_comparison/'.

from pathlib import Path
from typing import Optional

from PyQt6.QtCore import pyqtSignal
from PyQt6.QtWidgets import QStackedWidget, QVBoxLayout, QWidget


class ComparisonWorkspace(QWidget):
    """The Methods Comparison workspace: one page, no workflow steps."""

    status_message = pyqtSignal(str)
    log_message = pyqtSignal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        from kosmic.gui.comparison.pages.compare_page import ComparePage

        self.progress_bar = None
        self.project_folder: Optional[Path] = None
        self.tables = None   # the SavedTables shown, once run or loaded

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.stack = QStackedWidget()
        self.compare_page = ComparePage(self)
        self.compare_page.set_page_header(
            "Methods comparison",
            "Compares merged pseudobulk with the meta-analysis methods: the "
            "genes each calls, and how far they agree.")
        self.stack.addWidget(self.compare_page)
        lay.addWidget(self.stack)

    def set_project_directory_external(self, folder) -> None:
        """Set the project from AppWindow.project_changed."""
        if not folder or not Path(folder).is_dir():
            return
        if Path(folder) != self.project_folder:
            self.tables = None
        self.project_folder = Path(folder)
        self.compare_page.set_project(self.project_folder)

    def on_activated(self) -> None:
        """Called by AppWindow each time the workspace is shown: list the
        cell types again, since runs may have been saved meanwhile."""
        if self.project_folder is not None and not self.compare_page._busy():
            self.compare_page.set_project(self.project_folder)

    def set_tables(self, tables) -> None:
        """The saved tables shown, for Figures."""
        self.tables = tables

    def figure_inputs(self) -> dict:
        """What Figures reads from this workspace: the tables shown and the
        project they belong to (ADR-021 §5)."""
        return {'tables': self.tables, 'project_folder': self.project_folder}
