# Base class for Figure Export pages. Subclasses override
# 'dependencies_met()' (does the workspace have what this figure needs?)
# and '_make_render_func()' (closure returning a Figure or None).
#
# The scRNA and DE pages read their study's data through the workspace's
# StudySource (ADR-014): '_adata()' for the scRNA dataset, '_de()' for the
# DE workspace's attribute names, '_study_dir()' for the study folder. They
# do not know whether a workspace or the study's folder served them.

from __future__ import annotations

import io
import threading
from pathlib import Path
from typing import Callable, Optional

from PyQt6.QtCore import QSettings, pyqtSignal
from PyQt6.QtGui import QPixmap
from PyQt6.QtWidgets import QComboBox, QFileDialog, QHBoxLayout, QLabel

from kosmic.gui.figure_export.shared.preview_pane import PreviewPane
from kosmic.gui.shared import dialogs, run_worker
from kosmic.gui.shared.theme import get_export_dpi, get_font_sizes
from kosmic.gui.shared.widgets import (
    BaseWorker, SecondaryButton, SecondaryLabel, SidebarPage,
)
from kosmic.visualisation import save_figure
from kosmic.gui.shared import tokens as T


#: Held while a figure is built and drawn. Matplotlib is not thread-safe
#: (its mathtext parser fails on concurrent use), and a preview draws on a
#: worker thread while an export draws on the main thread, so the two take
#: turns: an export started during a preview waits for it.
MPL_LOCK = threading.Lock()

#: Export formats offered beside the Export button: (label, extension). The
#: choice is stored in QSettings, so every figure page shares it.
EXPORT_FORMATS = (('PNG', 'png'), ('PDF', 'pdf'), ('SVG', 'svg'))
_FORMAT_KEY = "plot/export_format"


def export_format() -> str:
    """The extension of the export format last chosen on a figure page."""
    fmt = QSettings("KOSMIC", "KOSMIC").value(_FORMAT_KEY, 'png')
    return fmt if fmt in {ext for _, ext in EXPORT_FORMATS} else 'png'


class PreviewPNG(bytes):
    """A preview's PNG bytes, with the size in inches the figure was drawn
    at ('size_inches'), which the size boxes show while Auto is on."""
    size_inches = None


def _fig_to_png_bytes(fig, dpi: int = 150) -> PreviewPNG:
    """Serialise a matplotlib Figure to PNG bytes and close it. Axis lines
    are styled as on export ('style_axes'), so the preview matches it."""
    import matplotlib.pyplot as plt

    from kosmic.visualisation.style import style_axes
    style_axes(fig)
    size = tuple(float(v) for v in fig.get_size_inches())
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, bbox_inches='tight',
                facecolor=fig.get_facecolor(), edgecolor='none')
    plt.close(fig)
    png = PreviewPNG(buf.getvalue())
    png.size_inches = size
    return png


# Preview renders still running. Qt aborts the process when a QThread is
# destroyed while it runs, which happened when KOSMIC was closed during a
# render (or a test ended during one). A render cannot be stopped part-way
# -- matplotlib has no cancellation point -- so KOSMIC waits for these to
# finish before it quits. The window is already closed by then.
_LIVE_RENDERS: set = set()
_quit_hooked = False


def wait_for_renders() -> None:
    """Block until every running preview render has finished."""
    for worker in list(_LIVE_RENDERS):
        worker.wait()
        _LIVE_RENDERS.discard(worker)


def _track(worker) -> None:
    """Record *worker* until it finishes, and make sure the application waits
    for running renders before it quits."""
    global _quit_hooked
    _LIVE_RENDERS.add(worker)
    # 'finished' arrives just before the thread exits; wait for the exit
    # before the last reference, and with it the QThread, goes.
    worker.finished.connect(
        lambda w=worker: (w.wait(), _LIVE_RENDERS.discard(w)))
    if not _quit_hooked:
        from PyQt6.QtWidgets import QApplication
        app = QApplication.instance()
        if app is not None:
            app.aboutToQuit.connect(wait_for_renders)
            _quit_hooked = True


class RenderWorker(BaseWorker):
    """
    Run 'func()' (returning a Figure or None) on a worker thread;
    emit 'finished_ok' with PNG bytes (b'' when 'func' returns None).
    """

    def __init__(self, func, parent=None):
        super().__init__(parent)
        self._func = func

    def _run(self):
        with MPL_LOCK:
            fig = self._func()
            if fig is None:
                return b''
            return _fig_to_png_bytes(fig)


class FigurePage(SidebarPage):
    """
    Abstract base for one figure type.

    Subclasses must override 'TITLE', '_build_controls()',
    'dependencies_met()', and '_make_render_func()'.
    """

    # SidebarPage geometry overrides for figure pages: figure controls
    # are short, so no scroll; margins slightly larger to suit the
    # title-on-top layout.
    SIDEBAR_SCROLLABLE = False
    SIDEBAR_MARGINS = (T.SPACE_MD,) * 4

    TITLE = "Figure"
    #: One line on what the figure shows, under its name in the header.
    PURPOSE = ""
    UNAVAILABLE_MESSAGE = "This figure is not available in the current state."

    # DE-driven pages set this True to show a banner when the DE / pathway
    # results predate the current data: a provenance token mismatch for the
    # DE workspace's run, or a results file older than the study's dataset
    # for one read from the folder. 'STALENESS_ATTR' names the results the
    # figure draws.
    CHECKS_DE_STALENESS = False
    STALENESS_ATTR = 'de_results'

    #: The figure list's section ('scrna', 'de' or 'meta'), set by the
    #: workspace; it decides which study data 'unavailable_reason' explains.
    study_section: Optional[str] = None

    log_message = pyqtSignal(str)

    def __init__(self, workspace):
        super().__init__()
        self.workspace = workspace
        self._render_worker: Optional[RenderWorker] = None
        self._cached_pixmap: Optional[QPixmap] = None
        self._cached_data_version: int = -1

        self._setup_ui()

    # -- UI scaffolding -------------------------------------------------

    def _setup_ui(self):
        # The figure's name and purpose are the page header (ADR-020);
        # the sidebar holds controls + export + status (SidebarPage's
        # self.sidebar_layout).
        self.set_page_header(self.TITLE, self.PURPOSE)

        self._controls = self._build_controls()
        if self._controls is not None:
            self._controls.changed.connect(self._invalidate_and_render)
            self.sidebar_layout.addWidget(self._controls)

        self.sidebar_layout.addStretch()

        format_row = QHBoxLayout()
        format_row.addWidget(QLabel("Format:"))
        self._format = QComboBox()
        for label, ext in EXPORT_FORMATS:
            self._format.addItem(label, ext)
        self._sync_format()
        self._format.currentIndexChanged.connect(
            lambda: QSettings("KOSMIC", "KOSMIC").setValue(_FORMAT_KEY, self._format.currentData()))
        format_row.addWidget(self._format, 1)
        self.sidebar_layout.addLayout(format_row)

        self._export_btn = SecondaryButton("Export figure…")
        self._export_btn.clicked.connect(self._export_current)
        self.sidebar_layout.addWidget(self._export_btn)

        self._status_lbl = SecondaryLabel("")
        self._status_lbl.setWordWrap(True)
        self.sidebar_layout.addWidget(self._status_lbl)

        # Content: an optional staleness banner above the preview pane.
        self._staleness_banner = SecondaryLabel("")
        self._staleness_banner.setWordWrap(True)
        self._staleness_banner.setProperty("role", "status_warning")
        self._staleness_banner.setVisible(False)
        self.content_layout.addWidget(self._staleness_banner)

        self._preview = PreviewPane(self.UNAVAILABLE_MESSAGE)
        self.content_layout.addWidget(self._preview)

    def _build_controls(self):
        """
        Override to return a 'FigureControls' subclass instance.

        Default: no controls.
        """
        return None

    # -- Lifecycle ------------------------------------------------------

    def _sync_format(self):
        """Show the format last chosen on any figure page."""
        self._format.blockSignals(True)
        self._format.setCurrentIndex(self._format.findData(export_format()))
        self._format.blockSignals(False)

    def on_activated(self):
        """Called by the workspace when this page becomes the visible one."""
        self._sync_format()
        if not self.dependencies_met():
            self._staleness_banner.setVisible(False)
            self._preview.set_message(self.unavailable_reason())
            self._export_btn.setEnabled(False)
            return
        self._update_staleness()
        self._export_btn.setEnabled(True)
        version = self.workspace.data_version()
        if (self._cached_pixmap is not None
                and version == self._cached_data_version):
            self._preview.set_pixmap(self._cached_pixmap)
            return
        self._render()

    def refresh_theme(self):
        """Theme changed -- drop the cached pixmap and re-render if visible."""
        self._cached_pixmap = None
        if self.isVisible() and self.dependencies_met():
            self._render()

    def invalidate(self):
        """Drop the cached pixmap (call when underlying data changes)."""
        self._cached_pixmap = None
        self._cached_data_version = -1

    # -- Rendering ------------------------------------------------------

    def _update_staleness(self):
        """Show/hide the 'results out of date' banner for DE-driven pages."""
        note = None
        de = self._de() if self.CHECKS_DE_STALENESS else None
        if de is not None:
            from kosmic.gui.figure_export.shared.staleness import (
                de_results_stale_note, saved_results_stale_note,
            )
            note = (de_results_stale_note(de)
                    or saved_results_stale_note(de.saved_path(self.STALENESS_ATTR),
                                                de.h5ad_path))
        self._staleness_banner.setText(note or "")
        self._staleness_banner.setVisible(bool(note))

    def _invalidate_and_render(self):
        self._cached_pixmap = None
        self._render()

    #: The page's Min |log2FC| box starts from the DE run's recorded rule
    #: (ADR-015), each time a different run is shown; a value set here
    #: stays until then.
    GATE_FROM_RUN = False

    def _sync_gate_from_run(self):
        gate = getattr(self._controls, 'lfc_gate', None)
        if not self.GATE_FROM_RUN or gate is None:
            return
        de = self._de()
        rule = getattr(de, 'significance', None) if de is not None else None
        key = (getattr(de, 'run_label', None), rule)
        if rule is None or key == getattr(self, '_gate_key', None):
            return
        self._gate_key = key
        if not hasattr(self, '_gate_tooltip'):
            self._gate_tooltip = gate.toolTip()
        gate.blockSignals(True)
        gate.setValue(rule[1])
        gate.blockSignals(False)
        note = ("\n\nStarted from the run's value"
                + (", assumed: the run did not record one." if rule[2] else "."))
        gate.setToolTip(self._gate_tooltip + note)

    def _render(self):
        self._sync_gate_from_run()
        func = self._make_render_func()
        if func is None:
            self._preview.set_message(self.UNAVAILABLE_MESSAGE)
            self._export_btn.setEnabled(False)
            return

        if self._render_worker is not None and self._render_worker.isRunning():
            self._render_worker.requestInterruption()
            self._render_worker.wait(50)

        self._status_lbl.setText("Rendering...")
        # No Qt parent: a child of the page is destroyed with it, and a
        # page discarded mid-render (a closed window, the end of a test)
        # took the running thread with it and aborted the process. The
        # registry keeps the worker until it has finished instead.
        self._render_worker = RenderWorker(func)
        _track(self._render_worker)
        run_worker(
            self._render_worker,
            on_finished=self._on_render_finished,
            on_failed=self._on_render_failed,
        )

    def _on_render_finished(self, png_bytes: bytes):
        self._render_worker = None
        if not png_bytes:
            self._preview.set_message("Nothing to render.")
            self._status_lbl.setText("Nothing to render.")
            return
        from PyQt6.QtGui import QImage
        img = QImage()
        img.loadFromData(png_bytes)
        pm = QPixmap.fromImage(img)
        self._cached_pixmap = pm
        self._cached_data_version = self.workspace.data_version()
        self._preview.set_pixmap(pm)
        self._status_lbl.setText("Ready.")
        figsize = getattr(getattr(self, '_controls', None), 'figsize', None)
        if figsize is not None:
            figsize.show_auto_size(getattr(png_bytes, 'size_inches', None))

    def _on_render_failed(self, message: str):
        self._render_worker = None
        first_line = message.splitlines()[0] if message else "Render failed."
        self._preview.set_message(f"Render failed: {first_line}")
        self._status_lbl.setText(f"Render failed: {first_line}")
        log = getattr(self.workspace, 'log_message', None)
        if log is not None:
            log.emit(f"Figure render failed:\n{message}")

    # -- Export ---------------------------------------------------------

    def _default_export_dir(self) -> Optional[Path]:
        """
        Override to provide a default export folder for this page.

        Returns None to fall back to a folder picker.
        """
        return None

    def _default_export_basename(self) -> str:
        return self.TITLE.lower().replace(' ', '_').replace('/', '_')

    def _export_current(self):
        func = self._make_render_func()
        if func is None:
            self._status_lbl.setText("Nothing to export.")
            return

        # The dialog opens on the format chosen beside the Export button. The
        # suggested name has no extension, so a type changed in the dialog
        # still sets the format (a suggested '.png' stayed when PDF was picked).
        default_dir = self._default_export_dir()
        if default_dir:
            default_dir.mkdir(parents=True, exist_ok=True)
            default_path = str(default_dir / self._default_export_basename())
        else:
            default_path = self._default_export_basename()

        filters = {ext: f"{label} (*.{ext})" for label, ext in EXPORT_FORMATS}
        path, chosen = QFileDialog.getSaveFileName(
            self, f"Export {self.TITLE}", default_path,
            ";;".join(filters.values()), filters[self._format.currentData()],
        )
        if not path:
            return
        if Path(path).suffix.lower().lstrip('.') not in filters:
            ext = next((e for e, f in filters.items() if f == chosen), self._format.currentData())
            path += '.' + ext
            # The dialog checked the name without this extension, so it could
            # not warn that the file already exists.
            if Path(path).exists() and not dialogs.confirm(
                    self, "Replace file?", f"{Path(path).name} already exists. Replace it?"):
                return

        # The export draws on this thread; on a large dataset (scoring every
        # cell, say) that takes many seconds, so show that it is working.
        from PyQt6.QtCore import Qt
        from PyQt6.QtWidgets import QApplication
        self._status_lbl.setText("Exporting...")
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        QApplication.processEvents()
        try:
            with MPL_LOCK:
                fig = func()
                if fig is None:
                    self._status_lbl.setText("Render returned no figure; export aborted.")
                    return
                saved = save_figure(fig, path, dpi=get_export_dpi())
            extra = self._export_companions(saved)
            msg = f"Exported to {saved}"
            if extra:
                msg += " (+ " + ", ".join(p.name for p in extra) + ")"
            self._status_lbl.setText(msg)
            self.log_message.emit(f"Figure exported: {saved}")
        except Exception as e:
            self._status_lbl.setText(f"Export failed: {e}")
        finally:
            QApplication.restoreOverrideCursor()

    # -- Hooks ----------------------------------------------------------

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """Override to write files next to the exported figure, such as a
        text file of the numbers behind it (ADR-010). Returns the paths
        written. Default: none."""
        return []

    def dependencies_met(self) -> bool:
        """Override: return True iff the workspace state can drive a render."""
        return False

    def unavailable_reason(self) -> str:
        """Why the figure is not available, for its tooltip and preview: a
        study folder that cannot be found, the scRNA dataset being read or
        unreadable, else 'UNAVAILABLE_MESSAGE' (the step to run)."""
        src = self._study_source()
        if src is not None and self.study_section in ('scrna', 'de'):
            study = src.study()
            if study is not None and not study.is_dir():
                return f"The study folder {study} cannot be found."
            if self.study_section == 'scrna':
                status = src.scrna_status()
                if status:
                    return status
        return self.UNAVAILABLE_MESSAGE

    def _make_render_func(self) -> Optional[Callable]:
        """Override: return a closure that renders a Figure, or None."""
        return None

    # -- The study's data (ADR-014) ---------------------------------------

    def _study_source(self):
        return getattr(self.workspace, 'source', None)

    def _study_dir(self) -> Optional[Path]:
        """The folder of the study the scRNA and DE figures show."""
        src = self._study_source()
        return src.study() if src is not None else None

    def _adata(self):
        """The study's scRNA dataset (obs, var, uns, embeddings), or None
        while it is not available (see 'StudySource.scrna_adata')."""
        src = self._study_source()
        return src.scrna_adata() if src is not None else None

    def _de(self):
        """The study's DE results under the DE workspace's attribute names
        ('StudySource.de_state'), or None with no study."""
        src = self._study_source()
        if src is None or src.study() is None:
            return None
        return src.de_state()

    def _meta_inputs(self):
        """The Meta figures' inputs (the keys of the Meta-Analysis
        workspace's figure_inputs(), ADR-010): the workspace's run, or a
        saved run read from the project folder (ADR-014)."""
        inputs = getattr(self.workspace, 'meta_inputs', None)
        if inputs is not None:
            return inputs()
        meta = getattr(self.workspace, 'meta_ws', None)
        return meta.figure_inputs() if meta is not None else None

    def _scrna_export_dir(self) -> Optional[Path]:
        study = self._study_dir()
        if study is None:
            return None
        from kosmic.paths import scrna_figures_dir
        return scrna_figures_dir(study)

    def _de_export_dir(self) -> Optional[Path]:
        study = self._study_dir()
        if study is None:
            return None
        from kosmic.paths import de_figures_dir
        return de_figures_dir(study)

    # -- Helpers --------------------------------------------------------

    @staticmethod
    def _font_sizes():
        return get_font_sizes()
