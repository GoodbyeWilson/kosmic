# QC & Preprocessing Tab
# Three tabs: QC Filtering, Doublet Detection, Normalization.
# Each tab has controls on the left and an inline plot on the right.

from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QGridLayout, QFrame, QScrollArea, QStackedWidget,
    QLabel, QPushButton, QButtonGroup,
    QCheckBox,
    QSizePolicy,
)
from PyQt6.QtCore import Qt, pyqtSignal
from pathlib import Path
import numpy as np
import pyqtgraph as pg

from kosmic.gui.shared.theme import get_color, NoScrollComboBox, NoScrollSpinBox, NoScrollDoubleSpinBox
from kosmic.gui.shared.widgets import (
    BaseWorker, CaptionLabel, PrimaryButton, SecondaryLabel, SecondaryButton,
    SidebarPage, StatusLabel, StepBar,
)
from kosmic.gui.shared import tokens as T
from kosmic.gui.shared import borderless, dialogs, run_worker
from kosmic.reference.contamination import builtin_panels
from kosmic.scrna.load.h5ad_meta import save_h5ad


# ---------------------------------------------------------------------------
# Interactive QC Histogram Widget
# ---------------------------------------------------------------------------

# Metric definitions: key -> (obs column, display name, has_min_line, has_max_line)
_METRICS = [
    ("n_genes_by_counts", "Genes / cell", True, True),
    ("total_counts", "Total counts", True, True),
    ("pct_counts_mt", "MT %", False, True),
]


class _QCHistogramWidget(QWidget):
    """
    Interactive pyqtgraph histogram with draggable threshold lines.

    Shows one metric at a time, selectable via toggle buttons.
    Emits threshold_changed(metric_key, "min"/"max", value) when a line is dragged.
    """

    threshold_changed = pyqtSignal(str, str, float)  # metric, "min"/"max", value
    preview_changed = pyqtSignal(int, int, str)       # cells kept, in all, by threshold

    def __init__(self, parent=None):
        super().__init__(parent)
        self._obs_df = None
        self._current_metric = 0  # index into _METRICS
        self._lines: dict[str, pg.InfiniteLine] = {}  # "min"/"max" -> line
        self._thresholds: dict[str, dict[str, float]] = {}  # metric -> {"min": v, "max": v}
        self._syncing = False  # guard against signal loops
        self._movable = True  # lines draggable in Fixed mode, static in MAD mode


        layout = borderless(QVBoxLayout, self)

        # --- Plot container (plot + overlaid buttons) ---
        plot_container = QWidget()
        plot_container_layout = borderless(QVBoxLayout, plot_container)

        from kosmic.gui.shared.plots import InteractivePlot
        self._plot = InteractivePlot(
            title='QC Metrics',
            left_label='Cells',
            unavailable_message='Run QC to see per-metric histograms.',
        )
        # X-axis interactive: scroll-wheel zoom + drag pan. Y stays
        # fixed (auto from histogram). Right-click exposes pyqtgraph's
        # axis-range / "View All" menu for explicit limit edits.
        self._plot.setMouseEnabled(x=True, y=False)
        self._plot.setMenuEnabled(True)
        self._plot.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        plot_container_layout.addWidget(self._plot, 1)

        # Metric selector buttons — overlaid top-right on the plot
        self._btn_bar = QWidget(self._plot)
        btn_row = QHBoxLayout(self._btn_bar)
        btn_row.setContentsMargins(0, 0, 0, 0)
        btn_row.setSpacing(2)
        self._btn_group = QButtonGroup(self)
        self._btn_group.setExclusive(True)
        self._metric_btns: list[QPushButton] = []
        for i, (_, label, _, _) in enumerate(_METRICS):
            btn = QPushButton(label)
            btn.setCheckable(True)
            btn.setChecked(i == 0)
            btn.setFixedHeight(22)
            btn.setProperty("role", "metric_toggle")
            self._btn_group.addButton(btn, i)
            btn_row.addWidget(btn)
            self._metric_btns.append(btn)
        # Log scale toggle
        self._log_btn = QPushButton("Log")
        self._log_btn.setCheckable(True)
        self._log_btn.setChecked(False)
        self._log_btn.setFixedHeight(22)
        self._log_btn.setProperty("role", "metric_toggle")
        self._log_btn.toggled.connect(self._on_log_toggled)
        btn_row.addWidget(self._log_btn)

        self._btn_bar.adjustSize()
        self._btn_group.idClicked.connect(self._on_metric_switched)

        layout.addWidget(plot_container, 1)

        # --- Info label ---
        self._info_label = SecondaryLabel("Load data to see QC histograms")
        self._info_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._info_label.setContentsMargins(4, 2, 4, 2)
        layout.addWidget(self._info_label)

        # Empty-state overlay is provided by InteractivePlot; no
        # hand-rolled placeholder needed here.
        self._plot.getPlotItem().hideButtons()
        self._btn_bar.hide()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._reposition_buttons()

    def _reposition_buttons(self):
        """Keep button bar pinned to top-right of the plot widget."""
        if hasattr(self, '_btn_bar'):
            self._btn_bar.adjustSize()
            plot_rect = self._plot.rect()
            self._btn_bar.move(
                plot_rect.width() - self._btn_bar.width() - 8,
                4,
            )

    def showEvent(self, event):
        super().showEvent(event)
        # Position buttons on first show
        self._reposition_buttons()

    # -- public API --

    def set_data(self, obs_df, n_excluded: int = 0):
        """Set observation DataFrame (adata.obs) and redraw current metric.

        ``n_excluded`` is how many cells of the dataset are not in
        ``obs_df`` because their role is 'exclude'; the info line says so,
        because the pass count would otherwise look like the whole
        dataset had shrunk.
        """
        self._obs_df = obs_df
        self._n_excluded = int(n_excluded)
        # InteractivePlot's empty-state overlay is hidden in '_draw()'
        # once a metric is rendered.
        self._btn_bar.show()
        self._draw()

    def set_threshold(self, metric: str, bound: str, value: float):
        """Programmatically move a threshold line (called from spinbox changes).

        A value of 0 means the bound is off -- the filter skips it -- so
        it is removed here too, and its line goes with it. Otherwise the
        pass/removed preview would count every cell as above a cap of 0.
        """
        if self._syncing:
            return
        key, _, _, _ = _METRICS[self._current_metric]
        if value <= 0:
            self._thresholds.get(metric, {}).pop(bound, None)
            if metric == key:
                self._draw()
            else:
                self._update_info()
            return
        had_line = bound in self._lines
        self._thresholds.setdefault(metric, {})[bound] = value
        # If this metric is currently displayed, move the line
        if metric == key and had_line:
            self._syncing = True
            self._lines[bound].setValue(value)
            self._syncing = False
            self._update_info()
        elif metric == key:
            self._draw()

    def set_lines_movable(self, movable: bool):
        """Set whether threshold lines are draggable (Fixed mode) or static (MAD mode)."""
        self._movable = movable
        for line in self._lines.values():
            line.setMovable(movable)

    # -- internals --

    def _on_metric_switched(self, idx: int):
        self._current_metric = idx
        self._draw()

    def _on_log_toggled(self, checked: bool):
        self._draw()

    def _draw(self):
        """Redraw histogram for the current metric."""
        self._plot.clear_plot_items()
        self._lines.clear()

        if self._obs_df is None:
            self._info_label.setText("Load data to see QC histograms")
            self._plot.show_unavailable_message()
            return

        self._plot.hide_unavailable_message()

        key, label, has_min, has_max = _METRICS[self._current_metric]

        if key not in self._obs_df.columns:
            self._info_label.setText(f"Column '{key}' not yet computed")
            return

        values = self._obs_df[key].values.astype(float)
        use_log = self._log_btn.isChecked()
        n_total = len(values)

        # Transform values if log mode
        plot_values = np.log1p(values) if use_log else values

        # Compute histogram bins
        n_bins = min(100, max(30, n_total // 50))
        hist_y, bin_edges = np.histogram(plot_values, bins=n_bins)

        # Draw bars using BarGraphItem
        bin_widths = np.diff(bin_edges)
        bin_centers = bin_edges[:-1] + bin_widths / 2
        bar_item = pg.BarGraphItem(
            x=bin_centers, height=hist_y, width=bin_widths * 0.9,
            brush=pg.mkBrush(get_color('accent_primary') + 'cc'),
            pen=pg.mkPen(get_color('accent_primary'), width=0.5),
        )
        self._plot.addItem(bar_item)
        x_label = f"log1p({label})" if use_log else label
        self._plot.setLabel('bottom', x_label)

        # Add threshold lines (only when a threshold value has been set)
        # Transform threshold positions to match the axis scale
        thresholds = self._thresholds.get(key, {})
        if has_min and 'min' in thresholds:
            pos = np.log1p(thresholds['min']) if use_log else thresholds['min']
            line = pg.InfiniteLine(
                pos=pos, angle=90, movable=(self._movable and not use_log),
                pen=pg.mkPen('#e74c3c', style=Qt.PenStyle.DashLine, width=2),
                hoverPen=pg.mkPen('#ff6b6b', width=3),
                label='min', labelOpts={'position': 0.95, 'color': '#e74c3c'},
            )
            if not use_log:
                line.sigPositionChanged.connect(lambda ln: self._on_line_dragged('min', ln))
            self._plot.addItem(line)
            self._lines['min'] = line

        if has_max and 'max' in thresholds:
            pos = np.log1p(thresholds['max']) if use_log else thresholds['max']
            line = pg.InfiniteLine(
                pos=pos, angle=90, movable=(self._movable and not use_log),
                pen=pg.mkPen('#e74c3c', style=Qt.PenStyle.DashLine, width=2),
                hoverPen=pg.mkPen('#ff6b6b', width=3),
                label='max', labelOpts={'position': 0.95, 'color': '#e74c3c'},
            )
            if not use_log:
                line.sigPositionChanged.connect(lambda ln: self._on_line_dragged('max', ln))
            self._plot.addItem(line)
            self._lines['max'] = line

        # Fix axes: Y starts at 0, X starts at 0.
        self._plot.setYRange(0, hist_y.max() * 1.1, padding=0)
        x_min = max(0, bin_edges[0] - bin_widths[0])
        x_max = bin_edges[-1] + bin_widths[-1]

        # Widen to include the threshold lines. Ranging on the histogram
        # alone puts a marker off-screen whenever it sits outside the data
        # -- which is the normal case for an untouched upper bound, and
        # exactly when you need to see where it is.
        marker_positions = [
            np.log1p(v) if use_log else v
            for bound, v in thresholds.items()
            if (bound == 'min' and has_min) or (bound == 'max' and has_max)
        ]
        if marker_positions:
            span = max(x_max - x_min, 1.0)
            x_min = min(x_min, min(marker_positions) - span * 0.02)
            x_max = max(x_max, max(marker_positions) + span * 0.02)
            x_min = max(0, x_min)

        self._plot.setXRange(x_min, x_max, padding=0)

        self._update_info()

    def _on_line_dragged(self, bound: str, line: pg.InfiniteLine):
        """Handle a threshold line being dragged by the user."""
        if self._syncing:
            return
        key = _METRICS[self._current_metric][0]
        value = float(line.value())
        self._thresholds.setdefault(key, {})[bound] = value
        self._syncing = True
        self.threshold_changed.emit(key, bound, value)
        self._syncing = False
        self._update_info()

    def _update_info(self):
        """Update the info label with cell pass/fail counts based on all thresholds."""
        if self._obs_df is None:
            return

        n_total = len(self._obs_df)
        combined_mask = np.ones(n_total, dtype=bool)
        per_metric = []

        # Compute per-metric and combined removal
        for key, label, has_min, has_max in _METRICS:
            if key not in self._obs_df.columns:
                continue
            vals = self._obs_df[key].values.astype(float)
            th = self._thresholds.get(key, {})
            metric_mask = np.ones(n_total, dtype=bool)
            if has_min and 'min' in th:
                metric_mask &= vals >= th['min']
            if has_max and 'max' in th:
                metric_mask &= vals <= th['max']
            combined_mask &= metric_mask
            n_fail = int((~metric_mask).sum())
            if n_fail > 0:
                per_metric.append(f"{label}: -{n_fail:,}")

        n_pass = int(combined_mask.sum())
        n_removed = n_total - n_pass
        pct = (n_removed / n_total * 100) if n_total > 0 else 0

        parts = [f"{n_pass:,} / {n_total:,} pass ({n_removed:,} removed, {pct:.1f}%)"]
        if per_metric:
            parts.append("  |  ".join(per_metric))
        n_excl = getattr(self, '_n_excluded', 0)
        if n_excl:
            parts.append(f"{n_excl:,} excluded cells not shown; the same "
                         "thresholds apply to them")
        self._info_label.setText("    ".join(parts))
        self.preview_changed.emit(n_pass, n_total, " · ".join(per_metric))


class _DoubletScoreHistogram(QWidget):
    """Each cell's doublet score as a histogram, drawn like the Filter
    histogram, with the cut when there is one (a per-sample run has one
    cut per sample, so none is drawn)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = borderless(QVBoxLayout, self)
        from kosmic.gui.shared.plots import InteractivePlot
        self._plot = InteractivePlot(
            title='Doublet scores', left_label='Cells',
            unavailable_message="Find doublets to see each cell's doublet score.")
        self._plot.setMouseEnabled(x=True, y=False)
        self._plot.getPlotItem().hideButtons()
        # Scores are 0-1: no 'x0.001' rescaling of the axis.
        self._plot.getPlotItem().getAxis('bottom').enableAutoSIPrefix(False)
        layout.addWidget(self._plot, 1)

    def set_scores(self, scores, threshold=None) -> None:
        self._plot.clear_plot_items()
        scores = np.asarray(scores, dtype=float)
        scores = scores[np.isfinite(scores)]
        if not scores.size:
            self._plot.show_unavailable_message()
            return
        self._plot.hide_unavailable_message()
        hist_y, edges = np.histogram(scores, bins=50)
        widths = np.diff(edges)
        self._plot.addItem(pg.BarGraphItem(
            x=edges[:-1] + widths / 2, height=hist_y, width=widths * 0.9,
            brush=pg.mkBrush(get_color('accent_primary') + 'cc'),
            pen=pg.mkPen(get_color('accent_primary'), width=0.5)))
        self._plot.setLabel('bottom', 'Doublet score')
        if threshold is not None:
            self._plot.addItem(pg.InfiniteLine(
                pos=float(threshold), angle=90, movable=False,
                pen=pg.mkPen('#e74c3c', style=Qt.PenStyle.DashLine, width=2),
                label='cut', labelOpts={'position': 0.95, 'color': '#e74c3c'}))
        self._plot.setYRange(0, hist_y.max() * 1.1, padding=0)

    def clear(self) -> None:
        self._plot.clear_plot_items()
        self._plot.show_unavailable_message()


# ---------------------------------------------------------------------------
# Worker threads
# ---------------------------------------------------------------------------

class QCFilterWorker(BaseWorker):
    """
    Worker for running 'run_qc_pipeline' + writing the result.

    Emits 'finished_ok' with '(adata, stats)'.
    """

    def __init__(self, adata, params: dict, output_path: str):
        super().__init__()
        self.adata = adata
        self.params = params
        self.output_path = output_path

    def _run(self):
        from kosmic.scrna.qc.filter import run_qc_pipeline

        self.progress.emit("Applying QC filters...")
        adata, stats = run_qc_pipeline(self.adata, self.params)

        self.progress.emit(f"Saving to {Path(self.output_path).name}...")
        save_h5ad(adata, self.output_path)
        return (adata, stats)


class NormalizeWorker(BaseWorker):
    """
    Worker for normalizing data.

    Emits 'finished_ok' with the normalized adata.
    """

    def __init__(self, adata, target_sum: int, log_transform: bool, output_path: str):
        super().__init__()
        self.adata = adata
        self.target_sum = target_sum
        self.log_transform = log_transform
        self.output_path = output_path

    def _run(self):
        from kosmic.scrna.qc.normalize import normalize_adata

        self.progress.emit(
            f"Normalizing to {self.target_sum:,} counts per cell...")
        self.adata = normalize_adata(
            self.adata,
            target_sum=self.target_sum,
            log_transform=self.log_transform,
        )

        self.progress.emit("Saving...")
        save_h5ad(self.adata, self.output_path)
        return self.adata


class ScrubletWorker(BaseWorker):
    """
    Worker for running Scrublet doublet detection.

    Emits 'finished_ok' with a tuple '(adata, message, results_dict)'.
    """

    def __init__(self, adata, expected_doublet_rate: float, min_counts: int, output_path: str,
                 sample_col=None, force_expected_rate=False):
        super().__init__()
        self.adata = adata
        self.expected_doublet_rate = expected_doublet_rate
        self.min_counts = min_counts
        self.output_path = output_path
        self.sample_col = sample_col
        self.force_expected_rate = force_expected_rate

    def _run(self):
        from kosmic.scrna.qc.scrublet import run_scrublet

        self.progress.emit("Running Scrublet doublet detection...")
        self.progress_pct.emit(10)

        self.adata, results = run_scrublet(
            self.adata,
            sample_col=self.sample_col,
            expected_doublet_rate=self.expected_doublet_rate,
            min_counts=self.min_counts,
            force_expected_rate=self.force_expected_rate,
            progress_callback=self.progress.emit,
        )

        self.progress.emit("Saving results...")
        self.progress_pct.emit(90)
        save_h5ad(self.adata, self.output_path)

        self.progress_pct.emit(100)
        n_doublets = results['n_doublets']
        pct = results['pct_doublets']
        n_total = results['n_total']
        msg = f"Detected {n_doublets:,} doublets ({pct:.1f}%) out of {n_total:,} cells"
        return (self.adata, msg, results)


class FilterDoubletsWorker(BaseWorker):
    """
    Worker for slicing out predicted doublets + saving the result.

    Slicing a (25k cells x 28k genes) sparse AnnData is several seconds
    of memory churn, plus another few seconds for 'write_h5ad'. Both
    must run off the main thread or the UI freezes during click->done.

    Emits 'finished_ok' with '(adata, n_removed)'.
    """

    def __init__(self, adata, output_path: str):
        super().__init__()
        self.adata = adata
        self.output_path = output_path

    def _run(self):
        n_before = self.adata.n_obs
        self.progress.emit(f"Filtering doublets from {n_before:,} cells...")
        self.progress_pct.emit(20)

        adata = self.adata[~self.adata.obs['predicted_doublet'], :].copy()
        n_after = adata.n_obs
        n_removed = n_before - n_after

        self.progress.emit(f"Saving {n_after:,} cells to disk...")
        self.progress_pct.emit(70)
        save_h5ad(adata, self.output_path)
        self.progress_pct.emit(100)

        return (adata, n_removed)


class SoupXWorker(BaseWorker):
    """
    Worker for running SoupX ambient-RNA correction.

    Emits 'finished_ok' with '(adata, message, info_dict)'. Info has
    contamination_fraction, used_filtered_as_raw, auto_estimated.
    """

    def __init__(self, adata, output_path: str, raw_path: str = None,
                 contamination_fraction: float = None,
                 tfidf_min: float = 1.0):
        super().__init__()
        self.adata = adata
        self.output_path = output_path
        self.raw_path = raw_path
        self.contamination_fraction = contamination_fraction
        self.tfidf_min = tfidf_min

    def _run(self):
        try:
            from kosmic.scrna.qc.soupx import run_soupx
        except ImportError as e:
            raise RuntimeError(
                "soupx-python not installed. Install with: pip install soupx-python") from e

        raw_adata = None
        if self.raw_path:
            self.progress.emit(f"Loading raw matrix from {self.raw_path}...")
            self.progress_pct.emit(5)
            try:
                from kosmic.scrna.load.converters import load_10x_folder
                raw_adata = load_10x_folder(self.raw_path)
            except Exception as exc:
                raise RuntimeError(
                    f"Failed to load raw 10x folder {self.raw_path!r}: {exc}") from exc

        self.progress.emit("Running SoupX...")
        self.progress_pct.emit(15)

        def _cb(msg):
            self.progress.emit(msg)

        self.adata, info = run_soupx(
            self.adata,
            raw_adata=raw_adata,
            contamination_fraction=self.contamination_fraction,
            tfidf_min=self.tfidf_min,
            progress_callback=_cb,
        )

        self.progress.emit("Saving...")
        self.progress_pct.emit(90)
        save_h5ad(self.adata, self.output_path)
        self.progress_pct.emit(100)
        return (self.adata, info['message'], info)


class QCMetricsWorker(BaseWorker):
    """
    Worker for computing QC metrics off the main thread.

    Always emits 'finished_ok' with the adata (possibly unmodified if the
    per-gene MT detection failed). Errors are logged via 'progress' rather
    than propagated, because the caller expects an adata in both cases.
    """

    def __init__(self, adata):
        super().__init__()
        self.adata = adata

    def _run(self):
        try:
            import scanpy as sc
            needs_qc = 'n_genes_by_counts' not in self.adata.obs.columns
            needs_mt = 'pct_counts_mt' not in self.adata.obs.columns

            if needs_qc or needs_mt:
                mt_genes = self.adata.var_names.str.lower().str.startswith('mt-')
                if mt_genes.sum() == 0:
                    mt_genes = self.adata.var_names.str.startswith('MT-')
                self.adata.var['mt'] = mt_genes

                if needs_qc:
                    sc.pp.calculate_qc_metrics(self.adata, qc_vars=['mt'], inplace=True)
                else:
                    # n_genes_by_counts already present; just compute pct_counts_mt
                    import numpy as np
                    if mt_genes.sum() > 0:
                        X = self.adata.X
                        total = np.asarray(X.sum(axis=1)).ravel()
                        mt_sum = np.asarray(X[:, mt_genes].sum(axis=1)).ravel()
                        with np.errstate(divide='ignore', invalid='ignore'):
                            pct = np.where(total > 0, mt_sum / total * 100, 0.0)
                        self.adata.obs['pct_counts_mt'] = pct
                    elif self.adata.raw is not None:
                        # MT genes filtered out during HVG selection -- use raw
                        raw_mt = self.adata.raw.var_names.str.startswith('MT-')
                        if raw_mt.sum() == 0:
                            raw_mt = self.adata.raw.var_names.str.lower().str.startswith('mt-')
                        if raw_mt.sum() > 0:
                            import numpy as np
                            X_raw = self.adata.raw.X
                            total = np.asarray(X_raw.sum(axis=1)).ravel()
                            mt_sum = np.asarray(X_raw[:, raw_mt].sum(axis=1)).ravel()
                            with np.errstate(divide='ignore', invalid='ignore'):
                                pct = np.where(total > 0, mt_sum / total * 100, 0.0)
                            self.adata.obs['pct_counts_mt'] = pct
                        else:
                            self.adata.obs['pct_counts_mt'] = 0.0
                    else:
                        self.adata.obs['pct_counts_mt'] = 0.0
        except Exception as e:
            import traceback
            self.progress.emit(
                f"QC worker error: {e}\n{traceback.format_exc()}")
        return self.adata


class QCTab(SidebarPage):
    """
    QC & Preprocessing tab: filtering, doublet detection, normalization.

    Three tabs with controls (left) and inline plots (right).
    """

    help_id = "scrna/qc"

    log_message = pyqtSignal(str)

    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self.project_dir = None
        self.adata = None
        self.h5ad_path = None
        self.normalize_worker = None
        self.scrublet_worker = None
        self._qc_filter_worker = None
        self._qc_plot_worker = None
        self._soupx_worker = None
        self._filter_doublets_worker = None
        self.progress_bar = None  # wired to sidebar by main.py
        # Per-mode threshold memory, so looking at MAD does not discard
        # values typed in Fixed mode (and vice versa).
        self._mode_thresholds: dict[str, dict] = {}
        self._qc_mode: str | None = None

        self._setup_ui()

    def _setup_ui(self):
        # One screen per stage, each built around its own picture with the
        # stage's settings beside it: the histogram for Filter, the score
        # plot for Doublets. A step bar on top switches stage; the stage's
        # action is in the action bar and names what it does. The stages
        # run in the standard order (filter, ambient RNA, doublets,
        # normalise): both optional stages work on raw counts, so they come
        # before normalising. No side panel.
        self.splitter.widget(0).hide()
        lay = self.content_layout

        def _panel(builder):
            page = QWidget()
            pl = QVBoxLayout(page)
            pl.setContentsMargins(T.SPACE_SM, 0, T.SPACE_SM, 0)
            pl.setSpacing(T.SPACE_SM)
            builder(pl)
            pl.addStretch()
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setFrameShape(QFrame.Shape.NoFrame)
            scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            scroll.setFixedWidth(290)
            scroll.setWidget(page)
            return scroll, pl

        def _screen(visual, panel):
            w = QWidget()
            h = QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            h.setSpacing(T.SPACE_MD)
            h.addWidget(visual, 1)
            h.addWidget(panel)
            return w

        def _words(text):
            w = QWidget()
            v = QVBoxLayout(w)
            v.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
            label = CaptionLabel(text)
            label.setWordWrap(True)
            v.addWidget(label)
            v.addStretch()
            return w

        #: Optional stages skipped, per working file (this session only).
        self._skipped: dict[str, set] = {}
        stages = (('filter', 'filter-funnel', "Filter cells", False),
                  ('soupx', 'flask-conical', "Ambient RNA", True),
                  ('doublets', 'cells', "Doublets", True),
                  ('normalise', 'bar-chart-2', "Normalise", False))
        self._stage_order = tuple(key for key, *_ in stages)

        top = QHBoxLayout()
        self._step_bar = StepBar()
        for key, icon, label, optional in stages:
            self._step_bar.add_step(key, icon, label, optional=optional)
        self._step_bar.step_chosen.connect(self._show_stage)
        top.addWidget(self._step_bar)
        top.addStretch(1)
        self.status_label = SecondaryLabel("No data loaded — go to Load Data first")
        top.addWidget(self.status_label)
        lay.addLayout(top)

        self._data_note = QLabel("")
        self._data_note.setProperty("role", "info_note")
        self._data_note.setWordWrap(True)
        self._data_note.hide()

        self._stage_stack = QStackedWidget()
        lay.addWidget(self._stage_stack, 1)
        self._stage_index: dict[str, int] = {}

        # Filter: the histogram, the thresholds beside it, and what they
        # would remove.
        panel, pl = _panel(self._setup_qc_panel)
        self._filter_preview = QLabel("")
        self._filter_preview.setProperty("role", "preview_count")
        self._filter_preview.setWordWrap(True)
        pl.insertWidget(pl.count() - 1, self._filter_preview)
        self._qc_histogram.preview_changed.connect(self._on_filter_preview)
        self._qc_histogram._info_label.hide()      # the count is in the panel
        # What the data already is, above the histogram it is about.
        filter_visual = QWidget()
        fv = QVBoxLayout(filter_visual)
        fv.setContentsMargins(0, 0, 0, 0)
        fv.setSpacing(T.SPACE_SM)
        fv.addWidget(self._data_note)
        fv.addWidget(self._qc_histogram, 1)
        self._stage_index['filter'] = self._stage_stack.addWidget(
            _screen(filter_visual, panel))

        # Ambient RNA: settings, for now.
        panel, _pl = _panel(self._setup_soupx_panel)
        self._stage_index['soupx'] = self._stage_stack.addWidget(_screen(_words(
            "SoupX subtracts the background RNA that leaks into every droplet "
            "from the surrounding solution. It corrects the raw counts, so it "
            "runs before Normalise. Optional."), panel))

        # Doublets: each cell's doublet score, the settings beside it.
        self._doublet_hist = _DoubletScoreHistogram()
        panel, _pl = _panel(self._setup_doublet_panel)
        self._stage_index['doublets'] = self._stage_stack.addWidget(
            _screen(self._doublet_hist, panel))

        # Normalise: settings, for now.
        panel, _pl = _panel(self._setup_norm_panel)
        self._stage_index['normalise'] = self._stage_stack.addWidget(_screen(_words(
            "Rescales every cell's counts to the same total and log-transforms "
            "them, so cells sequenced to different depths can be compared. "
            "The raw counts are kept."), panel))

        # The stage's actions, in the action bar; only the shown stage's.
        bar = self.action_bar
        self._filter_go = PrimaryButton("Apply filters")
        self._filter_go.clicked.connect(self._apply_qc_filters)
        self._soupx_go = PrimaryButton("Run SoupX")
        self._soupx_go.clicked.connect(self._run_soupx)
        self._soupx_skip = SecondaryButton("Skip")
        self._soupx_skip.clicked.connect(lambda: self._skip_stage('soupx'))
        self._doublet_go = PrimaryButton("Find doublets")
        self._doublet_go.clicked.connect(self._run_doublet_stage)
        self._doublet_rescore = SecondaryButton("Score again")
        self._doublet_rescore.clicked.connect(self._run_scrublet)
        self._doublet_skip = SecondaryButton("Skip")
        self._doublet_skip.clicked.connect(lambda: self._skip_stage('doublets'))
        self._norm_go = PrimaryButton("Normalise")
        self._norm_go.clicked.connect(self._normalize_data)
        self._stage_actions = {
            'filter': [self._filter_go],
            'soupx': [self._soupx_skip, self._soupx_go],
            'doublets': [self._doublet_skip, self._doublet_rescore, self._doublet_go],
            'normalise': [self._norm_go],
        }
        self._action_wanted: dict[QPushButton, bool] = {}
        for buttons in self._stage_actions.values():
            for btn in buttons:
                (bar.add_primary if isinstance(btn, PrimaryButton) else bar.add_secondary)(btn)
                self._action_wanted[btn] = True
                btn.hide()
        # The panels' own run buttons: the action bar has them now.
        for btn in (self.apply_qc_btn, self.run_soupx_btn, self.run_scrublet_btn,
                    self.filter_doublets_btn, self.normalize_btn):
            btn.hide()

        self._progress_for: str | None = None
        self._finished_before: set = set()
        self._current_stage = 'filter'
        self._show_stage('filter')

    def _show_stage(self, key: str) -> None:
        """Show a stage's screen and its actions."""
        self._current_stage = key
        self._step_bar.set_current(key)
        self._stage_stack.setCurrentIndex(self._stage_index[key])
        if key == 'doublets':
            self._draw_saved_doublet_scores()
        for stage, buttons in self._stage_actions.items():
            for btn in buttons:
                btn.setVisible(stage == key and self._action_wanted[btn])

    def _draw_saved_doublet_scores(self) -> None:
        """Doublet scores already in the data (an earlier run) are drawn
        when the stage is shown, once per dataset."""
        if self.adata is None or 'doublet_score' not in self.adata.obs.columns:
            return
        if getattr(self, '_scores_drawn_for', None) == id(self.adata):
            return
        self._scores_drawn_for = id(self.adata)
        self._generate_scrublet_plot(
            self.adata.obs['doublet_score'].to_numpy(dtype=float), None)

    def _on_filter_preview(self, n_pass: int, n_total: int, by_threshold: str = "") -> None:
        """What the thresholds would do, under them and on the action."""
        removed = n_total - n_pass
        pct = removed / n_total * 100 if n_total else 0.0
        detail = f"<br>{by_threshold.replace(': -', ': ')}" if by_threshold else ""
        self._filter_preview.setText(
            f"<b>{removed:,}</b> cells would be removed ({pct:.1f}%){detail}"
            f"<br><b>{n_pass:,}</b> kept")
        self._filter_go.setText(f"Remove {removed:,} cells" if removed
                                else "Apply filters (removes none)")

    # ------------------------------------------------------------------
    def _get_save_path(self) -> Path:
        """Return the current h5ad path — all saves overwrite the same file."""
        return self.h5ad_path

    # Panel builders
    # ------------------------------------------------------------------

    def _setup_qc_panel(self, parent_layout):
        """QC Filtering controls."""
        left_layout = parent_layout

        self.qc_status = StatusLabel("")
        self.qc_status.setWordWrap(True)
        left_layout.addWidget(self.qc_status)

        grid = QGridLayout()
        grid.setSpacing(4)

        # Row 0: QC Mode selector
        grid.addWidget(QLabel("Mode"), 0, 0)
        self.qc_mode_combo = NoScrollComboBox()
        self.qc_mode_combo.addItems(["Fixed Thresholds", "MAD-based"])
        self.qc_mode_combo.setToolTip(
            "Fixed: type the thresholds yourself.\n"
            "MAD-based: pre-fills the threshold boxes adaptively (a number\n"
            "of median absolute deviations from the median); you can still\n"
            "adjust any value before applying.")
        self.qc_mode_combo.currentTextChanged.connect(self._toggle_qc_mode)
        # The combo does not emit for the item it starts on, so without
        # this the first switch away from Fixed has no 'previous' mode to
        # stash and the typed thresholds are lost.
        self._qc_mode = self.qc_mode_combo.currentText()
        grid.addWidget(self.qc_mode_combo, 0, 1)

        # Row 1: MAD multiplier (only enabled in MAD mode)
        self.qc_mad_label = QLabel("MAD")
        grid.addWidget(self.qc_mad_label, 1, 0)
        self.qc_mad_spin = NoScrollDoubleSpinBox()
        self.qc_mad_spin.setRange(1.0, 10.0)
        self.qc_mad_spin.setValue(5.0)
        self.qc_mad_spin.setSingleStep(0.5)
        self.qc_mad_spin.setToolTip("Number of MADs from median (log1p space). Lower = stricter. 5 is standard, 3 is aggressive.")
        self.qc_mad_spin.setEnabled(False)
        grid.addWidget(self.qc_mad_spin, 1, 1)

        # Row 2: Min genes/cell
        grid.addWidget(QLabel("Min genes"), 2, 0)
        self.qc_min_genes_spin = NoScrollSpinBox()
        self.qc_min_genes_spin.setRange(0, 50000)
        self.qc_min_genes_spin.setValue(200)
        self.qc_min_genes_spin.setToolTip("Filter cells with fewer than this many genes")
        grid.addWidget(self.qc_min_genes_spin, 2, 1)

        # Row 3: Max genes/cell
        grid.addWidget(QLabel("Max genes"), 3, 0)
        self.qc_max_genes_spin = NoScrollSpinBox()
        self.qc_max_genes_spin.setRange(0, 50000)
        self.qc_max_genes_spin.setValue(6000)
        self.qc_max_genes_spin.setSpecialValueText("off")
        self.qc_max_genes_spin.setToolTip(
            "Filter cells with more than this many genes (0 = no filter). "
            "In tissues where one cell type carries far more transcripts "
            "than the others -- cardiomyocytes in heart -- a cap removes "
            "that type, not doublets; use Scrublet for doublets.")
        grid.addWidget(self.qc_max_genes_spin, 3, 1)

        # Row 4: Min counts/cell
        grid.addWidget(QLabel("Min counts"), 4, 0)
        self.qc_min_counts_spin = NoScrollSpinBox()
        self.qc_min_counts_spin.setRange(0, 500000)
        self.qc_min_counts_spin.setValue(0)
        self.qc_min_counts_spin.setSpecialValueText("off")
        self.qc_min_counts_spin.setToolTip("Filter cells with fewer than this many total counts (0 = no filter)")
        grid.addWidget(self.qc_min_counts_spin, 4, 1)

        # Row 5: Max counts/cell
        grid.addWidget(QLabel("Max counts"), 5, 0)
        self.qc_max_counts_spin = NoScrollSpinBox()
        self.qc_max_counts_spin.setRange(0, 500000)
        self.qc_max_counts_spin.setValue(0)
        self.qc_max_counts_spin.setSpecialValueText("off")
        self.qc_max_counts_spin.setToolTip("Filter cells with more than this many total counts (0 = no filter)")
        grid.addWidget(self.qc_max_counts_spin, 5, 1)

        # Row 6: Max MT %
        grid.addWidget(QLabel("Max MT %"), 6, 0)
        self.qc_max_mt_spin = NoScrollSpinBox()
        self.qc_max_mt_spin.setRange(1, 100)
        self.qc_max_mt_spin.setValue(20)
        self.qc_max_mt_spin.setToolTip("Filter cells with more than this percentage of mitochondrial genes")
        grid.addWidget(self.qc_max_mt_spin, 6, 1)

        # Row 7: Min cells per gene. Off by default: a gene seen in a
        # handful of cells is a measured near-zero, never an HVG, and the
        # DE gene filter sets it aside per run; dropping it here gives
        # each study its own gene list (Reichart-LV lost 3,126 genes to
        # the old default of 3), which shrinks the shared-gene set the
        # atlas and the meta-analysis are built on.
        grid.addWidget(QLabel("Min cells / gene"), 7, 0)
        self.qc_min_cells_gene_spin = NoScrollSpinBox()
        self.qc_min_cells_gene_spin.setRange(0, 1000)
        self.qc_min_cells_gene_spin.setValue(0)
        self.qc_min_cells_gene_spin.setSpecialValueText("off")
        self.qc_min_cells_gene_spin.setToolTip(
            "Drop genes detected in fewer than this many cells (0 = keep "
            "every gene). Removing them changes the study's gene list, "
            "so it is off by default; the count of genes kept is reported "
            "either way.")
        grid.addWidget(self.qc_min_cells_gene_spin, 7, 1)

        # Row 8: Ambient-contamination panel (optional). Scores a
        # dominant-cell-type gene panel into obs['pct_counts_<key>']
        # (percent.mito-style) on the pre-filter counts, for the DE
        # spillover diagnostic. Does NOT filter cells.
        grid.addWidget(QLabel("Contam. panel"), 8, 0)
        self.qc_contam_combo = NoScrollComboBox()
        self.qc_contam_combo.addItem("None", None)
        self._contam_panels = builtin_panels()
        for key, spec in self._contam_panels.items():
            self.qc_contam_combo.addItem(spec.get("display_name", key), key)
        self.qc_contam_combo.setToolTip(
            "Score a dominant-cell-type ambient-contamination panel per cell "
            "into pct_counts_<panel>, stored in obs so it survives subsetting "
            "and feeds the spillover diagnostic in DE. 'None' disables it.")
        grid.addWidget(self.qc_contam_combo, 8, 1)

        # Re-preview MAD thresholds when multiplier changes
        self.qc_mad_spin.valueChanged.connect(self._on_mad_spin_changed)

        left_layout.addLayout(grid)

        self.apply_qc_btn = QPushButton("Apply QC Filters")
        self.apply_qc_btn.clicked.connect(self._apply_qc_filters)
        self.apply_qc_btn.setEnabled(False)
        left_layout.addWidget(self.apply_qc_btn)

        # Histogram is created here but added to the right panel in _setup_ui
        self._qc_histogram = _QCHistogramWidget()
        self._qc_histogram.setMinimumHeight(220)

        # Connect threshold lines -> spinboxes
        self._qc_histogram.threshold_changed.connect(self._on_histogram_threshold_changed)

        # Connect spinboxes -> threshold lines
        self.qc_min_genes_spin.valueChanged.connect(
            lambda v: self._qc_histogram.set_threshold("n_genes_by_counts", "min", float(v)))
        self.qc_max_genes_spin.valueChanged.connect(
            lambda v: self._qc_histogram.set_threshold("n_genes_by_counts", "max", float(v)))
        self.qc_min_counts_spin.valueChanged.connect(
            lambda v: self._qc_histogram.set_threshold("total_counts", "min", float(v)))
        self.qc_max_counts_spin.valueChanged.connect(
            lambda v: self._qc_histogram.set_threshold("total_counts", "max", float(v)))
        self.qc_max_mt_spin.valueChanged.connect(
            lambda v: self._qc_histogram.set_threshold("pct_counts_mt", "max", float(v)))

    def _setup_doublet_panel(self, parent_layout):
        """Doublet Detection controls."""
        left_layout = parent_layout

        self.doublet_status = StatusLabel("")
        self.doublet_status.setWordWrap(True)
        left_layout.addWidget(self.doublet_status)

        grid = QGridLayout()
        grid.setSpacing(4)
        grid.addWidget(QLabel("Rate"), 0, 0)
        self.doublet_rate_spin = NoScrollSpinBox()
        self.doublet_rate_spin.setRange(1, 20)
        self.doublet_rate_spin.setValue(6)
        self.doublet_rate_spin.setSuffix("%")
        self.doublet_rate_spin.setToolTip("Expected doublet rate (typically 5-10%)")
        grid.addWidget(self.doublet_rate_spin, 0, 1)

        grid.addWidget(QLabel("Min counts"), 1, 0)
        self.doublet_min_counts_spin = NoScrollSpinBox()
        self.doublet_min_counts_spin.setRange(1, 10)
        self.doublet_min_counts_spin.setValue(2)
        self.doublet_min_counts_spin.setToolTip(
            "Minimum total counts for a cell to be scored")
        grid.addWidget(self.doublet_min_counts_spin, 1, 1)

        grid.addWidget(QLabel("Sample"), 2, 0)
        self.doublet_sample_combo = NoScrollComboBox()
        self.doublet_sample_combo.setToolTip(
            "Doublets form within one droplet library, so each sample is\n"
            "scored separately. Choose the column naming the library or\n"
            "sample; scoring all cells together simulates doublets from\n"
            "nuclei of different donors.")
        grid.addWidget(self.doublet_sample_combo, 2, 1)
        left_layout.addLayout(grid)

        self.doublet_force_check = QCheckBox("Force a cut at the expected rate")
        self.doublet_force_check.setToolTip(
            "Where a sample shows no clear doublet population, call the\n"
            "top-scoring cells at the expected rate anyway. Off by default:\n"
            "on a sample without doublets this removes good cells, most\n"
            "often those with the most transcripts.")
        left_layout.addWidget(self.doublet_force_check)

        self.run_scrublet_btn = QPushButton("Run Scrublet")
        self.run_scrublet_btn.clicked.connect(self._run_scrublet)
        self.run_scrublet_btn.setEnabled(False)
        left_layout.addWidget(self.run_scrublet_btn)

        self.filter_doublets_btn = QPushButton("Filter Doublets")
        self.filter_doublets_btn.clicked.connect(self._filter_doublets)
        self.filter_doublets_btn.setEnabled(False)
        left_layout.addWidget(self.filter_doublets_btn)


    def _setup_soupx_panel(self, parent_layout):
        """SoupX ambient-RNA correction controls."""
        left_layout = parent_layout

        self.soupx_status = StatusLabel("")
        self.soupx_status.setWordWrap(True)
        left_layout.addWidget(self.soupx_status)

        # Raw 10x folder picker
        raw_row = QHBoxLayout()
        raw_row.setSpacing(4)
        self.soupx_raw_label = SecondaryLabel("(no raw 10x; will use filtered-only fallback)")
        self.soupx_raw_label.setWordWrap(True)
        raw_row.addWidget(self.soupx_raw_label, 1)
        self.soupx_browse_btn = QPushButton("Browse...")
        self.soupx_browse_btn.setToolTip(
            "CellRanger raw_feature_bc_matrix folder (with empty droplets).\n"
            "Optional but recommended -- without it, SoupX uses the filtered\n"
            "matrix as a degraded soup approximation.")
        self.soupx_browse_btn.clicked.connect(self._browse_raw_10x)
        raw_row.addWidget(self.soupx_browse_btn)
        left_layout.addLayout(raw_row)
        self._soupx_raw_path = None

        # Mode: auto-estimate vs manual
        grid = QGridLayout()
        grid.setSpacing(4)
        grid.addWidget(QLabel("Mode"), 0, 0)
        self.soupx_mode_combo = NoScrollComboBox()
        self.soupx_mode_combo.addItems(["Auto-estimate", "Manual fraction"])
        self.soupx_mode_combo.setToolTip(
            "Auto: SoupX estimates contamination from cluster markers.\n"
            "Manual: skip auto-estimation, apply a fixed fraction "
            "(useful when auto fails due to insufficient cluster separation).")
        self.soupx_mode_combo.currentTextChanged.connect(self._on_soupx_mode_changed)
        grid.addWidget(self.soupx_mode_combo, 0, 1)

        # Manual contamination fraction (only when mode = Manual)
        grid.addWidget(QLabel("Fraction"), 1, 0)
        self.soupx_frac_spin = NoScrollDoubleSpinBox()
        self.soupx_frac_spin.setRange(0.01, 0.80)
        self.soupx_frac_spin.setValue(0.10)
        self.soupx_frac_spin.setSingleStep(0.01)
        self.soupx_frac_spin.setDecimals(2)
        self.soupx_frac_spin.setToolTip(
            "Fixed contamination fraction (0.05-0.20 typical).")
        self.soupx_frac_spin.setEnabled(False)
        grid.addWidget(self.soupx_frac_spin, 1, 1)

        # tf-idf min (auto mode tuning)
        grid.addWidget(QLabel("tf-idf min"), 2, 0)
        self.soupx_tfidf_spin = NoScrollDoubleSpinBox()
        self.soupx_tfidf_spin.setRange(0.1, 5.0)
        self.soupx_tfidf_spin.setValue(1.0)
        self.soupx_tfidf_spin.setSingleStep(0.1)
        self.soupx_tfidf_spin.setDecimals(1)
        self.soupx_tfidf_spin.setToolTip(
            "Lower = more permissive marker-gene cutoff. Try 0.5 if "
            "auto-estimation reports no plausible markers.")
        grid.addWidget(self.soupx_tfidf_spin, 2, 1)

        left_layout.addLayout(grid)

        self.run_soupx_btn = QPushButton("Run SoupX")
        self.run_soupx_btn.clicked.connect(self._run_soupx)
        self.run_soupx_btn.setEnabled(False)
        left_layout.addWidget(self.run_soupx_btn)


    def _setup_norm_panel(self, parent_layout):
        """Normalization controls."""
        left_layout = parent_layout

        self.norm_status = StatusLabel("")
        self.norm_status.setWordWrap(True)
        left_layout.addWidget(self.norm_status)

        grid = QGridLayout()
        grid.setSpacing(4)
        grid.addWidget(QLabel("Target sum"), 0, 0)
        self.target_sum_spin = NoScrollSpinBox()
        self.target_sum_spin.setRange(1000, 100000)
        self.target_sum_spin.setValue(10000)
        self.target_sum_spin.setSingleStep(1000)
        self.target_sum_spin.setToolTip(
            "Every cell's counts are rescaled to sum to this value, removing\n"
            "sequencing-depth differences between cells. 10,000 is the\n"
            "scanpy convention.")
        grid.addWidget(self.target_sum_spin, 0, 1)

        self.log_transform_check = QCheckBox("Log1p transform")
        self.log_transform_check.setChecked(True)
        self.log_transform_check.setToolTip(
            "Apply log(1 + x) after rescaling so highly expressed genes\n"
            "don't dominate. Standard for clustering; leave on.")
        grid.addWidget(self.log_transform_check, 1, 0, 1, 2)
        left_layout.addLayout(grid)

        self.normalize_btn = QPushButton("Normalize & Save")
        self.normalize_btn.setToolTip("Normalize counts to target sum per cell,\nthen apply log1p transform. Saves to h5ad file.")
        self.normalize_btn.clicked.connect(self._normalize_data)
        self.normalize_btn.setEnabled(False)
        left_layout.addWidget(self.normalize_btn)

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def set_project_directory(self, directory: str):
        self.project_dir = Path(directory)

    def set_data(self, adata, file_path=None):
        """Receive adata broadcast from ScRNAWorkspace.set_adata()."""
        self.adata = adata
        self.h5ad_path = Path(file_path) if file_path else None
        self._qc_plots_stale = True
        self._update_controls()

    def reset_state(self):
        """Clear all cached state (called on raw data reload)."""
        # Kill running workers
        for attr in ('normalize_worker', 'scrublet_worker', '_qc_filter_worker',
                     '_qc_plot_worker', '_soupx_worker',
                     '_filter_doublets_worker'):
            w = getattr(self, attr, None)
            if w is not None and w.isRunning():
                w.quit()
                w.wait(2000)
        self.normalize_worker = None
        self.scrublet_worker = None
        self._qc_filter_worker = None
        self._qc_plot_worker = None
        self._soupx_worker = None
        self._filter_doublets_worker = None
        self.adata = None
        self.h5ad_path = None
        self._last_adata_version = -1
        self._last_qc_params = None
        self._doublets_removed = 0
        self._last_norm_target = None
        # Reset UI
        self.status_label.setText("No data loaded — go to Load Data first")
        self.qc_status.setText("")
        self.qc_status.set_state('info')
        self.doublet_status.setText("Not analyzed")
        self.doublet_status.set_state('info')
        self.norm_status.setText("")
        self.norm_status.set_state('info')
        self._accordion.collapse_all()
        self.apply_qc_btn.setEnabled(False)
        self.run_scrublet_btn.setEnabled(False)
        self.filter_doublets_btn.setEnabled(False)
        self.normalize_btn.setEnabled(False)
        # Clear histogram
        self._qc_histogram._obs_df = None
        self._qc_histogram._thresholds.clear()
        self._qc_histogram._plot.clear()
        self._qc_histogram._lines.clear()
        self._qc_histogram._info_label.setText("Load data to see QC histograms")
        self._qc_histogram._btn_bar.hide()

    def refresh_theme(self):
        """Re-apply theme to pyqtgraph plot."""
        from kosmic.gui.shared.theme import style_pg_plot
        style_pg_plot(self._qc_histogram._plot, title='QC Metrics', left_label='Cells')

    def on_tab_activated(self):
        """Called when tab becomes visible — pull latest adata from workspace."""
        ws = self.main_window
        if ws.current_adata is None:
            self.status_label.setText("No data loaded — go to Load Data first")
            return
        version = getattr(ws, '_adata_version', 0)
        if version != getattr(self, '_last_adata_version', -1):
            self._last_adata_version = version
            self.set_data(ws.current_adata, ws.current_h5ad_path)
        if getattr(self, '_qc_plots_stale', False):
            self._qc_plots_stale = False
            self._generate_qc_plots()

        # Auto-detect if QC + normalization already done
        if self.adata is not None:
            qc_done = 'n_genes_by_counts' in self.adata.obs.columns
            normalized = self.adata.raw is not None or (
                hasattr(self.adata.X, 'max') and float(self.adata.X.max()) < 20
            )
            if qc_done and normalized:
                ws.mark_step_complete(3)

    # ------------------------------------------------------------------
    # QC metrics + plot generation
    # ------------------------------------------------------------------

    def _ensure_qc_metrics(self):
        """
        Compute QC metrics if not already present. Called on main thread
        only when user explicitly clicks Apply (acceptable brief block).

        MT-gene detection is delegated to
        'kosmic.scrna.qc.detect_mitochondrial_genes' (auto-detects
        species). Calculating 'pct_counts_mt' only -- when n_genes /
        total_counts already exist -- is done inline because scanpy
        always recomputes the whole metric set.
        """
        if self.adata is None:
            return
        needs_qc = 'n_genes_by_counts' not in self.adata.obs.columns
        needs_mt = 'pct_counts_mt' not in self.adata.obs.columns
        if not needs_qc and not needs_mt:
            return
        try:
            import scanpy as sc
            import numpy as np
            from kosmic.scrna.qc.filter import detect_mitochondrial_genes
            detect_mitochondrial_genes(self.adata)

            if needs_qc:
                sc.pp.calculate_qc_metrics(self.adata, qc_vars=['mt'], inplace=True)
            else:
                # genes/counts already present, only compute pct_counts_mt
                mt_mask = self.adata.var['mt'].values
                X = self.adata.X
                total = np.asarray(X.sum(axis=1)).ravel()
                mt_sum = (np.asarray(X[:, mt_mask].sum(axis=1)).ravel()
                          if mt_mask.sum() > 0 else np.zeros(len(total)))
                with np.errstate(divide='ignore', invalid='ignore'):
                    self.adata.obs['pct_counts_mt'] = np.where(
                        total > 0, mt_sum / total * 100, 0.0)
        except Exception as e:
            self.log_message.emit(f"QC metric computation failed: {e}")

    def _generate_qc_plots(self, thresholds=None):
        """Launch QCMetricsWorker to compute metrics off main thread."""
        if self.adata is None:
            return

        # Skip the worker entirely if ALL metrics already computed
        if ('n_genes_by_counts' in self.adata.obs.columns
                and 'pct_counts_mt' in self.adata.obs.columns):
            self._on_qc_metrics_finished(self.adata, thresholds)
            return

        self.status_label.setText("Computing QC metrics...")
        if self.progress_bar:
            self.progress_bar.setRange(0, 0)  # indeterminate

        self._qc_plot_worker = QCMetricsWorker(self.adata)
        run_worker(
            self._qc_plot_worker,
            on_finished=lambda adata: self._on_qc_metrics_finished(adata, thresholds),
            on_progress=self.log_message,
        )

    def _on_qc_metrics_finished(self, adata, thresholds=None):
        """Handle QC metrics computation -- populate histogram widget."""
        self.adata = adata
        if self.progress_bar:
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)

        # Guaranteed fallback: compute pct_counts_mt if still missing
        if 'pct_counts_mt' not in adata.obs.columns:
            try:
                import numpy as np
                mt_mask = adata.var_names.str.startswith('MT-')
                if mt_mask.sum() == 0:
                    mt_mask = adata.var_names.str.lower().str.startswith('mt-')

                if mt_mask.sum() > 0:
                    X = adata.X
                    total = np.asarray(X.sum(axis=1)).ravel().astype(float)
                    mt_sum = np.asarray(X[:, mt_mask].sum(axis=1)).ravel().astype(float)
                    pct = np.where(total > 0, mt_sum / total * 100, 0.0)
                    source = f"{mt_mask.sum()} MT genes in var"
                elif adata.raw is not None:
                    # MT genes removed by HVG selection -- use raw
                    raw_mt = adata.raw.var_names.str.startswith('MT-')
                    if raw_mt.sum() == 0:
                        raw_mt = adata.raw.var_names.str.lower().str.startswith('mt-')
                    if raw_mt.sum() > 0:
                        X_raw = adata.raw.X
                        total = np.asarray(X_raw.sum(axis=1)).ravel().astype(float)
                        mt_sum = np.asarray(X_raw[:, raw_mt].sum(axis=1)).ravel().astype(float)
                        pct = np.where(total > 0, mt_sum / total * 100, 0.0)
                        source = f"{raw_mt.sum()} MT genes in raw"
                    else:
                        pct = np.zeros(adata.n_obs)
                        source = "no MT genes found"
                else:
                    pct = np.zeros(adata.n_obs)
                    source = "no raw, no MT genes in var"

                adata.obs['pct_counts_mt'] = pct
                self.log_message.emit(
                    f"MT%: {source} -- max={pct.max():.1f}%, mean={pct.mean():.2f}%"
                )
            except Exception as e:
                self.log_message.emit(f"MT% fallback failed: {e}")

        self._update_controls()

        # Seed threshold positions from spinbox values if no explicit thresholds
        if thresholds is None:
            thresholds = {
                "n_genes_by_counts": {
                    "min": float(self.qc_min_genes_spin.value()),
                    "max": float(self.qc_max_genes_spin.value()),
                },
                "pct_counts_mt": {"max": float(self.qc_max_mt_spin.value())},
            }

        # Push thresholds into the histogram widget
        for metric, bounds in thresholds.items():
            for bound, val in bounds.items():
                self._qc_histogram.set_threshold(metric, bound, float(val))

        # Populate histogram with the cells the thresholds come from.
        self._refresh_histogram_source()
        # status_label is updated by _update_controls() above

    def _generate_scrublet_plot(self, scores, threshold):
        """Draw the doublet scores (and the cut, when there is one)."""
        self._doublet_hist.set_scores(scores, threshold)

    # ------------------------------------------------------------------
    # Status / progress handlers
    # ------------------------------------------------------------------

    def _on_status(self, message: str):
        self.status_label.setText(message)
        self.log_message.emit(message)

    def _on_progress(self, value: int):
        if self.progress_bar:
            self.progress_bar.setValue(value)

    # ------------------------------------------------------------------
    # Update controls from data state
    # ------------------------------------------------------------------

    def _update_controls(self):
        """Enable/disable controls based on loaded data."""
        if self.adata is None:
            return

        n = self.adata.n_obs
        self.status_label.setText("")        # the sidebar shows the dataset

        # QC — detect if already filtered
        qc_done = 'n_genes_by_counts' in self.adata.obs.columns
        if qc_done:
            params = getattr(self, '_last_qc_params', None)
            self.qc_status.setText(
                f"Filtered to {n:,} cells: genes {params['min_genes']}–"
                f"{params['max_genes']:,}, MT under {params['max_mt']}%" if params
                else f"QC metrics present — {n:,} cells")
            self.qc_status.set_state('success')
        else:
            self.qc_status.setText("")
        self.apply_qc_btn.setEnabled(True)

        # Doublet detection
        self._populate_doublet_sample_combo()
        self.run_scrublet_btn.setEnabled(True)
        if 'predicted_doublet' in self.adata.obs.columns:
            n_doublets = self.adata.obs['predicted_doublet'].sum()
            pct = (n_doublets / n) * 100
            self.doublet_status.setText(f"Detected: {n_doublets:,} doublets ({pct:.1f}%)")
            self.doublet_status.set_state('warning' if n_doublets else 'success')
            self.filter_doublets_btn.setEnabled(bool(n_doublets))
        elif getattr(self, '_doublets_removed', 0):
            self.doublet_status.setText("Doublets filtered")
            self.doublet_status.set_state('success')
            self.filter_doublets_btn.setEnabled(False)
        else:
            self.doublet_status.setText("Not analyzed")
            self.doublet_status.set_state('info')
            self.filter_doublets_btn.setEnabled(False)

        # SoupX corrects raw counts, so it runs before Normalise: once the
        # main matrix is normalised it is locked (writing corrected counts
        # over normalised values would leave the data un-normalised).
        x_max = float(self.adata.X.max()) if hasattr(self.adata.X, 'max') else 0
        normalised_now = x_max < 20
        already_corrected = 'counts_pre_soupx' in self.adata.layers
        self.run_soupx_btn.setEnabled(not normalised_now and not already_corrected)
        if already_corrected:
            self.soupx_status.setText("Ambient correction already applied")
            self.soupx_status.set_state('success')
        elif normalised_now:
            self.soupx_status.setText(
                "SoupX runs before Normalise. To run it now, restore the "
                "imported data on Load Data and redo QC.")
            self.soupx_status.set_state('info')
        else:
            self.soupx_status.setText("")

        # Normalization
        max_val = float(self.adata.X.max()) if hasattr(self.adata.X, 'max') else 0
        is_normalized = max_val < 20
        if is_normalized:
            self.norm_status.set_state('success')
            self.normalize_btn.setEnabled(False)
            target = getattr(self, '_last_norm_target', None)
            self.norm_status.setText(
                f"Normalised (target {target:,}, log1p)." if target
                else "Data is already normalised.")
        else:
            self.norm_status.set_state('warning')
            self.normalize_btn.setEnabled(True)
            self.norm_status.setText("Normalize after QC filtering and doublet removal")

        self._show_stage_progress(qc_done, already_corrected,
                                  'predicted_doublet' in self.adata.obs.columns
                                  or bool(getattr(self, '_doublets_removed', 0)),
                                  is_normalized)

    def _run_doublet_stage(self) -> None:
        """Find doublets, then (once scored) remove them: one stage, two
        actions, the row's Run naming the one due."""
        if self.filter_doublets_btn.isEnabled():
            self._filter_doublets()
        else:
            self._run_scrublet()

    def _skip_stage(self, key: str) -> None:
        """Go on without an optional stage."""
        self._skipped.setdefault(str(self.h5ad_path), set()).add(key)
        self._update_controls()

    def _show_stage_progress(self, filtered, corrected, doublets, normalised) -> None:
        """The step bar's ticks, the header's count, the note on the data,
        and each stage's actions. On new data, or when a stage has just
        finished, the next stage to do is shown."""
        skipped = self._skipped.get(str(self.h5ad_path), set())
        done = {'filter': filtered, 'soupx': corrected,
                'doublets': doublets, 'normalise': normalised}
        for key in self._stage_order:
            self._step_bar.set_state(
                key, 'done' if done[key] else 'skipped' if key in skipped else 'todo')
        finished = {k for k in self._stage_order if done[k] or k in skipped}
        if self.page_header is not None:          # the workspace frames the page
            self.page_header.set_status(
                'completed' if normalised else 'not_run',
                f"{len(finished)} of {len(self._stage_order)} done")
        self._show_data_note(normalised)

        # The actions: what each would do, and whether it can.
        self._filter_go.setEnabled(self.apply_qc_btn.isEnabled())
        self._soupx_go.setEnabled(self.run_soupx_btn.isEnabled())
        self._action_wanted[self._soupx_skip] = not corrected and not normalised
        scored = self.filter_doublets_btn.isEnabled()
        if scored:
            n = int(self.adata.obs['predicted_doublet'].sum())
            self._doublet_go.setText(f"Remove {n:,} doublets")
        else:
            self._doublet_go.setText("Find again" if doublets else "Find doublets")
        self._doublet_go.setEnabled(scored or self.run_scrublet_btn.isEnabled())
        self._action_wanted[self._doublet_rescore] = scored
        self._action_wanted[self._doublet_skip] = not doublets and not normalised
        self._norm_go.setEnabled(self.normalize_btn.isEnabled())
        for btn, due in ((self._filter_go, not filtered),
                         (self._soupx_go, not corrected and 'soupx' not in skipped),
                         (self._doublet_go, scored or (not doublets and 'doublets' not in skipped)),
                         (self._norm_go, not normalised)):
            self._emphasise(btn, due)

        data = str(self.h5ad_path)
        if data != self._progress_for or finished - self._finished_before:
            nxt = None if normalised else next(
                (k for k in self._stage_order if k not in finished), None)
            self._current_stage = nxt or 'filter'
        self._progress_for, self._finished_before = data, finished
        self._show_stage(self._current_stage)

    @staticmethod
    def _emphasise(btn, due: bool) -> None:
        """Blue while the stage still needs doing; plain once done, so the
        screen has one blue button (Continue, once QC is done)."""
        name = "primary_button" if due else "secondary_button"
        if btn.objectName() != name:
            btn.setObjectName(name)
            btn.style().unpolish(btn)
            btn.style().polish(btn)

    def _show_data_note(self, normalised: bool) -> None:
        """What the data already is: filtered (the lowest genes per cell
        and highest mitochondrial share present) and normalised."""
        obs = self.adata.obs
        facts = []
        if 'n_genes_by_counts' in obs.columns and len(obs):
            facts.append(f"at least {int(obs['n_genes_by_counts'].min()):,} genes")
        if 'pct_counts_mt' in obs.columns and len(obs):
            facts.append(f"at most {float(obs['pct_counts_mt'].max()):.1f}% "
                         "mitochondrial reads")
        has = " and ".join(facts)
        if normalised and facts:
            text = (f"This data is already normalised, and every cell has {has}: "
                    "thresholds at or below these remove nothing.")
        elif normalised:
            text = "This data is already normalised."
        elif facts:
            text = (f"Every cell has {has}: thresholds at or below these "
                    "remove nothing.")
        else:
            text = ""
        self._data_note.setText(text)
        self._data_note.setVisible(bool(text))

    # ------------------------------------------------------------------
    # QC filtering
    # ------------------------------------------------------------------

    _THRESHOLD_SPINS = ('qc_min_genes_spin', 'qc_max_genes_spin',
                        'qc_min_counts_spin', 'qc_max_counts_spin',
                        'qc_max_mt_spin')

    def _stash_thresholds(self, mode: str) -> None:
        """Remember the threshold values belonging to ``mode``."""
        self._mode_thresholds[mode] = {
            name: getattr(self, name).value() for name in self._THRESHOLD_SPINS}

    def _restore_thresholds(self, mode: str) -> bool:
        """Put ``mode``'s remembered values back. False if none stored."""
        stored = self._mode_thresholds.get(mode)
        if not stored:
            return False
        for name, value in stored.items():
            getattr(self, name).setValue(value)
        return True

    def _toggle_qc_mode(self, mode_text):
        """Enable/disable QC widgets based on selected mode.

        Each mode keeps its own thresholds. Switching to MAD used to
        overwrite the spin boxes with computed values and switching back
        left them there, so hand-typed limits were silently lost the
        moment you looked at what MAD suggested.
        """
        is_fixed = mode_text == "Fixed Thresholds"
        previous = getattr(self, '_qc_mode', None)
        if previous is not None and previous != mode_text:
            self._stash_thresholds(previous)
        self._qc_mode = mode_text

        self.qc_mad_spin.setEnabled(not is_fixed)
        # Threshold lines: movable in Fixed mode, static in MAD mode
        self._qc_histogram.set_lines_movable(is_fixed)

        if is_fixed:
            # Restore what was typed before, and redraw so the histogram
            # markers follow the spin boxes rather than the MAD values.
            if self._restore_thresholds(mode_text):
                self._sync_histogram_to_spins()
        else:
            self._preview_mad_thresholds()

    def _qc_obs(self):
        """The obs rows QC thresholds and histograms are built from.

        Cells marked '_role == exclude' are left out. They are still
        filtered by whatever thresholds you settle on -- the file stays
        internally consistent -- they just do not get to *define* those
        thresholds. On GSE292067 the excluded doxorubicin arm is 44% of
        the cells, so leaving it in means the median and MAD that bound
        your DCM and donor cells are set largely by a cohort you have
        already said you do not want.
        """
        from kosmic.scrna.inspect.roles import included_mask

        if self.adata is None:
            return None, 0, 0
        obs = self.adata.obs
        mask = included_mask(self.adata)
        if mask is None:
            return obs, len(obs), 0
        return obs.loc[mask], int(mask.sum()), int((~mask).sum())

    def _refresh_histogram_source(self):
        """Point the histogram at the included cells and say so."""
        obs, n_used, n_excluded = self._qc_obs()
        if obs is None:
            return
        self._qc_histogram.set_data(obs, n_excluded)
        if n_excluded:
            self.qc_status.setText(
                f"Thresholds computed from {n_used:,} cells; "
                f"{n_excluded:,} marked 'exclude' are not counted here "
                f"(they are still filtered by the thresholds you set).")
            self.qc_status.set_state('info')

    def _sync_histogram_to_spins(self):
        """Push the spin-box values onto the histogram's threshold lines."""
        pairs = (
            ("n_genes_by_counts", "min", self.qc_min_genes_spin),
            ("n_genes_by_counts", "max", self.qc_max_genes_spin),
            ("total_counts", "min", self.qc_min_counts_spin),
            ("total_counts", "max", self.qc_max_counts_spin),
            ("pct_counts_mt", "max", self.qc_max_mt_spin),
        )
        for metric, bound, spin in pairs:
            self._qc_histogram.set_threshold(metric, bound, float(spin.value()))
        self._qc_histogram._draw()

    def _on_mad_spin_changed(self, _value):
        """Re-preview MAD thresholds when the multiplier changes."""
        if self.qc_mode_combo.currentText() == "MAD-based":
            self._preview_mad_thresholds()

    def _preview_mad_thresholds(self):
        """Compute MAD thresholds and show them in spinboxes + histogram without filtering."""
        if self.adata is None:
            return
        self._ensure_qc_metrics()
        if 'n_genes_by_counts' not in self.adata.obs.columns:
            return

        from kosmic.scrna.qc.mad_thresholds import compute_mad_thresholds
        obs, _n_used, _n_excluded = self._qc_obs()
        bounds = compute_mad_thresholds(
            obs, nmads=self.qc_mad_spin.value())

        min_genes = bounds['n_genes_by_counts']['min']
        max_genes = bounds['n_genes_by_counts']['max']
        min_counts = bounds['total_counts']['min']
        max_counts = bounds['total_counts']['max']
        max_mt = bounds['pct_counts_mt']['max']

        # Update spinboxes (read-only in MAD mode, just showing values)
        self.qc_min_genes_spin.setValue(int(round(min_genes)))
        self.qc_max_genes_spin.setValue(int(round(max_genes)))
        self.qc_min_counts_spin.setValue(int(round(min_counts)))
        self.qc_max_counts_spin.setValue(int(round(max_counts)))
        self.qc_max_mt_spin.setValue(int(round(max_mt)))

        # Update histogram threshold lines
        self._qc_histogram.set_threshold("n_genes_by_counts", "min", float(min_genes))
        self._qc_histogram.set_threshold("n_genes_by_counts", "max", float(max_genes))
        self._qc_histogram.set_threshold("total_counts", "min", float(min_counts))
        self._qc_histogram.set_threshold("total_counts", "max", float(max_counts))
        self._qc_histogram.set_threshold("pct_counts_mt", "max", float(max_mt))

        # Redraw to show the new lines
        self._qc_histogram._draw()

    def _on_histogram_threshold_changed(self, metric: str, bound: str, value: float):
        """Update spinboxes when threshold lines are dragged in the histogram."""
        if metric == "n_genes_by_counts" and bound == "min":
            self.qc_min_genes_spin.setValue(int(round(value)))
        elif metric == "n_genes_by_counts" and bound == "max":
            self.qc_max_genes_spin.setValue(int(round(value)))
        elif metric == "total_counts" and bound == "min":
            self.qc_min_counts_spin.setValue(int(round(value)))
        elif metric == "total_counts" and bound == "max":
            self.qc_max_counts_spin.setValue(int(round(value)))
        elif metric == "pct_counts_mt" and bound == "max":
            self.qc_max_mt_spin.setValue(int(round(value)))

    def _apply_qc_filters(self):
        """Apply QC filters to the data (fixed thresholds or MAD-based)."""
        if self.adata is None or self.h5ad_path is None:
            return

        n_before = self.adata.n_obs
        use_mad = self.qc_mode_combo.currentText() == "MAD-based"

        if use_mad:
            self._apply_qc_mad(n_before)
        else:
            self._apply_qc_fixed(n_before)

    def _apply_qc_fixed(self, n_before):
        """Apply QC using fixed thresholds."""
        min_genes = self.qc_min_genes_spin.value()
        max_genes = self.qc_max_genes_spin.value()
        min_counts = self.qc_min_counts_spin.value()
        max_counts = self.qc_max_counts_spin.value()
        max_mt = self.qc_max_mt_spin.value()
        min_cells_gene = self.qc_min_cells_gene_spin.value()

        # Build filter description
        filters = [
            f"  - Min genes/cell: {min_genes}",
            f"  - Max genes/cell: {max_genes if max_genes > 0 else 'off'}",
        ]
        if min_counts > 0:
            filters.append(f"  - Min counts/cell: {min_counts:,}")
        if max_counts > 0:
            filters.append(f"  - Max counts/cell: {max_counts:,}")
        filters.append(f"  - Max MT %: {max_mt}%")
        filters.append(f"  - Min cells/gene: {min_cells_gene if min_cells_gene > 0 else 'off (every gene kept)'}")

        contam_key = self.qc_contam_combo.currentData()
        contam_spec = self._contam_panels.get(contam_key) if contam_key else None
        if contam_spec:
            filters.append(
                f"  - Score contamination panel: {contam_spec.get('display_name', contam_key)} "
                f"(no cells removed)")

        _obs, n_included, n_excluded = self._qc_obs()
        count_line = f"Current cell count: {n_before:,}"
        if n_excluded:
            count_line += (f" ({n_included:,} included, {n_excluded:,} marked "
                           "'exclude' -- kept in the file and filtered by the "
                           "same thresholds, so a later sensitivity run can "
                           "bring them back)")
        if not dialogs.confirm(self, "Apply QC Filters", "This will filter cells with the following criteria:\n\n"
            + "\n".join(filters) + "\n\n"
            f"{count_line}\n\n"
            "Proceed?"):
            return

        # Launch the pipeline on a worker thread. Filter + metrics
        # recompute + write_h5ad are all O(nnz) on a sparse matrix and
        # block the UI on big datasets if run on the main thread.
        self.apply_qc_btn.setEnabled(False)
        if self.progress_bar:
            self.progress_bar.setRange(0, 0)  # indeterminate

        save_path = self._get_save_path()
        self._qc_n_before = n_before  # finished handler reads this back

        params = {
            'min_genes': min_genes,
            'max_genes': max_genes,
            'min_counts': min_counts,
            'max_counts': max_counts,
            'max_mt': max_mt,
            'min_cells': min_cells_gene,
        }
        if contam_spec and contam_spec.get('genes'):
            params['signature_panels'] = {contam_key: contam_spec['genes']}

        self._last_qc_params = params
        self._qc_filter_worker = QCFilterWorker(
            self.adata,
            params,
            str(save_path),
        )
        run_worker(
            self._qc_filter_worker,
            on_finished=self._on_qc_filter_finished,
            on_failed=self._on_qc_filter_failed,
            on_progress=self._on_status,
        )

    def _on_qc_filter_finished(self, payload):
        """Handle QCFilterWorker completion: rebind adata, update UI, save."""
        adata, stats = payload
        self.apply_qc_btn.setEnabled(True)
        if self.progress_bar:
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)

        self.adata = adata
        save_path = self._get_save_path()
        self.main_window.set_adata(adata, str(save_path), switch=False)

        n_before = getattr(self, '_qc_n_before', adata.n_obs)
        n_after = adata.n_obs
        n_removed = n_before - n_after

        if hasattr(self.main_window, 'record_provenance'):
            p = {k: v for k, v in getattr(self, '_last_qc_params', {}).items()
                 if k != 'signature_panels'}  # gene lists too bulky for the record
            if 'signature_panels' in getattr(self, '_last_qc_params', {}):
                p['contamination_panels'] = list(self._last_qc_params['signature_panels'].keys())
            p['n_cells_before'] = int(n_before)
            p['n_cells_after'] = int(n_after)
            p['n_genes_before'] = int(stats.get('n_genes_before', adata.n_vars))
            p['n_genes_after'] = int(adata.n_vars)
            self.main_window.record_provenance('qc', p)
        self.main_window.mark_step_complete(3)

        g_before = int(stats.get('n_genes_before', adata.n_vars))
        g_after = int(adata.n_vars)
        genes_line = (f"{g_before:,} -> {g_after:,} genes ({g_before - g_after:,} removed)"
                      if g_after != g_before else f"{g_after:,} genes (none removed)")
        self.qc_status.setText(
            f"QC Applied: {n_before:,} -> {n_after:,} cells ({n_removed:,} removed); "
            f"{genes_line}")
        self.qc_status.set_state('success')
        self._update_controls()
        self.log_message.emit(
            f"QC: {n_before:,} -> {n_after:,} cells ({n_removed:,} removed); {genes_line}")

        # Refresh histogram with filtered data
        self._refresh_histogram_source()

        self.status_label.setText("Ready")
        pct = (n_removed / n_before * 100) if n_before else 0
        dialogs.info(
            self, "QC Complete",
            f"QC filtering complete!\n\n"
            f"Before: {n_before:,} cells\n"
            f"After: {n_after:,} cells\n"
            f"Removed: {n_removed:,} cells ({pct:.1f}%)\n\n"
            "Saved to file.")

    def _on_qc_filter_failed(self, message: str):
        self.apply_qc_btn.setEnabled(True)
        if self.progress_bar:
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)
        self.status_label.setText("Ready")
        dialogs.warning(self, "QC Failed", message)

    def _apply_qc_mad(self, n_before):
        """
        Apply QC using MAD-computed thresholds (from spinboxes, user may have overridden).

        The spinboxes already contain MAD-computed values from _preview_mad_thresholds().
        The user can adjust any value before clicking Apply. We just read the spinboxes.
        """
        # Read thresholds from spinboxes (MAD-computed, possibly user-adjusted)
        self._apply_qc_fixed(n_before)

    # ------------------------------------------------------------------
    # Scrublet doublet detection
    # ------------------------------------------------------------------

    _NO_SAMPLE = "(score all cells together)"

    def _populate_doublet_sample_combo(self):
        """Offer categorical obs columns; default to the study's sample column."""
        from kosmic.scrna.inspect.batch import _SAMPLE_COL_CANDIDATES

        obs = self.adata.obs
        options = [c for c in obs.columns
                   if not c.startswith('_')
                   and str(obs[c].dtype) in ('category', 'object')
                   and 2 <= obs[c].nunique() <= 500]
        current = self.doublet_sample_combo.currentText()
        self.doublet_sample_combo.blockSignals(True)
        self.doublet_sample_combo.clear()
        self.doublet_sample_combo.addItems(options + [self._NO_SAMPLE])
        default = next((c for c in (current, *_SAMPLE_COL_CANDIDATES) if c in options),
                       self._NO_SAMPLE)
        self.doublet_sample_combo.setCurrentText(default)
        self.doublet_sample_combo.blockSignals(False)

    def _doublet_sample_col(self):
        col = self.doublet_sample_combo.currentText()
        return None if col in ('', self._NO_SAMPLE) else col

    def _run_scrublet(self):
        """Run Scrublet doublet detection."""
        if self.adata is None or self.h5ad_path is None:
            return

        expected_rate = self.doublet_rate_spin.value() / 100.0
        min_counts = self.doublet_min_counts_spin.value()
        sample_col = self._doublet_sample_col()
        force = self.doublet_force_check.isChecked()
        scope = (f"each '{sample_col}' separately "
                 f"({self.adata.obs[sample_col].nunique()} samples)"
                 if sample_col else "all cells together, as one sample")

        if not dialogs.confirm(self, "Run Scrublet", f"This will run Scrublet doublet detection with:\n\n"
            f"  - Scoring: {scope}\n"
            f"  - Expected doublet rate: {expected_rate*100:.0f}%\n"
            f"  - Min counts: {min_counts}\n"
            f"  - Samples without a clear doublet population: "
            f"{'cut at the expected rate' if force else 'no doublets called'}\n\n"
            f"Current cell count: {self.adata.n_obs:,}\n\n"
            "This may take a few minutes. Proceed?"):
            return

        self.run_scrublet_btn.setEnabled(False)
        self.filter_doublets_btn.setEnabled(False)
        if self.progress_bar:
            self.progress_bar.setValue(0)

        self.scrublet_worker = ScrubletWorker(
            self.adata,
            expected_rate,
            min_counts,
            str(self.h5ad_path),
            sample_col=sample_col,
            force_expected_rate=force,
        )
        run_worker(
            self.scrublet_worker,
            on_finished=self._on_scrublet_finished,
            on_failed=self._on_scrublet_failed,
            on_progress=self._on_status,
            on_progress_pct=self._on_progress,
        )

    def _on_scrublet_finished(self, payload):
        """Handle Scrublet completion."""
        adata, message, results = payload
        if self.progress_bar:
            self.progress_bar.setValue(0)
        self.run_scrublet_btn.setEnabled(True)

        self.adata = adata
        self.main_window.set_adata(adata, str(self.h5ad_path), switch=False)

        self._update_controls()
        n_doublets = results['n_doublets']
        pct = results['pct_doublets']
        per_sample = results['per_sample']
        by_status = per_sample['status'].value_counts().to_dict()
        breakdown = ", ".join(f"{n} {status}" for status, n in by_status.items())
        self.doublet_status.setText(
            f"Detected: {n_doublets:,} doublets ({pct:.1f}%) -- samples: {breakdown}")
        self.doublet_status.set_state('warning' if n_doublets else 'success')
        self.filter_doublets_btn.setEnabled(n_doublets > 0)

        # A threshold line only when there is a single threshold to draw.
        threshold = per_sample['threshold'].iloc[0] if len(per_sample) == 1 else np.nan
        self._generate_scrublet_plot(
            results['doublet_scores'],
            None if np.isnan(threshold) else float(threshold))

        if hasattr(self.main_window, 'record_provenance'):
            self.main_window.record_provenance('doublets', {
                'method': 'scrublet',
                'sample_col': self._doublet_sample_col(),
                'expected_doublet_rate': self.doublet_rate_spin.value() / 100.0,
                'min_counts': self.doublet_min_counts_spin.value(),
                'force_expected_rate': self.doublet_force_check.isChecked(),
                'n_doublets': n_doublets,
                'samples_by_status': by_status,
            }, data_changed=False)

        self.log_message.emit(message)
        self.log_message.emit(per_sample.to_string(index=False))

        dialogs.info(self, "Scrublet Complete",
            f"{message}\n\nSamples: {breakdown}. Per-sample thresholds are in "
            f"the log.\n\n"
            + ("Click 'Filter Doublets' to remove them." if n_doublets
               else "Nothing to filter."))

    def _on_scrublet_failed(self, message: str):
        if self.progress_bar:
            self.progress_bar.setValue(0)
        self.run_scrublet_btn.setEnabled(True)
        self.doublet_status.setText("Scrublet failed")
        self.doublet_status.set_state('error')
        dialogs.warning(self, "Scrublet Failed", message)

    def _filter_doublets(self):
        """Filter out predicted doublets."""
        if self.adata is None or self.h5ad_path is None:
            return

        if 'predicted_doublet' not in self.adata.obs.columns:
            dialogs.warning(self, "No Doublet Data",
                "Run Scrublet first to detect doublets.")
            return

        n_doublets = self.adata.obs['predicted_doublet'].sum()
        n_total = self.adata.n_obs

        if not dialogs.confirm(self, "Filter Doublets", f"This will remove {n_doublets:,} predicted doublets "
            f"({n_doublets/n_total*100:.1f}%) from the dataset.\n\n"
            f"Before: {n_total:,} cells\n"
            f"After: {n_total - n_doublets:,} cells\n\n"
            "Proceed?"):
            return

        # Slicing + write_h5ad on a 25k+ cell sparse AnnData blocks the
        # main thread for many seconds. Hand off to a worker.
        self.filter_doublets_btn.setEnabled(False)
        if self.progress_bar:
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)

        self._filter_doublets_worker = FilterDoubletsWorker(
            self.adata, str(self.h5ad_path))
        run_worker(
            self._filter_doublets_worker,
            on_finished=self._on_filter_doublets_finished,
            on_failed=self._on_filter_doublets_failed,
            on_progress=self._on_status,
            on_progress_pct=self._on_progress,
        )

    def _on_filter_doublets_finished(self, payload):
        adata, n_removed = payload
        if self.progress_bar:
            self.progress_bar.setValue(0)

        # Per-sample counts come from the dataset as it was before the
        # filter; the filtered one has no doublets left to count.
        before = self.adata
        removed_by_sample = None
        sample_col = self._doublet_sample_col()
        if (before is not None and sample_col and sample_col in before.obs
                and 'predicted_doublet' in before.obs):
            called = before.obs['predicted_doublet'].astype(bool).to_numpy()
            removed_by_sample = {
                str(k): int(v) for k, v in
                before.obs.loc[called, sample_col].astype(str).value_counts().items()}

        self._doublets_removed = int(n_removed)
        self.adata = adata
        self.main_window.set_adata(adata, str(self.h5ad_path))
        if hasattr(self.main_window, 'record_provenance'):
            # Detection is recorded as 'doublets'; this records the cells
            # removed, so the Cell Filtering figure and Methods count them.
            self.main_window.record_provenance('doublet_filter', {
                'n_cells_before': int(adata.n_obs + n_removed),
                'n_cells_after': int(adata.n_obs),
                'n_removed': int(n_removed),
                'removed_by_sample': removed_by_sample,
            }, data_changed=True)

        self.doublet_status.setText(
            f"Filtered: {n_removed:,} doublets removed, "
            f"{adata.n_obs:,} cells remain")
        self.doublet_status.set_state('success')
        self._update_controls()
        self.log_message.emit(
            f"Filtered {n_removed:,} doublets, {adata.n_obs:,} cells remain")
        self.status_label.setText("Ready")

        dialogs.info(
            self, "Doublets Filtered",
            f"Removed {n_removed:,} doublets.\n\n"
            f"Remaining cells: {adata.n_obs:,}\n\n"
            "Saved to file.")

    def _on_filter_doublets_failed(self, message: str):
        self.filter_doublets_btn.setEnabled(True)
        if self.progress_bar:
            self.progress_bar.setValue(0)
        self.status_label.setText("Ready")
        dialogs.warning(self, "Filter Failed", message)

    # ------------------------------------------------------------------
    # SoupX ambient correction
    # ------------------------------------------------------------------

    def _on_soupx_mode_changed(self, text: str):
        """Toggle the manual-fraction spin enable based on mode."""
        is_manual = text == "Manual fraction"
        self.soupx_frac_spin.setEnabled(is_manual)
        # tf-idf is only meaningful in auto mode
        self.soupx_tfidf_spin.setEnabled(not is_manual)

    def _browse_raw_10x(self):
        """Pick a CellRanger raw_feature_bc_matrix folder."""
        from PyQt6.QtWidgets import QFileDialog
        start = str(self.project_dir) if self.project_dir else ""
        folder = QFileDialog.getExistingDirectory(
            self, "Select CellRanger raw_feature_bc_matrix folder", start)
        if not folder:
            return
        self._soupx_raw_path = folder
        self.soupx_raw_label.setText(Path(folder).name)
        self.soupx_raw_label.setProperty("role", "")
        self.soupx_raw_label.style().unpolish(self.soupx_raw_label)
        self.soupx_raw_label.style().polish(self.soupx_raw_label)

    def _run_soupx(self):
        """Launch SoupXWorker."""
        if self.adata is None or self.h5ad_path is None:
            return

        is_manual = self.soupx_mode_combo.currentText() == "Manual fraction"
        contamination = float(self.soupx_frac_spin.value()) if is_manual else None
        tfidf_min = float(self.soupx_tfidf_spin.value())

        msg_lines = [
            f"Mode: {'manual fraction' if is_manual else 'auto-estimate'}",
        ]
        if is_manual:
            msg_lines.append(f"Contamination fraction: {contamination:.0%}")
        else:
            msg_lines.append(f"tf-idf min: {tfidf_min}")
        msg_lines.append(
            f"Raw matrix: {Path(self._soupx_raw_path).name if self._soupx_raw_path else '(filtered-only fallback)'}")

        if not dialogs.confirm(self, "Run SoupX", "This will estimate ambient RNA contamination and replace "
            "adata.X with corrected counts. Original counts are preserved "
            "in adata.layers['counts_pre_soupx'].\n\n"
            + "\n".join(msg_lines) + "\n\nProceed?"):
            return

        self.run_soupx_btn.setEnabled(False)
        if self.progress_bar:
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)

        save_path = self._get_save_path()
        self._soupx_worker = SoupXWorker(
            self.adata,
            str(save_path),
            raw_path=self._soupx_raw_path,
            contamination_fraction=contamination,
            tfidf_min=tfidf_min,
        )
        run_worker(
            self._soupx_worker,
            on_finished=self._on_soupx_finished,
            on_failed=self._on_soupx_failed,
            on_progress=self._on_status,
            on_progress_pct=self._on_progress,
        )

    def _on_soupx_finished(self, payload):
        adata, message, info = payload
        self.run_soupx_btn.setEnabled(True)
        if self.progress_bar:
            self.progress_bar.setValue(0)

        self.adata = adata
        save_path = self._get_save_path()
        self.main_window.set_adata(adata, str(save_path), switch=False)

        contam = info.get('contamination_fraction', 0)
        fallback_note = " (filtered-only fallback)" if info.get('used_filtered_as_raw') else ""
        self.soupx_status.setText(
            f"Applied: {contam:.1%} contamination removed{fallback_note}")
        self.soupx_status.set_state('success')
        self._update_controls()
        self.log_message.emit(message)
        self.status_label.setText("Ready")

        dialogs.info(
            self, "SoupX Complete",
            f"{message}\n\n"
            f"Original counts preserved in "
            f"adata.layers['counts_pre_soupx'].\n"
            "Saved to file.")

    def _on_soupx_failed(self, message: str):
        self.run_soupx_btn.setEnabled(True)
        if self.progress_bar:
            self.progress_bar.setValue(0)
        self.status_label.setText("Ready")
        self.soupx_status.setText("SoupX failed")
        self.soupx_status.set_state('error')
        dialogs.warning(self, "SoupX Failed", message)

    # ------------------------------------------------------------------
    # Normalization
    # ------------------------------------------------------------------

    def _normalize_data(self):
        """Normalize the data."""
        if self.adata is None or self.h5ad_path is None:
            return

        # Guard: block double-normalization
        max_val = float(self.adata.X.max()) if hasattr(self.adata.X, 'max') else 0
        if max_val < 20:
            dialogs.info(
                self, "Already Normalized",
                "Data appears already normalized (max value < 20).\n"
                "Normalizing again would corrupt the data."
            )
            self.normalize_btn.setEnabled(False)
            self.norm_status.setText("Data is already normalized. Proceed to Cluster.")
            self.norm_status.set_state('success')
            return

        # Guard: preserve raw counts before normalization
        if 'counts' not in self.adata.layers:
            self.adata.layers['counts'] = self.adata.X.copy()

        if not dialogs.confirm(self, "Normalize Data", f"This will normalize the data to {self.target_sum_spin.value():,} counts per cell"
            + (" and log-transform." if self.log_transform_check.isChecked() else ".")
            + "\n\nThe original counts stay in layers['counts'].\n\nProceed?"):
            return

        self._last_norm_target = self.target_sum_spin.value()

        self.normalize_btn.setEnabled(False)
        save_path = self._get_save_path()
        self.normalize_worker = NormalizeWorker(
            self.adata,
            self.target_sum_spin.value(),
            self.log_transform_check.isChecked(),
            str(save_path)
        )
        self._pending_norm_path = save_path
        run_worker(
            self.normalize_worker,
            on_finished=self._on_normalize_finished,
            on_failed=self._on_normalize_failed,
            on_progress=self._on_status,
        )

    def _on_normalize_finished(self, adata):
        self.normalize_btn.setEnabled(True)
        self.adata = adata
        self.h5ad_path = self._pending_norm_path
        self.main_window.set_adata(adata, str(self.h5ad_path), switch=False)

        if hasattr(self.main_window, 'record_provenance'):
            # Say so when no cell filter preceded this, so methods.md cannot
            # imply one.
            from kosmic import provenance
            self.main_window.record_provenance('normalize', {
                'target_sum': self._last_norm_target,
                'log_transform': self.log_transform_check.isChecked(),
                'qc_filter_applied': provenance.last_stage(
                    Path(self.h5ad_path).parent, 'qc') is not None,
            })

        # Mark QC step complete after normalization
        self.main_window.mark_step_complete(3)

        self.norm_status.set_state('success')
        self.normalize_btn.setEnabled(False)
        self.norm_status.setText("Data is normalized. Proceed to Cluster.")
        self.log_message.emit("Normalization complete")

        dialogs.info(
            self, "Normalization Complete", "Normalization complete")

    def _on_normalize_failed(self, message: str):
        self.normalize_btn.setEnabled(True)
        dialogs.warning(
            self, "Normalization Failed", f"Normalization failed: {message}")
