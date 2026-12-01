# UMAP / t-SNE embedding plot page.
#
# One embedding plot coloured by the 'Color by' column, optionally with a
# single category highlighted. Reads the study's scRNA dataset
# (FigurePage._adata).

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PyQt6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox

from kosmic.gui.figure_export.pages._base import FigurePage
from kosmic.gui.figure_export.shared.controls_base import FigureControls

LABELS_ON_PLOT = "On plot"
LABELS_LEGEND = "Legend"


def _count_title(labels, col: str) -> str:
    """'93,302 cells across 12 cell types' for the column being shown."""
    k = len(set(labels))
    if 'cell_type' in col.lower():
        noun = 'cell types'
    elif 'leiden' in col.lower() or 'cluster' in col.lower():
        noun = 'clusters'
    else:
        noun = f'{col} groups'
    return f"{len(labels):,} cells across {k} {noun}"


def label_columns(adata) -> list[str]:
    """Categorical obs columns suitable for colouring or grouping, coarse-to-
    fine label columns first. The cap is high enough to include fine subtype
    columns (e.g. 'predicted_labels', ~70 categories)."""
    out: list[str] = []
    for c in ('cell_type', 'Names', 'predicted_labels', 'leiden',
              'clusters', 'seurat_clusters', 'condition', 'sample', 'batch'):
        if c in adata.obs.columns and c not in out:
            out.append(c)
    for c in adata.obs.columns:
        if c in out or c.startswith('_'):   # '_' columns are internal
            continue
        dtype = adata.obs[c].dtype
        if str(dtype) == 'category' or dtype == 'object':
            n = adata.obs[c].nunique()
            if 1 < n <= 100:
                out.append(c)
    return out


def category_colours_for(labels, scheme: str, study: Optional[Path], column: str) -> dict:
    """The colours for 'labels': assigned over the values of 'column' in
    every study of the project when 'study' is given, so a category has
    the same colour in each study's figures; else over 'labels' alone.
    Reads the project's files, so it is called in the render worker."""
    from kosmic.visualisation.scrna.umap import category_colours
    categories = None
    if study is not None:
        from kosmic.scrna.load.h5ad_meta import project_categories
        categories = project_categories(study, column)
    return category_colours(labels, scheme, categories)


def add_same_colours(controls: FigureControls) -> QCheckBox:
    """Add 'Same colours in every study' as 'controls.same_colours'."""
    controls.same_colours = QCheckBox("Same colours in every study")
    controls.same_colours.setChecked(True)
    controls.same_colours.setToolTip(
        "Give each value of the column one colour across the project's\n"
        "studies (the atlas included), so a cell type has the same colour\n"
        "in every study's figures. Off: only this study's values are\n"
        "coloured, so colours move when studies hold different types.")
    controls.same_colours.toggled.connect(controls.changed)
    controls.add_row("", controls.same_colours)
    return controls.same_colours


# Highlight selector default: colour every category (no single-category focus).
HL_NONE = "(show all categories)"


class _UMAPControls(FigureControls):

    def __init__(self, default_w: int = 8, default_h: int = 8):
        super().__init__(default_w, default_h)

        self.color_by = QComboBox()
        self.color_by.currentIndexChanged.connect(self.changed)
        self.add_row("Color by:", self.color_by)

        self.embedding = QComboBox()
        self.embedding.addItems(["UMAP", "t-SNE"])
        self.embedding.currentIndexChanged.connect(self.changed)
        self.add_row("Embedding:", self.embedding)

        self.point_size = QDoubleSpinBox()
        self.point_size.setRange(0.1, 30.0)
        self.point_size.setDecimals(2)
        self.point_size.setSingleStep(0.25)
        self.point_size.setValue(0.5)
        self.point_size.valueChanged.connect(self.changed)
        self.add_row("Point size:", self.point_size)

        from kosmic.visualisation.scrna.umap import PALETTE_NAMES
        self.colours = QComboBox()
        self.colours.addItems(PALETTE_NAMES)
        self.colours.currentIndexChanged.connect(self.changed)
        self.add_row("Colours:", self.colours)
        add_same_colours(self)

        # Category names written on the plot, or a legend beside it.
        self.labels = QComboBox()
        self.labels.addItems([LABELS_ON_PLOT, LABELS_LEGEND])
        self.labels.currentIndexChanged.connect(self.changed)
        self.add_row("Labels:", self.labels)

        # Colour only one category of the 'Color by' column; grey the rest.
        self.highlight = QComboBox()
        self.highlight.currentIndexChanged.connect(self.changed)
        self.add_row("Highlight:", self.highlight)

    def populate_highlight(self, values: list[str]):
        """Fill the highlight combo with '(show all)' plus category values."""
        prev = self.highlight.currentText()
        self.highlight.blockSignals(True)
        self.highlight.clear()
        self.highlight.addItems([HL_NONE] + list(values))
        idx = self.highlight.findText(prev)
        self.highlight.setCurrentIndex(idx if idx >= 0 else 0)
        self.highlight.blockSignals(False)

    def populate_columns(self, options: list[str]):
        """Populate the colour-by combo, preferring a biological label as
        the default."""
        prev = self.color_by.currentText()
        self.color_by.blockSignals(True)
        self.color_by.clear()
        self.color_by.addItems(options)
        target = prev
        if not target:
            target = next(
                (c for c in ('cell_type', 'Names', 'predicted_labels', 'leiden')
                 if c in options),
                options[0] if options else '')
        idx = self.color_by.findText(target)
        self.color_by.setCurrentIndex(idx if idx >= 0 else 0)
        self.color_by.blockSignals(False)


class UMAPPage(FigurePage):
    TITLE = "UMAP / t-SNE"
    PURPOSE = "An embedding coloured by a chosen column, optionally with one category highlighted."
    UNAVAILABLE_MESSAGE = (
        "Run dimensionality reduction in the scRNA workflow to view this figure."
    )

    def _build_controls(self) -> _UMAPControls:
        ctrl = _UMAPControls()
        # Refresh the highlight values whenever the colour-by column changes.
        ctrl.color_by.currentIndexChanged.connect(self._on_color_by_changed)
        # Initial column population happens at on_activated time when
        # we know which adata is loaded.
        return ctrl

    def _sync_highlight(self, adata):
        """Populate the highlight combo with the current colour-by column's
        categories (or empty when there is no column)."""
        col = self._controls.color_by.currentText()
        if col and col in adata.obs.columns:
            vals = sorted(adata.obs[col].astype(str).unique())
            self._controls.populate_highlight(vals)
        else:
            self._controls.populate_highlight([])

    def _on_color_by_changed(self):
        adata = self._adata()
        if adata is not None:
            self._sync_highlight(adata)

    def _embed_key(self) -> str:
        if self._controls.embedding.currentText() == 't-SNE':
            return 'X_tsne'
        return 'X_umap'


    def dependencies_met(self) -> bool:
        adata = self._adata()
        if adata is None:
            return False
        # Need at least one embedding key.
        return any(k in adata.obsm for k in ('X_umap', 'X_tsne'))

    def on_activated(self):
        adata = self._adata()
        if adata is not None:
            cols = label_columns(adata)
            self._controls.populate_columns(cols)
            self._sync_highlight(adata)
        super().on_activated()

    def _make_render_func(self):
        adata = self._adata()
        if adata is None:
            return None

        embed_key = self._embed_key()
        if embed_key not in adata.obsm:
            return None
        embed_name = 'UMAP' if 'umap' in embed_key else 't-SNE'
        ctrl = self._controls
        figsize = ctrl.figsize.get_figsize()
        point_size = ctrl.point_size.value()
        scheme = ctrl.colours.currentText()
        font_sizes = self._font_sizes()
        coords = adata.obsm[embed_key]

        col = ctrl.color_by.currentText()
        if not col or col not in adata.obs.columns:
            return None
        labels = adata.obs[col].astype(str).values
        study = self._study_dir() if ctrl.same_colours.isChecked() else None

        # Highlight mode: colour only one category, grey the rest.
        on_plot = ctrl.labels.currentText() == LABELS_ON_PLOT
        hl = ctrl.highlight.currentText()
        if hl and hl != HL_NONE and hl in set(labels):
            title = f"{embed_name}: {hl}"

            def _render(coords=coords, labels=labels, hl=hl, title=title,
                        embed_name=embed_name, figsize=figsize,
                        point_size=point_size, font_sizes=font_sizes, scheme=scheme,
                        on_plot=on_plot, study=study, col=col):
                from kosmic.visualisation.scrna.umap import create_highlight_plot
                return create_highlight_plot(
                    coords, labels, [hl], title=title,
                    embedding_name=embed_name, figsize=figsize,
                    point_size=point_size, font_sizes=font_sizes, scheme=scheme,
                    labels_on_plot=on_plot,
                    colours=category_colours_for(labels, scheme, study, col),
                )
            return _render

        title = _count_title(labels, col)

        def _render(coords=coords, labels=labels, title=title,
                    embed_name=embed_name, figsize=figsize,
                    point_size=point_size, font_sizes=font_sizes, scheme=scheme,
                    on_plot=on_plot, study=study, col=col):
            from kosmic.visualisation.scrna.umap import create_embedding_plot
            return create_embedding_plot(
                coords, labels, title=title, embedding_name=embed_name,
                figsize=figsize, point_size=point_size, font_sizes=font_sizes,
                scheme=scheme, labels_on_plot=on_plot,
                colours=category_colours_for(labels, scheme, study, col),
            )
        return _render

    def _default_export_dir(self) -> Optional[Path]:
        return self._scrna_export_dir()

    def _default_export_basename(self) -> str:
        choice = self._controls.color_by.currentText()
        hl = self._controls.highlight.currentText()
        if hl and hl != HL_NONE:
            safe = ''.join(ch if ch.isalnum() else '_' for ch in hl)
            return f"embedding_{choice}_{safe}"
        return f"embedding_{choice}"
