# Cell-type figure pages: a marker dot plot, one embedding per marker panel
# coloured by its module score, and cell-type composition by condition,
# sample or (in the atlas) study.
#
# Read the study's scRNA dataset (FigurePage._adata). The marker figures
# take expression from the study source: the scRNA workspace's dataset when
# it holds the study, else the panel's genes (dot plot) or the sampled
# cells (score embeddings) read from the study's file. Disease and control
# come from 'adata.obs["_role"]', so studies that name their conditions
# differently are grouped the same way.

from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
from PyQt6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QSpinBox

from kosmic.gui.figure_export.pages._base import FigurePage
from kosmic.gui.figure_export.pages.umap import (add_same_colours, category_colours_for,
                                                 label_columns)
from kosmic.gui.figure_export.shared.controls_base import FigureControls
from kosmic.gui.shared import dialogs

#: Labels that mean "no cell type"; their cells are left out of the figures.
UNLABELLED = {'', 'nan', 'none', 'unknown', 'unassigned'}

SOURCE_GENERAL = "General (built-in)"
SOURCE_FILE = "From file..."
BARS_CONDITION, BARS_SAMPLE = "By condition", "By sample"
#: Bars offered when the dataset has a 'study' column (the atlas).
BARS_STUDY_CONDITION, BARS_STUDY = "By study and condition", "By study"
UNITS = ("Cells", "Nuclei")
ROLES = (('control', 'Control'), ('disease', 'Disease'))


def _marker_sources() -> dict:
    """{source name: {cell type: [genes]}}: the bundled curated panels, then
    the general built-in markers."""
    from kosmic.reference.marker_panels import builtin_panels
    from kosmic.scrna.annotate.score import DEFAULT_MARKERS
    return {**builtin_panels(), SOURCE_GENERAL: dict(DEFAULT_MARKERS)}


def _labelled(values) -> np.ndarray:
    """Boolean mask of cells that carry a cell-type label."""
    v = np.char.lower(np.char.strip(np.asarray(values, dtype=str)))
    return ~np.isin(v, list(UNLABELLED))


def _expression_label(adata) -> str:
    """Colour bar label naming the unit of the expression summarised: log1p
    of counts per 10,000 when 'adata.X' recognisably is (each cell's expm1
    sums to 10,000), or when 'X' holds counts, which the summary normalises
    that way."""
    import scipy.sparse as sp

    from kosmic.scrna.counts import looks_log_normalised
    if not looks_log_normalised(adata.X):
        return 'Mean expression\nlog1p(CP10K)'
    x = adata.X[:50]
    x = x.toarray() if sp.issparse(x) else np.asarray(x)
    sums = np.expm1(x.astype(float)).sum(axis=1)
    sums = sums[sums > 0]             # a cell with no counts says nothing
    if len(sums) and np.allclose(sums, 1e4, rtol=0.01):
        return 'Mean expression\nlog1p(CP10K)'
    return 'Mean expression'


class _ColumnControls(FigureControls):
    """Controls with a cell-type column selector."""

    def __init__(self, default_w: int = 0, default_h: int = 0):
        super().__init__(default_w, default_h)
        self.column = QComboBox()
        self.column.currentIndexChanged.connect(self.changed)
        self.add_row("Cell types:", self.column)

    def populate_columns(self, options: list[str]):
        prev = self.column.currentText()
        self.column.blockSignals(True)
        self.column.clear()
        self.column.addItems(options)
        target = prev if prev in options else next(
            (c for c in ('cell_type', 'Names', 'predicted_labels') if c in options),
            options[0] if options else '')
        self.column.setCurrentIndex(max(self.column.findText(target), 0))
        self.column.blockSignals(False)


class _MarkerSource(QComboBox):
    """Marker source: a bundled panel, the general built-in markers, or a
    gene-set file chosen when 'From file...' is picked."""

    def __init__(self, controls: FigureControls):
        super().__init__()
        self._controls = controls
        self.file_markers: dict = {}
        self.addItems(list(_marker_sources()) + [SOURCE_FILE])
        self.activated.connect(self._on_activated)
        self.currentIndexChanged.connect(controls.changed)
        controls.add_row("Markers:", self)

    def _on_activated(self):
        if self.currentText() != SOURCE_FILE:
            return
        path, _ = QFileDialog.getOpenFileName(
            self, "Open marker set", "",
            "GMT gene sets (*.gmt);;All files (*)")
        markers = {}
        if path:
            from kosmic.reference.pathways.formats import load_gmt
            try:
                markers = {k: v for k, v in load_gmt(path).items() if v}
            except Exception as exc:
                dialogs.warning(self, "Could not read file", str(exc))
        if markers:
            self.file_markers = markers
            self._controls.changed.emit()
        else:
            self.setCurrentIndex(0)

    def markers(self) -> dict:
        if self.currentText() == SOURCE_FILE:
            return self.file_markers
        return _marker_sources().get(self.currentText(), {})


class _ScRNAPage(FigurePage):
    """Base: reads the study's scRNA dataset."""

    def _default_export_dir(self) -> Optional[Path]:
        return self._scrna_export_dir()


class _CellTypePage(_ScRNAPage):
    """Base for pages grouped by a cell-type column."""

    def _column(self) -> str:
        return self._controls.column.currentText()

    def dependencies_met(self) -> bool:
        adata = self._adata()
        if adata is None:
            return False
        if self._column() not in adata.obs.columns:
            # Not opened yet with this dataset: the selector is filled when
            # the page opens, and the list asks before then.
            self._controls.populate_columns(label_columns(adata))
        return self._column() in adata.obs.columns

    def on_activated(self):
        adata = self._adata()
        if adata is not None:
            self._controls.populate_columns(label_columns(adata))
        super().on_activated()


# -- Marker dot plot -------------------------------------------------------------

class MarkerDotPlotPage(_CellTypePage):
    TITLE = "Marker Dot Plot"
    PURPOSE = "Marker genes by cell type: colour is average expression, size is the share of cells expressing them."
    UNAVAILABLE_MESSAGE = "Load an annotated dataset in the scRNA workflow to view this figure."

    def __init__(self, workspace):
        self._cache: dict = {}
        super().__init__(workspace)

    def _build_controls(self):
        ctrl = _ColumnControls()
        ctrl.source = _MarkerSource(ctrl)
        return ctrl

    def _summary(self, adata, col, source, markers):
        """(mean, pct, owner, colour bar label) for the panel genes present,
        cached per dataset, column and marker source. Reads the panel's
        expression, from the study's file when no workspace holds it."""
        key = (id(adata), self.workspace.data_version(), col, source,
               tuple(markers))
        if key not in self._cache:
            from kosmic.scrna.inspect.gene_group import marker_panel, summarise_gene_group
            genes, owner = marker_panel(markers, cell_types=list(markers))
            src = self._study_source()
            expr = src.scrna_expression(genes)
            keep = _labelled(expr.obs[col])
            s = summarise_gene_group(expr[keep], genes, group_col=col)
            owner = {g: owner[g] for g in s.present}
            # The label judges the dataset's X, which a read of a few genes
            # cannot show; a few cells with every gene can.
            sample = expr if src.holds_scrna() else src.scrna_cells(
                np.arange(min(50, adata.n_obs)))
            self._cache = {key: (s.mean_matrix, s.pct_matrix, owner,
                                 _expression_label(sample))}
        return self._cache[key]

    def _make_render_func(self):
        adata = self._adata()
        col = self._column()
        markers = self._controls.source.markers()
        if adata is None or col not in adata.obs.columns or not markers:
            return None
        source = self._controls.source.currentText()
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(adata=adata, col=col, source=source, markers=markers,
                    sz=figsize, f=font_sizes):
            from kosmic.visualisation.scrna.markers import create_marker_dotplot
            mean, pct, owner, label = self._summary(adata, col, source, markers)
            if mean.empty:
                return None
            return create_marker_dotplot(mean, pct, owner, figsize=sz, font_sizes=f,
                                         colour_label=label)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """The numbers behind the dots, one row per gene and cell type."""
        adata = self._adata()
        mean, pct, owner, _label = self._summary(adata, self._column(),
                                         self._controls.source.currentText(),
                                         self._controls.source.markers())
        long = (mean.stack().rename('mean_expression').to_frame()
                .join(pct.mul(100).stack().rename('pct_expressing')))
        long.index.names = ['gene', 'cell_type']
        long.insert(0, 'marks', [owner[g] for g, _ in long.index])
        out = Path(fig_path).with_suffix('.csv')
        long.round(4).to_csv(out)
        return [out]

    def _default_export_basename(self) -> str:
        return "marker_dotplot"


# -- Marker score embeddings -----------------------------------------------------

class _ScoreControls(FigureControls):
    def __init__(self):
        super().__init__()
        self.source = _MarkerSource(self)

        self.embedding = QComboBox()
        self.embedding.addItems(["UMAP", "t-SNE"])
        self.embedding.currentIndexChanged.connect(self.changed)
        self.add_row("Embedding:", self.embedding)

        self.n_cells = QSpinBox()
        self.n_cells.setRange(10_000, 2_000_000)
        self.n_cells.setSingleStep(10_000)
        self.n_cells.setValue(150_000)
        self.n_cells.setGroupSeparatorShown(True)
        self.n_cells.setToolTip("Cells drawn, sampled at random. Scoring and\n"
                                "drawing every cell of a large atlas is slow and\n"
                                "looks the same.")
        self.n_cells.valueChanged.connect(self.changed)
        self.add_row("Cells shown:", self.n_cells)

        self.point_size = QDoubleSpinBox()
        self.point_size.setRange(0.1, 10.0)
        self.point_size.setDecimals(2)
        self.point_size.setSingleStep(0.25)
        self.point_size.setValue(1.0)
        self.point_size.valueChanged.connect(self.changed)
        self.add_row("Point size:", self.point_size)

        self.ncols = QSpinBox()
        self.ncols.setRange(1, 8)
        self.ncols.setValue(4)
        self.ncols.valueChanged.connect(self.changed)
        self.add_row("Columns:", self.ncols)


class MarkerScoreUMAPPage(_ScRNAPage):
    TITLE = "Marker Score UMAPs"
    PURPOSE = "A UMAP for each marker panel, coloured by how strongly each cell expresses it."
    UNAVAILABLE_MESSAGE = (
        "Run dimensionality reduction in the scRNA workflow to view this figure.")

    def __init__(self, workspace):
        self._cache: dict = {}
        super().__init__(workspace)

    def _build_controls(self):
        return _ScoreControls()

    def _embed_key(self) -> str:
        return 'X_tsne' if self._controls.embedding.currentText() == 't-SNE' else 'X_umap'

    def dependencies_met(self) -> bool:
        adata = self._adata()
        return adata is not None and self._embed_key() in adata.obsm

    def _make_render_func(self):
        adata = self._adata()
        markers = self._controls.source.markers()
        key = self._embed_key()
        if adata is None or key not in adata.obsm or not markers:
            return None
        c = self._controls
        source, n_cells = c.source.currentText(), c.n_cells.value()
        point_size, ncols = c.point_size.value(), c.ncols.value()
        figsize = c.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(adata=adata, markers=markers, key=key, source=source,
                    n_cells=n_cells, point_size=point_size, ncols=ncols,
                    sz=figsize, f=font_sizes):
            from kosmic.visualisation.scrna.markers import (
                create_marker_score_grid, panel_scores,
            )
            ck = (id(adata), self.workspace.data_version(), source, tuple(markers), n_cells)
            if ck not in self._cache:
                n = adata.n_obs
                idx = (np.arange(n) if n <= n_cells else
                       np.sort(np.random.default_rng(0).choice(n, n_cells, replace=False)))
                cells = self._study_source().scrna_cells(idx)
                self._cache = {ck: (idx, panel_scores(cells, markers))}
            idx, scores = self._cache[ck]
            if not scores:
                return None
            return create_marker_score_grid(
                np.asarray(adata.obsm[key])[idx], scores, ncols=ncols,
                point_size=point_size, title='Marker module scores',
                figsize=sz, font_sizes=f)
        return _render

    def _default_export_basename(self) -> str:
        return "marker_score_umaps"


# -- Composition -----------------------------------------------------------------

class _CompositionControls(_ColumnControls):
    def __init__(self):
        super().__init__()
        self.bars = QComboBox()
        self.bars.addItems([BARS_CONDITION, BARS_SAMPLE])
        self.bars.currentIndexChanged.connect(self.changed)
        self.add_row("Bars:", self.bars)

        self.counts = QCheckBox("Number under each bar")
        self.counts.setToolTip("Write the number of cells (or nuclei) in each\n"
                               "bar under its label.")
        self.counts.toggled.connect(self.changed)
        self.add_row("", self.counts)
        self.unit = QComboBox()
        self.unit.addItems(UNITS)
        self.unit.setToolTip("What was counted, as named on the y axis.")
        self.unit.currentIndexChanged.connect(self.changed)
        self.add_row("Counted:", self.unit)

        from kosmic.visualisation.scrna.umap import PALETTE_NAMES
        self.colours = QComboBox()
        self.colours.addItems(PALETTE_NAMES)
        self.colours.setToolTip("The same scheme as the UMAP page gives each\n"
                                "cell type the same colour in both figures.")
        self.colours.currentIndexChanged.connect(self.changed)
        self.add_row("Colours:", self.colours)
        add_same_colours(self)

    def populate_bars(self, has_study: bool):
        """Offer the study bars only for a dataset with a 'study' column."""
        options = [BARS_CONDITION, BARS_SAMPLE]
        if has_study:
            options += [BARS_STUDY_CONDITION, BARS_STUDY]
        if [self.bars.itemText(i) for i in range(self.bars.count())] == options:
            return
        prev = self.bars.currentText()
        self.bars.blockSignals(True)
        self.bars.clear()
        self.bars.addItems(options)
        self.bars.setCurrentIndex(max(self.bars.findText(prev), 0))
        self.bars.blockSignals(False)


def _study_order(study) -> list[str]:
    """The atlas's studies in their stored order (the order they were
    combined in), else in order of appearance."""
    if hasattr(study, 'cat'):
        present = set(study.astype(str))
        return [str(s) for s in study.cat.categories if str(s) in present]
    return list(dict.fromkeys(study.astype(str)))


class CompositionPage(_CellTypePage):
    TITLE = "Cell-Type Composition"
    PURPOSE = "How much of each cell type there is, by condition, sample or study."
    UNAVAILABLE_MESSAGE = (
        "Load an annotated dataset with disease and control roles set (Inspect "
        "tab) to view this figure.")

    def _build_controls(self):
        return _CompositionControls()

    def on_activated(self):
        adata = self._adata()
        if adata is not None:
            self._controls.populate_bars('study' in adata.obs.columns)
        super().on_activated()

    def dependencies_met(self) -> bool:
        adata = self._adata()
        if not (super().dependencies_met() and '_role' in adata.obs.columns):
            return False
        self._controls.populate_bars('study' in adata.obs.columns)
        need = {BARS_SAMPLE: 'sample', BARS_STUDY_CONDITION: 'study',
                BARS_STUDY: 'study'}.get(self._controls.bars.currentText())
        return need is None or need in adata.obs.columns

    def _table(self):
        """The current controls' bars: a dict of 'counts' (cells per bar and
        type, one uniquely named row per bar), 'pct' (the same as
        percentages), 'labels' (the text under each bar), 'blocks' (bracket
        (label, n_bars) or None) and 'colours' (arguments for
        'category_colours_for', called in the render worker since it may
        read the project's files)."""
        from kosmic.visualisation.scrna.composition import composition_counts, percentages
        obs = self._adata().obs
        col = self._column()
        study = self._study_dir() if self._controls.same_colours.isChecked() else None
        colours = (obs[col].astype(str).to_numpy(), self._controls.colours.currentText(),
                   study, col)
        role = obs['_role'].astype(str)
        keep = _labelled(obs[col]) & role.isin([r for r, _ in ROLES]).to_numpy()
        obs, role = obs[keep], role[keep]
        cell_types = obs[col].astype(str)
        names = dict(ROLES)
        bars = self._controls.bars.currentText()
        blocks = None
        if bars == BARS_CONDITION:
            counts = composition_counts(cell_types, role.map(names), [n for _, n in ROLES])
            labels = list(counts.index)
        elif bars == BARS_STUDY:
            study = obs['study']
            counts = composition_counts(cell_types, study.astype(str), _study_order(study))
            labels = list(counts.index)
        elif bars == BARS_STUDY_CONDITION:
            # Control then disease within each study, bracketed by study.
            study = obs['study']
            groups = study.astype(str).str.cat(role.map(names), sep=' ')
            order = [f'{s} {n}' for s in _study_order(study) for _, n in ROLES]
            counts = composition_counts(cell_types, groups, order)
            labels, blocks = [], []
            for s in _study_order(study):
                present = [n for _, n in ROLES if f'{s} {n}' in counts.index]
                if present:
                    labels += present
                    blocks.append((s, len(present)))
        else:
            sample = obs['sample'].astype(str)
            # Each sample under its majority role, controls first.
            sample_role = role.groupby(sample).agg(lambda r: r.value_counts().index[0])
            order, blocks = [], []
            for r, name in ROLES:
                members = sorted(sample_role.index[sample_role == r])
                if members:
                    order += members
                    blocks.append((name, len(members)))
            counts = composition_counts(cell_types, sample, order)
            labels = list(counts.index)
        pct = percentages(counts)
        return {'counts': counts[pct.columns], 'pct': pct, 'labels': labels,
                'blocks': blocks, 'colours': colours}

    def _make_render_func(self):
        if not self.dependencies_met():
            return None
        t = self._table()
        if t['pct'].empty:
            return None
        c = self._controls
        totals = t['counts'].sum(axis=1).to_numpy() if c.counts.isChecked() else None
        unit = c.unit.currentText()
        figsize = c.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(t=t, totals=totals, unit=unit, sz=figsize, f=font_sizes):
            from kosmic.visualisation.scrna.composition import create_composition_plot
            return create_composition_plot(
                t['pct'], category_colours_for(*t['colours']), blocks=t['blocks'],
                bar_labels=t['labels'], bar_counts=totals, unit=unit,
                figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """The percentages (<name>.csv) and the number of cells or nuclei
        (<name>_counts.csv, with a Total row): one column per bar, cell
        types in stack order."""
        t = self._table()
        fig_path = Path(fig_path)
        pct_out = fig_path.with_suffix('.csv')
        counts_out = fig_path.with_name(f'{fig_path.stem}_counts.csv')
        pct = t['pct'].T.round(4)
        pct.index.name = 'cell_type'
        pct.to_csv(pct_out)
        counts = t['counts'].T
        counts.loc['Total'] = counts.sum()
        counts.index.name = 'cell_type'
        counts.to_csv(counts_out)
        return [pct_out, counts_out]

    def _default_export_basename(self) -> str:
        return {BARS_SAMPLE: 'composition_by_sample',
                BARS_STUDY_CONDITION: 'composition_by_study_and_condition',
                BARS_STUDY: 'composition_by_study'}.get(
                    self._controls.bars.currentText(), 'composition_by_condition')
