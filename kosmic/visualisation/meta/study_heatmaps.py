"""
Study heatmaps
==============
Two heatmaps of the studies' own DE results, with one column per study:

- :func:`create_de_counts_heatmap`: cell types x studies, the number of
  genes each study calls significant (or up, down, tested), from
  :func:`kosmic.meta_analysis.across_studies.counts_matrix`. The Methods
  Comparison figure "Genes called by cell type" draws it too, with one
  column per method and counts or percentages from a saved comparison
  (``percent``, ``subtitle`` and ``note``).
- :func:`create_replicated_genes_heatmap`: genes x studies, each study's
  log2 fold change, for genes chosen by
  :func:`kosmic.meta_analysis.across_studies.pick_genes`.

A cell with no value (a study without a table for that cell type, or
without a fold change for that gene) is drawn in ``MISSING_COLOR`` and
marked with a dash. Each cell is its own rectangle
(:func:`kosmic.visualisation.shared.cells.draw_cells`), so an exported PDF
or SVG can be edited cell by cell.
"""

import textwrap

import numpy as np

from kosmic.visualisation.shared.cells import draw_cells, set_cell_limits
from kosmic.visualisation.style import FG, FG_SECONDARY, diverging_cmap, sequential_cmap

_DASH = '–'
_MINUS = '−'


def _grid(ax, n_rows, n_cols):
    """Unit cells with the first row at the top, studies along the top, no
    tick marks or spines."""
    set_cell_limits(ax, n_rows, n_cols)
    ax.tick_params(which='both', length=0)
    ax.xaxis.tick_top()
    for side in ax.spines.values():
        side.set_visible(False)


def _signed(v: float) -> str:
    return f"{v:g}".replace('-', _MINUS)


def create_de_counts_heatmap(matrix, value_label='DE genes (FDR < 0.05)', title=None,
                             annotate=True, figsize=None, font_sizes=None, percent=False,
                             subtitle=None, note=None):
    """Genes per study and cell type.

    Parameters
    ----------
    matrix : DataFrame
        Cell types (rows, top to bottom) x studies (columns); NaN where a
        study has no table for the cell type.
    value_label : str
        The colour bar's label.
    title : str, optional
    annotate : bool
        Write each count in its cell.
    figsize : tuple, optional
    font_sizes : dict, optional
    percent : bool
        The values are percentages: cells read '59.8', the colour bar
        whole percentages. Default counts ('1,019').
    subtitle : str, optional
        A line under the title (what is left out of the figure, and why).
    note : str, optional
        A note under the colour bar (how the values were counted).

    Returns
    -------
    matplotlib Figure, or None for an empty matrix.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if matrix is None or matrix.empty:
        return None
    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    values = matrix.to_numpy(float)
    n_rows, n_cols = values.shape
    cmap = sequential_cmap()
    vmax = np.nanmax(values) if np.isfinite(values).any() else 1.0
    vmax = vmax if vmax > 0 else 1.0
    norm = matplotlib.colors.Normalize(0, vmax)

    fig, ax = plt.subplots(figsize=figsize or (1.6 + 0.75 * n_cols, 1.4 + 0.3 * n_rows),
                           layout='constrained')
    image = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    ax.set_xticks(range(n_cols))
    # A long column name ("Merged pseudobulk") on two lines, so neighbours
    # do not run into each other; a name without spaces is kept whole.
    ax.set_xticklabels([textwrap.fill(str(c), 12, break_long_words=False)
                        for c in matrix.columns], fontsize=font_sizes['tick'])
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([str(r) for r in matrix.index], fontsize=font_sizes['tick'])
    _grid(ax, n_rows, n_cols)

    if annotate:
        for i in range(n_rows):
            for j in range(n_cols):
                v = values[i, j]
                text = (_DASH if not np.isfinite(v)
                        else f"{v:.1f}" if percent else f"{int(v):,}")
                dark = np.isfinite(v) and v / vmax > 0.55
                ax.text(j, i, text, ha='center', va='center',
                        fontsize=font_sizes['annotation'],
                        color='white' if dark else FG)

    bar = fig.colorbar(image, ax=ax, orientation='horizontal', fraction=0.05,
                       pad=0.04, aspect=30)
    bar.set_label(value_label, fontsize=font_sizes['colorbar_label'], color=FG)
    bar.ax.tick_params(labelsize=font_sizes['colorbar_tick'])
    bar.ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
        (lambda v, _p: f"{v:.0f}") if percent else (lambda v, _p: f"{int(v):,}")))
    bar.outline.set_visible(False)
    if title:
        fig.suptitle(title, fontsize=font_sizes['title'], fontweight='bold', x=0.02,
                     ha='left')
    if subtitle:
        # An axes title, so the constrained layout makes room for it;
        # matplotlib places it above the column names on top of the grid.
        # Wrapped to about the width of the grid.
        width = fig.get_figwidth() * 72 * 0.55 / (0.5 * font_sizes['annotation'])
        ax.set_title(textwrap.fill(subtitle, max(int(width), 30)), loc='left',
                     fontsize=font_sizes['annotation'], color=FG_SECONDARY)
    if note:
        fig.supxlabel(note, x=0.02, ha='left', fontsize=font_sizes['annotation'],
                      color=FG_SECONDARY)
    draw_cells(fig, ax, values, cmap, norm)
    return fig


def create_replicated_genes_heatmap(lfc, title=None, subtitle=None, vmax=None,
                                    figsize=None, font_sizes=None):
    """Each study's log2 fold change for a list of genes.

    Parameters
    ----------
    lfc : DataFrame
        Genes (rows, top to bottom) x studies (columns), log2 fold changes;
        NaN where a study has none.
    title, subtitle : str, optional
    vmax : float, optional
        The colour scale runs from -vmax (blue) to vmax (red); default the
        largest absolute value shown, rounded up to a whole number.
    figsize : tuple, optional
    font_sizes : dict, optional

    Returns
    -------
    matplotlib Figure, or None with no genes.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if lfc is None or lfc.empty:
        return None
    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    values = lfc.to_numpy(float)
    n_rows, n_cols = values.shape
    if not vmax:
        top = np.nanmax(np.abs(values)) if np.isfinite(values).any() else 1.0
        vmax = float(max(np.ceil(top), 1.0))
    cmap = diverging_cmap()
    norm = matplotlib.colors.Normalize(-vmax, vmax)

    fig, ax = plt.subplots(figsize=figsize or (1.8 + 0.55 * n_cols, 1.4 + 0.25 * n_rows),
                           layout='constrained')
    image = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([str(c) for c in lfc.columns], fontsize=font_sizes['tick'])
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([str(g) for g in lfc.index], fontsize=font_sizes['tick'],
                       fontstyle='italic')
    _grid(ax, n_rows, n_cols)
    for i, j in zip(*np.where(~np.isfinite(values))):
        ax.text(j, i, _DASH, ha='center', va='center', fontsize=font_sizes['annotation'],
                color=FG)

    bar = fig.colorbar(image, ax=ax, fraction=0.06, pad=0.04, aspect=12,
                       ticks=np.linspace(-vmax, vmax, 5))
    bar.ax.set_yticklabels([_signed(t) for t in np.linspace(-vmax, vmax, 5)])
    bar.ax.tick_params(labelsize=font_sizes['colorbar_tick'])
    bar.ax.set_title('log2FC', fontsize=font_sizes['colorbar_label'], color=FG, loc='left')
    bar.outline.set_visible(False)
    if title:
        fig.suptitle(title, fontsize=font_sizes['title'], fontweight='bold', x=0.02,
                     ha='left')
    if subtitle:
        ax.set_xlabel(subtitle, fontsize=font_sizes['tick'], color=FG, labelpad=6)
    draw_cells(fig, ax, values, cmap, norm)
    return fig
