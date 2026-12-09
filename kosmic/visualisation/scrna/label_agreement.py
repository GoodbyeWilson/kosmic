"""
Label agreement heatmap
=======================
How the nuclei of each label in one column are labelled in another
(:func:`kosmic.scrna.annotate.label_agreement.agreement_table`): one row
per label, each cell the percentage of the row's nuclei given the column's
label, so each row sums to 100. Labels found in both columns are placed on
the diagonal.
"""

import numpy as np

from kosmic.visualisation.style import FG, sequential_cmap


def create_label_agreement_heatmap(counts, row_label='Labels', col_label='Compared with',
                                   title=None, annotate=True,
                                   figsize=None, font_sizes=None):
    """Row percentages of a label agreement table.

    Parameters
    ----------
    counts : DataFrame
        Nuclei per pair of labels (rows: *row_label*, columns: *col_label*).
    row_label, col_label : str
        Axis titles: the names of the two label columns.
    title : str, optional
    annotate : bool
        Write each cell's percentage (cells under 0.5% are left blank).
    figsize : tuple, optional
    font_sizes : dict, optional

    Returns
    -------
    matplotlib Figure, or None for an empty table.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if counts is None or counts.empty:
        return None
    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    values = counts.to_numpy(float)
    totals = values.sum(axis=1, keepdims=True)
    pct = np.divide(values * 100, totals, out=np.zeros_like(values), where=totals > 0)
    n_rows, n_cols = pct.shape

    fig, ax = plt.subplots(figsize=figsize or (2.5 + 0.45 * n_cols, 2.0 + 0.32 * n_rows),
                           layout='constrained')
    image = ax.imshow(pct, cmap=sequential_cmap(), vmin=0, vmax=100, aspect='auto')
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([str(c) for c in counts.columns], rotation=45, ha='left',
                       rotation_mode='anchor', fontsize=font_sizes['tick'])
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([str(r) for r in counts.index], fontsize=font_sizes['tick'])
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which='minor', color='white', linewidth=1.0)
    ax.tick_params(which='both', length=0)
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position('top')
    for side in ax.spines.values():
        side.set_visible(False)
    ax.set_ylabel(row_label, fontsize=font_sizes['axis_label'])
    ax.set_xlabel(col_label, fontsize=font_sizes['axis_label'])

    if annotate:
        for i in range(n_rows):
            for j in range(n_cols):
                v = pct[i, j]
                if v < 0.5:
                    continue
                ax.text(j, i, f"{v:.0f}", ha='center', va='center',
                        fontsize=font_sizes['annotation'],
                        color='white' if v > 55 else FG)

    bar = fig.colorbar(image, ax=ax, fraction=0.04, pad=0.02, aspect=25)
    bar.set_label(f'{row_label} nuclei (%)', fontsize=font_sizes['colorbar_label'], color=FG)
    bar.ax.tick_params(labelsize=font_sizes['colorbar_tick'])
    bar.outline.set_visible(False)
    if title:
        fig.suptitle(title, fontsize=font_sizes['title'], fontweight='bold', x=0.02, ha='left')
    return fig
