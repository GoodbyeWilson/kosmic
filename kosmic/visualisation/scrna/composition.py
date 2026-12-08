"""
Cell-Type Composition
=====================
The percentage of cells of each type in each group (condition, sample or
study), as 100% stacked bars.
"""

import numpy as np
import pandas as pd

from kosmic.visualisation.labels import draw_bracket


def composition_counts(cell_types, groups, group_order=None):
    """Number of cells of each type within each group.

    Returns a DataFrame with one row per group (in *group_order* when
    given; groups with no cells are left out) and one column per cell type.
    """
    counts = pd.crosstab(pd.Series(np.asarray(groups), name='group'),
                         pd.Series(np.asarray(cell_types), name='cell_type'))
    if group_order is not None:
        counts = counts.reindex([g for g in group_order if g in counts.index])
    return counts


def percentages(counts):
    """Each row of *counts* (from ``composition_counts``) as percentages
    summing to 100. Columns run from the most to the least abundant type
    overall (the mean of the groups' percentages, so each group counts
    equally)."""
    pct = counts.div(counts.sum(axis=1), axis=0) * 100
    return pct[pct.mean().sort_values(ascending=False).index]


def composition_table(cell_types, groups, group_order=None):
    """Percentage of each cell type within each group: one row per group
    (in *group_order* when given), one column per cell type, rows summing
    to 100, columns from the most to the least abundant type."""
    return percentages(composition_counts(cell_types, groups, group_order))


def create_composition_plot(pct, colours, *, blocks=None, bar_labels=None, bar_counts=None,
                            unit='Cells', title='Cell-type composition',
                            figsize=None, font_sizes=None):
    """100% stacked bars of *pct* (from ``composition_table``), one bar per
    row, the most abundant type at the bottom.

    *colours* maps each cell type to its colour. *blocks* is an optional
    list of (label, n_bars) bracketing consecutive bars, such as samples
    grouped by condition. *bar_labels* replaces the row names under the
    bars, and *bar_counts* (one number per bar) adds the number of cells
    under each label. *unit* names what was counted ('Cells' or 'Nuclei')
    on the y axis. The legend lists the types in stack order, top first.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    n = len(pct)
    many = n > 12
    fig, ax = plt.subplots(figsize=figsize or ((min(3 + 0.18 * n, 16), 6) if many
                                               else (4.0 + 0.9 * n, 6)))
    x = np.arange(n)
    bottom = np.zeros(n)
    for ct in pct.columns:
        v = pct[ct].to_numpy(dtype=float)
        ax.bar(x, v, bottom=bottom, width=0.85 if many else 0.75, color=colours[ct],
               edgecolor='white', linewidth=0 if many else 0.5, label=ct)
        bottom += v

    labels = [str(v) for v in (pct.index if bar_labels is None else bar_labels)]
    if bar_counts is not None:
        # Rotated labels read along one line; upright ones stack the count.
        sep = ' ' if many else '\n'
        labels = [f'{lab}{sep}{"(" if many else ""}{int(c):,}{")" if many else ""}'
                  for lab, c in zip(labels, bar_counts)]
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=90 if many else 0,
                       fontsize=font_sizes['tick'] * (0.75 if many else 1))
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(0, 100)
    ax.set_ylabel(f'{unit} (%)', fontsize=font_sizes['axis_label'])
    ax.tick_params(axis='y', labelsize=font_sizes['tick'])
    ax.tick_params(axis='x', length=0)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)

    pad = 6
    if blocks:
        start = 0
        for label, size in blocks:
            draw_bracket(ax, start, start + size - 1, label,
                         fontsize=font_sizes['axis_label'])
            start += size
        pad = font_sizes['axis_label'] * 2 + 8
    ax.set_title(title, fontsize=font_sizes['title'], fontweight='bold', pad=pad)

    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], loc='center left', bbox_to_anchor=(1.02, 0.5),
              frameon=False, fontsize=font_sizes['legend'], handlelength=1.0,
              handleheight=1.0, labelspacing=0.5)
    fig.tight_layout()
    return fig
