"""
UpSet plot
==========
Which items (genes) each of several sets (methods, studies) contains, and
how the sets overlap, for more sets than a Venn diagram can show.

This is an implementation of the UpSet plot (Lex A, Gehlenborg N,
Strobelt H, Vuillemot R, Pfister H. UpSet: visualization of intersecting
sets. IEEE Trans Vis Comput Graph 2014;20:1983-92), following the
conventions of its R package UpSetR (Conway JR, Lex A, Gehlenborg N.
UpSetR: an R package for the visualization of intersecting sets and their
properties. Bioinformatics 2017;33:2938-40):

- each column is an exclusive intersection: the items in exactly the sets
  marked by the filled dots below it, and in no other set shown, so every
  item is counted in one column only;
- the bar above a column is the number of those items, and the bars on
  the left are each set's size;
- columns are ordered by degree (the number of sets), most first, then by
  size, largest first, unless an order is given.

It is drawn with matplotlib in the KOSMIC house style rather than with
the Python package upsetplot, whose count labels fail with the
matplotlib version KOSMIC uses. Its intersection counts were checked
against upsetplot's on real data and are identical.

:func:`intersections` counts the intersections; :func:`create_upset_plot`
draws them. The Methods Comparison's UpSet page draws the genes each
method calls, and the Meta-Analysis Study UpSet page the genes each study
calls significant.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from kosmic.visualisation.style import AXIS_COLOR, FG, MISSING_COLOR

#: Every label, count and title is black, as the axis lines are.
TEXT_COLOR = AXIS_COLOR


def intersections(sets: dict, order=None) -> pd.DataFrame:
    """The non-empty intersections of 'sets', or those in 'order'.

    Parameters
    ----------
    sets : dict
        ``{set name: set of items}``, in the order of the matrix rows.
    order : list of tuple, optional
        Intersections to show, each a tuple of set names, in this order;
        those with no items are kept (an empty column), so several plots
        can share one order. Default: every non-empty intersection, the
        most sets first, then the most items.

    Returns
    -------
    DataFrame
        One row per intersection: 'members' (tuple of set names, in the
        order of 'sets'), 'degree', 'size' and 'items' (sorted list).
    """
    names = list(sets)
    found: dict = {}
    for item in set().union(*sets.values()) if sets else ():
        key = tuple(n for n in names if item in sets[n])
        found.setdefault(key, []).append(item)
    if order is None:
        keys = sorted(found, key=lambda k: (-len(k), -len(found[k]), [names.index(n) for n in k]))
    else:
        keys = [tuple(n for n in names if n in set(k)) for k in order]
    rows = [{'members': k, 'degree': len(k), 'size': len(found.get(k, ())),
             'items': sorted(found.get(k, ()), key=str)} for k in keys]
    return pd.DataFrame(rows, columns=['members', 'degree', 'size', 'items'])


def create_upset_plot(sets: dict, order=None, colour=FG, bar_colours=None, title=None,
                      bar_label='Genes', set_label='Genes called', figsize=None,
                      font_sizes=None):
    """UpSet plot of 'sets'.

    Parameters
    ----------
    sets : dict
        ``{label: set of items}``, top to bottom in the matrix.
    order : list of tuple, optional
        The intersections and their order (see :func:`intersections`).
    colour : colour
        The bars' colour.
    bar_colours : callable, optional
        ``members -> colour or None``: a colour for an intersection's bar
        (None keeps 'colour').
    title : str, optional
    bar_label, set_label : str
        The intersection bars' and the set-size bars' axis labels.
    figsize : tuple, optional
    font_sizes : dict, optional

    Returns
    -------
    matplotlib Figure, or None when no set has an item.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    table = intersections(sets, order)
    if not sets or table.empty or not any(len(s) for s in sets.values()):
        return None
    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    names = list(sets)
    n_cols, n_rows = len(table), len(names)
    comma = FuncFormatter(lambda v, _p: f"{int(v):,}")

    fig = plt.figure(figsize=figsize or (max(4.0, 2.2 + 0.3 * n_cols), 2.6 + 0.3 * n_rows),
                     layout='constrained')
    fig.get_layout_engine().set(h_pad=0.01, w_pad=0.01, hspace=0.0, wspace=0.0)
    # The set-size panel takes a fixed share: about four matrix columns.
    grid = fig.add_gridspec(2, 2, width_ratios=[min(6, max(3, n_cols / 4)), n_cols],
                            height_ratios=[2, max(n_rows, 1) * 0.3])
    bars_ax = fig.add_subplot(grid[0, 1])
    matrix_ax = fig.add_subplot(grid[1, 1], sharex=bars_ax)
    sizes_ax = fig.add_subplot(grid[1, 0], sharey=matrix_ax)

    x = np.arange(n_cols)
    fills = [((bar_colours(m) if bar_colours else None) or colour) for m in table['members']]
    bars = bars_ax.bar(x, table['size'], width=0.7, color=fills, linewidth=0)
    labels = [f"{int(v):,}" if v else '' for v in table['size']]
    bars_ax.bar_label(bars, labels=labels, padding=1.5, fontsize=font_sizes['annotation'],
                      color=TEXT_COLOR, rotation=90 if n_cols > 20 else 0)
    bars_ax.set_ylabel(bar_label, fontsize=font_sizes['axis_label'], fontweight='bold',
                       color=TEXT_COLOR)
    bars_ax.yaxis.set_major_formatter(comma)
    bars_ax.yaxis.set_major_locator(MaxNLocator(4, integer=True))
    bars_ax.set_ylim(0, max(int(table['size'].max()), 1) * 1.15)   # bars sit on the x-axis
    bars_ax.tick_params(axis='x', bottom=False, labelbottom=False)
    bars_ax.tick_params(axis='y', labelsize=font_sizes['tick'], labelcolor=TEXT_COLOR)
    for side in ('top', 'right'):
        bars_ax.spines[side].set_visible(False)

    # Rows top to bottom: the first set at y = 0, drawn at the top.
    # Dot diameter in points: as large as fits a column of the default width.
    marker = 7.0 if n_cols <= 40 else 5.0
    # One dot per position, grey or dark (never one drawn over another), and
    # one line per column joining its dark dots, drawn in front of them.
    on = np.zeros((n_rows, n_cols), bool)
    for j, members in enumerate(table['members']):
        rows = [names.index(m) for m in members]
        on[rows, j] = True
        if len(rows) > 1:
            matrix_ax.plot([j, j], [min(rows), max(rows)], color=FG, linewidth=1.5, zorder=4,
                           solid_capstyle='butt')
    yy, xx = np.nonzero(~on)
    matrix_ax.scatter(xx, yy, s=marker ** 2, color=MISSING_COLOR, linewidths=0, zorder=3)
    yy, xx = np.nonzero(on)
    matrix_ax.scatter(xx, yy, s=marker ** 2, color=FG, linewidths=0, zorder=3)
    matrix_ax.set_ylim(n_rows - 0.5, -0.5)
    matrix_ax.set_xlim(-0.6, n_cols - 0.4)
    matrix_ax.tick_params(axis='both', length=0, labelbottom=False, labelleft=False)
    for side in matrix_ax.spines.values():
        side.set_visible(False)

    set_sizes = [len(sets[n]) for n in names]
    sizes_ax.barh(range(n_rows), set_sizes, height=0.6, color=colour, linewidth=0)
    sizes_ax.invert_xaxis()
    sizes_ax.set_yticks(range(n_rows))
    sizes_ax.set_yticklabels(names, fontsize=font_sizes['tick'], color=TEXT_COLOR)
    sizes_ax.yaxis.tick_right()
    sizes_ax.tick_params(axis='y', length=0, pad=6)
    sizes_ax.tick_params(axis='x', labelsize=font_sizes['tick'], labelcolor=TEXT_COLOR)
    sizes_ax.xaxis.set_major_formatter(comma)
    sizes_ax.xaxis.set_major_locator(MaxNLocator(2, integer=True))
    sizes_ax.set_xlabel(set_label, fontsize=font_sizes['axis_label'], fontweight='bold',
                        color=TEXT_COLOR)
    for side in ('top', 'left', 'right'):
        sizes_ax.spines[side].set_visible(False)

    fig.add_subplot(grid[0, 0]).set_axis_off()
    if title:
        fig.suptitle(title, fontsize=font_sizes['title'], fontweight='bold', x=0.02, ha='left',
                     color=TEXT_COLOR)
    return fig
