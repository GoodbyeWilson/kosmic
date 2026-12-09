"""
Study Agreement (Vote Levels)
=============================
Genes by the number of studies that call them significant in the same
direction (0/k ... k/k), split into up- and down-regulated, with genes
called up in one study and down in another as a separate 'conflict' bar.
Optionally hatches, in each bar, the genes a pooling method calls
significant. The same chart draws direction agreement (genes significant in
one study only, by how many other studies share the direction), and
'create_agreement_by_cell_type_plot' either view for every cell type at once.
"""

import numpy as np

from kosmic.visualisation.style import DOWN_COLOR, FG, FG_SECONDARY, NS_COLOR, UP_COLOR


VOTES_XLABEL = 'Studies significant in the same direction (FDR < 0.05)'
#: The x axis of the figure for all cell types: each bar is 100% of its genes.
AGREEMENT_XLABEL = 'Proportion of genes belonging to group'


def create_vote_levels_plot(levels, title='Study agreement', significant_label=None,
                            figsize=None, font_sizes=None, xlabel=VOTES_XLABEL,
                            subtitle=None, direction_labels=('Up', 'Down')):
    """Bar chart of genes per agreement level.

    Parameters
    ----------
    levels : DataFrame
        From 'kosmic.meta_analysis.pooling.vote_count.vote_levels': one row
        per level with 'up', 'down', 'total' and optionally 'significant'.
    title : str
    significant_label : str, optional
        Legend label for the hatched 'significant' bars (e.g. 'REML FDR <
        0.05'); drawn only when given and the column is present.
    figsize : tuple, optional
    font_sizes : dict, optional
    xlabel : str
        The levels' axis label; the direction agreement view passes its own.
    subtitle : str, optional
        A smaller line under the title, such as the genes counted.
    direction_labels : (str, str)
        Legend labels for the up and down parts of each bar.

    Returns
    -------
    matplotlib Figure, or None for an empty table.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    if levels is None or levels.empty:
        return None
    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    labels = [str(lv) for lv in levels.index]
    x = np.arange(len(labels))
    conflict = np.array([lv == 'conflict' for lv in labels])
    up = levels['up'].to_numpy(float)
    down = levels['down'].to_numpy(float)
    total = levels['total'].to_numpy(float)
    # The 0/k bar has no direction; draw its total in grey like conflicts.
    neutral = conflict | ((up + down) == 0)

    fig, ax = plt.subplots(figsize=figsize or (max(1.3 + 0.9 * len(labels), 7.0), 4.8))
    width = 0.7
    up_label, down_label = direction_labels
    ax.bar(x[~neutral], down[~neutral], width, color=DOWN_COLOR, edgecolor=FG,
           linewidth=0.6, label=down_label)
    ax.bar(x[~neutral], up[~neutral], width, bottom=down[~neutral], color=UP_COLOR,
           edgecolor=FG, linewidth=0.6, label=up_label)
    ax.bar(x[neutral], total[neutral], width, color=NS_COLOR, edgecolor=FG,
           linewidth=0.6)

    handles = [Patch(facecolor=UP_COLOR, edgecolor=FG, label=up_label),
               Patch(facecolor=DOWN_COLOR, edgecolor=FG, label=down_label)]
    if neutral.any():
        handles.append(Patch(facecolor=NS_COLOR, edgecolor=FG, label='None / conflict'))
    if significant_label and 'significant' in levels.columns:
        ax.bar(x, levels['significant'].to_numpy(float), width * 0.45,
               facecolor='none', edgecolor='black', hatch='///', linewidth=0.9)
        handles.append(Patch(facecolor='none', edgecolor='black', hatch='///',
                             label=significant_label))

    top = total.max() if len(total) else 0
    for xi, t in zip(x, total):
        ax.text(xi, t + top * 0.01, f'{int(t):,}', ha='center', va='bottom',
                fontsize=font_sizes['tick'])
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=font_sizes['tick'])
    ax.set_ylim(0, top * 1.12 if top else 1)
    ax.set_title(title, fontsize=font_sizes['title'], fontweight='bold',
                 pad=font_sizes['tick'] * 2.2 if subtitle else 6)
    if subtitle:
        ax.text(0.5, 1.015, subtitle, transform=ax.transAxes, ha='center', va='bottom',
                fontsize=font_sizes['tick'], color=FG)
    ax.set_xlabel(xlabel, fontsize=font_sizes['axis_label'], fontweight='bold')
    ax.set_ylabel('Genes', fontsize=font_sizes['axis_label'], fontweight='bold')
    ax.tick_params(direction='out', labelsize=font_sizes['tick'])
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.legend(handles=handles, frameon=False, fontsize=font_sizes['tick'])
    fig.tight_layout()
    return fig


#: One colour per level, fewest studies agreeing (light) to most (dark), as
#: a sequential scale; opposite directions in a hue of their own.
_LEVEL_COLOURS = ['#e6e6e6', '#b6d5f8', '#84b9f3', '#338ced', '#0f4a96']
_CONFLICT_COLOUR = '#f2a600'


def _level_colours(n):
    """'n' colours light to dark: the five above, or a blue scale for more."""
    if n <= len(_LEVEL_COLOURS):
        return _LEVEL_COLOURS[len(_LEVEL_COLOURS) - n:]
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list('levels', _LEVEL_COLOURS)
    return [cmap(i / (n - 1)) for i in range(n)]


def _blue_levels(n):
    """'n' blues light to dark, without the grey: for the levels of genes
    significant in at least one study, beside a grey 0 level."""
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list('blues', _LEVEL_COLOURS[1:])
    return [cmap(i / (n - 1)) if n > 1 else _LEVEL_COLOURS[-1] for i in range(n)]


#: The smallest share (%) of a bar whose segment is labelled with its value.
_MIN_LABELLED_PERCENT = 4


def _is_dark(colour) -> bool:
    """Whether white text reads better than dark text on 'colour'."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(colour)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.45


def create_agreement_by_cell_type_plot(table, view='votes', title=None,
                                       figsize=None, font_sizes=None, note=None,
                                       by_method=False):
    """Study agreement for several cell types: one bar per cell type, split
    into levels as a percentage of its genes, each level labelled with its
    percentage where the segment is wide enough.

    Parameters
    ----------
    table : DataFrame
        From 'kosmic.meta_analysis.saved.agreement_by_cell_type': indexed by
        cell type (top to bottom), with 'genes', 'significant' and one column
        per level.
    view : 'votes' or 'direction'
        'votes': all the run's genes ('genes'), by the studies significant
        in the same direction, from none to all, then opposite directions.
        'direction': genes significant in one study only ('significant'), by
        the other studies changing them in the same direction.
    title : str, optional
    figsize : tuple, optional
    font_sizes : dict, optional
    note : str, optional
        A line under the x axis label, such as the meta-analysis method the
        bars count.
    by_method : bool
        In the 'votes' view, with the table's 'by method' columns: each bar
        is the genes a meta-analysis method calls significant ('by method'),
        by vote level ('<level> by method'), so 0 of k is the genes the
        method calls that no study does. Opposite directions is drawn only
        when the method calls such a gene in some cell type.

    Returns
    -------
    matplotlib Figure, or None for an empty table.
    """
    import re

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if table is None or table.empty:
        return None
    if font_sizes is None:
        from kosmic.visualisation import default_font_sizes
        font_sizes = default_font_sizes()

    levels = [c for c in table.columns if re.fullmatch(r'\d+/\d+', str(c))]
    k = int(str(levels[-1]).split('/')[1])
    suffix = ''
    if view == 'votes':
        columns = levels + ['conflict']
        labels = [lv.split('/')[0] for lv in levels] + ['Opposite directions']
        colours = [_LEVEL_COLOURS[0]] + _blue_levels(len(levels) - 1) + [_CONFLICT_COLOUR]
        legend_title = 'Studies with the gene significant in the same direction'
        whole = 'genes'
        if by_method and 'by method' in table.columns:
            suffix, whole = ' by method', 'by method'
            if not (table['conflict by method'] > 0).any():
                columns, labels, colours = columns[:-1], labels[:-1], colours[:-1]
    else:
        columns = levels
        labels = [lv.split('/')[0] for lv in levels]
        colours = _level_colours(len(levels))
        legend_title = f'Other studies (of {k}) changing the gene in the same direction'
        whole = 'significant'

    data = table.iloc[::-1]                               # first row at the top
    n = data[whole].to_numpy(float)
    safe = np.where(n > 0, n, 1)
    percent = {c: data[f'{c}{suffix}'].to_numpy(float) / safe * 100 for c in columns}
    names = list(data.index)

    fig, ax = plt.subplots(figsize=figsize or (7.0, 1.3 + 0.3 * len(data)))
    y = np.arange(len(data))
    left = np.zeros(len(data))
    for column, label, colour in zip(columns, labels, colours):
        width = percent[column]
        bars = ax.barh(y, width, left=left, height=0.72, color=colour,
                       linewidth=0, label=label)
        ax.bar_label(bars, labels=[f"{p:.0f}%" if p >= _MIN_LABELLED_PERCENT else ''
                                   for p in width],
                     label_type='center', fontsize=font_sizes['tick'] - 2,
                     color='white' if _is_dark(colour) else FG)
        left += width

    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=font_sizes['tick'])
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(['0%', '25%', '50%', '75%', '100%'], fontsize=font_sizes['tick'])
    ax.set_xlabel(AGREEMENT_XLABEL, fontsize=font_sizes['tick'])
    ax.tick_params(axis='y', length=0)
    for side in ('top', 'right', 'left'):
        ax.spines[side].set_visible(False)
    ax.legend(title=legend_title, ncol=len(columns), loc='lower left',
              bbox_to_anchor=(0, 1.0), frameon=False, fontsize=font_sizes['tick'] - 1,
              title_fontsize=font_sizes['tick'] - 1, handlelength=1.2,
              columnspacing=0.8, alignment='left')
    if note:
        ax.annotate(note, xy=(0.5, 0), xycoords=ax.xaxis.label, xytext=(0, -4),
                    textcoords='offset points', ha='center', va='top',
                    fontsize=font_sizes['tick'] - 2, color=FG_SECONDARY)
    if title:
        fig.suptitle(title, fontsize=font_sizes['title'], fontweight='bold', x=0.02,
                     ha='left')
    fig.tight_layout()
    return fig
