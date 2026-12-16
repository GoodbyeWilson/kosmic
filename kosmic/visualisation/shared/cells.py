"""
Heatmap cells
=============
Draw a heatmap as one filled rectangle per cell, separated by a gap.

A heatmap drawn with ``imshow`` is saved as one raster image, and white grid
lines drawn over it only look like gaps: in a vector editor the cells cannot
be selected or recoloured one by one. :func:`draw_cells` adds each cell as its
own rectangle, so a PDF or SVG export holds one path per cell, and the space
between cells is empty rather than covered.

The gap is a fixed width in points. Converting it to data units needs the
axes' final size, so call :func:`draw_cells` after everything else (labels,
colour bar, titles) has been added: it lays the figure out once, adds the
cells, and then keeps that layout.
"""

import numpy as np

from kosmic.visualisation.style import MISSING_COLOR

#: Space between neighbouring cells, in points.
CELL_GAP_PT = 1.5


def set_cell_limits(ax, n_rows, n_cols):
    """Axis limits for an *n_rows* x *n_cols* grid of unit cells centred on
    whole numbers, the first row at the top (as ``imshow`` places them)."""
    ax.set_xlim(-0.5, n_cols - 0.5)
    ax.set_ylim(n_rows - 0.5, -0.5)


def draw_cells(fig, ax, values, cmap, norm, gap_pt=CELL_GAP_PT, missing_color=MISSING_COLOR):
    """Add one rectangle per cell of *values* to *ax*.

    Parameters
    ----------
    fig, ax : matplotlib Figure and Axes
        The axes' limits must already be set (``set_cell_limits``).
    values : 2-D array
        Rows top to bottom, columns left to right; NaN cells are drawn in
        *missing_color*.
    cmap, norm : matplotlib Colormap and Normalize
        Colour of each finite value.
    gap_pt : float
        Space between neighbouring cells, in points.

    Returns
    -------
    list of matplotlib.patches.Rectangle
        The cells, row by row.
    """
    from matplotlib.patches import Rectangle

    values = np.asarray(values, dtype=float)
    # Lay the figure out so the axes have their final size, then keep that
    # layout: cells added later would otherwise shift the gap's size.
    fig.canvas.draw()
    fig.set_layout_engine('none')
    box = ax.get_window_extent()
    gap = gap_pt * fig.dpi / 72
    gx = gap * np.ptp(ax.get_xlim()) / box.width if box.width else 0.0
    gy = gap * np.ptp(ax.get_ylim()) / box.height if box.height else 0.0
    gx, gy = min(gx, 0.5), min(gy, 0.5)

    cells = []
    for i, row in enumerate(values):
        for j, v in enumerate(row):
            colour = cmap(norm(v)) if np.isfinite(v) else missing_color
            rect = Rectangle((j - 0.5 + gx / 2, i - 0.5 + gy / 2), 1 - gx, 1 - gy,
                             facecolor=colour, edgecolor='none', linewidth=0, zorder=1)
            ax.add_patch(rect)
            cells.append(rect)
    return cells
