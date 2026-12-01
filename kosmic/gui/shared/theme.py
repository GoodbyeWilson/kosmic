# Centralised dark / light theming via QPalette + a generated global QSS.
from enum import Enum
from PyQt6.QtCore import QEvent, QObject, QSettings
from PyQt6.QtGui import QPalette, QColor
from PyQt6.QtWidgets import (
    QApplication, QComboBox, QDoubleSpinBox, QSizePolicy, QSpinBox, QWidget,
)
import re

from kosmic import DEFAULT_BASE_FONT_SIZE, DEFAULT_EXPORT_DPI, UI_FONT_SCALE
from kosmic.gui.shared import tokens as T


class ThemeMode(Enum):
    DARK = "dark"
    LIGHT = "light"


# Color palettes

DARK_COLORS = {
    # Backgrounds: slate, a little blue in the greys (ADR-020 section 4).
    'bg_primary': '#1b1e23',
    'bg_secondary': '#22262c',
    'bg_tertiary': '#2a2f36',
    'bg_hover': '#2c3139',
    'bg_active': '#353b44',
    # Recessed, not raised: inputs sit at bg_primary against the
    # bg_secondary chrome, so the border does the work.
    'bg_input': '#1b1e23',
    'bg_card': '#2a2f36',
    # Buttons: their own fill and a visible border, so a button on a
    # card (bg_card) still reads as a button.
    'button_bg': '#363d47',
    'button_hover': '#414955',
    'button_border': '#4f5764',

    # Foregrounds
    'fg_primary': '#d3d7dd',
    'fg_secondary': '#8b929b',
    'fg_tertiary': '#6b727b',
    'fg_inverse': '#ffffff',

    # Accents
    'accent_primary': '#007acc',
    'accent_hover': '#1c8ad6',
    'accent_active': '#0e639c',

    # Semantic
    'success': '#4ec9b0',
    'warning': '#ce9178',
    'error': '#f48771',
    'info': '#4fc1ff',

    # Borders: quieter than the old #3e3e42 on #252526.
    'border': '#353b44',
    'border_focus': '#007acc',
    'divider': '#2a2f36',

    # Plot colors (semantic, used across all charts)
    'plot_upregulated': '#e05252',
    'plot_downregulated': '#5288e0',
    'plot_insignificant': '#666666',
    'plot_control': '#4A9BD9',
    'plot_disease': '#D95A5A',
    'plot_bg': '#1b1e23',
    'plot_fg': '#d3d7dd',
    'plot_dot': 'rgba(255, 255, 255, 180)',
}

LIGHT_COLORS = {
    # Backgrounds  (aligned with Adobe Illustrator lightest)
    'bg_primary': '#ffffff',
    'bg_secondary': '#f0f0f0',
    'bg_tertiary': '#e4e4e4',
    'bg_hover': '#e0e0e0',
    'bg_active': '#d4d4d4',
    'bg_input': '#ffffff',
    'bg_card': '#ffffff',
    'button_bg': '#f3f4f6',
    'button_hover': '#e6e8ec',
    'button_border': '#aeb4bd',

    # Foregrounds
    'fg_primary': '#333333',
    'fg_secondary': '#505050',
    'fg_tertiary': '#6e6e6e',
    'fg_inverse': '#ffffff',

    # Accents
    'accent_primary': '#0078d4',
    'accent_hover': '#106ebe',
    'accent_active': '#005a9e',

    # Semantic
    'success': '#107c10',
    'warning': '#ca5010',
    'error': '#d13438',
    'info': '#0078d4',

    # Borders
    'border': '#c9c9c9',
    'border_focus': '#0078d4',
    'divider': '#c9c9c9',

    # Plot colors (semantic, used across all charts)
    'plot_upregulated': '#cc3333',
    'plot_downregulated': '#3366cc',
    'plot_insignificant': '#888888',
    'plot_control': '#3498DB',
    'plot_disease': '#E74C3C',
    'plot_bg': '#ffffff',
    'plot_fg': '#333333',
    'plot_dot': 'rgba(80, 80, 80, 150)',
}

_current_mode: ThemeMode = ThemeMode.DARK


def get_current_mode() -> ThemeMode:
    """Return the current theme mode."""
    return _current_mode


def get_color(key: str) -> str:
    """Return a single colour value for the current theme."""
    colors = DARK_COLORS if _current_mode == ThemeMode.DARK else LIGHT_COLORS
    return colors.get(key, '#000000')


def tint(hex_colour: str, alpha: float) -> str:
    """``rgba(...)`` of a '#rrggbb' colour at ``alpha``: a chip or highlight
    that takes its hue from the palette."""
    h = hex_colour.lstrip('#')
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return f"rgba({r}, {g}, {b}, {round(alpha * 255)})"


def get_colors() -> dict:
    """Return the full colour dictionary for the current theme."""
    return DARK_COLORS if _current_mode == ThemeMode.DARK else LIGHT_COLORS


def style_pg_plot(plot_widget, title: str = '', left_label: str = '',
                  bottom_label: str = ''):
    """Apply the current theme to a pyqtgraph PlotWidget.

    Call this after creating a pg.PlotWidget to match the app theme.
    Reads font sizes from plot settings so the user's base font is respected.
    All labels are linked to the Plot settings base font size.
    """
    from PyQt6.QtGui import QFont

    bg = get_color('bg_primary')
    fg = get_color('fg_primary')
    fg2 = get_color('fg_secondary')
    border = get_color('border')
    fs = get_font_sizes()

    plot_widget.setBackground(bg)

    # Axis styling with themed tick font
    tick_font = QFont()
    tick_font.setPointSizeF(fs['tick'])
    for axis_name in ('bottom', 'left', 'top', 'right'):
        ax = plot_widget.getAxis(axis_name)
        ax.setPen(border)
        ax.setTextPen(fg2)
        ax.setTickFont(tick_font)

    title_size = f'{fs["title"]:.0f}pt'
    label_size = f'{fs["axis_label"]:.0f}pt'
    if title:
        plot_widget.setTitle(title, color=fg, size=title_size)
    if left_label:
        plot_widget.setLabel('left', left_label, color=fg2, size=label_size)
    if bottom_label:
        plot_widget.setLabel('bottom', bottom_label, color=fg2, size=label_size)

    # Title colour and size for future setTitle calls
    plot_widget.getPlotItem().titleLabel.opts['color'] = fg
    plot_widget.getPlotItem().titleLabel.opts['size'] = title_size


def style_mpl_plot(fig, ax, title: str = '', left_label: str = '',
                   bottom_label: str = ''):
    """Apply the current theme to a matplotlib Figure + Axes pair.

    Mirror of 'style_pg_plot' for matplotlib-backed plots. Sets
    background, spine and tick colours, and label fonts from the user's
    plot-settings base font size. Pass either a single ax or an iterable.
    """
    bg = get_color('bg_primary')
    fg = get_color('fg_primary')
    fg2 = get_color('fg_secondary')
    border = get_color('border')
    fs = get_font_sizes()

    fig.patch.set_facecolor(bg)

    axes = ax if hasattr(ax, '__iter__') else [ax]
    for axis in axes:
        axis.set_facecolor(bg)
        for spine in axis.spines.values():
            spine.set_edgecolor(border)
        axis.tick_params(colors=fg2, labelsize=fs['tick'])
        axis.xaxis.label.set_color(fg2)
        axis.yaxis.label.set_color(fg2)
        if title:
            axis.set_title(title, color=fg, fontsize=fs['title'])
        if left_label:
            axis.set_ylabel(left_label, color=fg2, fontsize=fs['axis_label'])
        if bottom_label:
            axis.set_xlabel(bottom_label, color=fg2,
                            fontsize=fs['axis_label'])


def get_font_sizes() -> dict:
    """Return a dict of named font sizes based on the user's base font setting.

    Keys: title, suptitle, axis_label, tick, legend, annotation,
    colorbar_label, colorbar_tick, base.  Uses the same ratios as
    'kosmic.visualisation.default_font_sizes()'.
    """
    from kosmic.visualisation import default_font_sizes
    base = int(QSettings("KOSMIC", "KOSMIC").value(
        "plot/base_font_size", DEFAULT_BASE_FONT_SIZE))
    return default_font_sizes(base)


def get_plot_settings() -> dict:
    """Read global plot settings from QSettings.

    Returns dict with all plot configuration including font_sizes,
    export_dpi, and per-plot-type settings (heatmap, volcano, bar, dotplot).
    """
    s = QSettings("KOSMIC", "KOSMIC")
    return {
        'export_dpi': int(s.value("plot/export_dpi", DEFAULT_EXPORT_DPI)),
        'font_sizes': get_font_sizes(),
        # Heatmap
        'heatmap_cmap': s.value("plot/heatmap_cmap", "viridis"),
        'heatmap_vmin': float(s.value("plot/heatmap_vmin", 5)),
        'heatmap_vmax': float(s.value("plot/heatmap_vmax", 95)),
        # Volcano
        'volcano_color_scheme': int(s.value("plot/volcano_color_scheme", 0)),
        'volcano_point_size': int(s.value("plot/volcano_point_size", 9)),
        'volcano_max_labels': int(s.value("plot/volcano_max_labels", 10)),
    }


def get_export_dpi() -> int:
    """Return the user-configured export DPI."""
    return int(QSettings("KOSMIC", "KOSMIC").value("plot/export_dpi", DEFAULT_EXPORT_DPI))




def get_palette() -> QPalette:
    """Build a QPalette for the current theme."""
    c = get_colors()
    palette = QPalette()

    palette.setColor(QPalette.ColorRole.Window, QColor(c['bg_secondary']))
    palette.setColor(QPalette.ColorRole.WindowText, QColor(c['fg_primary']))
    palette.setColor(QPalette.ColorRole.Base, QColor(c['bg_input']))
    palette.setColor(QPalette.ColorRole.AlternateBase, QColor(c['bg_tertiary']))
    palette.setColor(QPalette.ColorRole.ToolTipBase, QColor(c['bg_primary']))
    palette.setColor(QPalette.ColorRole.ToolTipText, QColor(c['fg_primary']))
    palette.setColor(QPalette.ColorRole.Text, QColor(c['fg_primary']))
    palette.setColor(QPalette.ColorRole.Button, QColor(c['bg_tertiary']))
    palette.setColor(QPalette.ColorRole.ButtonText, QColor(c['fg_primary']))
    palette.setColor(QPalette.ColorRole.BrightText, QColor(c['error']))
    palette.setColor(QPalette.ColorRole.Link, QColor(c['accent_primary']))
    palette.setColor(QPalette.ColorRole.Highlight, QColor(c['accent_primary']))
    palette.setColor(QPalette.ColorRole.HighlightedText, QColor(c['fg_inverse']))

    palette.setColor(QPalette.ColorGroup.Disabled,
                     QPalette.ColorRole.WindowText, QColor(c['fg_tertiary']))
    palette.setColor(QPalette.ColorGroup.Disabled,
                     QPalette.ColorRole.Text, QColor(c['fg_tertiary']))
    palette.setColor(QPalette.ColorGroup.Disabled,
                     QPalette.ColorRole.ButtonText, QColor(c['fg_tertiary']))

    return palette


#: Explicit type ladder: source size -> shipped size, in px.
#:
#: The stylesheet grew ten distinct sizes (8, 10, 11, 12, 13, 14, 15, 16,
#: 21, 22) doing overlapping jobs -- 11px and 12px were both "small", 12px
#: and 13px were both "body", 14/15/16 were all "heading". Multiplying them
#: by a scale factor preserved that muddle and rounding made it worse, so
#: sizes one pixel apart ended up two or three apart.
#:
#: This collapses them onto six deliberate steps. Even 2px gaps at the
#: bottom where the eye notices small differences, wider jumps at the top.
_FONT_LADDER_PX = {
    8: 12, 10: 12, 11: 12,      # caption, secondary, footnotes
    12: 14, 13: 14,             # body -- the bulk of the app
    14: 16, 15: 16,             # emphasis, section + inline headings
    16: 18,                     # page headers
    21: 22, 22: 24,             # page titles, stat-tile numbers
}
#: No pt sizes remain in the sheet; kept so a stray one is not
#: silently left off the ladder.
_FONT_LADDER_PT: dict[int, int] = {}


def normalise_font_sizes(qss: str, scale: float = None) -> str:
    """Map every ``font-size`` in a stylesheet onto :data:`_FONT_LADDER_PX`.

    ``scale`` (default :data:`UI_FONT_SCALE`) is applied afterwards, so the
    ladder fixes the *relationships* and the config knob moves the whole
    thing up or down together. A size not on the ladder is scaled but
    otherwise left alone, so a new rule cannot silently vanish.

    Sizes never fall below 8px / 6pt.
    """
    if scale is None:
        scale = UI_FONT_SCALE

    def _remap(match: re.Match) -> str:
        value, unit = float(match.group(1)), match.group(2)
        ladder = _FONT_LADDER_PX if unit == 'px' else _FONT_LADDER_PT
        mapped = ladder.get(int(value), value) if value.is_integer() else value
        floor = 8.0 if unit == 'px' else 6.0
        return f"font-size: {max(round(mapped * scale), floor):g}{unit}"

    return re.sub(r"font-size:\s*([0-9.]+)(px|pt)", _remap, qss)


def get_stylesheet() -> str:
    """Generate the global QSS stylesheet for the current theme."""
    c = get_colors()

    return normalise_font_sizes(f"""
    /* === Base ============================================= */

    QWidget {{
        background-color: {c['bg_secondary']};
        color: {c['fg_primary']};
        font-size: 13px;
    }}

    /* === Scroll Areas ===================================== */

    QScrollArea {{
        background: transparent;
        border: none;
    }}

    QScrollArea > QWidget > QWidget {{
        background: transparent;
    }}

    /* === Group Boxes ====================================== */

    QGroupBox {{
        background-color: {c['bg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_MD}px;
        margin-top: 8px;
        padding: 8px 8px 6px 8px;
        font-weight: 600;
    }}

    QGroupBox::title {{
        subcontrol-origin: margin;
        subcontrol-position: top left;
        left: 12px;
        top: 0px;
        padding: 0 6px;
        background-color: {c['bg_secondary']};
        color: {c['fg_primary']};
        font-size: 13px;
        font-weight: 600;
    }}

    /* === Buttons ========================================== */

    QPushButton {{
        background-color: {c['button_bg']};
        color: {c['fg_primary']};
        border: 1px solid {c['button_border']};
        border-radius: {T.RADIUS_MD}px;
        padding: 0px {T.SPACE_MD}px;
        font-weight: 500;
    }}

    /* Framed buttons are CONTROL_HEIGHT tall (content + 1px borders). */
    QPushButton:!flat {{
        min-height: {T.CONTROL_HEIGHT - 2}px;
    }}

    /* Links, chips and toggles are text-sized, not control-sized. */
    QPushButton[role="link_accent"], QPushButton[role="flat_text"],
    QPushButton[role="row_action"], QPushButton[role="sidebar_link"],
    QPushButton[role="filter_chip"], QPushButton[role="metric_toggle"],
    QPushButton[role="toggle"], QPushButton[role="dataset_card"],
    QPushButton#ghost_button, QPushButton#tab_button,
    QPushButton#tutorial_btn, QPushButton#tutorial_btn_auto,
    QPushButton#tutorial_btn_primary, QPushButton#volcano_filter_btn {{
        min-height: 0px;
    }}

    QPushButton:hover {{
        background-color: {c['button_hover']};
        border-color: {c['accent_primary']};
    }}

    QPushButton:pressed {{
        background-color: {c['bg_active']};
    }}

    QPushButton:disabled {{
        background-color: {c['bg_secondary']};
        color: {c['fg_tertiary']};
        border-color: {c['border']};
    }}

    QPushButton:checked {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
        border-color: {c['accent_primary']};
    }}

    /* Primary action buttons */
    QPushButton#primary_button,
    QPushButton[role="primary"] {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
        border-color: {c['accent_primary']};
        font-weight: 600;
    }}

    QPushButton#primary_button:hover,
    QPushButton[role="primary"]:hover {{
        background-color: {c['accent_hover']};
        border-color: {c['accent_hover']};
    }}

    QPushButton#primary_button:pressed,
    QPushButton[role="primary"]:pressed {{
        background-color: {c['accent_active']};
        border-color: {c['accent_active']};
    }}

    /* The ID selector above outranks the generic
       'QPushButton:disabled', so without this a disabled primary
       button keeps its accent colour and reads as clickable. */
    QPushButton#primary_button:disabled,
    QPushButton#secondary_button:disabled,
    QPushButton[role="primary"]:disabled {{
        background-color: {c['bg_secondary']};
        color: {c['fg_tertiary']};
        border-color: {c['border']};
    }}

    /* === Inputs =========================================== */

    QLineEdit, QTextEdit, QPlainTextEdit {{
        background-color: {c['bg_input']};
        color: {c['fg_primary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        padding: 0px {T.SPACE_SM}px;
        selection-background-color: {c['accent_primary']};
    }}

    QLineEdit {{
        min-height: {T.CONTROL_HEIGHT - 2}px;
    }}

    QLineEdit:focus, QTextEdit:focus, QPlainTextEdit:focus {{
        border: 1px solid {c['border_focus']};
    }}

    QLineEdit:disabled, QTextEdit:disabled, QPlainTextEdit:disabled {{
        background-color: {c['bg_secondary']};
        color: {c['fg_tertiary']};
    }}

    QSpinBox, QDoubleSpinBox {{
        padding: 0px {T.SPACE_XS}px;
        min-height: {T.CONTROL_HEIGHT - 2}px;
    }}

    /* === ComboBox ========================================= */

    QComboBox {{
        background-color: {c['bg_input']};
        color: {c['fg_primary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        padding: 0px {T.SPACE_SM}px;
        min-height: {T.CONTROL_HEIGHT - 2}px;
    }}

    QComboBox:hover {{
        border-color: {c['accent_primary']};
    }}

    QComboBox:focus {{
        border-color: {c['border_focus']};
    }}

    QComboBox QAbstractItemView {{
        background-color: {c['bg_input']};
        color: {c['fg_primary']};
        border: 1px solid {c['border']};
        selection-background-color: {c['accent_primary']};
        selection-color: {c['fg_inverse']};
        outline: none;
    }}

    /* === Lists & Tables ================================== */

    /* One table style (ADR-020 rule 7): no gridlines and no alternating
       rows; a thin line under each row, a hover highlight. Row height is
       tokens.ROW_HEIGHT, set by the application style (style.py). */
    QListWidget, QTableWidget, QTableView {{
        background-color: {c['bg_input']};
        color: {c['fg_primary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        alternate-background-color: {c['bg_input']};
        gridline-color: transparent;
        selection-background-color: {c['accent_primary']};
        selection-color: {c['fg_inverse']};
        outline: none;
    }}

    QListWidget::item {{
        padding: {T.SPACE_XS}px;
    }}

    QTableWidget::item, QTableView::item {{
        padding: 0px {T.SPACE_SM}px;
        border-bottom: 1px solid {c['divider']};
    }}

    QListWidget::item:hover, QTableWidget::item:hover, QTableView::item:hover {{
        background-color: {c['bg_hover']};
    }}

    QListWidget::item:selected, QTableWidget::item:selected,
    QTableView::item:selected {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
    }}

    QHeaderView::section {{
        background-color: {c['bg_secondary']};
        color: {c['fg_secondary']};
        border: none;
        border-bottom: 1px solid {c['border']};
        padding: {T.SPACE_SM}px;
        font-size: 11px;
        font-weight: 600;
    }}

    /* === Progress Bar ===================================== */

    QProgressBar {{
        background-color: {c['bg_secondary']};
        border: 1px solid {c['border']};
        border-radius: 3px;
        text-align: center;
        color: {c['fg_primary']};
        font-size: 11px;
        max-height: 18px;
    }}

    QProgressBar::chunk {{
        background-color: {c['accent_primary']};
        border-radius: 2px;
    }}

    /* === Scrollbars ======================================= */

    QScrollBar:vertical {{
        background: {c['bg_primary']};
        width: 12px;
        margin: 0;
        border-radius: 6px;
    }}

    QScrollBar::handle:vertical {{
        background: {c['bg_active']};
        min-height: 30px;
        border-radius: 6px;
    }}

    QScrollBar::handle:vertical:hover {{
        background: {c['fg_tertiary']};
    }}

    QScrollBar:horizontal {{
        background: {c['bg_primary']};
        height: 12px;
        margin: 0;
        border-radius: 6px;
    }}

    QScrollBar::handle:horizontal {{
        background: {c['bg_active']};
        min-width: 30px;
        border-radius: 6px;
    }}

    QScrollBar::handle:horizontal:hover {{
        background: {c['fg_tertiary']};
    }}

    QScrollBar::add-line, QScrollBar::sub-line,
    QScrollBar::add-page, QScrollBar::sub-page {{
        background: none;
        border: none;
        height: 0px;
        width: 0px;
    }}

    /* === Splitter ========================================= */

    QSplitter::handle {{
        background-color: {c['divider']};
    }}

    QSplitter::handle:horizontal {{
        width: 1px;
    }}

    QSplitter::handle:vertical {{
        height: 1px;
    }}

    /* === Checkboxes & Radios ============================== */

    QCheckBox, QRadioButton {{
        spacing: 6px;
        color: {c['fg_primary']};
    }}

    QCheckBox::indicator, QRadioButton::indicator,
    QTableView::indicator {{
        width: 16px;
        height: 16px;
        border: 1px solid {c['button_border']};
        background-color: {c['bg_input']};
    }}

    QCheckBox::indicator, QTableView::indicator {{
        border-radius: {T.RADIUS_SM}px;
    }}

    QTableView::indicator:checked {{
        background-color: {c['accent_primary']};
        border-color: {c['accent_primary']};
    }}

    QRadioButton::indicator {{
        border-radius: 8px;
    }}

    QCheckBox::indicator:checked, QRadioButton::indicator:checked {{
        background-color: {c['accent_primary']};
        border-color: {c['accent_primary']};
    }}

    QCheckBox::indicator:hover, QRadioButton::indicator:hover {{
        border-color: {c['accent_primary']};
    }}

    /* === Tab Widget (internal tabs, e.g. DE Analysis) ===== */

    /* Flat tabs: the active one is underlined in the accent colour. */
    QTabWidget::pane {{
        border: none;
        border-top: 1px solid {c['border']};
        background-color: {c['bg_primary']};
    }}

    QTabBar::tab {{
        background-color: transparent;
        color: {c['fg_secondary']};
        border: none;
        border-bottom: {T.TAB_UNDERLINE}px solid transparent;
        padding: {T.SPACE_SM}px {T.SPACE_LG}px;
        margin-right: {T.SPACE_XS}px;
    }}

    QTabBar::tab:selected {{
        color: {c['fg_primary']};
        font-weight: 600;
        border-bottom: {T.TAB_UNDERLINE}px solid {c['accent_primary']};
    }}

    QTabBar::tab:hover:!selected {{
        color: {c['fg_primary']};
    }}

    /* === Status Bar ======================================= */

    QStatusBar {{
        background-color: {c['bg_secondary']};
        color: {c['fg_secondary']};
        border-top: 1px solid {c['border']};
        font-size: 12px;
        padding: 2px 8px;
    }}

    /* === Menus ============================================ */

    /* Every pop-up menu (the project menu, settings, help, row "..."
       menus): a raised panel with a clear border, roomy items, a visible
       highlight, and dim headings (disabled items) and shortcuts. */
    QMenu {{
        background-color: {c['bg_card']};
        color: {c['fg_primary']};
        border: 1px solid {c['button_border']};
        border-radius: {T.RADIUS_MD}px;
        padding: {T.SPACE_XS}px;
    }}
    QMenu::item {{
        padding: 6px 28px 6px 12px;
        border-radius: {T.RADIUS_SM}px;
        background: transparent;
    }}
    QMenu::item:selected {{
        background-color: {c['bg_active']};
    }}
    QMenu::item:disabled {{
        color: {c['fg_tertiary']};
    }}
    QMenu::separator {{
        height: 1px;
        background: {c['border']};
        margin: {T.SPACE_XS}px {T.SPACE_SM}px;
    }}

    /* === Home: recent projects ============================== */

    QFrame[role="recent_projects"] {{
        background-color: {c['bg_card']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}
    QPushButton[role="recent_project"] {{
        min-height: 54px;
        padding: 0px;
        background-color: transparent;
        border: none;
        border-radius: {T.RADIUS_MD}px;
        text-align: left;
    }}
    QPushButton[role="recent_project"]:hover {{
        background-color: {c['bg_active']};
    }}
    QLabel[role="recent_project_name"] {{
        font-size: 14px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}
    QLabel[role="recent_project_folder"] {{
        font-size: 12px;
        color: {c['fg_secondary']};
        background: transparent;
    }}

    /* === Tooltips ========================================= */

    QToolTip {{
        background-color: {c['bg_tertiary']};
        color: {c['fg_primary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        padding: 4px 8px;
    }}

    /* === Semantic labels ================================== */

    QLabel[role="header"] {{
        font-size: 15px;
        font-weight: 600;
        color: {c['fg_primary']};
        background-color: transparent;
    }}

    QLabel[role="secondary"] {{
        font-size: 11px;
        color: {c['fg_secondary']};
        background-color: transparent;
    }}

    /* === Section headers (uppercase sidebar labels) =============== */

    QLabel[role="section_header"] {{
        color: {c['fg_secondary']};
        font-family: "Segoe UI";
        font-size: 11px;
        font-weight: 600;
        padding-top: 4px;
        background-color: transparent;
    }}

    /* === Cards (bordered content panels) ========================= */

    QFrame[role="card"] {{
        background-color: {c['bg_secondary']};
        border: 2px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
        padding: 20px;
    }}

    /* Child labels inside cards inherit no border so inline
       'border: none' overrides are unnecessary. */
    QFrame[role="card"] QLabel {{
        background-color: transparent;
        border: none;
    }}

    /* Compact bordered panel (smaller than card).  Used for inline
       config sections / dataset lists / loaded-state boxes.  Padding
       is intentionally modest; callers may override via contentsMargins. */
    QFrame[role="panel"] {{
        background-color: {c['bg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_MD}px;
    }}

    QFrame[role="panel"] QLabel {{
        background-color: transparent;
        border: none;
    }}

    /* === Trees (help contents, pathway coverage) ================== */

    QTreeView {{
        background: {c['bg_secondary']};
        color: {c['fg_primary']};
        border: none;
        selection-background-color: {c['bg_active']};
        selection-color: {c['fg_primary']};
    }}

    QTreeView::item {{
        border: none;
    }}

    QTreeView::item:hover {{
        background: {c['bg_hover']};
        color: {c['fg_primary']};
    }}

    QTreeView::item:selected,
    QTreeView::item:selected:active {{
        background: {c['bg_active']};
        color: {c['fg_primary']};
    }}

    QTreeView::branch {{
        background: {c['bg_secondary']};
    }}

    QTreeView::branch:selected {{
        background: {c['bg_active']};
    }}

    /* === Hint labels (small italic secondary text) =============== */

    QLabel[role="hint"] {{
        color: {c['fg_secondary']};
        font-size: 10px;
        font-style: italic;
        background-color: transparent;
    }}

    /* === Caption / value labels (KPI grids, field/value pairs) ===== */

    QLabel[role="caption"] {{
        color: {c['fg_secondary']};
        font-size: 11px;
        background-color: transparent;
        border: none;
    }}

    QLabel[role="value"] {{
        color: {c['fg_primary']};
        font-size: 12px;
        font-weight: bold;
        background-color: transparent;
        border: none;
    }}

    /* Status-bar permanent metric (CPU/RAM monitor in main window). */
    QLabel[role="status_metric"] {{
        padding: 0 10px;
    }}

    /* === Status labels (state-coloured inline text) ================ */

    QLabel[role="status_info"] {{
        color: {c['info']};
        font-size: 12px;
        background-color: transparent;
    }}

    QLabel[role="status_success"] {{
        color: {c['success']};
        font-size: 12px;
        background-color: transparent;
    }}

    QLabel[role="status_warning"] {{
        color: {c['warning']};
        font-size: 12px;
        background-color: transparent;
    }}

    QLabel[role="status_error"] {{
        color: {c['error']};
        font-size: 12px;
        background-color: transparent;
    }}

    /* === Secondary / danger / tab buttons ========================== */

    QPushButton#secondary_button {{
        background-color: {c['button_bg']};
        color: {c['fg_primary']};
        border: 1px solid {c['button_border']};
        border-radius: {T.RADIUS_MD}px;
        padding: 0px {T.SPACE_MD}px;
        font-size: 13px;
    }}

    QPushButton#secondary_button:hover {{
        background-color: {c['button_hover']};
        border-color: {c['accent_primary']};
    }}

    QPushButton#danger_button {{
        background-color: {c['error']};
        color: {c['fg_inverse']};
        border: 1px solid {c['error']};
        border-radius: {T.RADIUS_SM}px;
        padding: 4px 24px;
        font-size: 13px;
        font-weight: bold;
    }}

    QPushButton#danger_button:hover {{
        background-color: {c['warning']};
        border-color: {c['warning']};
    }}

    QPushButton#tab_button {{
        background-color: transparent;
        color: {c['fg_secondary']};
        border: none;
        border-bottom: 2px solid transparent;
        font-size: 12px;
        padding: 6px 16px;
    }}

    QPushButton#tab_button:hover {{
        color: {c['fg_primary']};
    }}

    QPushButton#tab_button[active="true"] {{
        color: {c['fg_primary']};
        border-bottom: 2px solid {c['accent_primary']};
        font-weight: bold;
    }}

    /* === Ghost button (transparent bg + thin border + hover) ========= */

    QPushButton#ghost_button {{
        background-color: {c['bg_primary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        font-size: 12px;
        padding: 6px 12px;
    }}

    QPushButton#ghost_button:hover {{
        background-color: {c['bg_hover']};
    }}

    /* === Flat text button (tiny transparent "link"-style buttons) === */

    QPushButton[role="flat_text"] {{
        background-color: transparent;
        color: {c['fg_secondary']};
        border: none;
        font-size: 11px;
    }}

    QPushButton[role="flat_text"]:hover {{
        color: {c['fg_primary']};
    }}

    /* Group heading in the workflow sidebar (DATA PREPARATION, ANALYSIS). */
    QLabel[role="workflow_group"] {{
        color: {c['fg_primary']};
        font-size: 12px;
        font-weight: 700;
        letter-spacing: 1px;
        padding: 14px 12px 6px 12px;
        margin-top: 8px;
        border-top: 1px solid {c['border']};
        background: transparent;
    }}
    QLabel[role="workflow_group"][first="true"] {{
        padding-top: 12px;
        margin-top: 0px;
        border-top: none;
    }}

    /* "Output" in the status bar; marked when a failure is logged. */
    QToolButton[role="status_button"] {{
        background-color: transparent;
        color: {c['fg_secondary']};
        border: none;
        padding: 0 10px;
    }}
    QToolButton[role="status_button"]:hover {{
        color: {c['fg_primary']};
        background-color: {c['bg_hover']};
    }}
    QToolButton[role="status_button"][attention="true"] {{
        color: {c['fg_inverse']};
        background-color: {c['error']};
    }}

    /* Dataset context at the top of the workflow sidebar. */
    QWidget[role="dataset_context"] {{
        background-color: {c['bg_secondary']};
        border-bottom: 1px solid {c['border']};
    }}
    QLabel[role="context_title"] {{
        font-size: 15px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}
    QLabel[role="context_detail"] {{
        font-size: 11px;
        color: {c['fg_secondary']};
        background: transparent;
    }}

    /* "Open study folder" at the foot of the workflow sidebar. */
    QPushButton[role="sidebar_link"] {{
        background-color: transparent;
        color: {c['fg_secondary']};
        border: none;
        border-top: 1px solid {c['border']};
        text-align: left;
        padding: 10px 12px;
    }}
    QPushButton[role="sidebar_link"]:hover {{
        color: {c['fg_primary']};
        background-color: {c['bg_hover']};
    }}

    /* === Log output text area (OutputPanel) ===================== */

    QTextEdit[role="log_output"] {{
        background-color: {c['bg_primary']};
        color: {c['fg_primary']};
        padding: 4px 6px;
        selection-background-color: {c['bg_hover']};
    }}

    QFrame[role="walkthrough_card"] {{
        background-color: {c['bg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_MD}px;
    }}
    QToolButton[role="walkthrough_header"] {{
        background-color: transparent;
        border: none;
        text-align: left;
        padding: 4px 12px;
        color: {c['fg_primary']};
        font-weight: 600;
    }}
    QToolButton[role="walkthrough_header"]:hover {{
        background-color: {c['bg_hover']};
    }}
    QToolButton[role="walkthrough_header"]:checked {{
        background-color: {c['bg_tertiary']};
        border-bottom: 1px solid {c['border']};
    }}

    QLabel[role="active_badge"] {{
        background-color: {c['accent_primary']};
        color: white;
        font-size: 10px;
        font-weight: 600;
        padding: 2px 8px;
        border-radius: 8px;
    }}

    /* Flat in-table action buttons -- transparent so the row colour
       shows through; only background changes on hover. */
    QPushButton[role="row_action"] {{
        background-color: transparent;
        color: {c['accent_primary']};
        border: none;
        padding: 2px 10px;
        font-size: 11px;
        font-weight: 500;
    }}
    QPushButton[role="row_action"]:hover {{
        background-color: {c['bg_hover']};
        border-radius: {T.RADIUS_SM}px;
    }}

    /* Project, settings and help menus in the top bar. */
    QToolButton[role="top_bar"] {{
        background-color: transparent;
        color: {c['fg_primary']};
        border: 1px solid transparent;
        border-radius: {T.RADIUS_MD}px;
        padding: 6px 8px;
    }}
    QToolButton[role="top_bar"]:hover {{
        background-color: {c['bg_hover']};
        border-color: {c['border']};
    }}
    QToolButton[role="top_bar"]::menu-indicator {{
        image: none;
    }}
    QFrame[role="top_bar_divider"] {{
        background-color: {c['border']};
    }}
    /* The project menu looks like a button: outlined, with room for the
       down arrow the button draws. */
    QToolButton[role="top_bar"][project_menu="true"] {{
        background-color: {c['button_bg']};
        border-color: {c['button_border']};
        padding-right: 24px;
    }}
    QToolButton[role="top_bar"][project_menu="true"]:hover {{
        background-color: {c['button_hover']};
    }}

    /* === Compact list-item button used by setup/download dataset cards
           -- same shape but slightly roomier padding, different active state */

    QPushButton[role="dataset_card"] {{
        background-color: {c['bg_primary']};
        color: {c['fg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        padding: 8px 10px;
        font-size: 13px;
        text-align: left;
    }}

    QPushButton[role="dataset_card"]:hover {{
        color: {c['fg_primary']};
        border-color: {c['accent_primary']};
    }}

    QPushButton[role="dataset_card"][active="true"] {{
        color: {c['fg_primary']};
        border: 2px solid {c['success']};
    }}

    /* === Stages of a page (widgets/step_bar.py) and their screens ===== */

    QToolButton[role="step_pill"] {{
        background: transparent;
        border: 1px solid transparent;
        border-radius: 15px;
        padding: 5px 12px;
        color: {c['fg_secondary']};
        font-size: 13px;
    }}
    QToolButton[role="step_pill"]:hover {{
        background-color: {c['bg_hover']};
    }}
    QToolButton[role="step_pill"]:checked {{
        background-color: {tint(c['accent_primary'], 0.14)};
        border-color: {tint(c['accent_primary'], 0.55)};
        color: {c['fg_primary']};
    }}
    /* A fact about the data that changes what the page asks of you. */
    QLabel[role="info_note"] {{
        background-color: {tint(c['accent_primary'], 0.10)};
        border: 1px solid {tint(c['accent_primary'], 0.35)};
        border-radius: {T.RADIUS_MD}px;
        padding: 8px 12px;
        color: {c['fg_primary']};
        font-size: 12px;
    }}
    /* What the stage's action would do, under its settings. */
    QLabel[role="preview_count"] {{
        border-top: 1px solid {c['border']};
        padding-top: 8px;
        color: {c['fg_secondary']};
        font-size: 13px;
        background: transparent;
    }}

    /* === Dataset overview (widgets/dataset_overview.py) =============== */

    /* The cards of the Load Data pages: the dataset, its checks, its file
       details, the loading panel and messages. */
    QFrame[role="dataset_card"] {{
        background-color: {c['bg_card']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}
    QFrame[role="dataset_card"] QLabel,
    QFrame[role="dataset_card"] QWidget[role="check_row"] {{
        background-color: transparent;
    }}
    QFrame[role="dataset_card"] QLabel[role="active_badge"] {{
        background-color: {c['accent_primary']};
    }}
    /* One key number: an inset tile on the card. */
    QFrame[role="stat_tile"] {{
        background-color: {c['bg_secondary']};
        border: none;
        border-radius: {T.RADIUS_MD}px;
    }}
    QWidget[role="check_row"] {{
        border-top: 1px solid {c['border']};
    }}
    QWidget[role="check_row"][first="true"] {{
        border-top: none;
    }}
    QLabel[role="check_label"] {{
        font-size: 13px;
        color: {c['fg_primary']};
    }}
    QLabel[role="check_value"] {{
        font-size: 13px;
        color: {c['fg_secondary']};
    }}
    QToolButton[role="details_toggle"] {{
        background: transparent;
        border: none;
        color: {c['accent_primary']};
        font-size: 13px;
        padding: 2px 0px;
    }}
    QToolButton[role="details_toggle"]:hover {{
        color: {c['accent_hover']};
    }}

    /* === Overview primitives (widgets/overview.py) =================== */

    /* Card children paint no background of their own (the base QWidget
       rule would draw bg_secondary boxes on the lighter card). */
    QFrame#info_panel QLabel,
    StatBlock {{
        background-color: transparent;
    }}

    /* IconTile: rounded file-type / source tile */
    QFrame#icon_tile {{
        background-color: {c['bg_tertiary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QFrame#icon_tile QLabel {{
        background-color: transparent;
        border: none;
    }}

    QLabel[role="icon_tile_caption"] {{
        color: {c['accent_primary']};
        font-size: 8px;
        font-weight: 700;
        letter-spacing: 0.5px;
    }}

    QLabel[role="icon_tile_text"] {{
        color: {c['accent_primary']};
        font-size: 13px;
        font-weight: 700;
        letter-spacing: 1px;
    }}

    /* Selectable card row (GEO file list, assemble-from-parts rows) */
    QFrame[role="file_row"] {{
        background-color: {c['bg_card']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QFrame[role="file_row"]:hover {{
        border-color: {c['accent_hover']};
    }}

    QFrame[role="file_row"][selected="true"] {{
        border: 1px solid {c['accent_primary']};
    }}

    QFrame[role="file_row"] QLabel {{
        background-color: transparent;
    }}

    QLabel[role="file_row_name"] {{
        font-size: 13px;
        font-weight: 600;
        color: {c['fg_primary']};
    }}

    /* Tiny neutral tag pill (Required / Optional) */
    QLabel[role="tag"] {{
        background-color: {c['bg_tertiary']};
        color: {c['fg_secondary']};
        border: 1px solid {c['border']};
        border-radius: 8px;
        padding: 1px 8px;
        font-size: 10px;
    }}

    /* === Stage-flow primitives (widgets/stage_flow.py) =============== */

    QFrame#stage_card {{
        background-color: {c['bg_card']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QFrame#stage_card:hover {{
        border-color: {c['accent_hover']};
    }}

    QFrame#stage_card QLabel {{
        background-color: transparent;
    }}

    /* Same reason as the QLabel rule above: once any stylesheet rule
       matches a widget, Qt paints its palette background rather than
       leaving it clear, so a bare checkbox or radio inside a card drew
       a bg_secondary band across the card's lighter face. Input widgets
       (combo, spin, line edit) are left alone -- they are meant to
       carry their own fill. */
    QFrame#stage_card QCheckBox,
    QFrame#stage_card QRadioButton {{
        background-color: transparent;
    }}

    /* Selected-gene readout floating over the volcano. Opaque, because
       scatter points run underneath it. */
    QLabel#volcano_gene_legend {{
        background-color: {c['bg_card']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_MD}px;
        padding: 6px 8px;
        color: {c['fg_primary']};
    }}

    QLabel[role="stage_card_title"] {{
        font-size: 14px;
        font-weight: 600;
        color: {c['fg_primary']};
    }}

    /* Numbered step badge on section cards. The card-scoped selector
       re-asserts the fill over the info_panel transparent-QLabel rule. */
    QLabel[role="step_badge"],
    QFrame#info_panel QLabel[role="step_badge"] {{
        background-color: {c['accent_primary']};
        color: #ffffff;
        border-radius: 11px;
        font-size: 11px;
        font-weight: 600;
    }}

    /* Completion banners (Setup page) */
    QFrame[role="banner_success"] {{
        background-color: transparent;
        border: 1px solid {c['success']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QFrame[role="banner_success"] QLabel {{
        color: {c['success']};
        background-color: transparent;
        font-size: 12px;
    }}

    QFrame[role="banner_info"] {{
        background-color: transparent;
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QFrame[role="banner_info"] QLabel {{
        color: {c['fg_secondary']};
        background-color: transparent;
        font-size: 12px;
    }}

    /* Quiet accent link button (Edit, Close, View elbow plot) */
    QPushButton[role="link_accent"] {{
        background-color: transparent;
        border: none;
        color: {c['accent_primary']};
        font-size: 12px;
        padding: 2px 4px;
    }}

    QPushButton[role="link_accent"]:hover {{
        color: {c['accent_hover']};
        text-decoration: underline;
    }}

    /* Dashed drag-and-drop target */
    QFrame[role="drop_zone"] {{
        background-color: transparent;
        border: 1px dashed {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QFrame[role="drop_zone"] QLabel {{
        background-color: transparent;
    }}

    QLabel#hero_dataset_name {{
        font-size: 21px;
        font-weight: 600;
        color: {c['fg_primary']};
    }}

    /* StatBlock: big number over a small caption */
    QLabel[role="stat_value"] {{
        font-size: 22px;
        font-weight: 600;
        color: {c['fg_primary']};
    }}

    QFrame[role="stat_divider"] {{
        background-color: {c['border']};
    }}

    /* InfoPanel: titled key/value panel */
    QFrame#info_panel {{
        background-color: {c['bg_card']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_LG}px;
    }}

    QLabel[role="panel_title"] {{
        color: {c['fg_secondary']};
        font-size: 11px;
        font-weight: 600;
        letter-spacing: 1px;
    }}

    QLabel[role="kv_key"] {{
        color: {c['fg_secondary']};
        font-size: 12px;
    }}

    QLabel[role="kv_value"] {{
        color: {c['fg_primary']};
        font-size: 12px;
        font-weight: 500;
    }}

    /* StatusChip: rounded page-state pill */
    QLabel[role="chip_success"] {{
        background-color: {c['bg_tertiary']};
        color: {c['success']};
        border: 1px solid {c['border']};
        border-radius: 13px;
        padding: 5px 14px;
        font-size: 12px;
        font-weight: 600;
    }}

    QLabel[role="chip_info"] {{
        background-color: {c['bg_tertiary']};
        color: {c['info']};
        border: 1px solid {c['border']};
        border-radius: 13px;
        padding: 5px 14px;
        font-size: 12px;
        font-weight: 600;
    }}

    QLabel[role="chip_neutral"] {{
        background-color: {c['bg_tertiary']};
        color: {c['fg_secondary']};
        border: 1px solid {c['border']};
        border-radius: 13px;
        padding: 5px 14px;
        font-size: 12px;
        font-weight: 600;
    }}

    /* === Page frame (ADR-020): header at the top of a page, action
       bar at its foot ============================================ */
    QWidget[role="page_header_bar"] {{
        background-color: {c['bg_secondary']};
        border-bottom: 1px solid {c['border']};
    }}
    QLabel[role="page_title"] {{
        font-size: 16px;
        font-weight: 600;
        color: {c['fg_primary']};
        background-color: transparent;
    }}
    QLabel[role="page_purpose"] {{
        font-size: 12px;
        color: {c['fg_secondary']};
        background-color: transparent;
    }}
    /* === Project page (ADR-020 section 5) ======================== */

    /* Cards: a title row, then their content. */
    QLabel[role="card_title"] {{
        font-size: 16px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}
    QLabel[role="card_heading"] {{
        font-size: 21px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}
    QLabel[role="card_subtitle"] {{
        font-size: 13px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}
    QLabel[role="section_heading"] {{
        font-size: 21px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}
    QLabel[role="checklist_item"] {{
        font-size: 13px;
        color: {c['fg_secondary']};
        background: transparent;
    }}
    QLabel[role="checklist_item"][done="true"] {{
        color: {c['fg_primary']};
    }}
    QLabel[role="foot_title"] {{
        font-size: 15px;
        font-weight: 600;
        color: {c['fg_primary']};
        background: transparent;
    }}

    /* The New project wizard's list of pages. */
    QFrame[role="wizard_steps"] {{
        background-color: {c['bg_secondary']};
        border-right: 1px solid {c['border']};
    }}
    QLabel[role="wizard_step"] {{
        font-size: 13px;
        color: {c['fg_secondary']};
        background: transparent;
    }}
    QLabel[role="wizard_step"][state="current"] {{
        color: {c['fg_primary']};
        font-weight: 600;
    }}
    QLabel[role="wizard_step"][state="done"] {{
        color: {c['fg_primary']};
    }}

    /* Small filled status chips (the Status column, card badges). */
    QLabel[role="cell_chip"],
    QFrame#info_panel QLabel[role="cell_chip"] {{
        border-radius: 10px;
        padding: 2px 10px;
        font-size: 12px;
        font-weight: 600;
        background-color: {c['bg_active']};
        color: {c['fg_secondary']};
    }}
    QLabel[role="cell_chip"][state="active"],
    QFrame#info_panel QLabel[role="cell_chip"][state="active"] {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
    }}
    QLabel[role="cell_chip"][state="ready"],
    QFrame#info_panel QLabel[role="cell_chip"][state="ready"] {{
        background-color: {tint(c['success'], 0.22)};
        color: {c['success']};
    }}
    QLabel[role="cell_chip"][state="attention"],
    QFrame#info_panel QLabel[role="cell_chip"][state="attention"] {{
        background-color: {tint(c['warning'], 0.22)};
        color: {c['warning']};
    }}

    /* A card's actions: left-aligned, icon first; '...' buttons icon only. */
    QPushButton#secondary_button[action_row="true"] {{
        text-align: left;
        padding-left: {T.SPACE_MD}px;
    }}
    QPushButton#secondary_button[action_row="true"]::menu-indicator,
    QPushButton#secondary_button[icon_only="true"]::menu-indicator {{
        image: none;
        width: 0px;
    }}
    QPushButton#secondary_button[icon_only="true"] {{
        padding: 0px;
        min-height: 0px;
    }}

    QWidget[role="action_bar"] {{
        background-color: {c['bg_secondary']};
        border-top: 1px solid {c['border']};
    }}

    QLabel[role="chip_warning"] {{
        background-color: {c['bg_tertiary']};
        color: {c['warning']};
        border: 1px solid {c['border']};
        border-radius: 13px;
        padding: 5px 14px;
        font-size: 12px;
        font-weight: 600;
    }}

    /* Full-width informational strip under overview panels */
    QLabel[role="info_banner"] {{
        background-color: {c['bg_card']};
        color: {c['fg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_MD}px;
        padding: 10px 14px;
        font-size: 12px;
    }}

    /* === Tutorial overlay card ====================================== */

    QFrame#tutorial_card {{
        background-color: {c['bg_primary']};
        border: 1px solid {c['border']};
        border-left: 4px solid {c['accent_primary']};
        border-radius: {T.RADIUS_MD}px;
    }}

    QFrame#tutorial_card QLabel#tutorial_title {{
        color: {c['fg_primary']};
        font-size: 16px;
        font-weight: bold;
        background-color: transparent;
        border: none;
    }}

    QFrame#tutorial_card QLabel#tutorial_body {{
        color: {c['fg_primary']};
        font-size: 13px;
        background-color: transparent;
        border: none;
    }}

    QFrame#tutorial_card QLabel#tutorial_step_counter {{
        color: {c['fg_secondary']};
        font-size: 11px;
        background-color: transparent;
        border: none;
    }}

    QFrame#tutorial_card QPushButton#tutorial_btn {{
        background-color: transparent;
        color: {c['fg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        padding: 5px 12px;
        font-size: 12px;
    }}

    QFrame#tutorial_card QPushButton#tutorial_btn_primary {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
        border: 1px solid {c['accent_primary']};
        border-radius: {T.RADIUS_SM}px;
        padding: 5px 16px;
        font-size: 12px;
        font-weight: 600;
    }}

    QFrame#tutorial_card QPushButton#tutorial_btn_auto {{
        background-color: transparent;
        color: {c['accent_primary']};
        border: 1px solid {c['accent_primary']};
        border-radius: {T.RADIUS_SM}px;
        padding: 5px 12px;
        font-size: 12px;
        font-weight: 500;
    }}

    /* === Inline image preview (interactive_plots.ImagePreviewWidget) == */

    ImagePreviewWidget {{
        background-color: {c['bg_primary']};
        border: 1px solid {c['border']};
    }}

    /* === Emphasised inline headlines (bold + padding) =============== */

    QLabel[role="headline"] {{
        font-weight: bold;
        padding: 4px;
    }}

    /* === Narrow thumb scrollbars (filter_tab) ======================== */

    QScrollArea[role="thin_scroll"] QScrollBar:vertical {{
        width: 6px;
    }}

    QScrollArea[role="thin_scroll"] QScrollBar::handle:vertical {{
        border-radius: 3px;
    }}

    /* === Large centered italic empty-placeholder ===================== */

    QLabel[role="empty_placeholder"] {{
        color: {c['fg_secondary']};
        font-size: 12px;
        font-style: italic;
        padding: 40px;
        background-color: transparent;
    }}

    /* === Sub-section title (13px bold, used inside cards) ============ */

    QLabel[role="subsection_title"] {{
        font-size: 13px;
        font-weight: bold;
        background-color: transparent;
        border: none;
    }}

    /* === Success banner (green bold with padding) ==================== */

    QLabel[role="success_banner"] {{
        color: {c['success']};
        font-size: 12px;
        font-weight: bold;
        padding: 6px;
        background-color: transparent;
    }}

    /* === Borderless list widget (dataset picker) ===================== */

    QListWidget[role="borderless"] {{
        border: none;
    }}

    /* === Cluster-tab per-colour legend overlay ======================= */

    QFrame#legend_overlay {{
        background-color: {c['bg_secondary']};
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
    }}

    QFrame#legend_overlay QLabel[role="legend_text"] {{
        font-size: 10px;
        background-color: transparent;
        border: none;
    }}

    QFrame#legend_overlay QLabel[role="legend_text"][selected="true"] {{
        font-weight: bold;
    }}

    QFrame#legend_overlay QScrollArea, QFrame#legend_overlay QScrollArea > QWidget > QWidget {{
        background-color: transparent;
    }}

    /* === Cluster-tab compact toggle buttons (color/label/key) ======== */

    QPushButton[role="toggle"] {{
        background-color: {c['bg_tertiary']};
        color: {c['fg_secondary']};
        border: none;
        border-radius: {T.RADIUS_SM}px;
        padding: 4px;
        font-size: 11px;
    }}

    QPushButton[role="toggle"]:hover {{
        background-color: {c['bg_secondary']};
    }}

    QPushButton[role="toggle"][state="active"] {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
        font-weight: bold;
    }}

    QPushButton[role="toggle"][state="warning"] {{
        background-color: {c['warning']};
        color: {c['fg_inverse']};
        font-weight: bold;
    }}

    /* === Transient flash ring on edited spinboxes ==================== */

    QDoubleSpinBox[flash="true"], QSpinBox[flash="true"] {{
        border: 2px solid {c['success']};
    }}

    /* === Cluster-tab embedding-plot container ======================== */

    QWidget[role="embedding_plot"] {{
        background-color: {c['bg_secondary']};
        border: 1px solid {c['border']};
    }}

    QWidget[role="embedding_plot"][hover="true"] {{
        border: 2px solid {c['accent_primary']};
    }}

    /* === Volcano overlay filter button (gene_ma_page) ============== */

    QPushButton#volcano_filter_btn {{
        background-color: rgba(40, 40, 40, 180);
        color: #ddd;
        border: 1px solid #666;
        border-radius: {T.RADIUS_SM}px;
        padding: 3px 8px;
        font-size: 12px;
    }}

    QPushButton#volcano_filter_btn:hover {{
        background-color: rgba(60, 60, 60, 200);
    }}

    /* === Compact padded status label (gene_ma_page panel/gwas) ===== */

    QLabel[role="padded_status"] {{
        padding: 4px;
        background-color: transparent;
    }}

    /* === Tree widget with no outer border (meta workspace) =========== */

    QTreeWidget[role="borderless"] {{
        border: none;
        background-color: transparent;
    }}

    /* === Cluster-tab resolution-sweep thumbnail (default + selected) == */

    _SweepThumbnail {{
        border: 1px solid {c['border']};
        background-color: {c['bg_secondary']};
    }}

    _SweepThumbnail[selected="true"] {{
        border: 2px solid {c['accent_primary']};
    }}

    /* Toggleable compact button (qc_tab metric selector) */
    QPushButton[role="metric_toggle"] {{
        border: 1px solid {c['border']};
        border-radius: {T.RADIUS_SM}px;
        padding: 1px 6px;
        font-size: 11px;
        background-color: {c['bg_secondary']};
        color: {c['fg_secondary']};
    }}

    QPushButton[role="metric_toggle"]:checked {{
        background-color: {c['accent_primary']};
        color: {c['fg_inverse']};
        border-color: {c['accent_primary']};
    }}

    /* Filter chips: checkable pills that sit above a results table and
       carry the count of rows in each category. Larger than
       'metric_toggle', which is a compact 11px inline switch. */
    QPushButton[role="filter_chip"] {{
        border: 1px solid {c['border']};
        border-radius: 13px;
        padding: 5px 14px;
        font-size: 12px;
        font-weight: 600;
        background-color: {c['bg_tertiary']};
        color: {c['fg_secondary']};
    }}

    QPushButton[role="filter_chip"]:hover {{
        border-color: {c['accent_primary']};
        color: {c['fg_primary']};
    }}

    QPushButton[role="filter_chip"]:checked {{
        background-color: {c['accent_primary']};
        border-color: {c['accent_primary']};
        color: {c['fg_inverse']};
    }}

    QPushButton[role="filter_chip"]:disabled {{
        color: {c['fg_tertiary']};
        border-color: {c['border']};
    }}

    /* === 16px page-level titles ====================================== */

    QLabel[role="page_header"] {{
        font-size: 16px;
        font-weight: bold;
    }}

    /* === Selection header (bold 13px, used in filter_tab) ============ */

    QLabel[role="selection_header"] {{
        font-size: 13px;
        font-weight: bold;
    }}
    """)


def apply_theme(app: QApplication, mode: ThemeMode) -> None:
    """Apply palette + stylesheet to a QApplication."""
    global _current_mode
    _current_mode = mode
    app.setPalette(get_palette())
    app.setStyleSheet(get_stylesheet())
    _install_tooltip_wrapping(app)


# Tooltip wrapping
#
# Qt shows a plain-text tooltip as one line per paragraph, however long:
# a 240-character explanation ran across most of the screen. Rich text is
# wrapped to a readable width. Rather than write each of the ~200 tooltips
# as HTML, a widget's plain-text tooltip is converted when it is set, if
# any line of it is longer than _TOOLTIP_WRAP_CHARS. Tooltips already
# written as rich text, and short ones, are left alone. Tooltips of items
# in a table or list (Qt.ItemDataRole.ToolTipRole) are not widget
# tooltips and are not converted.

_TOOLTIP_WRAP_CHARS = 80


def wrapped_tooltip(text: str) -> str:
    """'text' as rich text that Qt wraps, or unchanged if it need not be."""
    import html
    if (not text or text.lstrip().startswith('<')
            or max(len(line) for line in text.split('\n')) <= _TOOLTIP_WRAP_CHARS):
        return text
    paragraphs = [p for p in text.split('\n\n') if p.strip()]
    return ''.join(f"<p>{html.escape(p).replace(chr(10), '<br>')}</p>"
                   for p in paragraphs)


class _TooltipWrapper(QObject):
    """Application event filter converting long plain tooltips on set."""

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Type.ToolTipChange and isinstance(obj, QWidget):
            text = obj.toolTip()
            wrapped = wrapped_tooltip(text)
            if wrapped != text:
                obj.setToolTip(wrapped)   # rich text now: not converted again
        return False


_tooltip_wrapper = None


def _install_tooltip_wrapping(app: QApplication) -> None:
    global _tooltip_wrapper
    if _tooltip_wrapper is None:
        _tooltip_wrapper = _TooltipWrapper(app)
        app.installEventFilter(_tooltip_wrapper)


# No-scroll widget variants

class NoScrollComboBox(QComboBox):
    """ComboBox that ignores scroll wheel events, and does not widen its
    parent.

    Qt sizes a combo to its widest entry by default. These sit in the
    fixed-width (320px) sidebars, so one long option -- "Median absolute
    deviation (MAD)" -- pushes the widget past the panel edge. Asking for a
    minimum content length instead lets it take the width it is given and
    clip, rather than dictating the layout.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        # 6 characters, not the widest entry: these live in 320px
        # sidebars beside a label, so anything larger pushes the row
        # past the panel edge. Expanding lets it use whatever width
        # the row actually has.
        self.setMinimumContentsLength(6)
        self.setSizePolicy(QSizePolicy.Policy.Expanding,
                           QSizePolicy.Policy.Fixed)

    def wheelEvent(self, event):
        event.ignore()


class NoScrollSpinBox(QSpinBox):
    """SpinBox that ignores scroll wheel events to prevent accidental changes."""
    def wheelEvent(self, event):
        event.ignore()


class NoScrollDoubleSpinBox(QDoubleSpinBox):
    """DoubleSpinBox that ignores scroll wheel events to prevent accidental changes."""
    def wheelEvent(self, event):
        event.ignore()
