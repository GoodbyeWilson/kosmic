# Top bar of the main window: logo (opens Home), the project menu (the open
# project's name: open, create or switch project), the workspaces as tabs,
# and on the right settings and help.
from __future__ import annotations

from PyQt6.QtCore import Qt, QPointF, QRectF, QSize, pyqtSignal
from PyQt6.QtGui import QPainter, QPen, QColor, QFont, QFontMetrics, QCursor
from PyQt6.QtWidgets import QFrame, QWidget, QHBoxLayout, QToolButton, QMenu

from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.icon_provider import make_icon, render_svg_to_painter


class _ProjectButton(QToolButton):
    """The project menu: an outlined button with a down arrow, so it reads
    as the place to open, create or switch project."""

    ARROW_SPACE = 18

    def paintEvent(self, event):
        super().paintEvent(event)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        pen = QPen(QColor(get_color('fg_secondary')), 1.6)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        cx, cy = self.width() - self.ARROW_SPACE / 2 - 3, self.height() / 2
        p.drawPolyline([QPointF(cx - 4, cy - 2), QPointF(cx, cy + 2),
                        QPointF(cx + 4, cy - 2)])
        p.end()


class _Tab(QWidget):
    """One workspace tab: icon + label, filled with the accent colour when
    active. Compact (icon only, the label as tooltip) when the window is too
    narrow for every label."""

    clicked = pyqtSignal()
    _H = 36
    _PAD = 14
    _ICON = 18
    _GAP = 8

    def __init__(self, icon_name: str, label: str):
        super().__init__()
        self._icon_name = icon_name
        self._label = label
        self._active = False
        self._hovered = False
        self._compact = False
        self._font = QFont("Segoe UI", 10)
        text_w = QFontMetrics(self._font).horizontalAdvance(label)
        self.full_width = self._PAD * 2 + self._ICON + self._GAP + text_w
        self.setFixedSize(self.full_width, self._H)
        self.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self.setToolTip(label)

    @property
    def label(self) -> str:
        return self._label

    def is_active(self) -> bool:
        return self._active

    def set_active(self, active: bool):
        self._active = active
        self.update()

    def set_compact(self, compact: bool):
        if compact == self._compact:
            return
        self._compact = compact
        self.setFixedWidth(self._ICON + 2 * 10 if compact else self.full_width)
        self.update()

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        w, h = self.width(), self.height()
        if self._active:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(get_color('accent_primary')))
            p.drawRoundedRect(QRectF(0, 0, w, h), 6, 6)
            fg = get_color('fg_inverse')
        else:
            if self._hovered:
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(QColor(get_color('bg_hover')))
                p.drawRoundedRect(QRectF(0, 0, w, h), 6, 6)
            fg = get_color('fg_primary')
        icon_x = (w - self._ICON) / 2 if self._compact else self._PAD
        render_svg_to_painter(p, self._icon_name, fg,
                              QRectF(icon_x, (h - self._ICON) / 2,
                                     self._ICON, self._ICON))
        if self._compact:
            p.end()
            return
        p.setPen(QColor(fg))
        p.setFont(self._font)
        x = self._PAD + self._ICON + self._GAP
        p.drawText(QRectF(x, 0, w - x, h),
                   Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                   self._label)
        p.end()

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()
        super().mousePressEvent(event)

    def enterEvent(self, event):
        self._hovered = True
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event):
        self._hovered = False
        self.update()
        super().leaveEvent(event)


class _Logo(QWidget):
    """The DNA mark and 'KOSMIC'; clicking it opens Home."""

    clicked = pyqtSignal()

    def __init__(self):
        super().__init__()
        self._font = QFont("Segoe UI", 13, QFont.Weight.Bold)
        text_w = QFontMetrics(self._font).horizontalAdvance("KOSMIC")
        self.setFixedSize(26 + 8 + text_w + 4, 36)
        self.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self.setToolTip("Home")

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        render_svg_to_painter(p, "dna", get_color('accent_primary'),
                              QRectF(0, (self.height() - 26) / 2, 26, 26))
        p.setPen(QColor(get_color('fg_primary')))
        p.setFont(self._font)
        p.drawText(QRectF(34, 0, self.width() - 34, self.height()),
                   Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                   "KOSMIC")
        p.end()

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()
        super().mousePressEvent(event)


class _WindowButton(QWidget):
    """Minimise, maximise/restore or close, drawn as on Windows 11."""

    clicked = pyqtSignal()
    WIDTH = 46

    def __init__(self, kind: str, tooltip: str):
        super().__init__()
        self.kind = kind            # 'minimise' | 'maximise' | 'restore' | 'close'
        self._hovered = False
        self.setFixedSize(self.WIDTH, TopBar.HEIGHT)
        self.setToolTip(tooltip)

    def set_kind(self, kind: str):
        self.kind = kind
        self.update()

    def paintEvent(self, event):
        p = QPainter(self)
        w, h = self.width(), self.height()
        close = self.kind == 'close'
        if self._hovered:
            p.fillRect(0, 0, w, h, QColor('#c42b1c' if close else get_color('bg_hover')))
        p.setRenderHint(QPainter.RenderHint.Antialiasing, close)
        pen = QPen(QColor('#ffffff' if close and self._hovered else get_color('fg_primary')))
        pen.setWidthF(1.0)
        p.setPen(pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        cx, cy, r = w / 2, h / 2, 5
        if self.kind == 'minimise':
            p.drawLine(QPointF(cx - r, cy), QPointF(cx + r, cy))
        elif self.kind == 'maximise':
            p.drawRect(QRectF(cx - r, cy - r, 2 * r, 2 * r))
        elif self.kind == 'restore':
            p.drawRect(QRectF(cx - r, cy - r + 2, 2 * r - 2, 2 * r - 2))
            p.drawPolyline([QPointF(cx - r + 2, cy - r + 2), QPointF(cx - r + 2, cy - r),
                            QPointF(cx + r, cy - r), QPointF(cx + r, cy + r - 2),
                            QPointF(cx + r - 2, cy + r - 2)])
        else:
            p.drawLine(QPointF(cx - r, cy - r), QPointF(cx + r, cy + r))
            p.drawLine(QPointF(cx + r, cy - r), QPointF(cx - r, cy + r))
        p.end()

    def mouseReleaseEvent(self, event):
        if (event.button() == Qt.MouseButton.LeftButton
                and self.rect().contains(event.position().toPoint())):
            self.clicked.emit()
        super().mouseReleaseEvent(event)

    def enterEvent(self, event):
        self._hovered = True
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event):
        self._hovered = False
        self.update()
        super().leaveEvent(event)


class TopBar(QWidget):
    """Logo, workspace tabs, the project / settings / help menus and, where
    the bar replaces the Windows title bar, the window buttons.

    The menus are filled by AppWindow (``project_menu``, ``settings_menu``,
    ``help_menu``); the bar only lays them out. Its empty space is the
    title bar: dragging it moves the window (kosmic.gui.shared.window_frame).
    """

    mode_selected = pyqtSignal(str)   # a key of _MODE_ITEMS
    home_clicked = pyqtSignal()
    minimise_clicked = pyqtSignal()
    maximise_clicked = pyqtSignal()   # maximise or restore
    close_clicked = pyqtSignal()

    # (mode_key, icon, label), in tab order.
    _MODE_ITEMS = (
        ("project", "folder-open",  "Overview"),
        ("scrna",   "umap",         "Single-cell analysis"),
        ("de",      "volcano",      "Differential expression"),
        ("meta",    "forest-plot",  "Meta-analysis"),
        ("compare", "bar-chart-2",  "Methods comparison"),
        ("figures", "image",        "Figures"),
    )

    HEIGHT = 52
    _PROJECT_NAME_WIDTH = 220   # longer names are elided; the tooltip has the path
    _GAP = 10                   # around the project menu and its divider

    def __init__(self):
        super().__init__()
        self.setFixedHeight(self.HEIGHT)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(14, 0, 12, 0)
        lay.setSpacing(4)

        self._logo = _Logo()
        self._logo.clicked.connect(self.home_clicked.emit)
        lay.addWidget(self._logo)
        lay.addSpacing(self._GAP)

        self.project_menu = QMenu(self)
        self._project_btn = self._menu_button("folder", "No project open",
                                              self.project_menu, _ProjectButton)
        self._project_btn.setProperty("project_menu", True)
        self._project_btn.setToolTip("Open, create or switch project")
        self._project_btn.setToolButtonStyle(
            Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        lay.addWidget(self._project_btn)
        lay.addSpacing(self._GAP)
        self._divider = QFrame()
        self._divider.setProperty("role", "top_bar_divider")
        self._divider.setFixedSize(1, 22)
        lay.addWidget(self._divider)
        lay.addSpacing(self._GAP)

        self._tabs: dict[str, _Tab] = {}
        for mode, icon, label in self._MODE_ITEMS:
            tab = _Tab(icon, label)
            tab.clicked.connect(lambda m=mode: self._select(m))
            self._tabs[mode] = tab
            lay.addWidget(tab)
        lay.addStretch()

        self.settings_menu = QMenu(self)
        self._settings_btn = self._menu_button("settings", "", self.settings_menu)
        self._settings_btn.setToolTip("Settings")
        lay.addWidget(self._settings_btn)

        self.help_menu = QMenu(self)
        self._help_btn = self._menu_button("circle-help", "", self.help_menu)
        self._help_btn.setToolTip("Help")
        lay.addWidget(self._help_btn)

        self._window_buttons = []
        win_lay = QHBoxLayout()
        win_lay.setContentsMargins(8, 0, 0, 0)
        win_lay.setSpacing(0)
        for kind, tip, signal in (("minimise", "Minimise", self.minimise_clicked),
                                  ("maximise", "Maximise", self.maximise_clicked),
                                  ("close", "Close", self.close_clicked)):
            btn = _WindowButton(kind, tip)
            btn.clicked.connect(signal.emit)
            btn.hide()
            win_lay.addWidget(btn)
            self._window_buttons.append(btn)
        lay.addLayout(win_lay)

        self._buttons = {"folder": self._project_btn,
                         "settings": self._settings_btn,
                         "circle-help": self._help_btn}
        self.refresh_theme()

    def _menu_button(self, icon: str, text: str, menu: QMenu,
                     cls=QToolButton) -> QToolButton:
        btn = cls()
        btn.setProperty("role", "top_bar")
        btn.setText(text)
        btn.setMenu(menu)
        btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        btn.setIconSize(QSize(18, 18))
        btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        return btn

    def show_window_buttons(self, show: bool):
        """Shown when the bar replaces the Windows title bar."""
        for btn in self._window_buttons:
            btn.setVisible(show)
        m = self.layout().contentsMargins()
        self.layout().setContentsMargins(m.left(), 0, 0 if show else 12, 0)
        self._fit_tabs()

    def set_maximised(self, maximised: bool):
        btn = self._window_buttons[1]
        btn.set_kind("restore" if maximised else "maximise")
        btn.setToolTip("Restore down" if maximised else "Maximise")

    def set_active(self, mode: str | None):
        """Highlight the tab for 'mode'; None (Home) highlights none."""
        for key, tab in self._tabs.items():
            tab.set_active(key == mode)

    def set_project_name(self, name: str | None, path: str | None = None):
        text = name or "No project open"
        metrics = QFontMetrics(self._project_btn.font())
        self._project_btn.setText(metrics.elidedText(
            text, Qt.TextElideMode.ElideRight, self._PROJECT_NAME_WIDTH))
        self._project_btn.setToolTip(
            f"{path or text}\nOpen, create or switch project" if name
            else "Open, create or switch project")
        self._fit_tabs()

    def _fit_tabs(self):
        """Labelled tabs when they all fit, icons only when they do not."""
        lay = self.layout()
        m = lay.contentsMargins()
        fixed = (m.left() + m.right() + self._logo.width() + 3 * self._GAP + 1
                 + self._project_btn.sizeHint().width()
                 + self._settings_btn.sizeHint().width()
                 + self._help_btn.sizeHint().width()
                 + sum(_WindowButton.WIDTH for b in self._window_buttons
                       if not b.isHidden()) + 8
                 + lay.spacing() * (len(self._tabs) + 9))
        need = fixed + sum(t.full_width for t in self._tabs.values())
        compact = need > self.width()
        for tab in self._tabs.values():
            tab.set_compact(compact)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit_tabs()

    def refresh_theme(self):
        fg = get_color('fg_primary')
        for icon, btn in self._buttons.items():
            btn.setIcon(make_icon(icon, fg, 18))
        self.update()
        self._logo.update()
        for tab in self._tabs.values():
            tab.update()

    def paintEvent(self, event):
        p = QPainter(self)
        w, h = self.width(), self.height()
        p.fillRect(0, 0, w, h, QColor(get_color('bg_secondary')))
        p.fillRect(0, h - 1, w, 1, QColor(get_color('border')))
        p.end()

    def _select(self, mode: str):
        self.set_active(mode)
        self.mode_selected.emit(mode)
