# DatasetOverview -- the one "here is your dataset" layout (ADR-020 5c).
#
# Load Data in single-cell analysis and in differential expression show the
# same things in the same places; the pages supply names, numbers and checks:
#
#     ov = DatasetOverview(stats=(("cells", "Cells"), ("genes", "Genes")))
#     ov.checks.add_row('counts', "Counts", "The matrix DE reads.")
#     ov.details.add_row('file', "File")
#     ov.show_loading("Loading Chaffin.h5ad", "12.4 GB")
#     ...
#     ov.set_name("Chaffin"); ov.stats['cells'].set_value("346,908")
#     ov.checks.set_value('counts', "DecontX-corrected", ok=True)
#     ov.show_content()
#     ov.show_message("No data yet", "Add data on the Project overview.", [button])
#
# One of three states fills the same place at the top of the page -- loading,
# the dataset, or a message -- so switching between them moves nothing else.
# The column's width comes from the window, never from its contents
# (COLUMN_MAX_WIDTH at most), and pages anchor it top-left.
from __future__ import annotations

from typing import Optional, Sequence

from PyQt6.QtCore import QElapsedTimer, QRectF, Qt, QTimer
from PyQt6.QtGui import QColor, QPainter, QPen
from PyQt6.QtWidgets import (
    QFrame, QGridLayout, QHBoxLayout, QLabel, QSizePolicy, QToolButton,
    QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets.semantic import CaptionLabel, StatusLabel


def _elapsed_text(ms: int) -> str:
    s = ms // 1000
    return f"{s} s" if s < 60 else f"{s // 60} min {s % 60} s"


def _card(role: str = "dataset_card") -> tuple[QFrame, QVBoxLayout]:
    frame = QFrame()
    frame.setProperty("role", role)
    lay = QVBoxLayout(frame)
    lay.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
    lay.setSpacing(T.SPACE_SM)
    return frame, lay


class Spinner(QWidget):
    """An indeterminate busy ring; it turns only while shown."""

    SIZE = 44

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setFixedSize(self.SIZE, self.SIZE)
        self._angle = 0
        self._timer = QTimer(self)
        self._timer.setInterval(16)
        self._timer.timeout.connect(self._turn)

    def _turn(self) -> None:
        self._angle = (self._angle + 6) % 360
        self.update()

    def showEvent(self, event):
        super().showEvent(event)
        self._timer.start()

    def hideEvent(self, event):
        super().hideEvent(event)
        self._timer.stop()

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        rect = QRectF(3, 3, self.SIZE - 6, self.SIZE - 6)
        track = QPen(QColor(get_color('border')), 4)
        p.setPen(track)
        p.drawEllipse(rect)
        arc = QPen(QColor(get_color('accent_primary')), 4)
        arc.setCapStyle(Qt.PenCapStyle.RoundCap)
        p.setPen(arc)
        p.drawArc(rect, -self._angle * 16, 100 * 16)
        p.end()


class LoadingPanel(QFrame):
    """A large spinner, what is loading, and how long it has taken."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setProperty("role", "dataset_card")
        self.setMinimumHeight(240)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(T.SPACE_LG, T.SPACE_XL, T.SPACE_LG, T.SPACE_XL)
        lay.setSpacing(T.SPACE_SM)
        lay.addStretch(1)
        self.spinner = Spinner()
        lay.addWidget(self.spinner, 0, Qt.AlignmentFlag.AlignHCenter)
        lay.addSpacing(T.SPACE_SM)
        self.title = QLabel("")
        self.title.setProperty("role", "card_title")
        self.title.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(self.title)
        self.detail = CaptionLabel("")
        self.detail.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.detail.setWordWrap(True)
        lay.addWidget(self.detail)
        lay.addStretch(1)
        self._detail = ""
        self._clock = QElapsedTimer()
        self._tick = QTimer(self)
        self._tick.setInterval(1000)
        self._tick.timeout.connect(self._show_elapsed)

    def start(self, title: str, detail: str = "") -> None:
        self.title.setText(title)
        self._detail = detail
        self._clock.start()
        self._show_elapsed()
        self._tick.start()

    def stop(self) -> None:
        self._tick.stop()

    def _show_elapsed(self) -> None:
        parts = [self._detail] if self._detail else []
        if self._clock.isValid() and self._clock.elapsed() >= 1000:
            parts.append(f"{_elapsed_text(self._clock.elapsed())} so far")
        self.detail.setText(" · ".join(parts))


class StatTile(QFrame):
    """One key number over its name (Cells, Genes, ...)."""

    def __init__(self, caption: str, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setProperty("role", "stat_tile")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(T.SPACE_MD, T.SPACE_SM, T.SPACE_MD, T.SPACE_SM)
        lay.setSpacing(0)
        self.value = QLabel("—")
        self.value.setProperty("role", "stat_value")
        lay.addWidget(self.value)
        lay.addWidget(CaptionLabel(caption))

    def set_value(self, text: str) -> None:
        self.value.setText(text or "—")


class CheckList(QFrame):
    """What matters about the dataset, one line each: a pass (✓), a warning
    (⚠, with what to do in its tooltip) or a plain fact (no mark).

    'add_row(key, label, tip, action=)' declares a row up front -- 'action'
    is an optional widget at its end (a menu button); 'set_value(key, text,
    ok=, tooltip=)' fills it: ok=True passes, ok=False warns, None neither.
    """

    def __init__(self, title: str = "Checks", parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setProperty("role", "dataset_card")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
        lay.setSpacing(T.SPACE_XS)
        heading = QLabel(title)
        heading.setProperty("role", "card_subtitle")
        lay.addWidget(heading)
        self._rows_layout = QVBoxLayout()
        self._rows_layout.setSpacing(0)
        lay.addLayout(self._rows_layout)
        self.footer = QHBoxLayout()
        self.footer.setContentsMargins(0, T.SPACE_XS, 0, 0)
        lay.addLayout(self.footer)
        self._rows: dict[str, tuple[QWidget, QLabel, QLabel]] = {}

    def add_row(self, key: str, label: str, tip: Optional[str] = None, *,
                action: Optional[QWidget] = None) -> None:
        row = QWidget()
        row.setAttribute(Qt.WidgetAttribute.WA_StyledBackground)
        row.setProperty("role", "check_row")
        row.setProperty("first", not self._rows)
        h = QHBoxLayout(row)
        h.setContentsMargins(0, T.SPACE_SM, 0, T.SPACE_SM)
        h.setSpacing(T.SPACE_MD)
        icon = QLabel()
        icon.setFixedSize(18, 18)
        h.addWidget(icon)
        name = QLabel(label)
        name.setProperty("role", "check_label")
        if tip:
            name.setToolTip(tip)
        h.addWidget(name, 1)
        value = QLabel("")
        value.setProperty("role", "check_value")
        value.setWordWrap(True)
        value.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        h.addWidget(value, 2)
        if action is not None:
            h.addWidget(action)
        self._rows_layout.addWidget(row)
        self._rows[key] = (row, value, icon)

    def set_value(self, key: str, text: str, *, ok: Optional[bool] = None,
                  tooltip: Optional[str] = None) -> None:
        _row, value, icon = self._rows[key]
        value.setText(text)
        value.setToolTip(tooltip or "")
        if ok is None:
            icon.clear()
        else:
            name, colour = (('circle-check', 'success') if ok
                            else ('triangle-alert', 'warning'))
            icon.setPixmap(make_icon(name, get_color(colour), 18).pixmap(18, 18))

    def value(self, key: str) -> str:
        return self._rows[key][1].text()


class DetailsList(QWidget):
    """Facts about the file, folded away under one line ("File details")."""

    def __init__(self, title: str = "File details", parent: Optional[QWidget] = None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(T.SPACE_XS)
        self.toggle = QToolButton()
        self.toggle.setProperty("role", "details_toggle")
        self.toggle.setText(title)
        self.toggle.setCheckable(True)
        self.toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.toggle.setCursor(Qt.CursorShape.PointingHandCursor)
        self.toggle.toggled.connect(self._on_toggled)
        lay.addWidget(self.toggle, 0, Qt.AlignmentFlag.AlignLeft)
        self.body = QFrame()
        self.body.setProperty("role", "dataset_card")
        self._grid = QGridLayout(self.body)
        self._grid.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
        self._grid.setHorizontalSpacing(T.SPACE_LG)
        self._grid.setVerticalSpacing(T.SPACE_XS)
        self._grid.setColumnStretch(1, 1)
        self.body.hide()
        lay.addWidget(self.body)
        self._rows: dict[str, QLabel] = {}
        self._on_toggled(False)

    def _on_toggled(self, shown: bool) -> None:
        self.body.setVisible(shown)
        self.toggle.setIcon(make_icon('chevron-down' if shown else 'chevron-right',
                                      get_color('accent_primary'), 14))

    def add_row(self, key: str, label: str, tip: Optional[str] = None) -> None:
        r = len(self._rows)
        name = QLabel(label)
        name.setProperty("role", "kv_key")
        if tip:
            name.setToolTip(tip)
        value = QLabel("")
        value.setProperty("role", "kv_value")
        value.setWordWrap(True)
        value.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self._grid.addWidget(name, r, 0, Qt.AlignmentFlag.AlignTop)
        self._grid.addWidget(value, r, 1)
        self._rows[key] = value

    def set_value(self, key: str, text: str, *, tooltip: Optional[str] = None) -> None:
        self._rows[key].setText(text)
        self._rows[key].setToolTip(tooltip or "")

    def refresh_theme(self) -> None:
        self._on_toggled(self.toggle.isChecked())


class MessagePanel(QFrame):
    """Why there is no dataset to show, and what to do: a title, a line of
    text and the page's buttons."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setProperty("role", "dataset_card")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(T.SPACE_LG, T.SPACE_LG, T.SPACE_LG, T.SPACE_LG)
        lay.setSpacing(T.SPACE_SM)
        self.title = QLabel("")
        self.title.setProperty("role", "card_title")
        lay.addWidget(self.title)
        self.text = CaptionLabel("")
        self.text.setWordWrap(True)
        lay.addWidget(self.text)
        self._buttons = QHBoxLayout()
        self._buttons.setContentsMargins(0, T.SPACE_SM, 0, 0)
        self._buttons.setSpacing(T.SPACE_SM)
        self._buttons.addStretch(1)
        lay.addLayout(self._buttons)
        self._shown: list[QWidget] = []

    def set_message(self, title: str, text: str, buttons: Sequence[QWidget] = ()) -> None:
        self.title.setText(title)
        self.text.setText(text)
        for b in self._shown:
            self._buttons.removeWidget(b)
            b.hide()
        self._shown = list(buttons)
        for i, b in enumerate(self._shown):
            self._buttons.insertWidget(i, b)
            b.show()


class DatasetOverview(QWidget):
    """Loading, the dataset, or a message, in one place at the top of the page."""

    #: The widest the column grows; narrower windows get their own width.
    COLUMN_MAX_WIDTH = 1100

    def __init__(self, *, stats: Sequence[tuple[str, str]],
                 icon: str = "dataset", parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setMaximumWidth(self.COLUMN_MAX_WIDTH)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Maximum)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(T.SPACE_MD)

        self.loading = LoadingPanel()
        self.loading.hide()
        outer.addWidget(self.loading)
        self.message = MessagePanel()
        self.message.hide()
        outer.addWidget(self.message)

        self.content = QWidget()
        content = QVBoxLayout(self.content)
        content.setContentsMargins(0, 0, 0, 0)
        content.setSpacing(T.SPACE_MD)
        outer.addWidget(self.content)

        # -- the dataset: name, where it is, its key numbers --
        self.hero, hero = _card()
        identity = QHBoxLayout()
        identity.setSpacing(T.SPACE_MD)
        self._icon_name = icon
        self._icon = QLabel()
        self._icon.setFixedSize(24, 24)
        identity.addWidget(self._icon, 0, Qt.AlignmentFlag.AlignTop)
        names = QVBoxLayout()
        names.setSpacing(0)
        name_row = QHBoxLayout()
        name_row.setSpacing(T.SPACE_SM)
        self.name = QLabel("")
        self.name.setProperty("role", "card_title")
        name_row.addWidget(self.name)
        self.badge = QLabel("Active")
        self.badge.setProperty("role", "active_badge")
        self.badge.hide()
        name_row.addWidget(self.badge, 0, Qt.AlignmentFlag.AlignVCenter)
        name_row.addStretch(1)
        names.addLayout(name_row)
        self.subtitle = CaptionLabel("")
        self.subtitle.setWordWrap(True)
        names.addWidget(self.subtitle)
        self.status = StatusLabel("", state='info')
        self.status.setWordWrap(True)
        self.status.hide()
        names.addWidget(self.status)
        identity.addLayout(names, 1)
        hero.addLayout(identity)
        hero.addSpacing(T.SPACE_XS)
        tiles = QGridLayout()
        tiles.setHorizontalSpacing(T.SPACE_SM)
        self.stats: dict[str, StatTile] = {}
        for i, (key, label) in enumerate(stats):
            tile = StatTile(label)
            tiles.addWidget(tile, 0, i)
            tiles.setColumnStretch(i, 1)
            self.stats[key] = tile
        hero.addLayout(tiles)
        content.addWidget(self.hero)

        # -- what matters, then the file's details --
        self.panels_widget = QWidget()
        panels = QVBoxLayout(self.panels_widget)
        panels.setContentsMargins(0, 0, 0, 0)
        panels.setSpacing(T.SPACE_SM)
        self.checks = CheckList()
        panels.addWidget(self.checks)
        self.details = DetailsList()
        panels.addWidget(self.details)
        content.addWidget(self.panels_widget)

        # -- page-specific extras --
        self.extra_layout = QVBoxLayout()
        self.extra_layout.setContentsMargins(0, 0, 0, 0)
        self.extra_layout.setSpacing(T.SPACE_MD)
        content.addLayout(self.extra_layout)
        self.content.hide()          # the page shows a state when it has one
        self.refresh_theme()

    # -- the three states ----------------------------------------------------

    def show_loading(self, title: str, detail: str = "") -> None:
        self.message.hide()
        self.content.hide()
        self.loading.start(title, detail)
        self.loading.show()

    def show_content(self) -> None:
        self.loading.stop()
        self.loading.hide()
        self.message.hide()
        self.content.show()

    def show_message(self, title: str, text: str,
                     buttons: Sequence[QWidget] = ()) -> None:
        self.loading.stop()
        self.loading.hide()
        self.content.hide()
        self.message.set_message(title, text, buttons)
        self.message.show()

    def is_loading(self) -> bool:
        return not self.loading.isHidden()

    # -- the dataset -----------------------------------------------------------

    def set_name(self, text: str, tooltip: str = "") -> None:
        self.name.setText(text)
        self.name.setToolTip(tooltip)

    def set_subtitle(self, text: str, tooltip: str = "") -> None:
        self.subtitle.setText(text)
        self.subtitle.setToolTip(tooltip)

    def set_status(self, text: str, state: str = 'info', tooltip: str = "") -> None:
        """A line under the subtitle (an error, "not loaded yet"); empty
        text hides it."""
        self.status.setText(text)
        self.status.set_state(state)
        self.status.setToolTip(tooltip)
        self.status.setVisible(bool(text))

    def refresh_theme(self) -> None:
        self._icon.setPixmap(make_icon(self._icon_name, get_color('accent_primary'), 24)
                             .pixmap(24, 24))
        self.details.refresh_theme()


def file_size_text(num_bytes: int) -> str:
    """12.43 GB, 512.0 MB."""
    mb = num_bytes / (1024 * 1024)
    return f"{mb / 1024:.2f} GB" if mb >= 1024 else f"{mb:.1f} MB"
