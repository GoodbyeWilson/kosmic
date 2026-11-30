# Small widgets the Project page and its study Details dialog share: status
# chips, cards, key/value rows, a checklist, icon buttons, and the words
# for a study's state.
from __future__ import annotations

from PyQt6.QtCore import QSize, Qt
from PyQt6.QtGui import QColor, QCursor
from PyQt6.QtWidgets import (
    QFrame, QGridLayout, QHBoxLayout, QLabel, QMenu, QPushButton, QVBoxLayout,
    QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import SecondaryButton

# Deterministic per-study identity dots (cycled).
DOT_COLORS = ('#9b59b6', '#2ecc71', '#3498db', '#f39c12',
              '#1abc9c', '#e84393', '#e74c3c', '#16a085')


def dot_icon(color_hex: str):
    """Small filled-circle icon used as a study identity marker."""
    from PyQt6.QtGui import QIcon, QPainter, QPixmap
    pm = QPixmap(12, 12)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setBrush(QColor(color_hex))
    p.setPen(Qt.PenStyle.NoPen)
    p.drawEllipse(1, 1, 10, 10)
    p.end()
    return QIcon(pm)


def repolish(widget: QWidget) -> None:
    widget.style().unpolish(widget)
    widget.style().polish(widget)


def chip(text: str = "", state: str = "neutral") -> QLabel:
    """A small filled status chip: 'active', 'ready', 'attention', 'neutral'."""
    label = QLabel()
    label.setProperty("role", "cell_chip")
    label.setAlignment(Qt.AlignmentFlag.AlignCenter)
    set_chip(label, text, state)
    return label


def set_chip(label: QLabel, text: str, state: str) -> None:
    label.setText(text)
    label.setProperty("state", state)
    repolish(label)
    label.ensurePolished()
    label.setMinimumWidth(label.sizeHint().width())   # never clipped


def card() -> tuple[QFrame, QVBoxLayout]:
    frame = QFrame()
    frame.setObjectName("info_panel")
    lay = QVBoxLayout(frame)
    lay.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
    lay.setSpacing(T.SPACE_SM)
    return frame, lay


def action_button(text: str, icon: str) -> QPushButton:
    """A left-aligned secondary button with an icon."""
    btn = SecondaryButton(text)
    btn.setProperty("action_row", True)
    btn.setProperty("icon_name", icon)
    btn.setIconSize(QSize(16, 16))
    btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
    return btn


def more_button(menu: QMenu, tooltip: str) -> QPushButton:
    """An icon-only "..." button that opens 'menu'."""
    btn = SecondaryButton("")
    btn.setProperty("icon_only", True)
    btn.setProperty("icon_name", "ellipsis")
    btn.setIconSize(QSize(18, 18))
    btn.setFixedSize(T.CONTROL_HEIGHT + T.SPACE_SM, T.CONTROL_HEIGHT)
    btn.setToolTip(tooltip)
    btn.setMenu(menu)
    return btn


def refresh_icons(buttons, primary_colour: str = "#ffffff") -> None:
    """Recolour the buttons' icons for the current theme."""
    fg = get_color('fg_primary')
    for btn in buttons:
        name = btn.property("icon_name")
        if name:
            colour = primary_colour if btn.objectName() == "primary_button" else fg
            btn.setIcon(make_icon(name, colour, 16))


class KeyValues(QWidget):
    """Rows of 'key   value' with an optional tick."""

    def __init__(self, rows: list[tuple[str, str]]):
        super().__init__()
        grid = QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(T.SPACE_LG)
        grid.setVerticalSpacing(T.SPACE_SM)
        self._values: dict[str, QLabel] = {}
        self._icons: dict[str, QLabel] = {}
        for i, (key, label) in enumerate(rows):
            k = QLabel(label)
            k.setProperty("role", "kv_key")
            grid.addWidget(k, i, 0)
            v = QLabel("")
            v.setProperty("role", "kv_value")
            v.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            grid.addWidget(v, i, 1)
            ic = QLabel()
            ic.setFixedSize(16, 16)
            grid.addWidget(ic, i, 2)
            self._values[key], self._icons[key] = v, ic
        grid.setColumnStretch(1, 1)

    def set(self, key: str, value: str, ok: bool | None = None, tooltip: str = "") -> None:
        self._values[key].setText(value)
        self._values[key].setToolTip(tooltip)
        icon = self._icons[key]
        if ok is None:
            icon.clear()
        else:
            icon.setPixmap(make_icon("circle-check" if ok else "circle",
                                     get_color('success' if ok else 'fg_tertiary'), 16)
                           .pixmap(16, 16))


class Checklist(QWidget):
    """A short list of things done (ticked) or still to do."""

    def __init__(self, items: list[tuple[str, str]]):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(T.SPACE_SM)
        self.rows: dict[str, tuple[QLabel, QLabel]] = {}
        for key, text in items:
            row = QHBoxLayout()
            row.setSpacing(T.SPACE_SM)
            icon = QLabel()
            icon.setFixedSize(18, 18)
            row.addWidget(icon)
            label = QLabel(text)
            label.setProperty("role", "checklist_item")
            row.addWidget(label, 1)
            lay.addLayout(row)
            self.rows[key] = (icon, label)

    def set(self, key: str, done: bool) -> None:
        icon, label = self.rows[key]
        icon.setPixmap(make_icon("circle-check" if done else "circle",
                                 get_color('success' if done else 'fg_tertiary'), 18)
                       .pixmap(18, 18))
        label.setProperty("done", done)
        repolish(label)


def study_verdict(status: dict, semantics: dict) -> str:
    """What a study needs next, in one phrase."""
    if not status["raw_data"] and not status["processed"]:
        return "No data"
    if not status["processed"]:
        return "Raw only: convert in scRNA Load Data"
    if not semantics:
        return "Samples and conditions not set"
    if not (status["de_results"] and status["pseudobulk"]):
        return "Needs DE and pseudobulk"
    return "Ready for meta-analysis"


def conditions_text(semantics: dict) -> str:
    roles = sorted({r for r in (semantics.get('role_map') or {}).values()
                    if r != 'exclude'})
    return f"{len(roles)} ({', '.join(roles)})" if roles else ""


def parse_accessions(raw: str) -> list[str]:
    """Pasted or typed text as a clean accession list: split on newlines
    and commas, trimmed, without path separators, reserved names or
    repeats."""
    candidates: list[str] = []
    for chunk in raw.replace(",", "\n").splitlines():
        name = chunk.strip()
        if not name or name.startswith("."):
            continue
        if "/" in name or "\\" in name:
            continue
        if name == "meta_analysis":
            continue
        if name not in candidates:
            candidates.append(name)
    return candidates
