# The steps of a multi-step job as a row of cards (ADR-020 section 5): the
# Project page's workflow. Each card has a numbered badge (a tick once done,
# blue for the next step to do) and the step's name. Clicking a step
# selects it, outlined, and the page shows that step's guidance and
# actions. A summary at the right says where the job stands.
from __future__ import annotations

from typing import Optional, Sequence

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QCursor
from PyQt6.QtWidgets import QFrame, QHBoxLayout, QLabel, QSizePolicy, QVBoxLayout, QWidget

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color

_BADGE = 32


def _repolish(widget: QWidget) -> None:
    widget.style().unpolish(widget)
    widget.style().polish(widget)


class _StageCard(QFrame):
    clicked = pyqtSignal()

    def __init__(self, number: int, title: str):
        super().__init__()
        self.setProperty("role", "stage_card")
        self.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
        self.number = number
        row = QHBoxLayout(self)
        row.setContentsMargins(T.SPACE_MD, T.SPACE_SM, T.SPACE_LG, T.SPACE_SM)
        row.setSpacing(T.SPACE_MD)
        self.badge = QLabel(str(number))
        self.badge.setProperty("role", "stage_badge")
        self.badge.setFixedSize(_BADGE, _BADGE)
        self.badge.setAlignment(Qt.AlignmentFlag.AlignCenter)
        row.addWidget(self.badge)
        self.title = QLabel(title)
        self.title.setProperty("role", "stage_title")
        row.addWidget(self.title)
        self.state = ""
        self.setProperty("selected", False)

    def set_state(self, state: str) -> None:
        """'done', 'current' or 'todo'."""
        self.state = state
        for w in (self, self.badge, self.title):
            w.setProperty("state", state)
            _repolish(w)
        if state == "done":
            self.badge.setPixmap(make_icon("check", get_color('fg_inverse'), 18).pixmap(18, 18))
        else:
            self.badge.clear()
            self.badge.setText(str(self.number))
        self.setToolTip(("Done. " if state == "done" else "")
                        + "Show this step's guidance and actions.")

    def set_selected(self, selected: bool) -> None:
        self.setProperty("selected", selected)
        _repolish(self)

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()
        super().mousePressEvent(event)


class StageIndicator(QFrame):
    """Step cards in a row, arrows between them, a summary at the right.
    Clicking a step selects it and emits its index."""

    stage_clicked = pyqtSignal(int)

    def __init__(self, stages: Sequence[str], parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setProperty("role", "stage_indicator")
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        row = QHBoxLayout(self)
        row.setContentsMargins(T.SPACE_SM, T.SPACE_SM, T.SPACE_LG, T.SPACE_SM)
        row.setSpacing(T.SPACE_SM)
        self._cards: list[_StageCard] = []
        self._arrows: list[QLabel] = []
        for i, title in enumerate(stages):
            if i:
                arrow = QLabel()
                arrow.setFixedWidth(28)
                arrow.setAlignment(Qt.AlignmentFlag.AlignCenter)
                row.addWidget(arrow)
                self._arrows.append(arrow)
            card = _StageCard(i + 1, title)
            card.clicked.connect(lambda k=i: self._on_clicked(k))
            row.addWidget(card)
            self._cards.append(card)
        row.addStretch(1)

        divider = QFrame()
        divider.setProperty("role", "stage_divider")
        divider.setFixedWidth(1)
        row.addWidget(divider)
        row.addSpacing(T.SPACE_SM)
        self._summary_icon = QLabel()
        self._summary_icon.setFixedSize(36, 36)
        row.addWidget(self._summary_icon)
        summary = QVBoxLayout()
        summary.setSpacing(0)
        self._summary_title = QLabel("")
        self._summary_title.setProperty("role", "stage_summary_title")
        summary.addWidget(self._summary_title)
        self._summary_detail = QLabel("")
        self._summary_detail.setProperty("role", "stage_detail")
        summary.addWidget(self._summary_detail)
        row.addLayout(summary)
        self._ok = False
        self.set_state([False] * len(self._cards), 0)
        self.refresh_theme()

    def set_state(self, done: Sequence[bool], current: Optional[int]) -> None:
        """Ticks for the done steps; 'current' is the next one to do."""
        for i, card in enumerate(self._cards):
            card.set_state("done" if done[i] else "current" if i == current else "todo")

    def select(self, index: int) -> None:
        for i, card in enumerate(self._cards):
            card.set_selected(i == index)

    def selected(self) -> int:
        return next((i for i, c in enumerate(self._cards) if c.property("selected")), 0)

    def _on_clicked(self, index: int) -> None:
        self.select(index)
        self.stage_clicked.emit(index)

    def set_summary(self, title: str, detail: str, ok: bool) -> None:
        self._ok = ok
        self._summary_title.setText(title)
        self._summary_title.setProperty("state", "ok" if ok else "todo")
        _repolish(self._summary_title)
        self._summary_detail.setText(detail)
        self._refresh_summary_icon()

    def _refresh_summary_icon(self) -> None:
        name, colour = (("circle-check", 'success') if self._ok else ("info", 'accent_primary'))
        self._summary_icon.setPixmap(make_icon(name, get_color(colour), 36).pixmap(36, 36))

    def refresh_theme(self) -> None:
        for arrow in self._arrows:
            arrow.setPixmap(make_icon("arrow-right", get_color('fg_tertiary'), 18).pixmap(18, 18))
        for card in self._cards:
            card.set_state(card.state or "todo")
        self._refresh_summary_icon()
