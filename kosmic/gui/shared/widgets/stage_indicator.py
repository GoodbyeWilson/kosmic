# A compact horizontal row of stages, each ticked when done (ADR-020
# section 5): the Project page's guide through setting up a project, in
# place of five pages that showed the same table.
from __future__ import annotations

from typing import Optional, Sequence

from PyQt6.QtCore import QSize, Qt, pyqtSignal
from PyQt6.QtGui import QCursor
from PyQt6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QSizePolicy, QWidget

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color


class StageIndicator(QWidget):
    """Stages in a row: a tick or an open circle, the name, and
    "(optional)" where it applies. Clicking a stage emits its index."""

    stage_clicked = pyqtSignal(int)

    def __init__(self, stages: Sequence[str], optional=(), parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground)
        self.setProperty("role", "stage_indicator")
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        row = QHBoxLayout(self)
        row.setContentsMargins(T.SPACE_LG, T.SPACE_SM, T.SPACE_LG, T.SPACE_SM)
        row.setSpacing(T.SPACE_XS)
        self._buttons: list[QPushButton] = []
        self._done: list[bool] = [False] * len(stages)
        for i, name in enumerate(stages):
            if i:
                line = QLabel()
                line.setProperty("role", "stage_link")
                line.setFixedSize(T.SPACE_XL, 1)
                row.addWidget(line, 0, Qt.AlignmentFlag.AlignVCenter)
            text = f"{name} (optional)" if i in optional else name
            btn = QPushButton(text)
            btn.setProperty("role", "stage_step")
            btn.setFlat(True)
            btn.setIconSize(QSize(16, 16))
            btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
            btn.clicked.connect(lambda _c=False, k=i: self.stage_clicked.emit(k))
            row.addWidget(btn)
            self._buttons.append(btn)
        row.addStretch(1)
        self._refresh()

    def set_done(self, done: Sequence[bool]) -> None:
        self._done = list(done)[:len(self._buttons)]
        self._refresh()

    def _refresh(self) -> None:
        for btn, done in zip(self._buttons, self._done):
            btn.setIcon(make_icon("circle-check" if done else "circle",
                                  get_color('success' if done else 'fg_tertiary'), 16))
            btn.setProperty("done", done)
            btn.style().unpolish(btn)
            btn.style().polish(btn)
            btn.setToolTip(("Done. " if done else "") + "Open the help for this stage.")

    def refresh_theme(self) -> None:
        self._refresh()
