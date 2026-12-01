# StepBar -- the stages of a page that works in stages (QC, later Cluster),
# as a row of pills: each stage's icon and name, a tick once done, and the
# one shown highlighted. Choosing a pill shows that stage's screen; the page
# decides which stage is shown on arrival (the next one to do).
#
#     bar = StepBar()
#     bar.add_step('filter', 'filter-funnel', "Filter cells")
#     bar.add_step('doublets', 'cells', "Doublets", optional=True)
#     bar.step_chosen.connect(page.show_stage)
#     bar.set_state('filter', 'done'); bar.set_current('doublets')
from __future__ import annotations

from PyQt6.QtCore import QSize, Qt, pyqtSignal
from PyQt6.QtWidgets import QButtonGroup, QHBoxLayout, QToolButton, QWidget

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color

#: A stage's state: 'todo', 'done' or 'skipped'.
STATES = ('todo', 'done', 'skipped')
_TIPS = {'todo': "", 'done': "Done", 'skipped': "Skipped"}


class StepBar(QWidget):
    """A page's stages as pills; emits ``step_chosen(key)``."""

    step_chosen = pyqtSignal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._row = QHBoxLayout(self)
        self._row.setContentsMargins(0, 0, 0, 0)
        self._row.setSpacing(T.SPACE_XS)
        self._group = QButtonGroup(self)
        self._group.setExclusive(True)
        self._steps: dict[str, tuple[QToolButton, str]] = {}
        self._states: dict[str, str] = {}

    def add_step(self, key: str, icon: str, label: str, *, optional: bool = False) -> None:
        btn = QToolButton()
        btn.setProperty("role", "step_pill")
        btn.setText(f"{label}  ·  optional" if optional else label)
        btn.setCheckable(True)
        btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        btn.setIconSize(QSize(16, 16))
        btn.setCursor(Qt.CursorShape.PointingHandCursor)
        btn.clicked.connect(lambda _c=False, k=key: self.step_chosen.emit(k))
        self._group.addButton(btn)
        self._row.addWidget(btn)
        self._steps[key] = (btn, icon)
        self._states[key] = 'todo'
        self._paint(key)

    def set_state(self, key: str, state: str) -> None:
        if state not in STATES:
            raise ValueError(f"state must be one of {STATES}, got {state!r}")
        self._states[key] = state
        self._paint(key)

    def state(self, key: str) -> str:
        return self._states[key]

    def set_current(self, key: str) -> None:
        self._steps[key][0].setChecked(True)

    def current(self) -> str | None:
        for key, (btn, _icon) in self._steps.items():
            if btn.isChecked():
                return key
        return None

    def _paint(self, key: str) -> None:
        btn, icon = self._steps[key]
        state = self._states[key]
        if state == 'done':
            btn.setIcon(make_icon('circle-check', get_color('success'), 16))
        else:
            colour = get_color('fg_tertiary' if state == 'skipped' else 'accent_primary')
            btn.setIcon(make_icon(icon, colour, 16))
        btn.setToolTip(_TIPS[state])
        btn.setProperty("state", state)
        style = btn.style()
        style.unpolish(btn)
        style.polish(btn)

    def refresh_theme(self) -> None:
        for key in self._steps:
            self._paint(key)
