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

from PyQt6.QtCore import QObject, QSize, Qt, pyqtSignal
from PyQt6.QtWidgets import (
    QButtonGroup, QFrame, QHBoxLayout, QScrollArea, QStackedWidget,
    QToolButton, QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets.semantic import PrimaryButton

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

    def set_enabled(self, key: str, enabled: bool) -> None:
        self._steps[key][0].setEnabled(enabled)

    def is_enabled(self, key: str) -> bool:
        return self._steps[key][0].isEnabled()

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


def stage_card(content: QWidget) -> QFrame:
    """'content' in an outline, on the page's own colour; plots in it
    take that colour too (theme.style_pg_plot)."""
    card = QFrame()
    card.setProperty("role", "stage_card")
    lay = QVBoxLayout(card)
    lay.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
    lay.addWidget(content)
    import pyqtgraph as pg
    for plot in [content, *content.findChildren(pg.PlotWidget)]:
        if isinstance(plot, pg.PlotWidget):
            plot.setBackground(get_color('bg_secondary'))
    return card


class _StageActions(QWidget):
    """A stage's buttons at the foot of its settings: the others (Skip,
    Find again) side by side, then the stage's own action, full width."""

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, T.SPACE_MD, 0, 0)
        lay.setSpacing(T.SPACE_SM)
        self._others = QHBoxLayout()
        self._others.setSpacing(T.SPACE_SM)
        lay.addLayout(self._others)
        self._main = QVBoxLayout()
        self._main.setSpacing(T.SPACE_SM)
        lay.addLayout(self._main)

    def add(self, btn, primary: bool) -> None:
        (self._main if primary else self._others).addWidget(btn)


def settings_panel(page: QWidget, width: int = 300) -> QFrame:
    """A stage's settings, scrolling, in an outline beside its picture,
    with the stage's buttons pinned at the foot ('panel.actions')."""
    page.setObjectName("stage_settings")
    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    scroll.setFrameShape(QFrame.Shape.NoFrame)
    scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    scroll.viewport().setAutoFillBackground(False)
    scroll.setWidget(page)
    body = QWidget()
    lay = QVBoxLayout(body)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(0)
    lay.addWidget(scroll, 1)
    actions = _StageActions()
    lay.addWidget(actions)
    card = stage_card(body)
    card.setFixedWidth(width)
    card.actions = actions
    return card


def stage_screen(visual: QWidget, settings: QWidget, *, card_visual: bool = True) -> QWidget:
    """A stage's screen: its picture and, beside it, its settings card.
    'card_visual' is off for a picture already made of framed boxes."""
    w = QWidget()
    h = QHBoxLayout(w)
    h.setContentsMargins(0, 0, 0, 0)
    h.setSpacing(T.SPACE_LG)
    h.addWidget(stage_card(visual) if card_visual else visual, 1)
    h.addWidget(settings)
    w.actions = getattr(settings, 'actions', None)
    return w


def emphasise(btn, due: bool) -> None:
    """Blue while it is the thing to do; plain otherwise, so a screen has
    one blue button."""
    name = "primary_button" if due else "secondary_button"
    if btn.objectName() != name:
        btn.setObjectName(name)
        btn.style().unpolish(btn)
        btn.style().polish(btn)


#: Content margins for a page in stages: room from the header above, the
#: action bar below and the window's edge.
STAGE_PAGE_MARGINS = (T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_LG)


class StagePager(QObject):
    """A page that works in stages (QC, Cluster): the step bar, one screen
    per stage, each stage's actions at the foot of its settings, and
    'Next: <stage>' in the page's action bar once the shown stage is
    finished.

    On new data the next stage to do is shown; after a stage runs it stays
    shown, so you see its result, and Next takes you on.

        pager = StagePager(page, (('pca', 'bar-chart-2', "PCA", False), ...),
                           landing='clustering')
        pager.add_screen('pca', widget)
        pager.add_action('pca', run_btn, primary=True)
        pager.finish()
        pager.update({'pca': True, ...}, data_id=path)
    """

    def __init__(self, page, stages, *, landing: str):
        super().__init__(page)
        self._page = page
        self.bar = StepBar()
        self.stack = QStackedWidget()
        self._order: list[str] = []
        self._labels: dict[str, str] = {}
        self._optional: dict[str, bool] = {}
        for key, icon, label, optional in stages:
            self.bar.add_step(key, icon, label, optional=optional)
            self._order.append(key)
            self._labels[key] = label
            self._optional[key] = optional
        self.bar.step_chosen.connect(self.show)
        # Room around the step bar and the screens.
        page.content_layout.setContentsMargins(*STAGE_PAGE_MARGINS)
        page.content_layout.setSpacing(T.SPACE_MD)
        self._index: dict[str, int] = {}
        self._panels: dict = {}
        self._actions: dict[str, list] = {k: [] for k in self._order}
        self._done = {k: False for k in self._order}
        self._skipped: set = set()
        self._landing = landing
        self._data_id = None
        self.current = self._order[0]
        self._shown_hooks: list = []
        self._holds: list = []
        self.next_btn = PrimaryButton("")
        self.next_btn.clicked.connect(self.go_next)
        self.next_btn.hide()

    @property
    def order(self) -> tuple:
        return tuple(self._order)

    def add_screen(self, key: str, widget) -> None:
        self._index[key] = self.stack.addWidget(widget)
        self._panels[key] = getattr(widget, 'actions', None)

    def add_action(self, key: str, btn, *, primary: bool) -> None:
        """A stage's button: at the foot of its settings (stage_screen), by
        the numbers it runs with; else in the page's action bar."""
        panel = self._panels.get(key)
        if panel is not None:
            panel.add(btn, primary)
        else:
            bar = self._page.action_bar
            (bar.add_primary if primary else bar.add_secondary)(btn)
        self._actions[key].append(btn)
        btn.setProperty("base_tip", btn.toolTip())
        btn.hide()

    def finish(self) -> None:
        """Call after the stages' actions: Next sits after them."""
        self._page.action_bar.add_primary(self.next_btn)

    def allow(self, btn, ok: bool, why: str = "") -> None:
        """Whether a stage's button can be used now. It stays in place
        either way: greyed when not, with 'why' as its tooltip."""
        btn.setEnabled(bool(ok))
        btn.setToolTip(btn.property("base_tip") or "" if ok else why)

    def hold_when(self, test) -> None:
        """Keep Continue plain while test() is true (unsaved edits)."""
        self._holds.append(test)

    def refresh(self) -> None:
        """Re-apply Next and Continue after something test()s changed."""
        self._sync_next()

    def on_show(self, hook) -> None:
        """Call hook(key) each time a stage is shown."""
        self._shown_hooks.append(hook)

    def show(self, key: str) -> None:
        self.current = key
        self.bar.set_current(key)
        self.stack.setCurrentIndex(self._index[key])
        for stage, buttons in self._actions.items():
            for btn in buttons:
                btn.setVisible(stage == key)
        self._sync_next()
        for hook in self._shown_hooks:
            hook(key)

    def finished(self, key: str) -> bool:
        return self._done[key] or key in self._skipped

    def n_finished(self) -> int:
        return sum(self.finished(k) for k in self._order)

    def update(self, done: dict, skipped=(), *, data_id=None) -> None:
        """The stages' states; on new data, show the next stage to do (an
        optional stage after the last required one is not 'to do')."""
        self._done = {k: bool(done.get(k)) for k in self._order}
        self._skipped = set(skipped)
        for key in self._order:
            self.bar.set_state(key, 'done' if self._done[key]
                               else 'skipped' if key in self._skipped else 'todo')
        if data_id is not None and data_id != self._data_id:
            self._data_id = data_id
            todo = [k for k in self._path() if not self.finished(k)]
            self.current = todo[0] if todo else self._landing
        self.show(self.current)

    def _path(self) -> list:
        """The stages up to the last required one. An optional stage after
        it (Cluster's Subcluster) is reached from the step bar only: Next
        never leads there, so once the required stages are done, Continue
        is the way on."""
        last_required = max(i for i, k in enumerate(self._order) if not self._optional[k])
        return self._order[:last_required + 1]

    def _later(self) -> list:
        """The stages after the shown one on the way through the page."""
        path = self._path()
        if self.current not in path:
            return []
        return path[path.index(self.current) + 1:]

    def _next_stage(self):
        later = self._later()
        return next((k for k in later if not self.finished(k)), None)

    def _sync_next(self) -> None:
        """Next is on every stage with one after it, so it never comes and
        goes; it is greyed until the shown stage is done (or skipped)."""
        later = self._later()
        self.next_btn.setVisible(bool(later))
        ready = self.finished(self.current)
        if later:
            nxt = self._next_stage() or later[0]
            self.next_btn.setText(f"Next: {self._labels[nxt]}")
            self.next_btn.setEnabled(ready)
            self.next_btn.setToolTip("" if ready else "Run this stage first"
                                     + (", or skip it." if self._optional[self.current] else "."))
        # Once every required stage is done, Continue (the page's next
        # step) is the one blue button.
        required_done = all(self._done[k] for k in self._order if not self._optional[k])
        emphasise(self.next_btn, ready and not required_done)
        self._page.action_bar.hold_continue(
            not required_done or any(test() for test in self._holds))

    def go_next(self) -> None:
        nxt = self._next_stage()
        if nxt is not None:
            self.show(nxt)
