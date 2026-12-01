# The page frame (ADR-020): a page header at the top of a page and an action
# bar at its foot, offered by every page base as optional slots.
#
#     class DecontXTab(SimplePage):
#         def _setup_ui(self):
#             self.set_page_header("Decontaminate", "Remove ambient RNA ...")
#             self.page_header.set_status('optional')
#             bar = self.action_bar
#             bar.add_primary(self._run_btn)
#             bar.set_previous("Marker Check", lambda: ws.switch_tab(5))
#             bar.set_continue("Decontaminate", lambda: ws.switch_tab(6))
#
# A page that never calls 'set_page_header' or touches 'action_bar' looks as
# it did; the slots are created on first use.
from __future__ import annotations

from typing import Callable, Optional

from PyQt6.QtCore import QEvent, QSize, Qt
from PyQt6.QtWidgets import QHBoxLayout, QLabel, QSizePolicy, QVBoxLayout, QWidget

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets.overview import StatusChip
from kosmic.gui.shared.widgets.semantic import PrimaryButton, SecondaryButton

#: The four step states (ADR-020 rule 4), and 'running' while a page loads
#: or runs: (chip text, chip state).
STEP_STATUS = {
    'running': ("Running", 'info'),
    'completed': ("Completed", 'success'),
    'not_run': ("Not run", 'neutral'),
    'optional': ("Optional", 'info'),
    'attention': ("Needs attention", 'warning'),
}


class PageHeader(QWidget):
    """The page's title (its step name), one line of purpose, and a status
    chip at the right."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground)
        self.setProperty("role", "page_header_bar")
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        row = QHBoxLayout(self)
        row.setContentsMargins(T.SPACE_LG, T.SPACE_MD, T.SPACE_LG, T.SPACE_MD)
        row.setSpacing(T.SPACE_MD)

        text = QVBoxLayout()
        text.setSpacing(T.SPACE_XS)
        self.title = QLabel("")
        self.title.setProperty("role", "page_title")
        text.addWidget(self.title)
        # One line: a wrapping label sizes the header for its narrowest
        # width, which left a gap under the title. It never forces the page
        # wider either; the tooltip has the whole line.
        self.purpose = QLabel("")
        self.purpose.setProperty("role", "page_purpose")
        self.purpose.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        text.addWidget(self.purpose)
        row.addLayout(text, 1)

        self.chip = StatusChip("", state='neutral')
        self.chip.hide()
        row.addWidget(self.chip, 0, Qt.AlignmentFlag.AlignTop)

    def set_text(self, title: str, purpose: str = "") -> None:
        self.title.setText(title)
        self.purpose.setText(purpose)
        self.purpose.setToolTip(purpose)
        self.purpose.setVisible(bool(purpose))

    def set_status(self, status: Optional[str], text: Optional[str] = None) -> None:
        """One of STEP_STATUS's keys, or None to hide the chip. 'text'
        replaces the default wording ("Completed", ...)."""
        if status is None:
            self.chip.hide()
            return
        label, state = STEP_STATUS[status]
        self.chip.setText(text or label)
        self.chip.set_state(state)
        self.chip.show()


class PageActionBar(QWidget):
    """The page's foot: ← previous step, secondary actions, then the primary
    action and "Continue to <next step> →" at the right. Hidden while none
    of its buttons is shown."""

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground)
        self.setProperty("role", "action_bar")
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        row = QHBoxLayout(self)
        row.setContentsMargins(T.SPACE_LG, T.SPACE_SM, T.SPACE_LG, T.SPACE_SM)
        row.setSpacing(T.SPACE_SM)

        self.previous_btn = SecondaryButton("")
        self.previous_btn.setIconSize(QSize(16, 16))
        self.previous_btn.hide()
        row.addWidget(self.previous_btn)
        self._secondary = QHBoxLayout()
        self._secondary.setSpacing(T.SPACE_SM)
        row.addLayout(self._secondary)
        row.addStretch(1)
        self._primary = QHBoxLayout()
        self._primary.setSpacing(T.SPACE_SM)
        row.addLayout(self._primary)

        self.continue_btn = PrimaryButton("")
        self.continue_btn.setIconSize(QSize(16, 16))
        # Icon after the text: the arrow points on to the next step.
        self.continue_btn.setLayoutDirection(Qt.LayoutDirection.RightToLeft)
        self.continue_btn.hide()
        row.addWidget(self.continue_btn)
        self._previous_cb: Optional[Callable] = None
        self._continue_cb: Optional[Callable] = None
        self._continue_tip = ""
        self.previous_btn.clicked.connect(lambda: self._previous_cb and self._previous_cb())
        self.continue_btn.clicked.connect(lambda: self._continue_cb and self._continue_cb())
        self._watched: list[QWidget] = []
        for btn in (self.previous_btn, self.continue_btn):
            self._watch(btn)
        self._refresh_icons()
        self._update_visibility()

    # ---- navigation ------------------------------------------------------
    def set_previous(self, step_name: str, callback: Callable) -> None:
        self.previous_btn.setText(step_name)
        self.previous_btn.setToolTip(f"Back to {step_name}")
        self._previous_cb = callback
        self.previous_btn.show()

    def set_continue(self, step_name: str, callback: Callable,
                     tooltip: str = "") -> None:
        self.continue_btn.setText(f"Continue to {step_name}")
        self._continue_tip = tooltip or f"Go to the next step: {step_name}."
        self.continue_btn.setToolTip(self._continue_tip)
        self._continue_cb = callback
        self.continue_btn.show()

    def set_continue_visible(self, visible: bool) -> None:
        self.continue_btn.setVisible(visible and self._continue_cb is not None)

    def set_continue_emphasis(self, done: bool) -> None:
        """Continue is plain until the page's step is done, then blue: the
        page's own action is what to do first (ADR-020)."""
        self._continue_due = done
        self._paint_continue()

    def hold_continue(self, held: bool) -> None:
        """Keep Continue plain while the page has more of its own to do
        (a page in stages, before its required stages are done)."""
        self._continue_held = held
        self._paint_continue()

    def _paint_continue(self) -> None:
        due = getattr(self, '_continue_due', False)
        held = getattr(self, '_continue_held', False)
        name = "primary_button" if due and not held else "secondary_button"
        if self.continue_btn.objectName() == name:
            return
        self.continue_btn.setObjectName(name)
        style = self.continue_btn.style()
        style.unpolish(self.continue_btn)
        style.polish(self.continue_btn)
        self._refresh_icons()

    def set_continue_enabled(self, enabled: bool, why_not: str = "") -> None:
        """Keep Continue in place but unavailable (the bar does not appear
        and disappear as a page loads); 'why_not' becomes its tooltip."""
        self.continue_btn.setEnabled(enabled)
        if not enabled and why_not:
            self.continue_btn.setToolTip(why_not)
        elif enabled:
            self.continue_btn.setToolTip(self._continue_tip)

    # ---- actions ---------------------------------------------------------
    def add_secondary(self, widget: QWidget) -> None:
        self._secondary.addWidget(widget)
        self._watch(widget)

    def add_primary(self, widget: QWidget) -> None:
        self._primary.addWidget(widget)
        self._watch(widget)

    # ---- visibility ------------------------------------------------------
    def _watch(self, widget: QWidget) -> None:
        self._watched.append(widget)
        widget.installEventFilter(self)
        self._update_visibility()

    def eventFilter(self, obj, event):
        if event.type() in (QEvent.Type.ShowToParent, QEvent.Type.HideToParent):
            self._update_visibility()
        return False

    def _update_visibility(self) -> None:
        self.setVisible(any(not w.isHidden() for w in self._watched))

    # ---- theme -----------------------------------------------------------
    def _refresh_icons(self) -> None:
        self.previous_btn.setIcon(make_icon("arrow-left", get_color('fg_primary'), 16))
        on_blue = self.continue_btn.objectName() == "primary_button"
        self.continue_btn.setIcon(make_icon(
            "arrow-right", get_color('fg_inverse' if on_blue else 'fg_primary'), 16))

    def showEvent(self, event):
        super().showEvent(event)
        self._refresh_icons()               # the theme may have changed


def sync_continue_emphasis(pages, completed) -> None:
    """Make each framed page's Continue blue when its step is done.
    'pages' maps step index to page; 'completed' step index to done."""
    for index, page in pages.items():
        page.action_bar.set_continue_emphasis(bool(completed.get(index)))


def frame_workflow_page(page, steps, index: int, go: Callable[[int], None]) -> None:
    """Give a workspace's step page its frame: the step's name and purpose
    as the header, and Previous / Continue to the steps either side.

    'steps' is the workspace's (name, purpose) list, 'index' this page's
    step, and 'go(i)' shows step i.
    """
    name, purpose = steps[index]
    page.set_page_header(name, purpose)
    bar = page.action_bar
    if index > 0:
        bar.set_previous(steps[index - 1][0], lambda: go(index - 1))
    if index + 1 < len(steps):
        bar.set_continue(steps[index + 1][0], lambda: go(index + 1))


class PageSlotsMixin:
    """The optional header and action bar of a page base. The base sets
    ``self._page_outer``, its outermost QVBoxLayout."""

    _page_outer: QVBoxLayout
    _page_header: Optional[PageHeader] = None
    _action_bar: Optional[PageActionBar] = None

    def set_page_header(self, title: str, purpose: str = "") -> PageHeader:
        if self._page_header is None:
            self._page_header = PageHeader()
            self._page_outer.insertWidget(0, self._page_header)
        self._page_header.set_text(title, purpose)
        return self._page_header

    @property
    def page_header(self) -> Optional[PageHeader]:
        return self._page_header

    def insert_below_header(self, widget: QWidget) -> None:
        """Put a full-width row under the page header (e.g. Project's
        stage indicator). Call after set_page_header."""
        index = 1 if self._page_header is not None else 0
        self._page_outer.insertWidget(index, widget)

    @property
    def action_bar(self) -> PageActionBar:
        if self._action_bar is None:
            self._action_bar = PageActionBar()
            self._page_outer.addWidget(self._action_bar)
        return self._action_bar
