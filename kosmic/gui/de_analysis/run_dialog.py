# The popup Run DE Analysis opens when the study holds several cell types.
#
# Two choices, each a card: compare within each cell type (the default; a
# table of the cell types, ticked, with the ones too small to test greyed
# and the reason given), or all cells as one group (the cell types it would
# sum are named). Clicking anywhere on a card picks it. Run is the one blue
# button; it says what it will run, and greys out with a reason when
# nothing is ticked.
from __future__ import annotations

from PyQt6.QtCore import Qt
from PyQt6.QtGui import QColor
from PyQt6.QtWidgets import (
    QButtonGroup, QDialog, QFrame, QHBoxLayout, QHeaderView, QLabel,
    QPushButton, QRadioButton, QTreeWidget, QTreeWidgetItem, QVBoxLayout,
    QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.theme import NoScrollComboBox, get_color
from kosmic.gui.shared.widgets import PrimaryButton, SecondaryLabel
from kosmic.gui.shared.widgets.semantic import HeaderLabel, SecondaryButton


class _ChoiceCard(QFrame):
    """A bordered option: a radio button with a sentence under it.
    A click anywhere on the card picks it."""

    def __init__(self, title: str, text: str, group: QButtonGroup, parent=None):
        super().__init__(parent)
        self.setProperty("role", "choice_card")
        self.setProperty("selected", "false")
        self.radio = QRadioButton(title)
        group.addButton(self.radio)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(T.SPACE_MD, T.SPACE_MD, T.SPACE_MD, T.SPACE_MD)
        lay.setSpacing(T.SPACE_XS)
        lay.addWidget(self.radio)
        self.note = SecondaryLabel(text)
        self.note.setWordWrap(True)
        self.note.setContentsMargins(22, 0, 0, 0)
        lay.addWidget(self.note)
        self.body = QWidget()
        self.body_layout = QVBoxLayout(self.body)
        self.body_layout.setContentsMargins(22, T.SPACE_SM, 0, 0)
        self.body_layout.setSpacing(T.SPACE_SM)
        lay.addWidget(self.body)
        self.radio.toggled.connect(self._on_toggled)

    def _on_toggled(self, on: bool):
        self.setProperty("selected", "true" if on else "false")
        self.style().unpolish(self)
        self.style().polish(self)

    def mousePressEvent(self, event):
        self.radio.setChecked(True)
        super().mousePressEvent(event)


def _short_reason(plan, min_per_arm: int) -> str:
    """Why a cell type cannot be tested, in a few words."""
    if not plan.n_cells:
        return "no cells"
    short_d = plan.n_disease_samples < min_per_arm
    short_c = plan.n_control_samples < min_per_arm
    if short_d and short_c:
        return "too few donors"
    return "too few disease donors" if short_d else "too few control donors"


class RunDEDialog(QDialog):
    """Ask how to compare disease with control, and which cell types.

    'plan_for(column)' returns the cell-type plans for a column (raises
    ValueError when it cannot); 'offer_all' adds the all-cells-as-one-group
    choice. After exec: 'all_chosen()', 'column()' and 'checked_types()'.
    """

    def __init__(self, parent, columns, plan_for, *, min_cells: int,
                 min_per_arm: int, offer_all: bool = True):
        super().__init__(parent)
        self.setWindowTitle("Run DE analysis" if offer_all
                            else "Run DE per cell type")
        self.setMinimumWidth(600)
        self._plan_for = plan_for
        self._min_cells = min_cells
        self._min_per_arm = min_per_arm
        self._names: list[str] = []

        outer = QVBoxLayout(self)
        outer.setContentsMargins(T.SPACE_XL, T.SPACE_XL, T.SPACE_XL, T.SPACE_LG)
        outer.setSpacing(T.SPACE_MD)
        outer.addWidget(HeaderLabel(
            "How should disease be compared with control?" if offer_all
            else "Which cell types should be compared?"))

        group = QButtonGroup(self)
        self.each_card = _ChoiceCard(
            "Within each cell type",
            "One result for each cell type, each tested on its own cells. "
            "Meta-analysis pools these cell type by cell type.", group)
        self.each_radio = self.each_card.radio
        outer.addWidget(self.each_card, 1)

        # Header row of the cell-type table: where the labels come from.
        head = QHBoxLayout()
        head.setSpacing(T.SPACE_SM)
        head.addWidget(QLabel("Cell types from"))
        self.col_combo = NoScrollComboBox()
        for col in columns:
            self.col_combo.addItem(col, col)
        self.col_combo.setSizeAdjustPolicy(
            NoScrollComboBox.SizeAdjustPolicy.AdjustToContents)
        head.addWidget(self.col_combo)
        head.addStretch()
        self.each_card.body_layout.addLayout(head)

        self.table = QTreeWidget()
        self.table.setProperty("role", "choice_table")
        self.table.setRootIsDecorated(False)
        self.table.setSelectionMode(QTreeWidget.SelectionMode.NoSelection)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.table.setUniformRowHeights(True)
        self.table.setAlternatingRowColors(False)
        self.table.setHeaderLabels(
            ["Cell type", "Cells", "Disease donors", "Control donors"])
        hdr = self.table.header()
        hdr.setStretchLastSection(False)
        hdr.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for i in (1, 2, 3):
            hdr.setSectionResizeMode(i, QHeaderView.ResizeMode.ResizeToContents)
            self.table.headerItem().setTextAlignment(
                i, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.table.headerItem().setToolTip(
            2, f"Donors with at least {min_cells} cells of this type.")
        self.table.headerItem().setToolTip(
            3, f"Donors with at least {min_cells} cells of this type.")
        self.each_card.body_layout.addWidget(self.table, 1)

        foot = QHBoxLayout()
        foot.setSpacing(T.SPACE_MD)
        self.summary = SecondaryLabel("")
        foot.addWidget(self.summary, 1)
        self.tick_all = QPushButton("Tick all")
        self.untick_all = QPushButton("Untick all")
        for b in (self.tick_all, self.untick_all):
            b.setProperty("role", "link_accent")
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            foot.addWidget(b)
        self.each_card.body_layout.addLayout(foot)

        if offer_all:
            self.all_card = _ChoiceCard(
                "All cells as one group", "", group)
            self.all_radio = self.all_card.radio
            self.all_card.body.hide()
            outer.addWidget(self.all_card)
        else:
            self.all_card = self.all_radio = None
            # Only one way to run: no choice to show.
            self.each_radio.hide()
            self.each_card.note.setContentsMargins(0, 0, 0, 0)
            self.each_card.body_layout.setContentsMargins(0, T.SPACE_SM, 0, 0)

        buttons = QHBoxLayout()
        buttons.addStretch()
        cancel = SecondaryButton("Cancel")
        self.run_btn = PrimaryButton("Run")
        self.run_btn.setDefault(True)
        cancel.clicked.connect(self.reject)
        self.run_btn.clicked.connect(self.accept)
        buttons.addWidget(cancel)
        buttons.addWidget(self.run_btn)
        outer.addLayout(buttons)

        self.each_radio.setChecked(True)
        self.each_radio.toggled.connect(self._refresh)
        self.col_combo.currentIndexChanged.connect(self._populate)
        self.table.itemChanged.connect(lambda *_: self._refresh())
        self.tick_all.clicked.connect(lambda: self._set_all(True))
        self.untick_all.clicked.connect(lambda: self._set_all(False))
        self._populate()

    # The table

    def _populate(self):
        self.table.blockSignals(True)
        self.table.clear()
        self._error = ""
        try:
            plans = self._plan_for(self.column())
        except ValueError as exc:
            plans, self._error = [], str(exc)
        self._names = [p.cell_type for p in plans]
        grey = QColor(get_color('fg_tertiary'))
        for plan in plans:
            item = QTreeWidgetItem([
                plan.cell_type, f"{plan.n_cells:,}",
                str(plan.n_disease_samples), str(plan.n_control_samples)])
            item.setData(0, Qt.ItemDataRole.UserRole, plan.cell_type)
            for i in (1, 2, 3):
                item.setTextAlignment(
                    i, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            if plan.eligible:
                item.setFlags(Qt.ItemFlag.ItemIsEnabled
                              | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(0, Qt.CheckState.Checked)
            else:
                # Shown, not hidden, so "where is pericyte?" is answered
                # in place.
                # An empty box that cannot be ticked, so the names line up.
                item.setFlags(Qt.ItemFlag.ItemIsEnabled)
                item.setCheckState(0, Qt.CheckState.Unchecked)
                item.setText(0, f"{plan.cell_type}  ({_short_reason(plan, self._min_per_arm)})")
                tip = (f"Needs at least {self._min_per_arm} disease and "
                       f"{self._min_per_arm} control donors with "
                       f"{self._min_cells} or more cells of this type; has "
                       f"{plan.n_disease_samples} disease and "
                       f"{plan.n_control_samples} control.")
                for i in range(4):
                    item.setForeground(i, grey)
                    item.setToolTip(i, tip)
            self.table.addTopLevelItem(item)
        self.table.blockSignals(False)
        # Tall enough for its rows, up to ten; more scroll.
        rows = min(max(self.table.topLevelItemCount(), 3), 10)
        row_h = max(self.table.sizeHintForRow(0), 24)
        self.table.setMinimumHeight(
            self.table.header().sizeHint().height() + rows * row_h
            + 2 * self.table.frameWidth() + 6)
        if self.all_card is not None:
            self.all_card.note.setText(self._all_cells_text())
        self._refresh()

    def _items(self):
        return [self.table.topLevelItem(i)
                for i in range(self.table.topLevelItemCount())]

    def _testable(self):
        return [it for it in self._items()
                if it.flags() & Qt.ItemFlag.ItemIsUserCheckable]

    def _set_all(self, on: bool):
        self.each_radio.setChecked(True)
        state = Qt.CheckState.Checked if on else Qt.CheckState.Unchecked
        self.table.blockSignals(True)
        for it in self._testable():
            it.setCheckState(0, state)
        self.table.blockSignals(False)
        self._refresh()

    def _all_cells_text(self) -> str:
        names = self._names
        shown = ", ".join(names[:4])
        if len(names) > 4:
            shown += f" and {len(names) - 4} more"
        return ("One result. Each donor's cells are added together"
                + (f" ({shown})" if shown else "")
                + ", so a shift in the mix of cell types between disease "
                "and control shows up as a change in expression.")

    def _refresh(self):
        each = self.each_radio.isChecked()
        self.each_card.body.setEnabled(each)
        n = len(self.checked_types())
        n_ok = len(self._testable())
        if self._error:
            self.summary.setText(self._error)
        elif not n_ok:
            self.summary.setText("No cell type has enough donors to test.")
        else:
            self.summary.setText(f"{n} of {n_ok} cell types ticked")
        if not each:
            self.run_btn.setText("Run")
            self.run_btn.setEnabled(True)
            self.run_btn.setToolTip("")
        elif n:
            self.run_btn.setText(f"Run {n} cell type{'s' if n != 1 else ''}")
            self.run_btn.setEnabled(True)
            self.run_btn.setToolTip("")
        else:
            self.run_btn.setText("Run")
            self.run_btn.setEnabled(False)
            self.run_btn.setToolTip("Tick at least one cell type.")

    # Answers

    def all_chosen(self) -> bool:
        return self.all_radio is not None and self.all_radio.isChecked()

    def column(self):
        return self.col_combo.currentData()

    def checked_types(self) -> list[str]:
        return [it.data(0, Qt.ItemDataRole.UserRole) for it in self._testable()
                if it.checkState(0) == Qt.CheckState.Checked]
