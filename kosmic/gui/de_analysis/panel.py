# The settings panel's pieces, shared by the DE pages: label-and-value
# rows, as on the single-cell analysis stages, under group headings that
# are brighter and bolder than the settings under them.
from __future__ import annotations

from PyQt6.QtCore import Qt
from PyQt6.QtWidgets import QComboBox, QGridLayout, QHBoxLayout, QLabel, QWidget

from kosmic.gui.shared import tokens as T


def group_title(text: str) -> QLabel:
    """A group's heading: brighter and bolder than the settings under it."""
    label = QLabel(text)
    label.setProperty("role", "group_title")
    return label


def with_unit(widget, unit: str) -> QWidget:
    """A number box with its unit after it ('[10] cells')."""
    box = QWidget()
    lay = QHBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(T.SPACE_SM)
    lay.addWidget(widget)
    if unit:
        lay.addWidget(QLabel(unit))
    lay.addStretch()
    return box


def form_rows(rows, label_width: int = 104, field_width: int | None = None):
    """Label-and-value rows, as on the single-cell analysis stages: the
    label on the left, its control or value on the right."""
    grid = QGridLayout()
    grid.setContentsMargins(0, 0, 0, 0)
    grid.setHorizontalSpacing(T.SPACE_MD)
    grid.setVerticalSpacing(T.SPACE_SM)
    grid.setColumnMinimumWidth(0, label_width)
    grid.setColumnStretch(1, 1)
    for r, (label, widget) in enumerate(rows):
        lab = QLabel(label)
        lab.setWordWrap(True)
        grid.addWidget(lab, r, 0, Qt.AlignmentFlag.AlignVCenter)
        if field_width and not isinstance(widget, (QLabel, QComboBox)):
            # A number box at a number's width, lined up with the others.
            widget.setFixedWidth(field_width)
            grid.addWidget(widget, r, 1, Qt.AlignmentFlag.AlignLeft)
        else:
            grid.addWidget(widget, r, 1)
    return grid


def section(title, rows=None, extra=()) -> QWidget:
    """A group of the panel: its heading, its rows, then any other widgets,
    as tall as its contents (the spare height goes below the last group)."""
    from PyQt6.QtWidgets import QSizePolicy, QVBoxLayout
    box = QWidget()
    lay = QVBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, T.SPACE_LG)
    lay.setSpacing(T.SPACE_SM)
    if title:
        lay.addWidget(group_title(title))
    if rows:
        lay.addLayout(form_rows(rows))
    for w in extra:
        lay.addWidget(w)
    box.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
    return box


def link_button(text: str, tooltip: str = ""):
    """A text link that does something (opens a window, clears a choice)."""
    from PyQt6.QtWidgets import QPushButton
    btn = QPushButton(text)
    btn.setProperty("role", "link_accent")
    btn.setCursor(Qt.CursorShape.PointingHandCursor)
    if tooltip:
        btn.setToolTip(tooltip)
    return btn


def left_aligned(widget) -> QWidget:
    """'widget' at its own width, on the left of a full-width row."""
    row = QWidget()
    lay = QHBoxLayout(row)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.addWidget(widget)
    lay.addStretch()
    return row
