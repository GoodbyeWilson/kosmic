# The workflow list and the status line.
#
# 'WorkflowSteps' draws the numbered steps of the visible workspace, in
# optional groups, with active / complete state and emits 'step_clicked';
# it lives in the 'WorkflowSidebar'. 'StepStatusPanel' is the one-line
# status and progress bar in the window's status bar. Both are driven by
# 'AppWindow' on workspace activation; workspaces never touch them
# directly.
from __future__ import annotations

import re

from PyQt6.QtCore import Qt, QRectF, pyqtSignal
from PyQt6.QtGui import QPainter, QColor, QFont, QCursor
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QProgressBar, QSizePolicy,
)

from kosmic.gui.shared.borderless import borderless
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.icon_provider import render_svg_to_painter


class WorkflowStepItem(QWidget):
    """Clickable step row with circle / circle-dot / circle-check icon."""

    clicked = pyqtSignal()

    def __init__(self, index: int, label: str, parent=None):
        super().__init__(parent)
        self._index = index
        self._label = label
        self._active = False
        self._complete = False
        self._hovered = False
        self.setFixedHeight(34)
        self.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))

    def set_active(self, active: bool):
        self._active = active
        self.update()

    def set_complete(self, complete: bool):
        self._complete = complete
        self.update()

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        w, h = self.width(), self.height()

        if self._active:
            painter.fillRect(0, 0, w, h, QColor(get_color('bg_active')))
        elif self._hovered:
            painter.fillRect(0, 0, w, h, QColor(get_color('bg_hover')))
        else:
            painter.fillRect(0, 0, w, h, QColor(get_color('bg_secondary')))

        if self._active:
            painter.fillRect(0, 0, 3, h, QColor(get_color('accent_primary')))

        if self._complete:
            fg_hex = get_color('success')
            icon_name = "circle-check"
        elif self._active:
            fg_hex = get_color('fg_primary')
            icon_name = "circle-dot"
        else:
            fg_hex = get_color('fg_secondary')
            icon_name = "circle"

        icon_size = 12
        render_svg_to_painter(
            painter, icon_name, fg_hex,
            QRectF(12, (h - icon_size) / 2, icon_size, icon_size),
        )

        painter.setPen(QColor(fg_hex))
        font = QFont("Segoe UI", 10)
        if self._active:
            font.setWeight(QFont.Weight.Medium)
        painter.setFont(font)
        text_x = 28
        painter.drawText(text_x, 0, w - text_x - 30, h,
                         Qt.AlignmentFlag.AlignVCenter, self._label)

        if self._complete:
            check_size = 12
            render_svg_to_painter(
                painter, "check", get_color('success'),
                QRectF(w - 24, (h - check_size) / 2, check_size, check_size),
            )

        painter.end()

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


class WorkflowSteps(QWidget):
    """Container for WorkflowStepItem rows with a "WORKFLOW" section header."""

    step_clicked = pyqtSignal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._items: list[WorkflowStepItem] = []
        self._group_labels: list[QLabel] = []

        layout = borderless(QVBoxLayout, self)

        self._header = QLabel("WORKFLOW")
        self._header.setProperty("role", "section_header")
        _header_font = self._header.font()
        _header_font.setLetterSpacing(QFont.SpacingType.AbsoluteSpacing, 1.5)
        self._header.setFont(_header_font)
        self._header.setFixedHeight(24)
        self._header.setContentsMargins(10, 4, 0, 0)
        layout.addWidget(self._header)

        self._steps_container = QWidget()
        self._steps_layout = borderless(QVBoxLayout, self._steps_container)
        layout.addWidget(self._steps_container)

    def set_steps(self, steps, groups=None):
        """Replace all steps. 'steps' is list[str] or list[tuple[str, str]]
        (name, hint). 'groups' maps a step index to the heading shown above
        it, e.g. {0: "Data preparation", 4: "Analysis"}; step indices are
        unchanged by it."""
        self.clear()
        groups = groups or {}
        # With groups, they are the headings; "WORKFLOW" above them would be
        # a third level.
        self._header.setVisible(not groups)
        for i, entry in enumerate(steps):
            if i in groups:
                label = QLabel(groups[i].upper())
                label.setProperty("role", "workflow_group")
                label.setProperty("first", not self._group_labels)
                self._steps_layout.addWidget(label)
                self._group_labels.append(label)
            name, hint = entry if isinstance(entry, tuple) else (entry, "")
            item = WorkflowStepItem(i, name)
            if hint:
                item.setToolTip(hint)
            item.clicked.connect(lambda idx=i: self._on_item_clicked(idx))
            self._steps_layout.addWidget(item)
            self._items.append(item)

    def set_active(self, index: int):
        for i, item in enumerate(self._items):
            item.set_active(i == index)

    def set_complete(self, index: int, complete: bool = True):
        if 0 <= index < len(self._items):
            self._items[index].set_complete(complete)

    def clear(self):
        for widget in (*self._items, *self._group_labels):
            self._steps_layout.removeWidget(widget)
            widget.deleteLater()
        self._items.clear()
        self._group_labels.clear()

    def _on_item_clicked(self, index: int):
        self.set_active(index)
        self.step_clicked.emit(index)

    def refresh_theme(self):
        self._header.style().unpolish(self._header)
        self._header.style().polish(self._header)
        for item in self._items:
            item.update()


class StepStatusPanel(QWidget):
    """One line in the window's status bar: the current workspace's status,
    then a long run's progress text and bar."""

    def __init__(self, parent=None):
        super().__init__(parent)

        layout = QHBoxLayout(self)
        layout.setContentsMargins(8, 0, 8, 0)
        layout.setSpacing(10)

        self._status_label = QLabel("Open a project folder to begin")
        self._status_label.setProperty("role", "status_warning")
        self._status_label.setTextFormat(Qt.TextFormat.RichText)
        # Long statuses are cut off rather than widening the window.
        self._status_label.setSizePolicy(QSizePolicy.Policy.Ignored,
                                         QSizePolicy.Policy.Preferred)
        layout.addWidget(self._status_label, 1)

        self.progress_label = QLabel("")
        self.progress_label.setProperty("role", "caption")
        layout.addWidget(self.progress_label)

        self.progress_bar = QProgressBar()
        self.progress_bar.setFixedSize(140, 6)
        self.progress_bar.setTextVisible(False)
        self.progress_bar.setValue(0)
        # Shown only while something runs.
        self.progress_bar.setVisible(False)
        self.progress_bar.valueChanged.connect(
            lambda v: self.progress_bar.setVisible(0 < v < self.progress_bar.maximum()))
        layout.addWidget(self.progress_bar)

    def update_status(self, text: str, state: str = "info"):
        """Update status text. 'state': 'info' (default) | 'success' | 'warning' | 'error'."""
        # One line: line breaks become separators.
        one_line = re.sub(r"\s*(<br\s*/?>|\n)+\s*", " · ", text.strip())
        self._status_label.setText(one_line)
        self._status_label.setToolTip(one_line)
        self._status_label.setProperty(
            "role", f"status_{state}" if state else "status_info")
        self._status_label.style().unpolish(self._status_label)
        self._status_label.style().polish(self._status_label)

    def refresh_theme(self):
        for w in (self._status_label, self.progress_label):
            w.style().unpolish(w)
            w.style().polish(w)
