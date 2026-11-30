# The output log: a window of its own, opened from the Output button in the
# status bar, the ? menu or Ctrl+`.
#
# Every workspace's 'log_message' signal ends up here, timestamped. It is
# the record of what the app did during a long run and the first place to
# look when something went wrong, so a message that reports a failure is
# announced ('problem_logged') for the main window to point to it.
from __future__ import annotations

import re
from datetime import datetime

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QFont, QCursor
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QTextEdit,
    QApplication,
)

# A message reporting a failure: "Import failed: ...", "Error reading ...",
# a traceback.
_PROBLEM = re.compile(r"\b(error|errors|failed|failure|exception|traceback)\b",
                      re.IGNORECASE)


def is_problem(message: str) -> bool:
    return bool(_PROBLEM.search(message or ""))


class OutputPanel(QWidget):
    """The output log window: a header row (title, Copy all, Clear) over a
    read-only text area. Created hidden; ``log`` works whether or not it is
    shown."""

    problem_logged = pyqtSignal(str)     # first line of a failure message
    visibility_changed = pyqtSignal(bool)

    def __init__(self, parent=None):
        super().__init__(parent, Qt.WindowType.Window)
        self.setWindowTitle("KOSMIC output")
        self.resize(760, 420)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 10)
        layout.setSpacing(6)

        header_row = QHBoxLayout()
        header_row.setSpacing(12)
        self._title = QLabel("OUTPUT")
        self._title.setProperty("role", "section_header")
        _tf = self._title.font()
        _tf.setLetterSpacing(QFont.SpacingType.AbsoluteSpacing, 1.5)
        self._title.setFont(_tf)
        header_row.addWidget(self._title)
        header_row.addStretch()
        self._buttons = []
        for text, slot in (("Copy all", self.copy_all), ("Clear", self.clear)):
            btn = QPushButton(text)
            btn.setProperty("role", "flat_text")
            btn.setFlat(True)
            btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
            btn.clicked.connect(slot)
            header_row.addWidget(btn)
            self._buttons.append(btn)
        layout.addLayout(header_row)

        self._log_text = QTextEdit()
        self._log_text.setProperty("role", "log_output")
        self._log_text.setReadOnly(True)
        self._log_text.setFont(QFont("Consolas", 9))
        self._log_text.setPlaceholderText("No output yet.")
        self._log_text.setFrameShape(QTextEdit.Shape.NoFrame)
        layout.addWidget(self._log_text)

    # ---- log ---------------------------------------------------------------
    def log(self, message: str):
        """Append a timestamped message and scroll to the bottom."""
        ts = datetime.now().strftime("%H:%M:%S")
        self._log_text.append(f"[{ts}] {message}")
        sb = self._log_text.verticalScrollBar()
        sb.setValue(sb.maximum())
        if is_problem(message):
            self.problem_logged.emit((message or "").splitlines()[0])

    def text(self) -> str:
        return self._log_text.toPlainText()

    def copy_all(self):
        QApplication.clipboard().setText(self.text())

    def clear(self):
        self._log_text.clear()

    # ---- window ------------------------------------------------------------
    def toggle_window(self):
        if self.isVisible():
            self.hide()
        else:
            self.show_window()

    def show_window(self):
        self.show()
        self.raise_()
        self.activateWindow()

    def showEvent(self, event):
        super().showEvent(event)
        self.visibility_changed.emit(True)

    def hideEvent(self, event):
        super().hideEvent(event)
        self.visibility_changed.emit(False)

    def refresh_theme(self):
        for w in (self._title, *self._buttons, self._log_text):
            w.style().unpolish(w)
            w.style().polish(w)
