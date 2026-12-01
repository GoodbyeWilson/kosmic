# New project wizard (ADR-020 section 5a, B): a focused, guided way to make a
# project. Four pages -- Create project, Add studies, Import data, Review --
# and nothing else: no tables of results, inspectors or analysis controls.
# The project page takes over once it is done.
#
# The wizard does no work itself; it asks the main window through signals:
# 'project_created(path)' makes the folder and opens it, 'studies_added(names)'
# makes the study folders, 'import_requested(accession, route)' imports a
# study's data. Local imports convert in the background (ImportQueue); the
# Import data page shows each study's state as it changes, and the wizard
# can be finished while conversions are still running.
from __future__ import annotations

from pathlib import Path

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QCursor
from PyQt6.QtWidgets import (
    QDialog, QFileDialog, QFrame, QGridLayout, QHBoxLayout, QLabel, QLineEdit,
    QListWidget, QMenu, QMessageBox, QStackedWidget, QVBoxLayout,
    QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.icon_provider import make_icon
from kosmic.gui.shared.theme import get_color
from kosmic.gui.shared.widgets import (
    CaptionLabel, PrimaryButton, SecondaryButton, SecondaryLabel,
)
from kosmic.gui.project.parts import chip, parse_accessions, repolish, set_chip
from kosmic.manifest import study_overview

PAGES = (
    ("Create project", "Name the project and choose where its folder goes."),
    ("Add studies", "Register the independent datasets you want to analyse."),
    ("Import data", "Give each study its dataset, now or later."),
    ("Review", "Check what was made, then open the project."),
)
CREATE, STUDIES, IMPORT, REVIEW = range(len(PAGES))

_ROUTES = (("Import h5ad...", 'h5ad'), ("Import Seurat RDS / Robj...", 'rds'),
           ("Import CSV / TSV...", 'csv'), (None, None),
           ("Download from GEO...", 'geo'), ("Assemble from parts...", 'assemble'))


class NewProjectWizard(QDialog):
    project_created = pyqtSignal(str)      # the new project's folder
    studies_added = pyqtSignal(list)       # accession names
    import_requested = pyqtSignal(str, str)  # (accession, route)

    def __init__(self, last_directory: str = "", parent=None):
        super().__init__(parent)
        self.setWindowTitle("New project")
        self.setMinimumSize(760, 520)
        self._location = Path(last_directory) if last_directory else Path.home()
        self.project_dir: Path | None = None
        self._added: list[str] = []          # study folders made
        self._states: dict[str, tuple[str, str]] = {}  # accession -> (state, text)

        outer = QHBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        steps = QFrame()
        steps.setProperty("role", "wizard_steps")
        steps.setFixedWidth(220)
        sl = QVBoxLayout(steps)
        sl.setContentsMargins(T.SPACE_LG, T.SPACE_XL, T.SPACE_LG, T.SPACE_LG)
        sl.setSpacing(T.SPACE_SM)
        heading = QLabel("New project")
        heading.setProperty("role", "card_title")
        sl.addWidget(heading)
        sl.addSpacing(T.SPACE_SM)
        self._step_rows: list[tuple[QLabel, QLabel]] = []
        for i, (name, _detail) in enumerate(PAGES):
            row = QHBoxLayout()
            row.setSpacing(T.SPACE_SM)
            icon = QLabel()
            icon.setFixedSize(20, 20)
            row.addWidget(icon)
            label = QLabel(f"{i + 1}. {name}")
            label.setProperty("role", "wizard_step")
            row.addWidget(label, 1)
            sl.addLayout(row)
            self._step_rows.append((icon, label))
        sl.addStretch()
        outer.addWidget(steps)

        main = QVBoxLayout()
        main.setContentsMargins(T.SPACE_XL, T.SPACE_XL, T.SPACE_XL, T.SPACE_LG)
        main.setSpacing(T.SPACE_MD)
        self._title = QLabel("")
        self._title.setProperty("role", "card_heading")
        main.addWidget(self._title)
        self._intro = SecondaryLabel("")
        self._intro.setWordWrap(True)
        main.addWidget(self._intro)
        self._pages = QStackedWidget()
        for build in (self._build_create, self._build_studies, self._build_import,
                      self._build_review):
            self._pages.addWidget(build())
        main.addWidget(self._pages, 1)

        nav = QHBoxLayout()
        self._cancel_btn = SecondaryButton("Cancel")
        self._cancel_btn.clicked.connect(self.reject)
        nav.addWidget(self._cancel_btn)
        nav.addStretch()
        self._back_btn = SecondaryButton("Back")
        self._back_btn.clicked.connect(lambda: self._go(self.page() - 1))
        nav.addWidget(self._back_btn)
        self._next_btn = PrimaryButton("Continue")
        self._next_btn.clicked.connect(self._on_continue)
        nav.addWidget(self._next_btn)
        main.addLayout(nav)
        outer.addLayout(main, 1)
        self._go(CREATE)

    # -- pages ---------------------------------------------------------------

    def _build_create(self) -> QWidget:
        page = QWidget()
        grid = QGridLayout(page)
        grid.setContentsMargins(0, T.SPACE_SM, 0, 0)
        grid.setHorizontalSpacing(T.SPACE_MD)
        grid.setVerticalSpacing(T.SPACE_MD)
        grid.addWidget(QLabel("Project name"), 0, 0)
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText("e.g. Heart DCM meta-analysis")
        self.name_edit.textChanged.connect(self._refresh_create)
        grid.addWidget(self.name_edit, 0, 1, 1, 2)
        grid.addWidget(QLabel("Location"), 1, 0)
        self.location_label = QLabel(str(self._location))
        self.location_label.setProperty("role", "kv_value")
        grid.addWidget(self.location_label, 1, 1)
        choose = SecondaryButton("Choose...")
        choose.clicked.connect(self._choose_location)
        grid.addWidget(choose, 1, 2)
        self.path_preview = CaptionLabel("")
        self.path_preview.setWordWrap(True)
        grid.addWidget(self.path_preview, 2, 1, 1, 2)
        grid.setColumnStretch(1, 1)
        grid.setRowStretch(3, 1)
        return page

    def _build_studies(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, T.SPACE_SM, 0, 0)
        lay.setSpacing(T.SPACE_SM)
        row = QHBoxLayout()
        self.accession_edit = QLineEdit()
        self.accession_edit.setPlaceholderText(
            "Accession, e.g. GSE183852 (several: separate with commas)")
        self.accession_edit.returnPressed.connect(self._add_accessions)
        row.addWidget(self.accession_edit, 1)
        add = PrimaryButton("Add")
        add.clicked.connect(self._add_accessions)
        row.addWidget(add)
        lay.addLayout(row)
        self.study_list = QListWidget()
        lay.addWidget(self.study_list, 1)
        bottom = QHBoxLayout()
        self.remove_btn = SecondaryButton("Remove selected")
        self.remove_btn.clicked.connect(self._remove_selected)
        bottom.addWidget(self.remove_btn)
        bottom.addStretch()
        self.studies_hint = CaptionLabel("")
        bottom.addWidget(self.studies_hint)
        lay.addLayout(bottom)
        return page

    def _build_import(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, T.SPACE_SM, 0, 0)
        lay.setSpacing(T.SPACE_SM)
        self.import_rows = QVBoxLayout()
        self.import_rows.setSpacing(T.SPACE_SM)
        lay.addLayout(self.import_rows)
        lay.addStretch()
        note = CaptionLabel(
            "Imports carry on in the background, so you can finish before they "
            "are done. Anything left can be added later from the study's menu on "
            "the project page.")
        note.setWordWrap(True)
        lay.addWidget(note)
        self._import_widgets: dict[str, QLabel] = {}
        return page

    def _build_review(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, T.SPACE_SM, 0, 0)
        lay.setSpacing(T.SPACE_SM)
        self.review_lines = QLabel("")
        self.review_lines.setProperty("role", "kv_value")
        self.review_lines.setWordWrap(True)
        lay.addWidget(self.review_lines)
        nxt = SecondaryLabel(
            "Next, each study is analysed on its own: in single-cell analysis set "
            "its samples and conditions and run QC, then run differential "
            "expression. The project page shows what each study still needs.")
        nxt.setWordWrap(True)
        lay.addWidget(nxt)
        lay.addStretch()
        return page

    # -- navigation -------------------------------------------------------------

    def page(self) -> int:
        return self._pages.currentIndex()

    def _go(self, index: int) -> None:
        index = max(CREATE, min(REVIEW, index))
        self._pages.setCurrentIndex(index)
        name, intro = PAGES[index]
        self._title.setText(name)
        self._intro.setText(intro)
        for i, (icon, label) in enumerate(self._step_rows):
            state = "done" if i < index else "current" if i == index else "todo"
            label.setProperty("state", state)
            repolish(label)
            icon.setPixmap(make_icon("circle-check" if state == "done" else "circle",
                                     get_color('success' if state == "done" else
                                               'accent_primary' if state == "current"
                                               else 'fg_tertiary'), 20).pixmap(20, 20))
        # Once made, the project folder is not made again; Back shows it.
        self._back_btn.setVisible(index > CREATE and not (index == STUDIES
                                                          and self.project_dir is None))
        self._next_btn.setText("Finish" if index == REVIEW else "Continue")
        if index == CREATE:
            self._refresh_create()
        elif index == STUDIES:
            self._refresh_studies()
        elif index == IMPORT:
            self._fill_import_rows()
        elif index == REVIEW:
            self._fill_review()

    def _on_continue(self) -> None:
        index = self.page()
        if index == CREATE and not self._create_project():
            return
        if index == STUDIES:
            self._make_studies()
        if index == REVIEW:
            self.accept()
            return
        self._go(index + 1)

    # -- Create project -----------------------------------------------------------

    def _target(self) -> Path | None:
        name = self.name_edit.text().strip()
        if not name or any(c in name for c in '\\/:*?"<>|'):
            return None
        return self._location / name

    def _refresh_create(self) -> None:
        if self.project_dir is not None:
            self.name_edit.setEnabled(False)
            self.path_preview.setText(f"Created: {self.project_dir}")
            self._next_btn.setEnabled(True)
            return
        target = self._target()
        self.path_preview.setText(f"The project folder will be {target}" if target
                                  else "Type a name for the project's folder.")
        self._next_btn.setEnabled(target is not None)

    def _choose_location(self) -> None:
        folder = QFileDialog.getExistingDirectory(
            self, "Where should the project folder go?", str(self._location))
        if folder:
            self._location = Path(folder)
            self.location_label.setText(folder)
            self._refresh_create()

    def _create_project(self) -> bool:
        if self.project_dir is not None:
            return True
        target = self._target()
        if target is None:
            return False
        if target.exists() and any(target.iterdir()):
            reply = QMessageBox.question(
                self, "Folder not empty",
                f"'{target.name}' already exists and contains files. Use it as a "
                "KOSMIC project anyway?")
            if reply != QMessageBox.StandardButton.Yes:
                return False
        self.project_dir = target
        self.project_created.emit(str(target))
        return True

    # -- Add studies --------------------------------------------------------------

    def _studies(self) -> list[str]:
        return [self.study_list.item(i).text() for i in range(self.study_list.count())]

    def _add_accessions(self) -> None:
        names = parse_accessions(self.accession_edit.text())
        have = set(self._studies())
        for name in names:
            if name not in have:
                self.study_list.addItem(name)
                have.add(name)
        self.accession_edit.clear()
        self._refresh_studies()

    def _remove_selected(self) -> None:
        for item in self.study_list.selectedItems():
            if item.text() not in self._added:          # made folders stay
                self.study_list.takeItem(self.study_list.row(item))
        self._refresh_studies()

    def _refresh_studies(self) -> None:
        n = len(self._studies())
        self.studies_hint.setText(
            f"{n} {'study' if n == 1 else 'studies'}"
            + ("" if n >= 2 else ". A meta-analysis needs at least two."))
        self._next_btn.setEnabled(n >= 1)

    def _make_studies(self) -> None:
        new = [s for s in self._studies() if s not in self._added]
        if new:
            self._added.extend(new)
            self.studies_added.emit(new)

    # -- Import data --------------------------------------------------------------

    def _fill_import_rows(self) -> None:
        while self.import_rows.count():
            item = self.import_rows.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
        self._import_widgets = {}
        for accession in self._added:
            row = QFrame()
            row.setObjectName("info_panel")
            rl = QHBoxLayout(row)
            rl.setContentsMargins(T.SPACE_MD, T.SPACE_SM, T.SPACE_MD, T.SPACE_SM)
            name = QLabel(accession)
            name.setProperty("role", "card_subtitle")
            rl.addWidget(name)
            state = chip()
            rl.addWidget(state)
            rl.addStretch()
            btn = SecondaryButton("Add data")
            menu = QMenu(btn)
            for label, route in _ROUTES:
                if label is None:
                    menu.addSeparator()
                else:
                    menu.addAction(label, lambda a=accession, r=route:
                                   self.import_requested.emit(a, r))
            btn.setMenu(menu)
            btn.setCursor(QCursor(Qt.CursorShape.PointingHandCursor))
            rl.addWidget(btn)
            self.import_rows.addWidget(row)
            self._import_widgets[accession] = state
            self._show_state(accession)

    def set_import_state(self, accession: str, state: str, text: str = "") -> None:
        """The ImportQueue's report for a study: queued, converting, done,
        failed."""
        self._states[accession] = (state, text)
        if accession in self._import_widgets:
            self._show_state(accession)

    def refresh_study(self, accession: str) -> None:
        """Data arrived outside the queue (GEO, assemble): read it again."""
        self._states.pop(accession, None)
        if accession in self._import_widgets:
            self._show_state(accession)

    def _show_state(self, accession: str) -> None:
        label = self._import_widgets[accession]
        state, text = self._states.get(accession, ("", ""))
        if state == "queued":
            set_chip(label, "Waiting", "neutral")
        elif state == "converting":
            set_chip(label, "Converting", "active")
        elif state == "failed":
            set_chip(label, "Failed", "attention")
        else:
            status = (study_overview(self.project_dir / accession)["status"]
                      if self.project_dir else {})
            if status.get("processed"):
                set_chip(label, "Has data", "ready")
            elif status.get("raw_data"):
                set_chip(label, "Raw data only", "attention")
            else:
                set_chip(label, "No data yet", "neutral")
        label.setToolTip(text)

    # -- Review --------------------------------------------------------------------

    def _fill_review(self) -> None:
        studies = self._added
        counts = {"Has data": 0, "Converting": 0, "Waiting": 0}
        for a in studies:
            if a in self._import_widgets:
                text = self._import_widgets[a].text()
                if text in counts:
                    counts[text] += 1
        lines = [f"Project: {self.project_dir.name if self.project_dir else ''}",
                 f"Folder: {self.project_dir}",
                 f"Studies: {len(studies)} ({', '.join(studies)})"
                 if studies else "Studies: none yet",
                 f"With data: {counts['Has data']}"]
        busy = counts["Converting"] + counts["Waiting"]
        if busy:
            lines.append(f"Still converting in the background: {busy}")
        lines.append(f"Without data: {len(studies) - counts['Has data'] - busy}")
        self.review_lines.setText("\n".join(lines))
