# A study's details, opened from its row on the Project page (Details...,
# or a double-click): what it is, what it has, how its samples and
# conditions are set, what it still needs, and the workspaces to open it in.
from __future__ import annotations

from datetime import datetime
from pathlib import Path

from PyQt6.QtCore import pyqtSignal
from PyQt6.QtGui import QFont, QGuiApplication
from PyQt6.QtWidgets import (
    QDialog, QGridLayout, QHBoxLayout, QLabel, QPlainTextEdit, QTabWidget,
    QVBoxLayout, QWidget,
)

from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.widgets import CaptionLabel
from kosmic.gui.project.parts import (
    Checklist, KeyValues, action_button, chip, conditions_text, refresh_icons,
    study_verdict,
)
from kosmic.manifest import study_overview


def methods_record(study_dir: Path) -> str:
    """The study's methods record: what each processing step ran with,
    written next to its working data file (processed_data/methods.md)."""
    from kosmic.paths import processed_data_dir
    path = processed_data_dir(study_dir) / "methods.md"
    try:
        return path.read_text(encoding="utf-8")
    except OSError:
        return ""


class StudyDetailsDialog(QDialog):
    """One study's details. Emits ``open_in(mode)`` for its buttons:
    'scrna', 'de', 'figures' or 'inspect'."""

    open_in = pyqtSignal(str)

    def _methods_tab(self, study_dir: Path) -> QWidget:
        """The study's methods record, with Copy."""
        wrap = QWidget()
        wl = QVBoxLayout(wrap)
        wl.setContentsMargins(0, T.SPACE_MD, 0, 0)
        text = methods_record(study_dir)
        self.methods_text = QPlainTextEdit()
        self.methods_text.setReadOnly(True)
        self.methods_text.setFont(QFont("Consolas", 9))
        self.methods_text.setPlainText(
            text or "Nothing recorded yet: the record is written as the study "
                    "is processed in single-cell analysis.")
        self.methods_text.setMinimumHeight(220)
        wl.addWidget(self.methods_text, 1)
        row = QHBoxLayout()
        copy_btn = action_button("Copy", "file")
        copy_btn.setEnabled(bool(text))
        copy_btn.clicked.connect(lambda: QGuiApplication.clipboard().setText(text))
        row.addWidget(copy_btn)
        row.addStretch()
        wl.addLayout(row)
        return wrap

    def __init__(self, study_dir, kind: str = "study", parent_study: str | None = None,
                 active: bool = False, parent=None):
        super().__init__(parent)
        study_dir = Path(study_dir)
        self.setWindowTitle(f"{study_dir.name} — details")
        self.setMinimumWidth(560)
        overview = study_overview(study_dir)
        status = overview["status"]
        dataset = overview["dataset"] or {}
        semantics = overview["semantics"] or {}

        lay = QVBoxLayout(self)
        lay.setContentsMargins(T.SPACE_XL, T.SPACE_LG, T.SPACE_XL, T.SPACE_LG)
        lay.setSpacing(T.SPACE_MD)

        head = QHBoxLayout()
        name = QLabel(study_dir.name)
        name.setProperty("role", "card_heading")
        head.addWidget(name)
        if active:
            head.addWidget(chip("Active", "active"))
        head.addStretch()
        lay.addLayout(head)
        kind_text = f"Subset of {parent_study}" if kind == "subset" else "Study"
        self.kind_label = CaptionLabel(kind_text)
        lay.addWidget(self.kind_label)

        self.tabs = QTabWidget()
        self.overview = KeyValues([('dataset', "Dataset"), ('conditions', "Conditions"),
                                   ('modified', "Last modified"), ('status', "Status")])
        self.assets = KeyValues([('raw', "Raw data"), ('processed', "Processed data"),
                                 ('de', "DE results"), ('pseudobulk', "Pseudobulk")])
        self.mapping = KeyValues([('sample', "Sample column"),
                                  ('condition', "Condition column"),
                                  ('control', "Control"), ('disease', "Disease"),
                                  ('excluded', "Exclusions")])
        for widget, title in ((self.overview, "Overview"), (self.assets, "Data"),
                              (self.mapping, "Mapping")):
            wrap = QWidget()
            wl = QVBoxLayout(wrap)
            wl.setContentsMargins(0, T.SPACE_MD, 0, 0)
            wl.addWidget(widget)
            wl.addStretch()
            self.tabs.addTab(wrap, title)
        self.tabs.addTab(self._methods_tab(study_dir), "Methods")
        lay.addWidget(self.tabs)

        ready = bool(status["de_results"] and status["pseudobulk"])
        if dataset:
            self.overview.set('dataset', f"{dataset.get('n_cells', 0):,} cells × "
                              f"{dataset.get('n_genes', 0):,} genes",
                              tooltip=dataset.get('file', ''))
        else:
            self.overview.set('dataset', "not recorded")
        self.overview.set('conditions', conditions_text(semantics) or "not set")
        try:
            mtime = datetime.fromtimestamp(study_dir.stat().st_mtime)
            self.overview.set('modified', mtime.strftime("%d %b %Y %H:%M"))
        except OSError:
            self.overview.set('modified', "?")
        self.overview.set('status', study_verdict(status, semantics),
                          ok=True if ready else None)
        paths = {'raw': "raw_data/", 'processed': "processed_data/",
                 'de': "results/de_analysis/", 'pseudobulk': "results/de_analysis/"}
        for key, flag in (('raw', status["raw_data"]), ('processed', status["processed"]),
                          ('de', status["de_results"]), ('pseudobulk', status["pseudobulk"])):
            self.assets.set(key, "Available" if flag else "None", ok=bool(flag),
                            tooltip=str(study_dir / paths[key]))
        role_map = semantics.get('role_map', {})
        controls = [v for v, r in role_map.items() if r == 'control']
        diseases = [v for v, r in role_map.items() if r == 'disease']
        excludes = [v for v, r in role_map.items() if r == 'exclude']
        for key, value in (('sample', semantics.get('sample_column')),
                           ('condition', semantics.get('condition_column')),
                           ('control', ", ".join(controls)),
                           ('disease', ", ".join(diseases))):
            self.mapping.set(key, str(value) if value else "not set", ok=bool(value))
        self.mapping.set('excluded', ", ".join(excludes) if excludes else "None")

        steps_title = QLabel("Next steps for this study")
        steps_title.setProperty("role", "card_subtitle")
        lay.addWidget(steps_title)
        self.steps = Checklist([
            ("data", "Add data"),
            ("mapping", "Set samples and conditions"),
            ("prepared", "Prepare data (QC, DE, pseudobulk)"),
            ("meta", "Include in meta-analysis"),
        ])
        self.steps.set("data", bool(status["raw_data"] or status["processed"]))
        self.steps.set("mapping", bool(semantics))
        self.steps.set("prepared", ready)
        self.steps.set("meta", ready)
        lay.addWidget(self.steps)

        open_title = QLabel("Open this study in")
        open_title.setProperty("role", "card_subtitle")
        lay.addWidget(open_title)
        grid = QGridLayout()
        grid.setSpacing(T.SPACE_SM)
        self.buttons = {}
        for i, (label, mode, icon) in enumerate((
                ("Single-cell analysis", "scrna", "umap"),
                ("Differential expression", "de", "volcano"),
                ("Results and figures", "figures", "image"),
                ("Samples and conditions", "inspect", "settings"))):
            btn = action_button(label, icon)
            btn.clicked.connect(lambda _c=False, m=mode: self._open(m))
            grid.addWidget(btn, i // 2, i % 2)
            self.buttons[mode] = btn
        lay.addLayout(grid)
        refresh_icons(self.buttons.values())

    def _open(self, mode: str) -> None:
        self.open_in.emit(mode)
        self.accept()
