# Meta-Analysis Study agreement step: do the studies agree, gene by gene?
#
# Reads only the loaded per-study DE, so it needs no pooling run. Three
# views (kosmic.meta_analysis.reproducibility): study by study, each
# study's significant genes found again elsewhere, and each gene's number
# of studies.
#
# One screen, as the DE pages: the views on the left; on the right a
# panel with the studies and what the check does, Run at its foot.
#
# This step replaces Validation, whose other two tabs were removed on
# 2026-12-03: held-out replication (pool the other studies, check the
# left-out one's calls) and the Olink panels (already an overlay on the
# Gene Meta-Analysis volcano). A leave-one-out sensitivity step may
# follow it.
from __future__ import annotations

from typing import Optional

from PyQt6.QtCore import pyqtSignal
from PyQt6.QtWidgets import QLabel, QVBoxLayout, QWidget

from kosmic.gui.de_analysis.panel import section
from kosmic.gui.shared import dialogs, run_worker
from kosmic.gui.shared import tokens as T
from kosmic.gui.shared.widgets import PrimaryButton, SecondaryLabel, SidebarTabbedPage
from kosmic.gui.shared.widgets.step_bar import (
    STAGE_PAGE_MARGINS, emphasise, settings_panel, stage_screen,
)
from kosmic.gui.meta_analysis.pages.gene_ma.workers import ReproducibilityWorker


class StudyAgreementPage(SidebarTabbedPage):
    """Study agreement: gene-by-gene agreement between the loaded studies."""

    help_id = "meta/study_agreement"

    log_message = pyqtSignal(str)

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._datasets = []
        self._pw_worker = None
        self._project_folder = None
        self._selection = None
        self._done = False
        # Assigned by the workspace, as on the other pages.
        self.progress_bar = None
        self._setup_ui()

    # -- UI ------------------------------------------------------------

    def _setup_ui(self):
        # No side panel of the page's own: the settings go in an outlined
        # panel to the right of the results, as on the DE pages.
        self.splitter.widget(0).hide()
        self.content_layout.setContentsMargins(*STAGE_PAGE_MARGINS)
        self.content_layout.removeWidget(self.tabs)
        self.tabs.hide()
        self._panel = QWidget()
        panel_lay = QVBoxLayout(self._panel)
        panel_lay.setContentsMargins(T.SPACE_SM, 0, T.SPACE_SM, 0)
        panel_lay.setSpacing(0)

        self._studies_value = QLabel("None loaded")
        self._studies_value.setWordWrap(True)
        about = SecondaryLabel(
            "Do the studies agree, gene by gene? Each study's significant "
            "genes are looked for in the other studies, in the same "
            "direction. Needs no pooling run: it reads each study's own DE.")
        about.setWordWrap(True)
        self._note = SecondaryLabel("")
        self._note.setWordWrap(True)
        panel_lay.addWidget(section(None, [("Studies", self._studies_value)],
                                    [about, self._note]))
        panel_lay.addStretch()

        self._run_btn = PrimaryButton("Run study agreement")
        self._run_btn.setToolTip(
            "Gene-by-gene agreement between the loaded studies. Needs no "
            "pooling run -- it reads the per-study DE directly.")
        self._run_btn.clicked.connect(self._run_repro_analysis)
        # Kept for the tests but not shown: the note above says the same.
        self._status_label = SecondaryLabel("")

        from kosmic.gui.meta_analysis.pages.gene_ma.reproducibility import (
            ReproducibilityTab)
        self._repro_tab = ReproducibilityTab()

        panel = settings_panel(self._panel, width=340)
        panel.actions.add(self._run_btn, primary=True)
        self.content_layout.addWidget(stage_screen(self._repro_tab, panel), 1)
        self._sync_buttons()

    def set_project_folder(self, folder, selection=None):
        """Where the run's provenance sidecar lives ('selection': the
        output folder of the selection, ADR-007)."""
        self._project_folder = folder
        self._selection = selection

    # -- Inputs from the workspace -------------------------------------

    def set_studies(self, datasets):
        """Per-study DE, available as soon as studies are imported."""
        from kosmic.gui.meta_analysis.pages.gene_ma_page import _short_study_names
        names_before = [d['name'] for d in self._datasets]
        self._datasets = list(datasets or [])
        if [d['name'] for d in self._datasets] != names_before:
            self._done = False
        n = len(self._datasets)
        names = _short_study_names([str(d['name']) for d in self._datasets])
        self._studies_value.setText(f"{n}: " + ", ".join(names) if n else "None loaded")
        self._sync_buttons()

    def _sync_buttons(self):
        """Say why Run is off rather than just grey it out."""
        n = len(self._datasets)
        why = "" if n >= 2 else "Needs at least 2 studies."
        self._run_btn.setEnabled(n >= 2)
        self._note.setText(why)
        self._note.setVisible(bool(why))
        self._status_label.setText(why)
        # Blue until it has run; then Continue is.
        emphasise(self._run_btn, n >= 2 and not self._done)

    # -- Run -----------------------------------------------------------

    def _run_repro_analysis(self):
        """Run the agreement check on a worker thread (no pooling needed)."""
        if not self._datasets or len(self._datasets) < 2:
            dialogs.warning(
                self, "Too Few Studies",
                f"Study agreement needs at least 2 studies; have "
                f"{len(self._datasets) if self._datasets else 0}. "
                "Choose them on Load Data first.")
            return

        de_dfs = [d['df'] for d in self._datasets]
        labels = [d['name'] for d in self._datasets]
        K = len(de_dfs)

        self._run_btn.setEnabled(False)
        self._repro_tab.set_status(f"Comparing {K} studies...")
        self.log_message.emit(f"Study agreement: {K} studies")

        self._pw_worker = ReproducibilityWorker(de_dfs, labels)
        run_worker(
            self._pw_worker,
            on_finished=self._on_repro_finished,
            on_failed=self._on_repro_failed,
            on_progress=self._on_repro_progress,
        )

    def _on_repro_progress(self, msg):
        self._repro_tab.set_status(msg)
        self.log_message.emit(f"  agreement: {msg}")

    def _on_repro_finished(self, result):
        self._done = True
        self._sync_buttons()
        K = result['n_studies']
        summary = result['summary']
        self._repro_tab.populate(result)
        self._repro_tab.set_status(
            f"{K} studies compared; "
            f"{summary['modes']['strict']['n_unique_DEGs']:,} genes significant "
            f"(FDR < 0.05) in at least one.")
        self.log_message.emit(
            f"Study agreement done: on average "
            f"{summary['modes']['strict']['mean_orphan_pct']:.1f}% of a study's "
            f"significant genes are found in no other study")

        from kosmic.meta_analysis.io import record_meta_stage
        strict = summary['modes']['strict']
        record_meta_stage(self._project_folder, 'meta_reproducibility', {
            'n_studies': K,
            'studies': [d.get('name', '?') for d in (self._datasets or [])],
            'n_unique_strict_degs': strict['n_unique_DEGs'],
            'mean_orphan_pct': round(float(strict['mean_orphan_pct']), 2),
        }, selection=self._selection)

    def _on_repro_failed(self, msg):
        self._sync_buttons()
        self._repro_tab.set_status(f"Study agreement failed: {msg}")
        self.log_message.emit(f"Study agreement failed: {msg}")
        dialogs.warning(self, "Study Agreement Failed", msg)
