# Label Agreement figure page (Cell Types): how the nuclei of each label in
# one obs column are labelled in another, such as a study's own cell types
# ('cell_type') against the atlas labels ('cell_type_atlas').
#
# 'This study' compares the two columns of the study's scRNA dataset.
# 'Every study in the project' reads the two columns (and the role) from
# each study's file and pools the nuclei; the result is kept until one of
# the files changes. With the atlas open the page starts on 'Every study
# in the project'. Each study's 'cell_type_atlas' holds the labels
# propagated from the atlas; the atlas file's own 'cell_type_atlas', when
# it has one, was carried in from the studies when the atlas was combined,
# so it holds the labels of an earlier atlas. The counting is in kosmic.scrna.annotate.label_agreement.

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PyQt6.QtWidgets import QCheckBox, QComboBox

from kosmic.gui.figure_export.pages.cell_types import _CellTypePage
from kosmic.gui.figure_export.shared.controls_base import FigureControls

SCOPE_STUDY, SCOPE_PROJECT = "This study", "Every study in the project"
#: Offered first as the second column, in this order.
PREFERRED_OTHER = ('cell_type_atlas', 'cell_type_author')


class _AgreementControls(FigureControls):
    def __init__(self):
        super().__init__()
        self.column = QComboBox()
        self.column.currentIndexChanged.connect(self.changed)
        self.add_row("Labels:", self.column)
        self.other = QComboBox()
        self.other.currentIndexChanged.connect(self.changed)
        self.add_row("Compared with:", self.other)
        self.scope = QComboBox()
        self.scope.addItems([SCOPE_STUDY, SCOPE_PROJECT])
        self.scope.setToolTip("Every study in the project reads the two columns\n"
                              "from each study's file and pools the nuclei.")
        self.scope.currentIndexChanged.connect(self.changed)
        # Set when the user picks a scope; until then it follows the dataset.
        self.scope_chosen = False
        self.scope.activated.connect(self._on_scope_chosen)
        self.add_row("Studies:", self.scope)
        self.annotate = QCheckBox("Percentages in the cells")
        self.annotate.setChecked(True)
        self.annotate.toggled.connect(self.changed)
        self.add_row("", self.annotate)

    def _on_scope_chosen(self):
        self.scope_chosen = True

    def default_scope(self, is_atlas: bool):
        """Every study for the atlas, this study otherwise, unless the
        user has picked a scope."""
        if self.scope_chosen:
            return
        self.scope.blockSignals(True)
        self.scope.setCurrentText(SCOPE_PROJECT if is_atlas else SCOPE_STUDY)
        self.scope.blockSignals(False)

    def populate_columns(self, options: list[str]):
        """Fill both selectors: 'cell_type' first, then the atlas (or the
        authors') labels to compare it with."""
        prev = self.column.currentText()
        first = prev if prev in options else next(
            (c for c in ('cell_type', 'Names', 'predicted_labels') if c in options),
            options[0] if options else '')
        prev_other = self.other.currentText()
        rest = [o for o in options if o != first]
        other = prev_other if prev_other in rest else next(
            (c for c in PREFERRED_OTHER if c in rest), rest[0] if rest else '')
        for box, target in ((self.column, first), (self.other, other)):
            box.blockSignals(True)
            box.clear()
            box.addItems(options)
            box.setCurrentIndex(max(box.findText(target), 0))
            box.blockSignals(False)


class LabelAgreementPage(_CellTypePage):
    TITLE = "Label Agreement"
    PURPOSE = ("How the nuclei of each label in one column are labelled in another, "
               "such as a study's own cell types against the atlas labels.")
    UNAVAILABLE_MESSAGE = (
        "Load a dataset with two label columns (for example cell_type and "
        "cell_type_atlas) and choose two different columns to view this figure.")

    def __init__(self, workspace):
        self._cache: dict = {}
        super().__init__(workspace)

    def _build_controls(self):
        return _AgreementControls()

    def _other(self) -> str:
        return self._controls.other.currentText()

    def on_activated(self):
        from kosmic.paths import MASTER_ACCESSION
        study = self._study_dir()
        self._controls.default_scope(study is not None
                                     and Path(study).name == MASTER_ACCESSION)
        super().on_activated()

    def _project(self) -> Optional[Path]:
        """The project folder when the page pools its studies, else None."""
        if self._controls.scope.currentText() != SCOPE_PROJECT:
            return None
        study = self._study_dir()
        return Path(study).parent if study is not None else None

    def dependencies_met(self) -> bool:
        if not super().dependencies_met():
            return False
        other = self._other()
        if not other or other == self._column():
            return False
        if self._controls.scope.currentText() == SCOPE_PROJECT:
            return self._project() is not None
        return other in self._adata().obs.columns

    def _result(self):
        """(counts, by_study, skipped) for the current controls, as
        'project_agreement' returns them. The project's result is kept
        until a study's file changes."""
        import pandas as pd

        from kosmic.scrna.annotate.label_agreement import (agreement_table,
                                                           project_agreement, same_label)
        a, b = self._column(), self._other()
        project = self._project()
        if project is None:
            obs = self._adata().obs
            t = agreement_table(obs[a], obs[b], obs.get('_role'))
            study = self._study_dir()
            name = Path(study).name if study is not None else 'This study'
            return t, pd.DataFrame([{'study': name, **same_label(t)}]).set_index('study'), []
        key = (str(project), a, b, _files_state(project))
        if key not in self._cache:
            self._cache = {key: project_agreement(project, a, b)}
        return self._cache[key]

    def _make_render_func(self):
        if not self.dependencies_met():
            return None
        a, b = self._column(), self._other()
        annotate = self._controls.annotate.isChecked()
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(a=a, b=b, annotate=annotate, sz=figsize, f=font_sizes):
            from kosmic.visualisation.scrna.label_agreement import (
                create_label_agreement_heatmap,
            )
            counts, by_study, _skipped = self._result()
            if counts.empty:
                return None
            total = by_study.iloc[-1]
            studies = len(by_study) - 1 if len(by_study) > 1 else 0
            where = f" in {studies} studies" if studies else ""
            title = (f"Same label in {total['percent']:.1f}% of "
                     f"{int(total['nuclei']):,} nuclei{where}")
            return create_label_agreement_heatmap(counts, row_label=a, col_label=b,
                                                  title=title, annotate=annotate,
                                                  figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """The nuclei per pair of labels (<name>.csv) and the share with the
        same label per study and pooled (<name>_summary.csv); studies left
        out are listed with the reason."""
        import pandas as pd

        counts, by_study, skipped = self._result()
        fig_path = Path(fig_path)
        counts_out = fig_path.with_suffix('.csv')
        summary_out = fig_path.with_name(f'{fig_path.stem}_summary.csv')
        counts.to_csv(counts_out)
        summary = by_study.round({'percent': 4}).assign(note='')
        if skipped:
            summary = pd.concat([summary, pd.DataFrame(
                [{'study': s, 'note': f'left out: {why}'} for s, why in skipped]
            ).set_index('study')])
        summary.to_csv(summary_out)
        return [counts_out, summary_out]

    def _default_export_basename(self) -> str:
        return f"label_agreement_{self._column()}_vs_{self._other()}"


def _files_state(project: Path) -> tuple:
    """(study, modification time, size) of each study's file, so a cached
    result is dropped when one changes."""
    from kosmic.paths import list_studies
    from kosmic.scrna.load.h5ad_meta import registered_h5ad

    state = []
    for name in list_studies(project):
        path = registered_h5ad(project / name)
        try:
            st = path.stat() if path is not None else None
        except OSError:
            st = None
        state.append((name, st.st_mtime_ns if st else 0, st.st_size if st else 0))
    return tuple(state)
