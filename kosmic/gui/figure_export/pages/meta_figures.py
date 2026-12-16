# Meta-analysis figure pages: pooled volcano, per-study forest,
# leave-one-out sensitivity and the study agreement (vote levels) of a
# gene meta-analysis, and two heatmaps of the studies' own DE results:
# the DE genes of every study and cell type on the selection's counts,
# and each study's fold change for the genes most studies call
# (kosmic.meta_analysis.across_studies).
#
# Read the Meta figures' inputs (FigurePage._meta_inputs): the Meta-Analysis
# workspace's figure_inputs() (ADR-010) -- the pooled tables of the latest
# runs and the studies' own DE tables for the current selection -- or the
# same keys for a run saved in the project folder (ADR-014). The forest
# and leave-one-out figures are unavailable when a study the run pooled
# has no DE table in the project.

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PyQt6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QLineEdit, QSpinBox

from kosmic import DEFAULT_FDR
from kosmic.gui.figure_export.pages._base import FigurePage
from kosmic.gui.figure_export.shared.controls_base import FigureControls


#: The folder under ``meta_analysis/<counts>/`` for figures of every cell type.
ALL_CELL_TYPES_DIR = 'All_Cell_Types'


class MetaFigurePage(FigurePage):
    """Base for pages drawn from a gene meta-analysis result."""

    UNAVAILABLE_MESSAGE = ("Run a gene meta-analysis in the Meta-Analysis "
                           "workspace to view this figure.")
    #: Whether the figure depends on the analysis chosen (the run's methods
    #: and calibration). False for a figure drawn from the studies' own DE
    #: tables over the run's genes, which are the same in every analysis of
    #: a cell type: Figure Export then hides its Analysis list.
    USES_ANALYSIS = True

    def _inputs(self) -> Optional[dict]:
        return self._meta_inputs()

    def _results(self):
        inputs = self._inputs()
        df = inputs.get('gene_results') if inputs else None
        return df if df is not None and len(df) else None

    def _studies(self) -> list:
        inputs = self._inputs()
        return inputs.get('gene_studies', []) if inputs else []

    def _labelled_studies(self) -> list:
        """The run's (name, table) pairs with each name shortened to its
        study for figure labels (``study_labels``)."""
        from kosmic.meta_analysis.io import study_labels
        studies = self._studies()
        labels = study_labels([n for n, _ in studies], (self._inputs() or {}).get('selection'))
        return [(label, df) for label, (_, df) in zip(labels, studies)]

    def _selection_label(self) -> str:
        inputs = self._inputs() or {}
        from kosmic.meta_analysis.io import split_selection
        sel = split_selection(inputs.get('selection'))[1].replace('_', ' ')
        n = len(self._studies())
        return f"{sel} ({n} studies)" if sel else f"{n} studies"

    def dependencies_met(self) -> bool:
        inputs = self._inputs()
        if hasattr(inputs, 'available'):          # a saved run: no table read
            return inputs.available('gene_results')
        return self._results() is not None

    def _default_export_dir(self) -> Optional[Path]:
        inputs = self._inputs() or {}
        if not inputs.get('project_folder'):
            return None
        from kosmic.paths import meta_output_dir
        return meta_output_dir(inputs['project_folder'], inputs.get('selection'))

    def _counts_export_dir(self) -> Optional[Path]:
        """For a figure of every cell type: ``meta_analysis/<counts>/
        All_Cell_Types/``, beside the cell types' folders rather than in the
        folder of the cell type chosen. Created on export; it holds no run,
        so ``saved.list_meta_runs`` does not list it."""
        inputs = self._inputs() or {}
        if not inputs.get('project_folder'):
            return None
        from kosmic.meta_analysis.io import split_selection
        from kosmic.paths import meta_output_dir
        counts = split_selection(inputs.get('selection'))[0]
        return meta_output_dir(inputs['project_folder'], counts or None) / ALL_CELL_TYPES_DIR


# -- Volcano -----------------------------------------------------------------

class _MetaVolcanoControls(FigureControls):
    def __init__(self, max_labels: int, point_size: int, genes: bool = True):
        super().__init__(8, 8)
        self.max_labels = QSpinBox()
        self.max_labels.setRange(0, 60)
        self.max_labels.setValue(max_labels)
        self.max_labels.valueChanged.connect(self.changed)
        self.add_row("Max labels:", self.max_labels)
        # Pathways have descriptive names; the option is for genes only.
        self.named_labels = self.add_named_labels() if genes else None

        self.point_size = QSpinBox()
        self.point_size.setRange(1, 30)
        self.point_size.setValue(point_size)
        self.point_size.valueChanged.connect(self.changed)
        self.add_row("Point size:", self.point_size)

        # Off: significant on FDR alone, as the Meta-Analysis workspace counts.
        self.add_lfc_gate("pooled log2 fold change")


class MetaVolcanoPage(MetaFigurePage):
    TITLE = "Gene Meta-Analysis Volcano"
    PURPOSE = "Every gene's combined change against its significance."
    HEADLINE = "Meta-Analysed Differential Gene Expression"

    def _build_controls(self):
        return _MetaVolcanoControls(max_labels=10, point_size=3, genes=True)

    def _make_render_func(self):
        df = self._results()
        if df is None:
            return None
        dr = df[['names', 'logfoldchanges', 'fdr']].rename(columns={'fdr': 'pvals_adj'})
        ctrl = self._controls
        ml, ps = ctrl.max_labels.value(), ctrl.point_size.value() ** 2
        unnamed = ctrl.named_labels is None or not ctrl.named_labels.isChecked()
        gate = ctrl.lfc_gate.value()
        sub, headline = self._selection_label(), self.HEADLINE
        figsize = ctrl.figsize.get_figsize() or (8, 8)
        font_sizes = self._font_sizes()

        def _render(dr=dr, ml=ml, unnamed=unnamed, ps=ps, gate=gate, sub=sub,
                    headline=headline, sz=figsize, f=font_sizes):
            from kosmic.visualisation.de.volcano import create_volcano_plot
            return create_volcano_plot(
                dr, '', '', title=headline, subtitle=sub,
                xlabel='Pooled log2 fold change', max_labels=ml,
                label_unnamed=unnamed,
                logfc_threshold=gate,
                point_size=ps, figsize=sz, font_sizes=f)
        return _render

    def _default_export_basename(self) -> str:
        return "gene_meta_volcano"


# -- Forest and leave-one-out --------------------------------------------------

class _ItemControls(FigureControls):
    """Pick one gene (most significant first) and the x range."""

    def __init__(self):
        super().__init__()
        self.item = QComboBox()
        self.item.setEditable(True)
        self.item.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
        self.item.currentIndexChanged.connect(self.changed)
        self.add_row("Gene:", self.item)

        # 0 = symmetric range fitted to the data.
        self.x_limit = QDoubleSpinBox()
        self.x_limit.setRange(0.0, 20.0)
        self.x_limit.setSingleStep(0.5)
        self.x_limit.setDecimals(1)
        self.x_limit.setSpecialValueText("Auto")
        self.x_limit.valueChanged.connect(self.changed)
        self.add_row("X limit (+/- log2FC):", self.x_limit)

    def populate_items(self, names: list[str]):
        prev = self.item.currentText()
        self.item.blockSignals(True)
        self.item.clear()
        self.item.addItems(names)
        idx = self.item.findText(prev)
        self.item.setCurrentIndex(idx if idx >= 0 else 0)
        self.item.blockSignals(False)


class _ItemPage(MetaFigurePage):
    """Shared item handling for the forest and leave-one-out pages."""

    def _missing_studies(self) -> list:
        """Studies a saved run pooled whose DE table is not in the project."""
        inputs = self._inputs() or {}
        return list(inputs.get('missing_gene_studies') or [])

    def dependencies_met(self) -> bool:
        return super().dependencies_met() and not self._missing_studies()

    def unavailable_reason(self) -> str:
        missing = self._missing_studies()
        if missing:
            return ("The DE tables of studies this run pooled are not in the "
                    f"project: {', '.join(missing)}.")
        return super().unavailable_reason()

    def on_activated(self):
        df = self._results()
        if df is not None:
            order = df.sort_values('fdr')['names'].astype(str).tolist()
            self._controls.populate_items(order)
        super().on_activated()

    def _item_row(self):
        df = self._results()
        item = self._controls.item.currentText()
        if df is None or not item:
            return None, None
        hit = df[df['names'].astype(str) == item]
        return item, (hit.iloc[0] if len(hit) else None)

    def _display_name(self, item: str) -> str:
        return item.replace('_', ' ')

    def _write_report(self, fig_path: Path, text: str) -> list[Path]:
        out = Path(fig_path).with_suffix('.txt')
        out.write_text(text, encoding='utf-8')
        return [out]


class StudyForestPage(_ItemPage):
    TITLE = "Gene Forest Plot"
    PURPOSE = "One gene's change in each study, and the combined estimate."

    def _build_controls(self):
        return _ItemControls()

    def _make_render_func(self):
        item, row = self._item_row()
        if row is None:
            return None
        studies = self._labelled_studies()
        name = self._display_name(item)
        xl = self._controls.x_limit.value() or None
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(item=item, row=row, studies=studies, name=name, xl=xl,
                    sz=figsize, f=font_sizes):
            from kosmic.visualisation.meta.study_forest import (
                create_study_forest, study_effects,
            )
            return create_study_forest(name, study_effects(item, studies), row,
                                       figsize=sz, font_sizes=f, x_limit=xl)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        item, row = self._item_row()
        if row is None:
            return []
        from kosmic.visualisation.meta.study_forest import forest_report, study_effects
        text = forest_report(self._display_name(item),
                             study_effects(item, self._labelled_studies()), row)
        return self._write_report(fig_path, text)

    def _default_export_basename(self) -> str:
        return f"forest_{self._controls.item.currentText()}"


class LeaveOneOutPage(_ItemPage):
    TITLE = "Leave-One-Out Sensitivity"
    PURPOSE = "One gene's combined change with each study left out in turn."

    def _build_controls(self):
        return _ItemControls()

    def _make_render_func(self):
        item, row = self._item_row()
        if row is None:
            return None
        studies = self._labelled_studies()
        name = self._display_name(item)
        xl = self._controls.x_limit.value() or None
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(item=item, row=row, studies=studies, name=name, xl=xl,
                    sz=figsize, f=font_sizes):
            from kosmic.visualisation.meta.study_forest import (
                create_loo_plot, loo_estimates,
            )
            return create_loo_plot(name, loo_estimates(item, studies, row), row,
                                   figsize=sz, font_sizes=f, x_limit=xl)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        item, row = self._item_row()
        if row is None:
            return []
        from kosmic.visualisation.meta.study_forest import loo_estimates, loo_report
        text = loo_report(self._display_name(item),
                          loo_estimates(item, self._labelled_studies(), row), row)
        return self._write_report(fig_path, text)

    def _default_export_basename(self) -> str:
        return f"leave_one_out_{self._controls.item.currentText()}"


# -- Study agreement (vote levels) ---------------------------------------------

_NO_OVERLAY = "None"
#: Merged pseudobulk's id in a saved comparison (``kosmic.comparison.inputs``).
_MERGED_ID = 'pb_merged'

_OVERLAY_TIP = (
    "The genes a method calls significant (FDR < 0.05), as the saved Methods\n"
    "Comparison of the cell type counts them; with several methods, a gene\n"
    "must pass every one. Merged pseudobulk: the DESeq2 run on the combined\n"
    "atlas (_master), its FDR corrected over the genes the meta-analysis\n"
    "tested. ")
_NO_COMPARISON_TIP = (
    "No Methods Comparison is saved for this cell type with these studies.\n"
    "Run Methods Comparison to compare methods here.")


class _VoteLevelsControls(FigureControls):
    """Figure size and fonts and, for vote levels, the 'Significant by'
    list; direction agreement has no method to choose."""

    def __init__(self, every_cell_type: bool = False, methods: bool = True):
        super().__init__(7, 5)
        self.overlay = None
        if not methods:
            return
        self._tip = _OVERLAY_TIP + (
            "Each bar is then those genes, by the number of studies calling\n"
            "them significant in the same direction." if every_cell_type else
            "They are hatched in each bar.")
        self.overlay = QComboBox()
        self.overlay.setToolTip(_NO_COMPARISON_TIP)
        self.overlay.currentIndexChanged.connect(self.changed)
        self.add_row("Significant by:", self.overlay)

    def populate_methods(self, choices: list):
        """``[(choice id, label)]`` from the saved comparison, after None.
        With none, only None, and the tooltip says to run the comparison."""
        if self.overlay is None:
            return
        prev = self.overlay.currentData()
        self.overlay.blockSignals(True)
        self.overlay.clear()
        self.overlay.addItem(_NO_OVERLAY, None)
        for choice, label in choices:
            self.overlay.addItem(label, choice)
        self.overlay.setCurrentIndex(max(self.overlay.findData(prev), 0))
        self.overlay.setToolTip(self._tip if choices else _NO_COMPARISON_TIP)
        self.overlay.blockSignals(False)


def _support_of(project, selection: Optional[str], study_names: list):
    """The saved study support of a selection when its comparison pooled
    the same studies as the run shown, else None
    (``kosmic.comparison.saving.load_study_support``)."""
    from kosmic.comparison.saving import load_study_support
    support = load_study_support(project, selection)
    if support is None or sorted(support.params.get('studies') or []) != sorted(study_names):
        return None
    return support


class VoteLevelsPage(MetaFigurePage):
    """How far the studies agree in the chosen cell type: genes by the
    number of studies calling them significant in the same direction (vote
    levels), optionally with a method's significant genes hatched.
    :class:`DirectionAgreementPage` draws the other agreement view.

    The levels are counted from the studies, and are the same in every saved
    run of a cell type, so the page does not use the Analysis list.
    'Significant by' lists the methods and combinations of the cell type's
    saved Methods Comparison, and their genes by level are read from its
    study-support table (ADR-021): nothing about a method is recalculated."""

    TITLE = "Study Agreement"
    PURPOSE = "How many studies call each gene significant in the same direction."
    USES_ANALYSIS = False
    #: The counts drawn: ``saved.VOTES`` or ``saved.DIRECTION``.
    VIEW = 'votes'
    #: One bar per cell type (``VoteLevelsByCellTypePage``), instead of the
    #: chosen cell type's levels.
    EVERY_CELL_TYPE = False

    def __init__(self, workspace):
        self._table_cache = (None, None)
        super().__init__(workspace)

    def _build_controls(self):
        from kosmic.meta_analysis.saved import VOTES
        return _VoteLevelsControls(self.EVERY_CELL_TYPE, methods=self.VIEW == VOTES)

    # -- The view drawn ----------------------------------------------------------

    def _view(self) -> str:
        return self.VIEW

    def _every_cell_type(self) -> bool:
        return self.EVERY_CELL_TYPE

    def _saved_run(self):
        """The saved run shown, or None for the Meta-Analysis workspace's."""
        return getattr(self._inputs(), 'run', None)

    def _missing_studies(self) -> list:
        inputs = self._inputs() or {}
        return list(inputs.get('missing_gene_studies') or [])

    def dependencies_met(self) -> bool:
        from kosmic.meta_analysis.saved import DIRECTION
        df = self._results()
        if df is None or not {'n_up', 'n_down'} <= set(df.columns):
            return False
        if self._every_cell_type():
            return self._saved_run() is not None
        if self._view() == DIRECTION:
            return not self._missing_studies()
        return True

    def unavailable_reason(self) -> str:
        if self._results() is not None:
            if self._every_cell_type() and self._saved_run() is None:
                return ("This figure is drawn from the project's saved runs: "
                        "choose a saved cell type above.")
            missing = self._missing_studies()
            if missing and not self._every_cell_type():
                return ("The DE tables of studies this run pooled are not in the "
                        f"project: {', '.join(missing)}.")
        return super().unavailable_reason()

    def _study_names(self) -> list:
        """The names of the studies the run shown pooled."""
        run = self._saved_run()
        if run is not None:
            from kosmic.meta_analysis.saved import read_parameters
            return list(read_parameters(run.gene_path).get('study_names') or [])
        return [n for n, _ in (self._inputs() or {}).get('gene_studies') or []]

    def _support(self):
        """The cell type's saved study support (one cell type), or None."""
        inputs = self._inputs() or {}
        return _support_of(inputs.get('project_folder'), inputs.get('selection'),
                           self._study_names())

    def _runs(self) -> list:
        """The saved runs drawn by cell type (``saved.runs_by_cell_type``)."""
        from kosmic.meta_analysis.saved import runs_by_cell_type
        run = self._saved_run()
        # Neither view depends on one run's pooling methods, so a cell type
        # without the chosen analysis uses another of its runs.
        return runs_by_cell_type(run, same_analysis=False) if run is not None else []

    def _choices(self) -> list:
        """``[(choice id, label)]`` for 'Significant by': the saved
        comparison's methods and combinations; by cell type, those of every
        cell type's comparison, in the order first met."""
        if self._every_cell_type():
            from kosmic.meta_analysis.saved import read_parameters
            out: dict = {}
            for r in self._runs():
                names = read_parameters(r.gene_path).get('study_names') or []
                support = _support_of(r.project, r.selection, names)
                for choice, label in (support.choices() if support is not None else []):
                    out.setdefault(choice, label)
            return list(out.items())
        support = self._support()
        return support.choices() if support is not None else []

    def _choice_label(self, choice: str) -> str:
        return dict(self._choices()).get(choice, choice)

    def on_activated(self):
        if self._controls.overlay is not None:
            self._controls.populate_methods(self._choices())
        super().on_activated()

    # -- The counts --------------------------------------------------------------

    def _levels(self):
        """The chosen run's counts per level, and the overlay's legend label
        or None. A method's genes by level ('significant') are the saved
        comparison's."""
        from kosmic.meta_analysis.saved import DIRECTION
        df = self._results()
        if self._view() == DIRECTION:
            from kosmic.meta_analysis.direction import direction_agreement
            return direction_agreement(df, [t for _, t in self._studies()]), None
        from kosmic.meta_analysis.pooling.vote_count import vote_levels
        levels = vote_levels(df, len(self._study_names()))
        choice = self._choice()
        support = self._support() if choice else None
        by = support.levels(choice) if support is not None else None
        if by is None:
            return levels, None
        levels['significant'] = by.reindex(levels.index).fillna(0).astype(int)
        return levels, f"{self._choice_label(choice)} FDR < {DEFAULT_FDR:g}"

    def _choice(self) -> Optional[str]:
        """The 'Significant by' methods ('reml+stouffer'), or None."""
        overlay = self._controls.overlay
        return overlay.currentData() if overlay is not None else None

    def _by_cell_type(self, key=None):
        """All cell types' counts (``saved.agreement_by_cell_type``), from
        the saved runs like the one chosen, over the genes each run tested;
        with a method chosen, its genes by level from each cell type's saved
        comparison. Read once per view, run, data version and choice: the
        render and the export's table use the same counts."""
        from kosmic.meta_analysis.saved import agreement_by_cell_type, read_parameters
        key = key or self._table_key()
        cached_key, table = self._table_cache
        if cached_key != key:
            view, run, _version, choice = key
            n = len(read_parameters(run.gene_path).get('study_names') or [])

            def by_method(r, choice=choice):
                names = read_parameters(r.gene_path).get('study_names') or []
                support = _support_of(r.project, r.selection, names)
                return support.levels(choice) if support is not None else None
            table = agreement_by_cell_type(self._runs(), view, n,
                                           by_method=by_method if choice else None)
            self._table_cache = (key, table)
        return table

    def _table_key(self):
        return (self._view(), self._saved_run(), self.workspace.data_version(),
                self._choice())

    def _by_cell_type_title(self, table) -> str:
        from kosmic.meta_analysis.io import counts_text, split_selection
        from kosmic.meta_analysis.saved import DIRECTION, read_parameters
        run = self._saved_run()
        direction = self._view() == DIRECTION
        n = len(read_parameters(run.gene_path).get('study_names') or [])
        counts = split_selection(run.selection)[0]
        what = "Direction Agreement" if direction else "Study Agreement"
        title = f"{what} by Cell Type ({n} studies" + (
            f", {counts_text(counts)})" if counts else ")")
        left_out = table.attrs.get('left_out') if table is not None else None
        if left_out:
            missing = ("other studies, or no saved Methods Comparison with "
                       f"{self._choice_label(self._choice())}" if self._choice()
                       else "other studies, or tables missing")
            title += f"\nNot shown ({missing}): {', '.join(left_out)}"
        return title

    # -- Drawing and export ------------------------------------------------------

    def _make_render_func(self):
        from kosmic.meta_analysis.saved import DIRECTION
        if not self.dependencies_met():
            return None
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()
        if self._every_cell_type():
            key, view, choice = self._table_key(), self._view(), self._choice()
            note = (f"Genes the meta-analysis calls significant: {self._choice_label(choice)} "
                    f"(FDR < {DEFAULT_FDR:g}), from the saved Methods Comparison"
                    if choice else None)
            if choice == _MERGED_ID:
                note = (f"Genes merged pseudobulk calls significant (FDR < {DEFAULT_FDR:g})\n"
                        "DESeq2 on every study's nuclei, FDR corrected over the genes "
                        "the meta-analysis tested")
            if view == DIRECTION:
                note = (f"Each bar: the genes the meta-analysis tested that are significant "
                        f"(FDR < {DEFAULT_FDR:g}) in one study only.\n"
                        "Direction in the other studies: the sign of the log2 fold change, "
                        "where the gene is not significant.")

            def _render_all(key=key, view=view, note=note, sz=figsize, f=font_sizes):
                from kosmic.visualisation.meta.vote_levels import (
                    create_agreement_by_cell_type_plot,
                )
                table = self._by_cell_type(key)
                return create_agreement_by_cell_type_plot(
                    table, view=view, title=self._by_cell_type_title(table),
                    figsize=sz, font_sizes=f, note=note, by_method=choice is not None)
            return _render_all

        levels, sig_label = self._levels()
        if self._view() == DIRECTION:
            from kosmic.visualisation.meta.vote_levels import create_vote_levels_plot
            n = int(levels['total'].sum()) if len(levels) else 0
            subtitle = f"{n:,} genes significant (FDR < 0.05) in one study only"
            if levels.attrs.get('not_in_every_study'):
                subtitle += (f"; {levels.attrs['not_in_every_study']:,} not tested in "
                             "every study left out")
            title = f"Direction Agreement: {self._selection_label()}"

            def _render_direction(levels=levels, title=title, subtitle=subtitle,
                                  sz=figsize, f=font_sizes):
                return create_vote_levels_plot(
                    levels, title=title, subtitle=subtitle, figsize=sz, font_sizes=f,
                    xlabel="Other studies changing the gene in the same direction",
                    direction_labels=('Up where significant', 'Down where significant'))
            return _render_direction

        title = f"Study Agreement: {self._selection_label()}"

        def _render(levels=levels, sig_label=sig_label, title=title,
                    sz=figsize, f=font_sizes):
            from kosmic.visualisation.meta.vote_levels import create_vote_levels_plot
            return create_vote_levels_plot(levels, title=title,
                                           significant_label=sig_label,
                                           figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """The counts behind the bars. With a method chosen, the figure
        only: its numbers are in the saved Methods Comparison's tables
        (``study_support.csv`` and ``comparison.xlsx``)."""
        if not self.dependencies_met() or self._choice():
            return []
        out = Path(fig_path).with_suffix('.csv')
        if self._every_cell_type():
            from kosmic.meta_analysis.saved import agreement_counts_and_percent
            table = agreement_counts_and_percent(self._by_cell_type(), self._view())
        else:
            table = self._levels()[0]
        table.to_csv(out)
        return [out]

    def _default_export_basename(self) -> str:
        from kosmic.meta_analysis.saved import DIRECTION
        name = ("direction_agreement" if self._view() == DIRECTION
                else "study_agreement_vote_levels")
        return name + ("_by_cell_type" if self._every_cell_type() else "")

    def _default_export_dir(self) -> Optional[Path]:
        if self._every_cell_type():
            return self._counts_export_dir()
        return super()._default_export_dir()


class VoteLevelsByCellTypePage(VoteLevelsPage):
    """Study agreement in every cell type at once: one bar per cell type,
    from a saved run of each cell type on the same counts that pooled the
    same number of studies (``saved.runs_by_cell_type``), ordered by the
    nuclei each analysed; with a method chosen, its genes by level from each
    cell type's saved Methods Comparison. Exported with its counts (without
    a method) into the counts folder."""

    TITLE = "Study Agreement by Cell Type"
    PURPOSE = "How far the studies agree in every cell type with a saved run."
    EVERY_CELL_TYPE = True


class DirectionAgreementPage(VoteLevelsPage):
    """The genes significant in one study only, in the chosen cell type, by
    how many of the other studies change them in the same direction, by the
    sign of a fold change that is not significant there
    (``direction.direction_agreement``)."""

    TITLE = "Direction Agreement"
    PURPOSE = ("Whether the other studies share the direction of genes "
               "significant in one study only.")
    VIEW = 'direction'
    USES_ANALYSIS = False


class DirectionAgreementByCellTypePage(DirectionAgreementPage):
    """Direction agreement in every cell type at once: one bar per cell type,
    from each cell type's saved run with the analysis chosen or, without
    one, its newest run pooling the same number of studies (the counts do
    not depend on the pooling method), over the genes each run tested
    (``saved.agreement_by_cell_type``). Exported with its counts into the
    counts folder."""

    TITLE = "Direction Agreement by Cell Type"
    PURPOSE = ("Whether the other studies share the direction of genes significant "
               "in one study only, in every cell type.")
    EVERY_CELL_TYPE = True


# -- DE genes by study ---------------------------------------------------------

#: What the DE Genes by Study heatmap counts: (value, label, colour bar).
_COUNT_VIEWS = (
    ('significant', "Significant genes", f"DE genes (FDR < {DEFAULT_FDR:g})"),
    ('up', "Up-regulated", f"Up-regulated genes (FDR < {DEFAULT_FDR:g})"),
    ('down', "Down-regulated", f"Down-regulated genes (FDR < {DEFAULT_FDR:g})"),
    ('tested', "Genes tested", "Genes tested"),
)


class _StudyCountsControls(FigureControls):
    def __init__(self):
        super().__init__(7, 6)
        self.value = QComboBox()
        for key, label, _bar in _COUNT_VIEWS:
            self.value.addItem(label, key)
        self.value.setToolTip(
            "Genes each study calls significant (FDR < 0.05), only those up or\n"
            "down in the disease group, or the genes it tested (those with an\n"
            "adjusted p-value).")
        self.value.currentIndexChanged.connect(self.changed)
        self.add_row("Show:", self.value)

        self.annotate = QCheckBox("Write the number in each cell")
        self.annotate.setChecked(True)
        self.annotate.toggled.connect(self.changed)
        self.add_row("", self.annotate)


class StudyDECountsPage(MetaFigurePage):
    """Genes each study calls DE, per cell type: every study's saved DESeq2
    tables on the chosen selection's counts, whether or not a cell type has
    a meta-analysis run (``across_studies.de_counts_by_study``)."""

    TITLE = "DE Genes by Study"
    PURPOSE = "How many genes each study calls DE in each cell type."
    UNAVAILABLE_MESSAGE = ("Choose a cell type of a meta-analysis (run or saved) to "
                           "count each study's DE genes on its counts.")
    USES_ANALYSIS = False

    def __init__(self, workspace):
        self._table_cache = (None, None)
        super().__init__(workspace)

    def _build_controls(self):
        return _StudyCountsControls()

    def _project_and_counts(self):
        """(project folder, counts folder) of the chosen selection, or (None, None)."""
        from kosmic.meta_analysis.io import UNSPECIFIED_COUNTS, split_selection
        inputs = self._inputs() or {}
        project = inputs.get('project_folder')
        counts = split_selection(inputs.get('selection'))[0]
        if not project or not counts:
            return None, None
        return Path(project), (None if counts == UNSPECIFIED_COUNTS else counts)

    def dependencies_met(self) -> bool:
        return self._project_and_counts()[0] is not None

    def _study_order(self) -> list:
        """The chosen run's studies, as the Meta figures label them."""
        from kosmic.meta_analysis.io import study_labels
        inputs = self._inputs() or {}
        run = getattr(inputs, 'run', None)
        if run is not None and run.gene_path is not None:
            from kosmic.meta_analysis.saved import read_parameters
            names = read_parameters(run.gene_path).get('study_names') or []
        else:
            names = [n for n, _ in inputs.get('gene_studies') or []]
        return study_labels(names, inputs.get('selection'))

    def _table(self, key=None):
        """Every study's counts. Read once per project, counts and data
        version: the render and the export use the same table."""
        from kosmic.meta_analysis.across_studies import de_counts_by_study
        key = key or self._table_key()
        cached_key, table = self._table_cache
        if cached_key != key:
            project, counts, order, _version = key
            table = de_counts_by_study(project, counts, study_order=order)
            self._table_cache = (key, table)
        return table

    def _table_key(self):
        project, counts = self._project_and_counts()
        return (project, counts, tuple(self._study_order()), self.workspace.data_version())

    def _make_render_func(self):
        if not self.dependencies_met():
            return None
        from kosmic.meta_analysis.io import counts_text
        key = self._table_key()
        value = self._controls.value.currentData()
        bar = next(b for k, _l, b in _COUNT_VIEWS if k == value)
        title = f"DE Genes by Study ({counts_text(key[1])})"
        annotate = self._controls.annotate.isChecked()
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(key=key, value=value, bar=bar, title=title, annotate=annotate,
                    sz=figsize, f=font_sizes):
            from kosmic.meta_analysis.across_studies import counts_matrix
            from kosmic.visualisation.meta.study_heatmaps import create_de_counts_heatmap
            return create_de_counts_heatmap(
                counts_matrix(self._table(key), value), value_label=bar, title=title,
                annotate=annotate, figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """Every count, per study and cell type."""
        if not self.dependencies_met():
            return []
        out = Path(fig_path).with_suffix('.csv')
        self._table().to_csv(out, index=False)
        return [out]

    def _default_export_basename(self) -> str:
        return f"de_genes_by_study_{self._controls.value.currentData()}"

    def _default_export_dir(self) -> Optional[Path]:
        return self._counts_export_dir()             # every cell type


# -- Replicated genes ----------------------------------------------------------

class _ReplicatedControls(FigureControls):
    def __init__(self):
        super().__init__(5, 6)
        self._k = None
        self.min_studies = QSpinBox()
        self.min_studies.setRange(1, 99)
        self.min_studies.setSuffix(" studies")
        self.min_studies.setToolTip(
            "A gene is on the list when at least this many studies call it\n"
            "significant (FDR < 0.05) in one direction and none in the other.")
        self.min_studies.valueChanged.connect(self.changed)
        self.add_row("Significant in at least:", self.min_studies)

        self.per_direction = QSpinBox()
        self.per_direction.setRange(1, 100)
        self.per_direction.setValue(5)
        self.per_direction.setToolTip(
            "The genes shown: this many up and this many down, most studies\n"
            "first, then the largest median log2 fold change across the studies.")
        self.per_direction.valueChanged.connect(self.changed)
        self.add_row("Genes per direction:", self.per_direction)

        self.genes = QLineEdit()
        self.genes.setPlaceholderText("Or type genes, e.g. MYH6, NPPA")
        self.genes.setToolTip("Show these genes, in this order, instead of the top genes.\n"
                              "Genes not on the list are named under the heatmap.")
        self.genes.editingFinished.connect(self.changed)
        self.add_row("Genes:", self.genes)

        # 0 = the largest |log2FC| shown, rounded up.
        self.limit = QDoubleSpinBox()
        self.limit.setRange(0.0, 20.0)
        self.limit.setSingleStep(0.5)
        self.limit.setDecimals(1)
        self.limit.setSpecialValueText("Auto")
        self.limit.valueChanged.connect(self.changed)
        self.add_row("Colour limit (+/- log2FC):", self.limit)

    def typed_genes(self) -> list[str]:
        import re
        return [g for g in re.split(r'[\s,;]+', self.genes.text().strip()) if g]

    def set_studies(self, k: int):
        """Allow 1 to k studies. A run of another number of studies starts
        at all but one (all of them for two studies or fewer)."""
        if k == self._k:
            return
        self._k = k
        self.min_studies.blockSignals(True)
        self.min_studies.setRange(1, max(k, 1))
        self.min_studies.setValue(k - 1 if k >= 3 else max(k, 1))
        self.min_studies.blockSignals(False)


class ReplicatedGenesPage(MetaFigurePage):
    """Each study's log2 fold change for the genes that most studies call
    significant in the same direction (the vote-counting rule), from the
    studies' own DE tables of the chosen run (``across_studies``)."""

    TITLE = "Replicated Genes"
    PURPOSE = "Each study's fold change for the genes the studies call in common."
    USES_ANALYSIS = False

    def _build_controls(self):
        return _ReplicatedControls()

    def _missing_studies(self) -> list:
        inputs = self._inputs() or {}
        return list(inputs.get('missing_gene_studies') or [])

    def dependencies_met(self) -> bool:
        return super().dependencies_met() and not self._missing_studies()

    def unavailable_reason(self) -> str:
        missing = self._missing_studies()
        if missing:
            return ("The DE tables of studies this run pooled are not in the "
                    f"project: {', '.join(missing)}.")
        return super().unavailable_reason()

    def on_activated(self):
        if self._results() is not None:
            self._controls.set_studies(len(self._studies()))
        super().on_activated()

    def _list(self):
        """(every gene on the list, the rows shown, typed genes not on it)."""
        from kosmic.meta_analysis.across_studies import pick_genes, replicated_genes
        studies = self._labelled_studies()
        table = replicated_genes(self._results(), studies,
                                 self._controls.min_studies.value())
        shown, missing = pick_genes(table, self._controls.per_direction.value(),
                                    self._controls.typed_genes())
        return table, shown, missing

    def _make_render_func(self):
        if not self.dependencies_met():
            return None
        table, shown, missing = self._list()
        labels = [label for label, _ in self._labelled_studies()]
        k, m = len(labels), self._controls.min_studies.value()
        subtitle = (f"{len(table):,} genes significant (FDR < {DEFAULT_FDR:g}) in at least "
                    f"{m} of {k} studies in one direction, none in the other")
        if missing:
            subtitle += f"\nNot on the list: {', '.join(missing)}"
        title = f"Replicated Genes: {self._selection_label()}"
        lfc = shown[labels]
        vmax = self._controls.limit.value() or None
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(lfc=lfc, title=title, subtitle=subtitle, vmax=vmax,
                    sz=figsize, f=font_sizes):
            from kosmic.visualisation.meta.study_heatmaps import (
                create_replicated_genes_heatmap,
            )
            return create_replicated_genes_heatmap(lfc, title=title, subtitle=subtitle,
                                                   vmax=vmax, figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """Every gene on the list with each study's log2 fold change, and
        whether the figure shows it."""
        if not self.dependencies_met():
            return []
        table, shown, _missing = self._list()
        out = Path(fig_path).with_suffix('.csv')
        table.assign(shown=table.index.isin(shown.index)).to_csv(out)
        return [out]

    def _default_export_basename(self) -> str:
        return "replicated_genes"
