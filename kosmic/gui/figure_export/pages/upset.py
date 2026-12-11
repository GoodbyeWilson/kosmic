# UpSet figure pages (kosmic.visualisation.upset): which genes each
# method of a comparison calls (Methods Comparison section), and which
# genes each study of a gene meta-analysis calls significant (Meta
# section), each for any direction, up or down.
#
# The methods page reads the saved comparison tables as the Venn page does
# (ComparisonFigurePage) and its export writes the figure only; the
# studies page reads the Meta figures' inputs (MetaFigurePage), the
# studies' own DE tables of the run.

from __future__ import annotations

from pathlib import Path
from typing import Optional

import pandas as pd
from PyQt6.QtWidgets import QComboBox

from kosmic import DEFAULT_FDR
from kosmic.gui.figure_export.pages.meta_figures import MetaFigurePage
from kosmic.gui.figure_export.pages.methods_comparison import (
    ComparisonFigurePage, MethodChecks,
)
from kosmic.gui.figure_export.shared.controls_base import FigureControls

_DIRECTIONS = (('any', "Any direction"), ('up', "Up-regulated"), ('down', "Down-regulated"))


def _direction_box(tip: str) -> QComboBox:
    box = QComboBox()
    for key, label in _DIRECTIONS:
        box.addItem(label, key)
    box.setToolTip(tip)
    return box


def _bar_colour(direction: str):
    from kosmic.visualisation.style import DOWN_COLOR, FG, UP_COLOR
    return {'up': UP_COLOR, 'down': DOWN_COLOR}.get(direction, FG)


def _direction_text(direction: str) -> str:
    return {'up': "up-regulated", 'down': "down-regulated"}.get(direction, "")


# -- Methods -------------------------------------------------------------------

class _MethodsUpSetControls(FigureControls):
    def __init__(self):
        super().__init__(8, 4)
        self.direction = _direction_box(
            "Any direction: every gene a method calls. Up- or down-regulated:\n"
            "only the genes a method calls with that direction.")
        self.direction.currentIndexChanged.connect(self.changed)
        self.add_row("Genes:", self.direction)

        self.methods = MethodChecks()
        self.methods.changed.connect(self.changed)
        self.add_row("Methods:", self.methods)

    @property
    def method_checks(self) -> dict:
        return self.methods.checks

    def populate(self, methods: list, labels: dict):
        self.methods.populate(methods, labels)

    def chosen(self) -> list:
        return self.methods.chosen()


class MethodsUpSetPage(ComparisonFigurePage):
    """UpSet plot of the genes the methods of a comparison call."""

    TITLE = "Genes Called (UpSet)"
    PURPOSE = "Which genes each method finds, and every overlap, for any number of methods."

    def _build_controls(self):
        return _MethodsUpSetControls()

    def on_activated(self):
        tables = self._tables()
        self._controls.populate(tables.methods if tables is not None else [],
                                tables.labels if tables is not None else {})
        super().on_activated()

    def _sets(self) -> Optional[dict]:
        """``{method: genes}`` of the methods ticked, in the chosen direction."""
        tables = self._tables()
        if tables is None:
            return None
        chosen = [m for m in self._controls.chosen() if m in tables.methods]
        if len(chosen) < 2:
            return None
        sets = tables.call_sets(self._controls.direction.currentData())
        return {m: sets[m] for m in chosen if m in sets}

    def unavailable_reason(self) -> str:
        if self.dependencies_met() and self._sets() is None:
            return "Tick at least two methods."
        return super().unavailable_reason()

    def _make_render_func(self):
        tables, sets = self._tables(), self._sets()
        if tables is None or not sets or len(sets) < 2:
            return None
        labels = tables.labels
        labelled = {labels.get(m, m): genes for m, genes in sets.items()}
        direction = self._controls.direction.currentData()
        colour = _bar_colour(direction)
        what = _direction_text(direction)
        title = self._title(f"genes called{' ' + what if what else ''}")
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(sets=labelled, colour=colour, title=title, sz=figsize, f=font_sizes):
            from kosmic.visualisation.upset import create_upset_plot
            return create_upset_plot(sets, colour=colour, title=title, figsize=sz,
                                     font_sizes=f)
        return _render

    def _default_export_basename(self) -> str:
        return f"methods_upset_{self._controls.direction.currentData()}"


# -- Studies -------------------------------------------------------------------

class _StudyUpSetControls(FigureControls):
    def __init__(self):
        super().__init__(8, 5)
        self.direction = _direction_box(
            "Up- or down-regulated: the genes each study calls significant in that\n"
            "direction. Any direction: both, a gene called up in some studies and\n"
            "down in others counted once in each direction. The three share one\n"
            "column order, so a column is the same studies in each.")
        self.direction.currentIndexChanged.connect(self.changed)
        self.add_row("Genes:", self.direction)


class StudyUpSetPage(MetaFigurePage):
    """UpSet plot of the genes each study of a gene meta-analysis calls
    significant (study FDR < 0.05), from the studies' own DE tables."""

    TITLE = "Study UpSet"
    PURPOSE = "Which genes each study calls significant, and every overlap."
    USES_ANALYSIS = False

    def _build_controls(self):
        return _StudyUpSetControls()

    def _missing_studies(self) -> list:
        inputs = self._inputs() or {}
        return list(inputs.get('missing_gene_studies') or [])

    def dependencies_met(self) -> bool:
        return (super().dependencies_met() and not self._missing_studies()
                and len(self._studies()) >= 2)

    def unavailable_reason(self) -> str:
        missing = self._missing_studies()
        if missing:
            return ("The DE tables of studies this run pooled are not in the "
                    f"project: {', '.join(missing)}.")
        return super().unavailable_reason()

    def _sets_and_order(self):
        """({study: items} in the chosen direction, the column order). The
        order is that of 'any direction' for all three."""
        from kosmic.meta_analysis.direction import study_call_sets
        from kosmic.visualisation.upset import intersections
        results, studies = self._results(), self._labelled_studies()
        every = study_call_sets(results, studies, 'any')
        order = list(intersections(every)['members'])
        direction = self._controls.direction.currentData()
        sets = every if direction == 'any' else study_call_sets(results, studies, direction)
        return sets, order

    def _make_render_func(self):
        if not self.dependencies_met():
            return None
        sets, order = self._sets_and_order()
        direction = self._controls.direction.currentData()
        what = _direction_text(direction)
        title = (f"Genes called{' ' + what if what else ''} by each study: "
                 f"{self._selection_label()}")
        colour = _bar_colour(direction)
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(sets=sets, order=order, colour=colour, title=title, sz=figsize,
                    f=font_sizes):
            from kosmic.visualisation.upset import create_upset_plot
            return create_upset_plot(sets, order=order, colour=colour, title=title,
                                     set_label=f"Genes (FDR < {DEFAULT_FDR:g})",
                                     figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """Every gene a study calls, with its direction and the studies
        calling it in that direction."""
        if not self.dependencies_met():
            return []
        from kosmic.meta_analysis.direction import study_call_sets
        sets = study_call_sets(self._results(), self._labelled_studies(), 'any')
        studies = list(sets)
        items = sorted(set().union(*sets.values()), key=lambda i: (i[0], i[1]))
        rows = [{'gene': g, 'direction': d,
                 'called_by': ' + '.join(s for s in studies if (g, d) in sets[s]),
                 **{s: (g, d) in sets[s] for s in studies}} for g, d in items]
        direction = self._controls.direction.currentData()
        table = pd.DataFrame(rows, columns=['gene', 'direction', 'called_by', *studies])
        if direction != 'any':
            table = table[table['direction'] == direction]
        out = Path(fig_path).with_suffix('.csv')
        table.to_csv(out, index=False)
        return [out]

    def _default_export_basename(self) -> str:
        return f"study_upset_{self._controls.direction.currentData()}"
