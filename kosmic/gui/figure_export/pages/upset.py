# UpSet figure pages (kosmic.visualisation.upset): which genes each
# method of a comparison calls (Methods Comparison section), and which
# genes each study of a gene meta-analysis calls significant (Meta
# section), each for any direction, up or down.
#
# The methods page reads the comparison as the Venn page does (the
# workspace's comparison_inputs()); the studies page reads the Meta
# figures' inputs (MetaFigurePage), the studies' own DE tables of the run.

from __future__ import annotations

import json
from pathlib import Path
from typing import Optional

import pandas as pd
from PyQt6.QtWidgets import QCheckBox, QComboBox, QVBoxLayout, QWidget

from kosmic import DEFAULT_FDR
from kosmic.comparison.standard import METHOD_LABELS
from kosmic.gui.figure_export.pages._base import FigurePage
from kosmic.gui.figure_export.pages.meta_figures import MetaFigurePage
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
        self.direction.currentIndexChanged.connect(self._sync)
        self.add_row("Genes:", self.direction)

        self._methods_box = QWidget()
        self._methods_layout = QVBoxLayout(self._methods_box)
        self._methods_layout.setContentsMargins(0, 0, 0, 0)
        self.method_checks: dict = {}
        self.add_row("Methods:", self._methods_box)

        self.by_group = QCheckBox("Colour by method group")
        self.by_group.setChecked(True)
        self.by_group.setToolTip(
            "Any direction only: genes called by merged pseudobulk and a\n"
            "meta-analysis method in brown, by merged pseudobulk only in orange,\n"
            "by meta-analysis only in dark grey.")
        self.by_group.toggled.connect(self.changed)
        self.add_row("", self.by_group)

    def _sync(self):
        self.by_group.setEnabled(self.direction.currentData() == 'any')
        self.changed.emit()

    def populate(self, methods: list):
        """One box per method; a method offered before keeps its choice.
        Vote counting starts unticked: it is a rule, not a test."""
        if list(self.method_checks) == list(methods):
            return
        before = {m: c.isChecked() for m, c in self.method_checks.items()}
        for check in self.method_checks.values():
            self._methods_layout.removeWidget(check)
            check.deleteLater()
        self.method_checks = {}
        for m in methods:
            check = QCheckBox(METHOD_LABELS.get(m, m))
            check.setChecked(before.get(m, m != 'ma_vote'))
            check.toggled.connect(self.changed)
            self._methods_layout.addWidget(check)
            self.method_checks[m] = check

    def chosen(self) -> list:
        return [m for m, c in self.method_checks.items() if c.isChecked()]


class MethodsUpSetPage(FigurePage):
    """UpSet plot of the genes the methods of a comparison call."""

    TITLE = "Genes Called (UpSet)"
    PURPOSE = "Which genes each method finds, and every overlap, for any number of methods."
    UNAVAILABLE_MESSAGE = ("Run a comparison in the Methods Comparison workspace to view "
                           "this figure.")

    def _build_controls(self):
        return _MethodsUpSetControls()

    def _bundle(self):
        inputs = getattr(self.workspace, 'comparison_inputs', lambda: None)()
        return (inputs or {}).get('bundle')

    def dependencies_met(self) -> bool:
        bundle = self._bundle()
        return bundle is not None and len(bundle.methods) >= 2

    def on_activated(self):
        bundle = self._bundle()
        self._controls.populate(bundle.methods if bundle is not None else [])
        super().on_activated()

    def _sets(self) -> Optional[dict]:
        """``{method: genes}`` of the methods ticked, in the chosen direction."""
        bundle = self._bundle()
        if bundle is None:
            return None
        chosen = [m for m in self._controls.chosen() if m in bundle.methods]
        if len(chosen) < 2:
            return None
        from kosmic.comparison.agreement import call_sets
        sets = call_sets(bundle.results, self._controls.direction.currentData())
        return {m: sets[m] for m in chosen}

    def unavailable_reason(self) -> str:
        if self.dependencies_met() and self._sets() is None:
            return "Tick at least two methods."
        return super().unavailable_reason()

    def _group_colour(self, methods: list):
        """``members -> colour`` by method group, or None when not drawn so."""
        if (self._controls.direction.currentData() != 'any'
                or not self._controls.by_group.isChecked() or 'pb_merged' not in methods):
            return None
        from kosmic.visualisation.style import (
            BOTH_METHODS_COLOR, MERGED_ONLY_COLOR, META_ONLY_COLOR,
        )
        merged = METHOD_LABELS.get('pb_merged', 'pb_merged')

        def colour(members):
            if merged not in members:
                return META_ONLY_COLOR
            return BOTH_METHODS_COLOR if len(members) > 1 else MERGED_ONLY_COLOR
        return colour

    def _title(self, bundle) -> str:
        cell_type = bundle.params.get('cell_type')
        what = _direction_text(self._controls.direction.currentData())
        text = f"genes called{' ' + what if what else ''}"
        return f"{cell_type}: {text}" if cell_type else text.capitalize()

    def _make_render_func(self):
        bundle, sets = self._bundle(), self._sets()
        if bundle is None or sets is None:
            return None
        labelled = {METHOD_LABELS.get(m, m): genes for m, genes in sets.items()}
        direction = self._controls.direction.currentData()
        colour, groups = _bar_colour(direction), self._group_colour(list(sets))
        title = self._title(bundle)
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(sets=labelled, colour=colour, groups=groups, title=title, sz=figsize,
                    f=font_sizes):
            from kosmic.visualisation.upset import create_upset_plot
            return create_upset_plot(sets, colour=colour, bar_colours=groups, title=title,
                                     figsize=sz, font_sizes=f)
        return _render

    def _export_companions(self, fig_path: Path) -> list[Path]:
        """Every gene called with the methods calling it, and the
        comparison's parameters, beside the figure."""
        from kosmic.comparison.agreement import venn_regions
        bundle, sets = self._bundle(), self._sets()
        if bundle is None or sets is None:
            return []
        rows = venn_regions(sets).rename(columns={m: METHOD_LABELS.get(m, m) for m in sets})
        rows['region'] = rows['region'].map(
            lambda r: ' + '.join(METHOD_LABELS.get(m, m) for m in r.split(' + ')))
        rows = rows.rename(columns={'region': 'called_by'})
        csv = Path(fig_path).with_suffix('.csv')
        rows.to_csv(csv, index=False)
        params = Path(fig_path).with_name(Path(fig_path).stem + '_params.json')
        params.write_text(json.dumps({**bundle.params, 'methods_shown': list(sets),
                                      'direction': self._controls.direction.currentData(),
                                      'rule': bundle.rule.as_dict(),
                                      'rule_text': bundle.rule.text}, indent=2, default=str),
                          encoding='utf-8')
        return [csv, params]

    def _default_export_dir(self) -> Optional[Path]:
        bundle = self._bundle()
        return bundle.folder if bundle is not None else None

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
