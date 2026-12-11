# Methods Comparison figure pages (ADR-017, ADR-021): the figures of the
# Comparison section, each drawn from saved comparison tables.
#
# - ComparisonFigurePage: the archetype of the section's pages. It reads the
#   tables through the workspace's comparison_inputs(): the tables of the
#   cell type the Cell type list names, and the comparison of every cell
#   type on the same counts. A figure computes nothing and
#   its export writes the figure only: the numbers are in the saved tables.
# - MethodsVennPage: the area-proportional Venn diagram of the genes two to
#   four methods call, for one cell type.
# - GenesCalledByCellTypePage: the genes each method calls in each cell
#   type, from the counts folder's summary.csv.
#
# The UpSet page of the section (MethodsUpSetPage) is in upset.py.

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PyQt6.QtCore import pyqtSignal
from PyQt6.QtWidgets import QCheckBox, QComboBox, QVBoxLayout, QWidget

from kosmic.gui.figure_export.pages._base import FigurePage
from kosmic.gui.figure_export.shared.controls_base import FigureControls

_NONE = "None"
#: The methods the diagram opens on, when the comparison has them.
_DEFAULT_METHODS = ('pb_merged', 'ma_reml', 'ma_stouffer', 'ma_vote')
_LABELS = ("First method:", "Second method:", "Third method:", "Fourth method:")

_RUN_FIRST = ("Run Methods Comparison to view this figure: it draws the tables the "
              "comparison saves.")


class MethodChecks(QWidget):
    """One box per method of a comparison, for the figures that draw any
    number of methods. Vote counting starts unticked: it is a rule, not a
    test. Emits ``changed`` when a box is ticked or unticked."""

    changed = pyqtSignal()

    def __init__(self):
        super().__init__()
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self.checks: dict = {}

    def populate(self, methods: list, labels: dict):
        """A method offered before keeps its choice."""
        if list(self.checks) == list(methods):
            return
        before = {m: c.isChecked() for m, c in self.checks.items()}
        for check in self.checks.values():
            self._layout.removeWidget(check)
            check.deleteLater()
        self.checks = {}
        for m in methods:
            check = QCheckBox(labels.get(m, m))
            check.setChecked(before.get(m, not m.startswith('ma_vote')))
            check.toggled.connect(self.changed)
            self._layout.addWidget(check)
            self.checks[m] = check

    def chosen(self) -> list:
        return [m for m, c in self.checks.items() if c.isChecked()]


class ComparisonFigurePage(FigurePage):
    """A figure of saved Methods Comparison tables (ADR-021).

    ``USES_CELL_TYPE`` False: the page draws every cell type, and the
    section hides its Cell type list. Otherwise the page draws the cell
    type chosen."""

    USES_CELL_TYPE = True
    UNAVAILABLE_MESSAGE = _RUN_FIRST

    def _comparison(self) -> dict:
        inputs = getattr(self.workspace, 'comparison_inputs', lambda: None)()
        return inputs or {}

    def _tables(self):
        """The tables drawn: the cell type chosen, or every cell type's
        for a page that draws them all."""
        return self._comparison().get('tables' if self.USES_CELL_TYPE else 'all')

    def dependencies_met(self) -> bool:
        tables = self._tables()
        return tables is not None and len(tables.methods) >= 2

    def unavailable_reason(self) -> str:
        if self._tables() is None:
            return _RUN_FIRST
        if not self.dependencies_met():
            return "The comparison has fewer than two methods."
        return super().unavailable_reason()

    def _render(self):
        super()._render()
        if not self.dependencies_met():
            self._preview.set_message(self.unavailable_reason())

    def _title(self, what: str) -> str:
        tables = self._tables()
        cell_type = tables.cell_type if tables is not None else None
        return f"{cell_type}: {what}" if cell_type else what[:1].upper() + what[1:]

    def _rule_text(self) -> str:
        from kosmic.comparison.tables import RULE_TEXT
        tables = self._tables()
        return (tables.params.get('rule') if tables is not None else None) or RULE_TEXT

    def _default_export_dir(self) -> Optional[Path]:
        tables = self._tables()
        return tables.folder if tables is not None else None


# -- Venn ----------------------------------------------------------------------

class _VennControls(FigureControls):
    def __init__(self):
        super().__init__(8, 5)
        self.method_boxes = []
        for label in _LABELS:
            box = QComboBox()
            box.currentIndexChanged.connect(self.changed)
            self.add_row(label, box)
            self.method_boxes.append(box)
        for box in self.method_boxes[2:]:
            box.setToolTip("None leaves this method out: the diagram draws two to four.")

    def populate(self, methods: list, labels: dict):
        """Offer ``methods``; keep the choices made where still offered."""
        for i, box in enumerate(self.method_boxes):
            # A box filled before keeps its choice ('None' included).
            chose = box.count() > 0
            prev = box.currentData()
            box.blockSignals(True)
            box.clear()
            if i >= 2:
                box.addItem(_NONE, None)
            for m in methods:
                box.addItem(labels.get(m, m), m)
            index = box.findData(prev) if chose else -1
            if index < 0:
                wanted = list(dict.fromkeys(
                    [m for m in _DEFAULT_METHODS if m in methods] + methods))
                index = box.findData(wanted[i] if i < len(wanted) else None)
            box.setCurrentIndex(max(index, 0))
            box.blockSignals(False)

    def chosen(self) -> list:
        """The methods chosen, each once, in the order of the boxes."""
        out = []
        for box in self.method_boxes:
            m = box.currentData()
            if m is not None and m not in out:
                out.append(m)
        return out


class MethodsVennPage(ComparisonFigurePage):
    """Area-proportional Venn diagram of the genes two to four methods call."""

    TITLE = "Genes Called (Venn)"
    PURPOSE = "Which genes each method finds, and the overlap, drawn to scale."

    def _build_controls(self):
        return _VennControls()

    def on_activated(self):
        tables = self._tables()
        self._controls.populate(tables.methods if tables is not None else [],
                                tables.labels if tables is not None else {})
        super().on_activated()

    def _sets(self) -> Optional[dict]:
        tables = self._tables()
        if tables is None:
            return None
        chosen = [m for m in self._controls.chosen() if m in tables.methods]
        if len(chosen) < 2:
            return None
        sets = tables.sets
        return {m: sets[m] for m in chosen if m in sets}

    def _make_render_func(self):
        tables, sets = self._tables(), self._sets()
        if tables is None or not sets or len(sets) < 2:
            return None
        labels = {m: tables.labels.get(m, m) for m in sets}
        n, title, rule = tables.n_genes, self._title("genes called"), self._rule_text()
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(sets=sets, labels=labels, n=n, title=title, rule=rule, sz=figsize,
                    f=font_sizes):
            from kosmic.visualisation.comparison.venn import create_venn_plot
            return create_venn_plot(sets, labels, n, title=title, rule_text=rule,
                                    figsize=sz, font_sizes=f)
        return _render

    def _default_export_basename(self) -> str:
        return "methods_venn"


# -- Genes called by cell type -------------------------------------------------

class _CalledByCellTypeControls(FigureControls):
    def __init__(self):
        super().__init__(7, 6)
        from kosmic.comparison.saving import HEATMAP_VALUES
        self.value = QComboBox()
        for key, label, _bar in HEATMAP_VALUES:
            self.value.addItem(label, key)
        self.value.setToolTip(
            "% of genes compared: the genes a method calls as a share of the\n"
            "genes the cell type's meta-analysis tested (n in the row label).\n"
            "Genes called (n): the number of genes. Both directions together;\n"
            "up and down are in summary.csv.")
        self.value.currentIndexChanged.connect(self.changed)
        self.add_row("Value:", self.value)
        self.methods = MethodChecks()
        self.methods.changed.connect(self.changed)
        self.add_row("Methods:", self.methods)


class GenesCalledByCellTypePage(ComparisonFigurePage):
    """Heatmap of the genes each method calls in each cell type, read from
    the saved comparison's ``summary.csv`` of every cell type."""

    TITLE = "Genes Called by Cell Type"
    PURPOSE = "How many genes each method calls in each cell type."
    USES_CELL_TYPE = False

    def _build_controls(self):
        return _CalledByCellTypeControls()

    def on_activated(self):
        from kosmic.comparison.inputs import method_order
        from kosmic.comparison.saving import HEATMAP_POOLING
        tables = self._tables()
        methods = (method_order(tables.summary['method'], pooling=HEATMAP_POOLING)
                   if tables is not None else [])
        self._controls.methods.populate(methods, tables.labels if tables is not None else {})
        super().on_activated()

    def _chosen(self) -> list:
        """The methods ticked; every method before the boxes are filled."""
        tables = self._tables()
        if tables is None:
            return []
        saved = list(dict.fromkeys(tables.summary['method']))
        if not self._controls.methods.checks:
            return saved
        return [m for m in self._controls.methods.chosen() if m in saved]

    def dependencies_met(self) -> bool:
        return self._tables() is not None and bool(self._chosen())

    def unavailable_reason(self) -> str:
        if self._tables() is not None and not self._chosen():
            return "Tick at least one method."
        return super().unavailable_reason()

    def _make_render_func(self):
        if not self.dependencies_met():
            return None
        from kosmic.comparison.saving import HEATMAP_VALUES, genes_called_matrix
        from kosmic.meta_analysis.io import counts_text
        tables = self._tables()
        value = self._controls.value.currentData()
        bar = next(b for k, _l, b in HEATMAP_VALUES if k == value)
        matrix, left_out = genes_called_matrix(tables, value, self._chosen())
        title = f"Genes called by cell type ({counts_text(tables.counts)})"
        subtitle = ("Not shown: " + "; ".join(left_out) + ".") if left_out else None
        note = ("Called: FDR < 0.05 (vote counting: its vote pass), no log2 fold change "
                "threshold.\nn: the genes compared, those the cell type's meta-analysis "
                "tested" + ("; the denominator of %." if value == 'percent' else "."))
        figsize = self._controls.figsize.get_figsize()
        font_sizes = self._font_sizes()

        def _render(matrix=matrix, bar=bar, title=title, subtitle=subtitle, note=note,
                    percent=value == 'percent', sz=figsize, f=font_sizes):
            from kosmic.visualisation.meta.study_heatmaps import create_de_counts_heatmap
            return create_de_counts_heatmap(matrix, value_label=bar, title=title,
                                            figsize=sz, font_sizes=f, percent=percent,
                                            subtitle=subtitle, note=note)
        return _render

    def _default_export_basename(self) -> str:
        return f"genes_called_by_cell_type_{self._controls.value.currentData()}"
