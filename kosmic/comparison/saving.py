"""Saving the comparison tables in the project (ADR-021 §3).

One run compares every cell type on a counts source and saves it in
``methods_comparison/<counts>/`` (:func:`counts_folder`):

- the tables of every cell type, one row per cell type and method (or
  pair, group or level): ``summary.csv``, ``pairwise.csv``,
  ``method_groups.csv``, ``two_methods.csv`` (per pair of methods, the
  genes both call and the genes each calls alone), ``study_support.csv``,
  and ``skipped.csv``, the cell types and methods left out and why;
- ``comparison.xlsx``, the same tables with traceable percentages;
- ``params.json`` and a ``methods_comparison`` stage in ``provenance.json``
  (replacing the previous one, because a new run overwrites the tables);
- ``cell_types/<cell type>/`` (:func:`cell_type_folder`): the gene-level
  tables of one cell type, ``calls.csv`` and ``genes.csv``, and its
  ``params.json`` (its studies, inputs and merged design).

The workbook starts with an *About* sheet (the gene set, the call rule, the
methods and what was left out). Every percentage in it is a ``ROUND``
formula over the counts it is a share of, so it can be traced in Excel:

- *Summary*: the % of genes compared, over the same row;
- *Method groups* and *Method group range*: per group of methods, the
  number of cell types that have it and the minimum and maximum of each
  measure across them, as ``MINIFS`` / ``MAXIFS`` over *Method groups*;
- *Two methods* and *Two method range*: per pair of methods, the genes
  both call and each calls alone, the % with the same direction as a
  formula over the same row; then per row label, the number of cell types
  and the minimum and maximum across them;
- *Pairwise*: the nesting percentages, over the same row;
- *Nesting*: one row per cell type and one column per ordered pair of
  methods (A in B), each a formula over the *Pairwise* sheet, then ``MIN``
  and ``MAX`` rows, the range across cell types;
- *Vote levels*: the genes compared by vote level, one row per cell type
  (the master sheet of study support);
- one sheet per method and combination of methods: its called genes by
  level, with its share of the genes compared and of each level (over the
  *Vote levels* sheet) and each level's share of its genes (over the same
  row).

Saving removes what an earlier comparison left in the counts folder (the
ADR-017 folders and the ADR-021 folders of one cell type and
``All_Cell_Types``) and the folders of cell types this run did not
compare. Only files a comparison writes are deleted; a folder that still
holds anything else is kept.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from kosmic.comparison.tables import (
    GENE_SET, RULE_TEXT, AllCellTypes, CellTypeTables, levels_of,
)

#: The folder of the gene-level tables of each cell type.
CELL_TYPES_DIR = 'cell_types'
WORKBOOK = 'comparison.xlsx'
PARAMS_FILE = 'params.json'
PROVENANCE_STAGE = 'methods_comparison'
#: Written by ADR-017; removed when ADR-021 tables are saved in its folder.
EARLIER_RESULTS = 'results.csv'
#: Marks a folder saved by ADR-021.
FORMAT = 'ADR-021'

CSV = {'calls': 'calls.csv', 'summary': 'summary.csv',
       'pairwise': 'pairwise.csv', 'study_support': 'study_support.csv',
       'genes': 'genes.csv', 'method_groups': 'method_groups.csv',
       'two_methods': 'two_methods.csv', 'skipped': 'skipped.csv'}
#: Every file a comparison folder may hold, now or under ADR-017 and the
#: first ADR-021 layout; saving deletes only these.
OWN_FILES = frozenset({*CSV.values(), 'overlap.csv', EARLIER_RESULTS, WORKBOOK, PARAMS_FILE,
                       'provenance.json', 'methods.md'})


def counts_folder(project, counts: str) -> Path:
    """``methods_comparison/<counts>``: the comparison of every cell type."""
    from kosmic.paths import comparison_output_dir
    return comparison_output_dir(project, counts)


def cell_type_folder(project, counts: str, folder: str) -> Path:
    """``methods_comparison/<counts>/cell_types/<folder>``: one cell type's
    gene-level tables."""
    return counts_folder(project, counts) / CELL_TYPES_DIR / folder

VOTES_SHEET = 'Vote levels'


def _kosmic_version() -> Optional[str]:
    from importlib.metadata import PackageNotFoundError, version
    try:
        return version('kosmic')
    except PackageNotFoundError:
        return None


def _stamp(path) -> Optional[str]:
    try:
        return datetime.fromtimestamp(Path(path).stat().st_mtime).isoformat(
            timespec='seconds')
    except OSError:
        return None


def _inputs(files) -> list:
    return [{'path': str(f), 'modified': _stamp(f)} for f in dict.fromkeys(map(str, files))]


def cell_type_params(t: CellTypeTables) -> dict:
    """What one cell type's comparison read and how it counted."""
    inp = t.inputs
    return {'format': FORMAT, 'counts': inp.counts, 'cell_type': inp.cell_type,
            'selection': inp.folder, 'studies': inp.study_names,
            'n_studies': inp.n_studies, 'gene_set': GENE_SET,
            'n_genes_compared': len(inp.genes), 'rule': RULE_TEXT,
            'methods': [{'id': s.id, 'label': s.label, 'path': str(s.path), 'note': s.note}
                        for s in inp.sources],
            'missing': inp.missing, 'merged': inp.merged,
            'inputs': _inputs(inp.files),
            'saved': datetime.now().isoformat(timespec='seconds'),
            'kosmic_version': _kosmic_version()}


# -- The workbook ------------------------------------------------------------------------

def _clean(v):
    if v is None:
        return None
    if isinstance(v, (float, np.floating)) and np.isnan(v):
        return None
    if hasattr(v, 'item'):
        return v.item()
    return v


def _write(ws, frame: pd.DataFrame) -> dict:
    """``frame`` (no index) as values; returns {column: letter}."""
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter
    headers = [str(c) for c in frame.columns]
    ws.append(headers)
    for cell in ws[1]:
        cell.font = Font(bold=True)
    for row in frame.itertuples(index=False):
        ws.append([_clean(v) for v in row])
    for i, h in enumerate(headers, start=1):
        width = max([len(h)] + [len(str(v)) for v in frame.iloc[:, i - 1].head(200)
                                if not isinstance(v, float)])
        ws.column_dimensions[get_column_letter(i)].width = min(width, 40) + 2
    return {h: get_column_letter(i) for i, h in enumerate(headers, start=1)}


def _share(num: str, den: str, digits: int = 2) -> str:
    return f'=IF(OR({den}="",{den}=0),"",ROUND({num}/{den}*100,{digits}))'


def _sheet_name(label: str, used: set) -> str:
    name = ''.join('-' if ch in '[]:*?/\\' else ch for ch in label)[:31]
    base, i = name, 2
    while name in used:
        suffix = f' ({i})'
        name, i = base[:31 - len(suffix)] + suffix, i + 1
    used.add(name)
    return name


def _about(ws, lines: list):
    from openpyxl.styles import Font
    for key, value in lines:
        ws.append([key, value])
        ws.cell(ws.max_row, 1).font = Font(bold=True)
    ws.column_dimensions['A'].width = 24
    ws.column_dimensions['B'].width = 100


def _summary_sheet(ws, summary: pd.DataFrame):
    cols = _write(ws, summary)
    for r in range(2, len(summary) + 2):
        ws[f"{cols['% of genes compared']}{r}"] = _share(
            f"{cols['n called']}{r}", f"{cols['genes compared']}{r}")
        if '% same direction' in cols and pd.notna(summary['n same direction'].iloc[r - 2]):
            ws[f"{cols['% same direction']}{r}"] = _share(
                f"{cols['n same direction']}{r}", f"{cols['n called']}{r}")


def _pairwise_sheet(ws, pw: pd.DataFrame) -> dict:
    cols = _write(ws, pw)
    for r in range(2, len(pw) + 2):
        n_both = f"{cols['n_both']}{r}"
        ws[f"{cols['pct_a_in_b']}{r}"] = _share(n_both, f"{cols['n_a']}{r}", 1)
        ws[f"{cols['pct_b_in_a']}{r}"] = _share(n_both, f"{cols['n_b']}{r}", 1)
    return cols


def _nesting_sheet(ws, pw: pd.DataFrame, pw_cols: dict, order: list, labels: dict):
    """One row per cell type, one column per ordered pair (A in B), each a
    formula over the Pairwise sheet; then MIN and MAX rows."""
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter
    pairs = []
    present = set(zip(pw['method_a'], pw['method_b']))
    for a in order:
        for b in order:
            if a != b and ((a, b) in present or (b, a) in present):
                pairs.append((a, b))
    headers = ['cell_type'] + [f"{labels[a]} in {labels[b]} (%)" for a, b in pairs]
    ws.append(headers)
    for cell in ws[1]:
        cell.font = Font(bold=True)
    rows = {(ct, a, b): i for i, (ct, a, b) in
            enumerate(zip(pw['cell_type'], pw['method_a'], pw['method_b']), start=2)}
    cell_types = list(dict.fromkeys(pw['cell_type']))
    for ct in cell_types:
        line = [ct]
        for a, b in pairs:
            if (ct, a, b) in rows:
                r, den = rows[ct, a, b], 'n_a'
            elif (ct, b, a) in rows:
                r, den = rows[ct, b, a], 'n_b'
            else:
                line.append(None)
                continue
            line.append(_share(f"Pairwise!{pw_cols['n_both']}{r}",
                               f"Pairwise!{pw_cols[den]}{r}", 1))
        ws.append(line)
    last = ws.max_row
    for stat in ('MIN', 'MAX'):
        ws.append([stat.lower()] + [f"={stat}({get_column_letter(i)}2:"
                                    f"{get_column_letter(i)}{last})"
                                    for i in range(2, len(headers) + 1)])
        for cell in ws[ws.max_row]:
            cell.font = Font(bold=True)
    ws.column_dimensions['A'].width = max([len(c) for c in cell_types] + [9]) + 2
    for i in range(2, len(headers) + 1):
        ws.column_dimensions[get_column_letter(i)].width = min(len(headers[i - 1]), 30) + 2


def _support_sheets(book, support: pd.DataFrame, used: set):
    """The Vote levels master sheet and one sheet per method or combination."""
    n_levels = [c for c in support.columns if str(c).endswith(' n')]
    levels = [c[:-2] for c in n_levels]
    master = support[support['method'] == 'genes'][['cell_type', 'n called', *n_levels]]
    master = master.rename(columns={'n called': 'genes compared'})
    ws = book.create_sheet(_sheet_name(VOTES_SHEET, used))
    mcols = _write(ws, master.reset_index(drop=True))
    mrow = {ct: i for i, ct in enumerate(master['cell_type'], start=2)}
    ref = f"'{ws.title}'"
    choices = support[support['method'] != 'genes']
    for method in dict.fromkeys(choices['method']):
        part = choices[choices['method'] == method]
        label = part['label'].iloc[0]
        frame = pd.DataFrame({'cell_type': part['cell_type'].to_numpy()})
        frame[f'{label} n'] = part['n called'].to_numpy()
        frame[f'{label} % of genes compared'] = np.nan
        for lv in levels:
            frame[f'{lv} n'] = part[f'{lv} n'].to_numpy()
            frame[f'{lv} % of {label}'] = np.nan
            frame[f'% of {lv}'] = np.nan
        ws = book.create_sheet(_sheet_name(label, used))
        cols = _write(ws, frame)
        for r, ct in enumerate(frame['cell_type'], start=2):
            m = mrow.get(ct)
            own = f"{cols[f'{label} n']}{r}"
            if m is not None:
                ws[f"{cols[f'{label} % of genes compared']}{r}"] = _share(
                    own, f"{ref}!{mcols['genes compared']}{m}")
            for lv in levels:
                n = f"{cols[f'{lv} n']}{r}"
                ws[f"{cols[f'{lv} % of {label}']}{r}"] = _share(n, own)
                if m is not None:
                    ws[f"{cols[f'% of {lv}']}{r}"] = _share(n, f"{ref}!{mcols[f'{lv} n']}{m}")


#: The range sheets' measures: (column of the source sheet, heading, scale, digits).
_GROUP_RANGE = (('same_direction', 'Same direction (%)', 100, 1),
                ('median_abs_reml_effect', 'Median |log2FC| (REML)', 1, 2),
                ('median_i2', 'Median I²', 1, 2),
                ('no_single_study', 'No single study (%)', 100, 1))
_TWO_METHOD_RANGE = (('% same direction', 'Same direction (%)', 1, 1),
                     ('median abs reml log2fc', 'Median |log2FC| (REML)', 1, 2),
                     ('% of genes compared', 'Called (%)', 1, 1))


def _range_sheet(ws, sheet: str, cols: dict, frame: pd.DataFrame, heading: str,
                 measures: tuple, labels: list):
    """One row per ``label`` of the ``sheet`` (rows of every cell type):
    the cell types that have it, and the minimum and maximum across them of
    each measure, as MINIFS / MAXIFS formulas over that sheet."""
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter
    last = len(frame) + 1
    key = f"'{sheet}'!${cols['label']}$2:${cols['label']}${last}"
    headers = [heading, 'Cell types']
    for _c, head, _s, _d in measures:
        headers += [f"{head} min", f"{head} max"]
    ws.append(headers)
    for cell in ws[1]:
        cell.font = Font(bold=True)
    for r, label in enumerate(labels, start=2):
        line = [label, f"=COUNTIF({key},$A{r})"]
        for col, _h, scale, digits in measures:
            rng = f"'{sheet}'!${cols[col]}$2:${cols[col]}${last}"
            # Blank when no cell type has a number (MINIFS would give 0): a
            # share of no genes is a formula giving "", which "<>" would
            # count. Every measure is >= 0. '_xlfn.' marks the functions
            # Excel added in 2019.
            for fn in ('MINIFS', 'MAXIFS'):
                line.append(f'=IF(COUNTIFS({key},$A{r},{rng},">=0")=0,"",'
                            f'ROUND(_xlfn.{fn}({rng},{key},$A{r})*{scale},{digits}))')
        ws.append(line)
    ws.column_dimensions['A'].width = min(max(len(x) for x in labels) + 2, 60)
    for i in range(2, len(headers) + 1):
        ws.column_dimensions[get_column_letter(i)].width = min(len(headers[i - 1]), 28) + 2


def _group_range_sheet(ws, sheet: str, cols: dict, groups: pd.DataFrame):
    """Method group range: per group of methods, most methods first."""
    order = (groups.groupby('label')['n_methods'].first()
             .sort_values(ascending=False, kind='stable'))
    _range_sheet(ws, sheet, cols, groups, 'Called by exactly these methods', _GROUP_RANGE,
                 list(order.index))


def _two_methods_sheet(ws, frame: pd.DataFrame) -> dict:
    """The two-method table, its % with the same direction as a formula
    over the same row."""
    cols = _write(ws, frame)
    for r in range(2, len(frame) + 2):
        ws[f"{cols['% same direction']}{r}"] = _share(
            f"{cols['n same direction']}{r}", f"{cols['n called']}{r}", 1)
    return cols


def _two_method_range_sheet(ws, sheet: str, cols: dict, frame: pd.DataFrame):
    """Two method range: per row label ("REML, not SumRank"), in the
    table's order."""
    _range_sheet(ws, sheet, cols, frame, 'Genes called by', _TWO_METHOD_RANGE,
                 list(dict.fromkeys(frame['label'])))


def _workbook(path: Path, about: list, sheets: list, pairwise: pd.DataFrame,
              support: pd.DataFrame, nesting: Optional[tuple] = None) -> Path:
    from openpyxl import Workbook
    book = Workbook()
    ws = book.active
    ws.title = 'About'
    _about(ws, about)
    used = {'About'}
    for name, frame in sheets:
        if frame is None or frame.empty:
            continue
        ws = book.create_sheet(_sheet_name(name, used))
        # A table of every cell type is followed by its range sheet.
        if name == 'Summary':
            _summary_sheet(ws, frame)
        elif name == 'Method groups' and 'cell_type' in frame:
            _group_range_sheet(book.create_sheet(_sheet_name('Method group range', used)),
                               ws.title, _write(ws, frame), frame)
        elif name == 'Two methods' and 'cell_type' in frame:
            _two_method_range_sheet(book.create_sheet(_sheet_name('Two method range', used)),
                                    ws.title, _two_methods_sheet(ws, frame), frame)
        else:
            _write(ws, frame)
    ws = book.create_sheet(_sheet_name('Pairwise', used))
    pw_cols = _pairwise_sheet(ws, pairwise)
    if nesting is not None:
        _nesting_sheet(book.create_sheet(_sheet_name('Nesting', used)), pairwise, pw_cols,
                       *nesting)
    _support_sheets(book, support, used)
    book.save(path)
    return path


def _about_lines(counts: str, what: str, methods: list, skipped) -> list:
    lines = [('Counts', counts.replace('_', ' ')), ('Cell types', what),
             ('Genes compared', f"Per cell type, {GENE_SET}."),
             ('A call', RULE_TEXT),
             ('Methods', ', '.join(methods)),
             ('Percentages', "Formulas over the counts they are a share of.")]
    for row in skipped:
        lines.append(('Left out', ': '.join(x for x in row if x)))
    lines.append(('Saved', datetime.now().isoformat(timespec='seconds')))
    return lines


# -- Saving --------------------------------------------------------------------------------

def _record(project, folder: Path, params: dict, label: str):
    from kosmic import provenance
    try:
        provenance.record_stage(folder, f"{Path(project).name} ({label})", PROVENANCE_STAGE,
                                params, replace=True)
    except Exception:   # noqa: BLE001 - a methods note must never lose the tables
        pass


def _remove(folder: Path):
    """Delete the comparison files in ``folder``, then ``folder`` if empty."""
    for name in OWN_FILES:
        (folder / name).unlink(missing_ok=True)
    try:
        folder.rmdir()
    except OSError:
        pass


def _clear(root: Path, keep: set):
    """Remove an earlier comparison's folders from ``root``: every folder
    but ``cell_types`` holding a comparison, and the cell type folders not
    in ``keep``."""
    if not root.is_dir():
        return
    for child in root.iterdir():
        if child.is_dir() and child.name != CELL_TYPES_DIR and (
                (child / PARAMS_FILE).is_file() or (child / EARLIER_RESULTS).is_file()):
            _remove(child)
    cell_types = root / CELL_TYPES_DIR
    if cell_types.is_dir():
        for child in cell_types.iterdir():
            if child.is_dir() and child.name not in keep:
                _remove(child)


def _save_cell_type(folder: Path, t: CellTypeTables):
    """One cell type's gene-level tables and ``params.json``."""
    folder.mkdir(parents=True, exist_ok=True)
    t.calls.to_csv(folder / CSV['calls'])
    if t.genes is not None:
        t.genes.to_csv(folder / CSV['genes'])
    else:
        (folder / CSV['genes']).unlink(missing_ok=True)
    (folder / PARAMS_FILE).write_text(
        json.dumps(cell_type_params(t), indent=2, default=str), encoding='utf-8')


def save_all(project, out: AllCellTypes) -> Path:
    """Write the comparison of every cell type on ``out.counts``; returns
    the counts folder."""
    from kosmic.comparison.inputs import method_order
    folder = counts_folder(project, out.counts)
    names = {Path(t.inputs.folder).name: t for t in out.tables}
    _clear(folder, set(names))
    for name, t in names.items():
        _save_cell_type(folder / CELL_TYPES_DIR / name, t)
    summary, pairwise, support = out.summary, out.pairwise, out.study_support
    groups = out.method_groups
    summary.to_csv(folder / CSV['summary'], index=False)
    pairwise.to_csv(folder / CSV['pairwise'], index=False)
    support.to_csv(folder / CSV['study_support'], index=False)
    out.skipped.to_csv(folder / CSV['skipped'], index=False)
    if groups.empty:
        (folder / CSV['method_groups']).unlink(missing_ok=True)
    else:
        groups.to_csv(folder / CSV['method_groups'], index=False)
    two = out.two_methods
    if two.empty:
        (folder / CSV['two_methods']).unlink(missing_ok=True)
    else:
        two.to_csv(folder / CSV['two_methods'], index=False)
    labels = {}
    for t in out.tables:
        labels.update(t.inputs.labels)
    order = method_order(labels)
    files = [f for t in out.tables for f in t.inputs.files]
    params = {'format': FORMAT, 'counts': out.counts, 'cell_types': out.cell_types,
              'folders': {t.cell_type: name for name, t in names.items()},
              'gene_set': f"Per cell type, {GENE_SET}",
              'n_genes_compared': {t.cell_type: len(t.inputs.genes) for t in out.tables},
              'rule': RULE_TEXT,
              'methods': {t.cell_type: t.methods for t in out.tables},
              'method_labels': labels,
              'skipped': out.skipped.to_dict('records'),
              'inputs': _inputs(files),
              'saved': datetime.now().isoformat(timespec='seconds'),
              'kosmic_version': _kosmic_version()}
    (folder / PARAMS_FILE).write_text(json.dumps(params, indent=2, default=str),
                                      encoding='utf-8')
    skipped = [(r['cell_type'], r['method'], r['reason'])
               for r in out.skipped.to_dict('records')]
    _workbook(folder / WORKBOOK,
              _about_lines(out.counts, ', '.join(out.cell_types),
                           [labels[m] for m in order], skipped),
              [('Summary', summary), ('Skipped', out.skipped), ('Method groups', groups),
               ('Two methods', two)],
              pairwise, support, nesting=(order, labels))
    _record(project, folder, params, out.counts)
    return folder


__all__ = ['CELL_TYPES_DIR', 'WORKBOOK', 'PARAMS_FILE', 'CSV', 'FORMAT', 'counts_folder',
           'cell_type_folder', 'save_all', 'cell_type_params', 'levels_of']


# -- Reading the saved tables ---------------------------------------------------------------

@dataclass
class SavedTables:
    """A saved comparison, read back for the page and for Figure Export:
    of every cell type (the counts folder; ``every`` is True) or of one
    cell type (its rows of the counts folder's tables, with its calls and
    genes)."""

    folder: Path
    params: dict
    summary: pd.DataFrame
    pairwise: pd.DataFrame
    study_support: pd.DataFrame
    calls: Optional[pd.DataFrame] = None
    method_groups: Optional[pd.DataFrame] = None
    skipped: Optional[pd.DataFrame] = None
    genes: Optional[pd.DataFrame] = None
    two_methods: Optional[pd.DataFrame] = None

    @property
    def every(self) -> bool:
        return 'cell_types' in self.params

    @property
    def counts(self) -> str:
        return self.params.get('counts') or ''


    @property
    def methods(self) -> list:
        """The methods compared, in the comparison's order."""
        from kosmic.comparison.inputs import method_order
        return method_order(self.summary['method'])

    @property
    def labels(self) -> dict:
        return dict(zip(self.summary['method'], self.summary['label']))

    @property
    def cell_type(self) -> Optional[str]:
        """The cell type compared; None for every cell type."""
        return None if self.every else self.params.get('cell_type')

    @property
    def n_genes(self) -> Optional[int]:
        """The genes compared (one cell type only)."""
        n = self.params.get('n_genes_compared')
        return int(n) if isinstance(n, (int, float)) else None

    @property
    def sets(self) -> dict:
        """``{method: set of genes it calls}`` (one cell type only)."""
        return self.call_sets('any')

    def call_sets(self, direction: str = 'any') -> dict:
        """``{method: set of genes it calls}`` in ``direction`` ('any', 'up'
        or 'down': the genes called with that sign); one cell type only."""
        if direction not in ('any', 'up', 'down'):
            raise ValueError(f"direction must be 'any', 'up' or 'down', not {direction!r}")
        if self.calls is None:
            return {}
        out = {}
        for m in self.methods:
            if f'{m} call' not in self.calls.columns:
                continue
            keep = self.calls[f'{m} call']
            if direction != 'any':
                sign = pd.to_numeric(self.calls.get(f'{m} direction'), errors='coerce')
                keep = keep & ((sign > 0) if direction == 'up' else (sign < 0))
            out[m] = set(self.calls.index[keep])
        return out


#: The heatmap's column order (ADR-021 §5): merged pseudobulk, then the
#: pooling methods roughly from most genes called to fewest.
HEATMAP_POOLING = ('stouffer', 'reml', 'sumrank', 'vote_count')
#: The heatmap's values: (key, control label, colour bar label).
HEATMAP_VALUES = (('percent', "% of genes compared", "Genes called (% of genes compared)"),
                  ('n', "Genes called (n)", "Genes called (n)"))


def genes_called_matrix(tables: 'SavedTables', value: str = 'percent', methods=None):
    """The Genes called by cell type heatmap's numbers, read from the saved
    summary of every cell type.

    Returns ``(matrix, left_out)``: cell types (rows, labelled "Fibroblast
    (n = 8,081)") x method labels, ``% of genes compared`` or ``n called``
    (NaN where a method has no saved result for the cell type); and one
    ``"<cell type>[ (<method>)]: <reason>"`` per cell type or method left
    out (``skipped.csv``). ``methods`` limits the columns, and what is
    named as left out, to those methods; None draws every method."""
    from kosmic.comparison.inputs import method_order
    column = {'percent': '% of genes compared', 'n': 'n called'}[value]
    summary = tables.summary
    methods = [m for m in method_order(summary['method'], pooling=HEATMAP_POOLING)
               if methods is None or m in set(methods)]
    labels = dict(zip(summary['method'], summary['label']))
    cell_types = list(dict.fromkeys(summary['cell_type']))
    n = summary.groupby('cell_type', sort=False)['genes compared'].first()
    matrix = (summary.pivot(index='cell_type', columns='method', values=column)
              .reindex(index=cell_types, columns=methods).astype(float))
    matrix.index = [f"{c} (n = {int(n[c]):,})" for c in cell_types]
    matrix.columns = [labels[m] for m in methods]
    left_out, named = [], set()
    skipped = tables.skipped if tables.skipped is not None else pd.DataFrame()
    for row in skipped.itertuples(index=False):
        method = row.method if isinstance(row.method, str) and row.method else None
        if method is not None and method not in matrix.columns:
            continue   # a method not drawn
        named.add((row.cell_type, method))
        reason = str(row.reason).split('. ')[0].rstrip('.')
        reason = reason[:1].lower() + reason[1:]
        left_out.append(f"{row.cell_type}{f' ({method})' if method else ''}: {reason}")
    # A method saved for some cell types only, without a recorded reason.
    for m in methods:
        absent = [c for c, v in zip(cell_types, matrix[labels[m]]) if pd.isna(v)
                  and (c, labels[m]) not in named]
        if absent:
            where = (', '.join(absent) if len(absent) <= 2
                     else f"{len(absent)} of {len(cell_types)} cell types")
            left_out.append(f"{labels[m]}: no saved result for {where}")
    return matrix, left_out


def two_method_rows(tables: 'SavedTables', a: str, b: str) -> Optional[pd.DataFrame]:
    """One cell type's saved rows of the two-method table for ``a`` and
    ``b``, in that order: both, ``a`` only, ``b`` only (the table holds each
    pair once, so a pair asked the other way round is read swapped). None
    when the comparison has no such rows (saved before the table existed)."""
    two = tables.two_methods
    if two is None or two.empty:
        return None
    rows = two[(two['method_a'] == a) & (two['method_b'] == b)]
    if rows.empty:
        rows = two[(two['method_a'] == b) & (two['method_b'] == a)]
        if rows.empty:
            return None
        rows = rows.assign(group=rows['group'].map(
            {'both': 'both', 'a_only': 'b_only', 'b_only': 'a_only'}))
    order = {'both': 0, 'a_only': 1, 'b_only': 2}
    return rows.sort_values('group', key=lambda g: g.map(order)).reset_index(drop=True)


def _read(path: Path, **kw) -> Optional[pd.DataFrame]:
    try:
        return pd.read_csv(path, **kw)
    except (OSError, ValueError):
        return None


def _params(folder: Path) -> Optional[dict]:
    """``folder``'s ``params.json`` when this layout saved it, else None."""
    try:
        params = json.loads((folder / PARAMS_FILE).read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return None
    return params if params.get('format') == FORMAT else None


def _rows(frame: Optional[pd.DataFrame], cell_type: Optional[str]):
    """``frame``'s rows of ``cell_type`` without the column; all of it for None."""
    if frame is None or cell_type is None or 'cell_type' not in frame:
        return frame
    return frame[frame['cell_type'] == cell_type].drop(columns='cell_type'
                                                        ).reset_index(drop=True)


def _flags(frame: Optional[pd.DataFrame], columns) -> Optional[pd.DataFrame]:
    if frame is not None:
        frame.index = frame.index.astype(str)
        for col in columns:
            frame[col] = frame[col].astype(str).str.lower().isin(['true', '1'])
    return frame


def load_tables(folder) -> Optional[SavedTables]:
    """The comparison saved in ``folder``: a counts folder (every cell
    type) or a cell type's folder under ``cell_types``. None when nothing
    is saved there in this layout (an earlier comparison is run again)."""
    folder = Path(folder)
    params = _params(folder)
    if params is None:
        return None
    one = 'cell_types' not in params
    root = folder.parent.parent if one else folder
    if one and _params(root) is None:
        return None
    cell_type = params.get('cell_type') if one else None
    summary = _rows(_read(root / CSV['summary']), cell_type)
    pairwise = _rows(_read(root / CSV['pairwise']), cell_type)
    support = _rows(_read(root / CSV['study_support']), cell_type)
    if summary is None or pairwise is None or support is None:
        return None
    groups = _rows(_read(root / CSV['method_groups']), cell_type)
    if groups is not None and one and groups.empty:
        groups = None
    calls = genes = None
    if one:
        calls = _read(folder / CSV['calls'], index_col=0)
        calls = _flags(calls, [c for c in calls.columns if str(c).endswith(' call')]
                       if calls is not None else [])
        genes = _read(folder / CSV['genes'], index_col=0)
        genes = _flags(genes, ['same_direction'] if genes is not None
                       and 'same_direction' in genes else [])
    skipped = None if one else _read(root / CSV['skipped'])
    two = _rows(_read(root / CSV['two_methods']), cell_type)
    return SavedTables(folder, params, summary, pairwise, support, calls, groups, skipped,
                       genes, two)


@dataclass
class StudySupport:
    """One cell type's saved study-support rows (``study_support.csv``):
    each method's and combination's called genes by vote level, which
    Study Agreement's **Significant by** draws (ADR-021 §5)."""

    params: dict
    table: pd.DataFrame

    @property
    def n_studies(self) -> Optional[int]:
        n = self.params.get('n_studies')
        return int(n) if isinstance(n, (int, float)) else None

    def choices(self) -> list:
        """``[(choice id, label)]`` for **Significant by**: every method and
        combination but vote counting, whose calls are whole levels."""
        from kosmic.comparison.tables import ALL_GENES
        rows = self.table[self.table['method'] != ALL_GENES]
        return [(m, label) for m, label in zip(rows['method'], rows['label'])
                if not any(part.startswith('ma_vote') for part in str(m).split('+'))]

    def levels(self, choice: str) -> Optional[pd.Series]:
        """The genes ``choice`` calls, by vote level ('0/k' ... 'conflict'),
        or None when the comparison has no such choice."""
        row = self.table[self.table['method'] == choice]
        if row.empty:
            return None
        cols = [c for c in self.table.columns if str(c).endswith(' n')]
        out = row.iloc[0][cols].astype(int)
        out.index = [c[:-len(' n')] for c in cols]
        return out


def load_study_support(project, selection: str) -> Optional[StudySupport]:
    """The saved study support of a meta-analysis selection ('<counts>/<cell
    type folder>'), or None when no comparison is saved for it. Reads the
    cell type's ``params.json`` and its rows of ``study_support.csv``."""
    from kosmic.meta_analysis.io import split_selection
    if not project or not selection:
        return None
    counts, name = split_selection(selection)
    if not counts or not name:
        return None
    root = counts_folder(project, counts)
    params = _params(root / CELL_TYPES_DIR / name)
    if params is None or _params(root) is None:
        return None
    table = _rows(_read(root / CSV['study_support']), params.get('cell_type'))
    return StudySupport(params, table) if table is not None and not table.empty else None


def earlier_comparison(folder) -> bool:
    """Whether the counts folder ``folder`` holds only a comparison saved
    in an earlier layout (ADR-017, or one folder per cell type)."""
    folder = Path(folder)
    if _params(folder) is not None or not folder.is_dir():
        return False
    return any(child.is_dir() and child.name != CELL_TYPES_DIR and (
        (child / PARAMS_FILE).is_file() or (child / EARLIER_RESULTS).is_file())
        for child in folder.iterdir())


def saved_tables(project, counts: Optional[str] = None) -> list:
    """``[(counts, cell type folder)]`` of the cell types the project's
    saved comparisons hold, by counts then name."""
    from kosmic.paths import comparison_output_dir
    root = comparison_output_dir(project)
    if not root.is_dir():
        return []
    out = []
    for params in root.glob(f'*/{CELL_TYPES_DIR}/*/{PARAMS_FILE}'):
        folder = params.parent
        name = folder.parent.parent.name
        if counts is not None and name != counts:
            continue
        if _params(folder) is None or _params(folder.parent.parent) is None:
            continue
        out.append((name, folder.name))
    return sorted(out, key=lambda x: (x[0], x[1].lower()))
