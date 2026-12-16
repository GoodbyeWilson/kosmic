"""The comparison tables of one cell type or of every cell type (ADR-021 §3).

Every table is made from what :func:`kosmic.comparison.inputs.read_cell_type`
read, over one gene set per cell type: the genes the cell type's
meta-analysis tested (:data:`GENE_SET`). Nothing is fitted, pooled or
corrected; the tables only count the saved calls.

For one cell type (:func:`cell_type_tables`):

- ``calls``: per gene, its vote level, its study calls up and down, and
  each method's call, direction and adjusted p-value;
- ``summary``: per method, the genes compared, tested, called (n and % of
  the genes compared), up and down, and the genes called whose log2 fold
  change has the same sign in every study (n and % of the genes called)
  and their median |REML log2 fold change|;
- ``pairwise``: per pair of methods, the genes each and both call, the
  nesting percentages, the Jaccard index, direction concordance and rank
  correlation (:func:`kosmic.comparison.agreement.pairwise`);
- ``study_support``: per method, and per combination of pooling methods of
  one calibration (the Study Agreement **Significant by** choices), its
  called genes by vote level, n and % of its called genes; the first row,
  ``genes``, counts every gene compared by level;
- ``genes`` and ``method_groups``: per gene, what the studies and REML say
  about it, and the genes each group of methods calls (ADR-017 §8);
- ``two_methods``: per pair of methods, the genes both call, the genes only
  the first calls and the genes only the second calls, with the summary's
  measures (:func:`two_method_table`).

For every cell type (:func:`all_cell_type_tables`), the summary, pairwise,
study-support and method-group tables stacked with a ``cell_type``
column, and ``skipped``: the cell types and methods left out, and why.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations
from typing import Callable, Optional

import numpy as np
import pandas as pd

from kosmic import DEFAULT_FDR
from kosmic.comparison.agreement import gene_characteristics, method_groups, pairwise
from kosmic.comparison.inputs import (
    MERGED_ID, CellTypeInputs, SkippedCellType, method_key, method_label, read_cell_type,
    selection_folders,
)

#: The gene set every table of a cell type counts (ADR-021 §2).
GENE_SET = "the genes the cell type's meta-analysis tested"
#: The call rule (ADR-021 §2).
RULE_TEXT = (f"FDR < {DEFAULT_FDR:g} (vote counting: its vote pass); "
             "each method's FDR as the method saved it; no log2 fold change threshold")

#: The id of the first study-support row: every gene compared.
ALL_GENES = 'genes'
#: Joins the methods of a combination in an id ('ma_reml+ma_stouffer').
AND = '+'


@dataclass
class CellTypeTables:
    """The tables of one cell type."""

    inputs: CellTypeInputs
    calls: pd.DataFrame
    summary: pd.DataFrame
    pairwise: pd.DataFrame
    study_support: pd.DataFrame
    genes: Optional[pd.DataFrame] = None
    method_groups: Optional[pd.DataFrame] = None
    two_methods: Optional[pd.DataFrame] = None

    @property
    def cell_type(self) -> str:
        return self.inputs.cell_type

    @property
    def methods(self) -> list:
        return self.inputs.methods


def _rule_frame(inp: CellTypeInputs) -> pd.DataFrame:
    """The calls in the shape :mod:`kosmic.comparison.agreement` reads:
    every gene in the gene set, ``significant`` the call."""
    out = inp.calls.copy()
    out['in_universe'] = True
    out['significant'] = out['call'].astype(bool)
    return out


def calls_table(inp: CellTypeInputs) -> pd.DataFrame:
    """Per gene: level, study calls, then each method's call, direction
    and adjusted p-value (``<method> call``, ``... direction``, ``... padj``)."""
    out = inp.votes.copy()
    for mid in inp.methods:
        rows = inp.calls[inp.calls['method'] == mid].set_index('gene').reindex(out.index)
        out[f'{mid} call'] = rows['call'].astype(bool)
        out[f'{mid} direction'] = rows['direction'].astype(int)
        out[f'{mid} padj'] = rows['padj']
    return out


def _median(values: Optional[pd.Series], genes) -> float:
    """The median of ``values`` over ``genes``, NaN when there is none."""
    if values is None:
        return np.nan
    v = values.reindex(list(genes)).dropna()
    return float(v.median()) if len(v) else np.nan


#: The rows of each pair in :func:`two_method_table`.
TWO_METHOD_GROUPS = ('both', 'a_only', 'b_only')


def split_two_methods(calls: pd.DataFrame, genes: Optional[pd.DataFrame], labels: dict,
                      a: str, b: str) -> pd.DataFrame:
    """The genes two methods call, split three ways (``group``): called by
    both, by ``a`` but not ``b``, and by ``b`` but not ``a``, from a calls
    table (:func:`calls_table`) and the per-gene ``genes`` table.

    Columns: ``method_a``, ``method_b``, ``group``, ``label`` ("REML,
    not SumRank"), ``n called``, ``% of genes compared``, ``n up`` and
    ``n down`` (by the calling method's direction; for both, genes both
    change the same way, so a gene the two call in opposite directions is
    in neither), ``n same direction`` and ``% same direction`` (of the
    row's genes, those with the same sign in every study) and ``median abs
    reml log2fc``; the last three empty without ``genes``."""
    n = len(calls)
    call = {m: calls[f'{m} call'].astype(bool) for m in (a, b)}
    sign = {m: pd.to_numeric(calls[f'{m} direction'], errors='coerce') for m in (a, b)}
    same = (genes['same_direction'].reindex(calls.index).fillna(False).astype(bool)
            if genes is not None and 'same_direction' in genes else None)
    effect = (pd.to_numeric(genes['reml_effect'], errors='coerce').abs().reindex(calls.index)
              if genes is not None and 'reml_effect' in genes else None)
    la, lb = labels.get(a, a), labels.get(b, b)
    groups = ((f"{la} and {lb}", call[a] & call[b], (sign[a] + sign[b]) / 2),
              (f"{la}, not {lb}", call[a] & ~call[b], sign[a]),
              (f"{lb}, not {la}", call[b] & ~call[a], sign[b]))
    rows = []
    for group, (label, mask, direction) in zip(TWO_METHOD_GROUPS, groups):
        k = int(mask.sum())
        n_same = int(same[mask].sum()) if same is not None else np.nan
        rows.append({'method_a': a, 'method_b': b, 'group': group, 'label': label,
                     'n called': k, '% of genes compared': 100 * k / n if n else np.nan,
                     'n up': int((direction[mask] > 0).sum()),
                     'n down': int((direction[mask] < 0).sum()),
                     'n same direction': n_same,
                     '% same direction': 100 * n_same / k if k and n_same == n_same else np.nan,
                     'median abs reml log2fc': (float(effect[mask].median())
                                                if effect is not None and effect[mask].notna().any()
                                                else np.nan)})
    return pd.DataFrame(rows)


def two_method_table(calls: pd.DataFrame, genes: Optional[pd.DataFrame], labels: dict,
                     methods) -> pd.DataFrame:
    """:func:`split_two_methods` for every pair of ``methods``, in the order
    of the pairwise table (the earlier method is ``a``)."""
    frames = [split_two_methods(calls, genes, labels, a, b)
              for a, b in combinations(methods, 2)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def summary_table(inp: CellTypeInputs, genes: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Per method: the genes compared, tested and called, up and down, and
    of the genes called, those whose log2 fold change has the same sign in
    every study (``same_direction`` of :func:`gene_characteristics`
    ``genes``; empty without it), and the median |REML log2 fold change| of
    the genes called (empty without a REML effect)."""
    n = len(inp.genes)
    same = (genes['same_direction'].fillna(False).astype(bool)
            if genes is not None and 'same_direction' in genes else None)
    effect = (pd.to_numeric(genes['reml_effect'], errors='coerce').abs()
              if genes is not None and 'reml_effect' in genes else None)
    rows = []
    for mid in inp.methods:
        t = inp.calls[inp.calls['method'] == mid]
        called = t[t['call']]
        n_same = (int(same.reindex(called['gene']).fillna(False).sum())
                  if same is not None else np.nan)
        rows.append({'method': mid, 'label': inp.labels[mid], 'genes compared': n,
                     'n tested': int(t['tested'].sum()), 'n called': len(called),
                     '% of genes compared': 100 * len(called) / n if n else np.nan,
                     'n up': int((called['direction'] > 0).sum()),
                     'n down': int((called['direction'] < 0).sum()),
                     'n same direction': n_same,
                     '% same direction': (100 * n_same / len(called)
                                          if len(called) and n_same == n_same else np.nan),
                     'median abs reml log2fc': _median(effect, called['gene'])})
    return pd.DataFrame(rows)


def _sets(inp: CellTypeInputs) -> dict:
    return {m: set(inp.calls.loc[(inp.calls['method'] == m) & inp.calls['call'], 'gene'])
            for m in inp.methods}


def pairwise_table(inp: CellTypeInputs) -> pd.DataFrame:
    """:func:`kosmic.comparison.agreement.pairwise` over the gene set, with
    the methods' labels."""
    out = pairwise(_rule_frame(inp))
    out.insert(2, 'label_a', out['method_a'].map(inp.labels))
    out.insert(3, 'label_b', out['method_b'].map(inp.labels))
    return out


def support_choices(methods) -> list:
    """The Study Agreement **Significant by** choices among ``methods``:
    each method, then every combination of two or more pooling methods with
    an FDR (not vote counting) and the same calibration. Each choice is a
    tuple of method ids."""
    from kosmic.meta_analysis.saved import split_method_key
    out = [(m,) for m in methods]
    groups: dict = {}
    for m in methods:
        key = method_key(m)
        if key is None or split_method_key(key)[0] == 'vote_count':
            continue
        groups.setdefault(split_method_key(key)[1], []).append(m)
    for group in groups.values():
        for size in range(2, len(group) + 1):
            out.extend(combinations(group, size))
    return out


def choice_label(choice) -> str:
    """'REML + Stouffer'; a calibrated combination named once:
    'REML + Stouffer (calibrated)'."""
    if len(choice) == 1:
        return method_label(choice[0])
    from kosmic.meta_analysis.saved import calibration_text, split_method_key
    calib = split_method_key(method_key(choice[0]))[1]
    label = ' + '.join(method_label(m.partition(':')[0]) for m in choice)
    return label if calib == 'analytical' else f"{label} ({calibration_text(calib)})"


def levels_of(n_studies: int) -> list:
    """'0/k' ... 'k/k', then 'conflict'."""
    from kosmic.meta_analysis.pooling.vote_count import CONFLICT
    return [f'{v}/{n_studies}' for v in range(n_studies + 1)] + [CONFLICT]


def study_support_table(inp: CellTypeInputs) -> pd.DataFrame:
    """Per method and combination (:func:`support_choices`): its called
    genes by vote level, '<level> n' and '<level> %' (of its called genes).
    The first row, ``genes``, is every gene compared by level ('%' of the
    genes compared)."""
    levels = levels_of(inp.n_studies)
    level = inp.votes['level']
    sets = _sets(inp)

    def row(mid, label, genes):
        at = level[level.index.isin(genes)]
        counts = at.value_counts().reindex(levels, fill_value=0)
        n = int(counts.sum())
        out = {'method': mid, 'label': label, 'n called': n}
        for lv in levels:
            out[f'{lv} n'] = int(counts[lv])
        for lv in levels:
            out[f'{lv} %'] = 100 * counts[lv] / n if n else np.nan
        return out

    rows = [row(ALL_GENES, 'Genes compared', set(inp.genes))]
    rows[0]['n called'] = len(inp.genes)
    for choice in support_choices(inp.methods):
        genes = set.intersection(*(sets[m] for m in choice))
        rows.append(row(AND.join(choice), choice_label(choice), genes))
    return pd.DataFrame(rows)


def cell_type_tables(inp: CellTypeInputs,
                     progress: Optional[Callable[[str], None]] = None) -> CellTypeTables:
    """Every table of one cell type from its inputs."""
    say = progress or (lambda _m: None)
    genes = groups = None
    if inp.study_tables:
        if inp.reml_table is None:
            say(f"{inp.cell_type}: REML's effect and I² are left "
                "out of the per-gene summaries: no single-method REML run is saved.")
        genes = gene_characteristics(inp.study_tables, inp.reml_table, DEFAULT_FDR)
        genes = genes.reindex(pd.Index(inp.genes, name='gene'))
        groups = method_groups(_rule_frame(inp), genes)
    else:
        say(f"{inp.cell_type}: per-gene study summaries left out: no study DE table could "
            "be read.")
    calls = calls_table(inp)
    return CellTypeTables(inp, calls, summary_table(inp, genes),
                          pairwise_table(inp), study_support_table(inp), genes, groups,
                          two_method_table(calls, genes, inp.labels, inp.methods))


@dataclass
class AllCellTypes:
    """The tables of every cell type on one counts source."""

    counts: str
    tables: list                                   # [CellTypeTables]
    skipped: pd.DataFrame = field(default_factory=pd.DataFrame)

    def _stack(self, name: str) -> pd.DataFrame:
        frames = [getattr(t, name).assign(cell_type=t.cell_type) for t in self.tables]
        if not frames:
            return pd.DataFrame()
        out = pd.concat(frames, ignore_index=True)
        return out[['cell_type'] + [c for c in out.columns if c != 'cell_type']]

    @property
    def summary(self) -> pd.DataFrame:
        return self._stack('summary')

    @property
    def pairwise(self) -> pd.DataFrame:
        return self._stack('pairwise')

    @property
    def study_support(self) -> pd.DataFrame:
        return self._stack('study_support')

    @property
    def two_methods(self) -> pd.DataFrame:
        return self._stack('two_methods')

    @property
    def method_groups(self) -> pd.DataFrame:
        """Every cell type's method groups, with ``label``: the methods by
        name ('Merged pseudobulk + Stouffer'). Cell types without study DE
        tables have none."""
        frames = []
        for t in self.tables:
            if t.method_groups is None or t.method_groups.empty:
                continue
            labels = t.inputs.labels
            g = t.method_groups.assign(cell_type=t.cell_type)
            g.insert(1, 'label', [' + '.join(labels.get(m, m) for m in str(ms).split(' + '))
                                  for ms in g['methods']])
            frames.append(g)
        if not frames:
            return pd.DataFrame()
        out = pd.concat(frames, ignore_index=True)
        return out[['cell_type'] + [c for c in out.columns if c != 'cell_type']]

    @property
    def cell_types(self) -> list:
        return [t.cell_type for t in self.tables]


SKIPPED_COLUMNS = ['cell_type', 'method', 'reason']


def cell_type_folders(project, counts: str) -> list:
    """The cell type folders of a counts source: those with a saved
    meta-analysis run, and those with per-study DESeq2 runs in at least two
    studies (listed as skipped when they have no meta-analysis run)."""
    from kosmic.comparison.run import available_selections
    from kosmic.meta_analysis.io import split_selection
    folders = set(selection_folders(project, counts))
    folders |= {split_selection(s.path)[1] for s in available_selections(project)
                if s.counts == counts}
    return sorted(folders, key=str.lower)


def all_cell_type_tables(project, counts: str, folders=None,
                         progress: Optional[Callable[[str], None]] = None) -> AllCellTypes:
    """The tables of every cell type on ``counts`` (or of ``folders``).
    Each study's obs is read once for the design checks."""
    say = progress or (lambda _m: None)
    runs = selection_folders(project, counts)
    folders = cell_type_folders(project, counts) if folders is None else list(folders)
    cache: dict = {}
    tables, skipped = [], []
    for folder in folders:
        name = folder.replace('_', ' ')
        say(f"Reading {name}")
        try:
            inp = read_cell_type(project, counts, folder, run=runs.get(folder),
                                 obs_cache=cache)
        except SkippedCellType as exc:
            skipped.append({'cell_type': name, 'method': '', 'reason': str(exc)})
            say(f"{name} left out: {exc}")
            continue
        for miss in inp.missing:
            skipped.append({'cell_type': name, **miss})
            say(f"{name}: {miss['method']} left out: {miss['reason']}")
        tables.append(cell_type_tables(inp, say))
    return AllCellTypes(counts, tables, pd.DataFrame(skipped, columns=SKIPPED_COLUMNS))


__all__ = ['GENE_SET', 'RULE_TEXT', 'MERGED_ID', 'CellTypeTables', 'AllCellTypes',
           'cell_type_tables', 'all_cell_type_tables', 'cell_type_folders',
           'support_choices', 'choice_label', 'levels_of', 'split_two_methods',
           'two_method_table', 'TWO_METHOD_GROUPS']
