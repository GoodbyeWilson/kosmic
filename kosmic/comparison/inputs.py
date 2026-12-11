"""What a comparison of one cell type reads (ADR-021 §1, §2).

:func:`read_cell_type` collects, for one counts source and cell type, every
result the comparison tables are made from. Each is read as it was saved;
nothing is fitted, pooled or corrected (ADR-017 §9):

- **The meta-analysis methods.** Every pooling method saved for the cell
  type, in any run of its selection folder that pooled the same studies as
  the newest run (:func:`kosmic.meta_analysis.saved.runs_of_cell_type`). A
  method run with calibrated p-values is a separate method ("REML
  (calibrated)"). Each method is read from its single-method run when
  there is one, else from the first run that saved its FDR. Vote counting
  is read from its ``vote_pass``.
- **Merged pseudobulk.** The atlas's (``_master``) saved DESeq2 run for the
  counts and cell type, only when its FDR was corrected over the genes the
  meta-analysis tested (``fdr_scope`` 'meta_genes'); otherwise it is
  missing, with where to make it. Its design is compared with the
  per-study designs (:mod:`kosmic.comparison.design`), and the differences
  are recorded rather than asked about (ADR-021 §4). Merged pseudobulk is
  never counted as a study.
- **The genes.** The genes the newest run tested (its pooled table). A gene
  a method has no result for is not called by it.
- **The vote levels.** Each gene's study calls up and down, as the run
  saved them ('n_up', 'n_down': study FDR < 0.05 with a non-zero log2 fold
  change), and its level, '0/k' ... 'k/k' or 'conflict'
  (:func:`kosmic.meta_analysis.pooling.vote_count.vote_level`).

A call is FDR < 0.05 (``DEFAULT_FDR``) for a method with an FDR, and
``vote_pass`` for vote counting; there is no log2 fold change gate.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import pandas as pd

from kosmic import DEFAULT_FDR
from kosmic.comparison.standard import METHOD_LABELS, to_standard

#: Merged pseudobulk's method id.
MERGED_ID = 'pb_merged'

#: The pooling methods in the order the Meta-Analysis page lists them; any
#: other key follows, by name.
POOLING_ORDER = ('reml', 'stouffer', 'sumrank', 'vote_count')

#: Pooling key -> the comparison's method id, as ADR-017 named them.
_IDS = {'reml': 'ma_reml', 'sumrank': 'ma_sumrank', 'stouffer': 'ma_stouffer',
        'vote_count': 'ma_vote'}


class SkippedCellType(Exception):
    """A cell type that cannot be compared; the message says why."""


def method_id(key: str) -> str:
    """The comparison's id of a pooling method key: 'reml' -> 'ma_reml',
    'reml:cc' -> 'ma_reml:cc', 'vote_count' -> 'ma_vote'."""
    from kosmic.meta_analysis.saved import split_method_key
    method, calib = split_method_key(key)
    base = _IDS.get(method, f'ma_{method}')
    return base if calib == 'analytical' else f'{base}:{calib}'


def method_key(mid: str) -> Optional[str]:
    """The pooling key of a method id ('ma_reml:cc' -> 'reml:cc'), None for
    merged pseudobulk."""
    if mid == MERGED_ID:
        return None
    base, _, calib = mid.partition(':')
    key = {v: k for k, v in _IDS.items()}.get(base, base[len('ma_'):])
    return f'{key}:{calib}' if calib else key


def method_label(mid: str) -> str:
    """'ma_reml' -> 'REML'; 'ma_reml:cc' -> 'REML (calibrated)';
    'ma_sumrank_top50' -> 'SumRank (best 50% of studies)'."""
    if mid == MERGED_ID:
        return METHOD_LABELS[MERGED_ID]
    from kosmic.meta_analysis.pooling_dispatch import sumrank_proportion
    from kosmic.meta_analysis.saved import calibration_text, split_method_key
    method, calib = split_method_key(method_key(mid))
    prop = sumrank_proportion(method)
    if prop is not None and prop < 1.0:
        label = f"SumRank (best {int(round(prop * 100))}% of studies)"
    else:
        label = METHOD_LABELS.get(_IDS.get(method, ''), method)
    return label if calib == 'analytical' else f"{label} ({calibration_text(calib)})"


def method_order(ids, pooling=POOLING_ORDER) -> list:
    """``ids`` in the comparison's one order: merged pseudobulk, then the
    analytical pooling methods in the Meta-Analysis page's order (or
    ``pooling``), then each calibration's."""
    from kosmic.meta_analysis.saved import split_method_key

    def rank(mid):
        if mid == MERGED_ID:
            return (0, '', 0, '')
        method, calib = split_method_key(method_key(mid))
        base = 'sumrank' if method.startswith('sumrank') else method
        pos = pooling.index(base) if base in pooling else len(pooling)
        return (1 + (calib != 'analytical'), calib, pos, method)
    return sorted(dict.fromkeys(ids), key=rank)


@dataclass
class MethodSource:
    """Where one method's result was read from."""

    id: str
    label: str
    path: Path
    note: str = ''


@dataclass
class CellTypeInputs:
    """Everything one cell type's comparison tables are made from.

    ``calls`` is one row per gene of ``genes`` and method: ``gene, method,
    effect, direction, pvalue, padj, tested, call, rank`` (the standard
    columns of :mod:`kosmic.comparison.standard`, ``call`` the comparison's
    call). ``votes`` is indexed by gene: 'n_up', 'n_down' and 'level'.
    ``missing`` lists ``{'method', 'reason'}`` for each method left out.
    """

    counts: str
    cell_type: str                 # 'Mast Cell'
    folder: str                    # the selection folder, 'decontX_counts/Mast_Cell'
    study_names: list
    genes: list
    votes: pd.DataFrame
    calls: pd.DataFrame
    sources: list                  # [MethodSource], in method order
    missing: list = field(default_factory=list)
    merged: dict = field(default_factory=dict)
    files: list = field(default_factory=list)
    #: Raw tables kept for the per-gene summaries: REML's pooled table and
    #: the studies' DE tables ([(name, DataFrame)]).
    reml_table: Optional[pd.DataFrame] = None
    study_tables: list = field(default_factory=list)

    @property
    def n_studies(self) -> int:
        return len(self.study_names)

    @property
    def methods(self) -> list:
        return [s.id for s in self.sources]

    @property
    def labels(self) -> dict:
        return {s.id: s.label for s in self.sources}


def selection_folders(project, counts: str) -> dict:
    """``{cell type folder: newest MetaRun}`` of the counts source's
    per-cell-type meta-analysis selections (whole-study and mixed
    selections left out)."""
    from kosmic.meta_analysis.io import ALL_CELLS, MIXED, split_selection
    from kosmic.meta_analysis.saved import list_meta_runs
    out = {}
    for run in list_meta_runs(project):           # newest first within a selection
        c, folder = split_selection(run.selection)
        if c != counts or folder in (MIXED, ALL_CELLS) or run.gene_path is None:
            continue
        out.setdefault(folder, run)
    return out


def _run_methods(table_columns) -> list:
    """The pooling keys a saved table holds a result of: each 'fdr_<key>'
    column, and vote counting where it has 'vote_pass'."""
    keys = [c[len('fdr_'):] for c in table_columns if str(c).startswith('fdr_')]
    if 'vote_pass' in table_columns and 'vote_count' not in keys:
        keys.append('vote_count')
    return keys


def _method_table(run, key: str, table: pd.DataFrame, single: bool) -> pd.DataFrame:
    """One method's columns of a saved pooled table, in the shape its
    standard adapter reads: its own table for a single-method run; from a
    run of several methods, its 'pvals_<key>' and 'fdr_<key>' as the
    p-value and FDR."""
    method = key.partition(':')[0]
    if single:
        out = table.copy()
    else:
        keep = [c for c in ('names', 'logfoldchanges', 'z_stat', 'n_tested', 'n_studies',
                            'vote_pass') if c in table.columns]
        out = table[keep].copy()
        if f'pvals_{method}' in table.columns:
            out['pvals_pooled'] = table[f'pvals_{method}']
        if method.startswith('sumrank') and 'rank_sum' in table.columns:
            out['rank_sum'] = table['rank_sum']
    if f'fdr_{method}' in table.columns:
        out['fdr'] = table[f'fdr_{method}']
    return out


def _adapter(method: str) -> str:
    """The standard adapter for a pooling key."""
    if method.startswith('sumrank'):
        return 'ma_sumrank'
    return _IDS.get(method, 'ma_reml')


def _standard(mid: str, adapter: str, table: pd.DataFrame, genes: list) -> pd.DataFrame:
    """The standard rows of one method over ``genes``, with ``call``: a
    gene the method has no result for is untested and not called."""
    rows = to_standard(adapter, table, DEFAULT_FDR)
    rows['method'] = mid
    rows = rows.set_index('gene').reindex(pd.Index(genes, name='gene'))
    rows['method'] = mid
    rows['tested'] = rows['tested'].eq(True)
    rows['called'] = rows['called'].eq(True)
    rows['direction'] = rows['direction'].fillna(0).astype(int)
    rows['call'] = rows['called'] & rows['tested']
    return rows.reset_index().drop(columns=['called'])


def _study_accessions(project, paths: dict) -> dict:
    """``{study folder: DE table path}`` from ``{dataset name: path}``."""
    out = {}
    for path in paths.values():
        try:
            out[Path(path).resolve().relative_to(Path(project).resolve()).parts[0]] = path
        except ValueError:
            continue
    return out


def _merged(project, counts: str, cell_type: str, design) -> tuple:
    """(path or None, record, note): the atlas's saved run on the
    meta-analysis genes, else None and why, with where to make it."""
    from kosmic.comparison.merged import fdr_scope_note, where_to_fit
    from kosmic.de.saved import list_gene_de_runs, read_run_record
    from kosmic.paths import master_study_dir

    folder = master_study_dir(project)
    want = cell_type.replace('_', ' ').lower()
    found = []
    if folder.is_dir():
        found = [r for r in list_gene_de_runs(folder, counts=counts)
                 if r.method == 'deseq2' and r.counts in (None, counts)
                 and (r.cell_type or '').replace('_', ' ').lower() == want]
    for run in found:
        record = read_run_record(run.path) or {}
        if 'meta_genes' in (record.get('fdr_scope') or ''):
            return run.path, record, ''
    if found:
        record = read_run_record(found[0].path) or {}
        return None, record, fdr_scope_note(record)
    return None, {}, ("No saved merged pseudobulk run on the atlas for this counts "
                      "source and cell type. " + where_to_fit(design))


def read_cell_type(project, counts: str, folder: str, *, run=None,
                   obs_cache: Optional[dict] = None) -> CellTypeInputs:
    """Read every saved result one cell type's comparison is made from.

    Parameters
    ----------
    project : path
    counts : str
        The counts folder ('decontX_counts').
    folder : str
        The cell type's selection folder ('Mast_Cell').
    run : MetaRun, optional
        The cell type's newest saved run (:func:`selection_folders`).
    obs_cache : dict, optional
        Shared between cell types, so each study's obs is read once
        (:func:`kosmic.comparison.design.load_design`).

    Raises
    ------
    SkippedCellType
        Without a saved meta-analysis run, or with fewer than two methods.
    """
    from kosmic.comparison.design import differences, load_design
    from kosmic.meta_analysis.pooling.vote_count import vote_level
    from kosmic.meta_analysis.saved import (
        calibration, method_key as join_key, read_parameters, run_study_paths,
        runs_of_cell_type, study_tables,
    )

    project = Path(project)
    cell_type = folder.replace('_', ' ')
    if run is None:
        run = selection_folders(project, counts).get(folder)
    if run is None:
        raise SkippedCellType("No saved meta-analysis run for this cell type. Run it in "
                              "Meta-analysis > Gene Meta-Analysis.")
    names = [str(n) for n in read_parameters(run.gene_path).get('study_names') or []]
    base = pd.read_csv(run.gene_path)
    base['names'] = base['names'].astype(str)
    base = base.drop_duplicates('names')
    genes = list(base['names'])
    files = [run.gene_path]

    # Every pooling method saved for the cell type, single-method runs first.
    candidates: dict = {}
    for r in runs_of_cell_type(run):
        table = base if r is run else pd.read_csv(r.gene_path)
        keys = _run_methods(table.columns)
        for key in keys:
            full = join_key(key, calibration(r))
            candidates.setdefault(full, []).append((r, table, len(keys) == 1))
    sources, tables, reml_table = [], [], None
    for full in candidates:
        options = candidates[full]
        r, table, single = next((o for o in options if o[2]), options[0])
        mid = method_id(full)
        method = full.partition(':')[0]
        frame = _method_table(r, full, table, single)
        frame['names'] = frame['names'].astype(str)
        tables.append(_standard(mid, _adapter(method), frame, genes))
        note = f"Read from {r.gene_path.name}."
        if not single:
            note += " Its direction is the sign of that run's pooled log2 fold change."
        sources.append(MethodSource(mid, method_label(mid), r.gene_path, note))
        if r.gene_path not in files:
            files.append(r.gene_path)
        if full == 'reml':
            reml_table = table if single else None

    # Merged pseudobulk, under the meta-analysis genes rule.
    paths, _missing_tables = run_study_paths(run)
    design = load_design(project, _study_accessions(project, paths), obs_cache=obs_cache)
    merged_path, record, reason = _merged(project, counts, cell_type, design)
    missing, merged = [], {'design_formula': design.formula,
                           'design_warnings': list(design.warnings)}
    if merged_path is None:
        missing.append({'method': method_label(MERGED_ID), 'reason': reason})
    else:
        from kosmic.comparison.merged import SavedMerged
        from kosmic.de.saved import run_counts
        saved = SavedMerged(merged_path, record, run_counts(merged_path),
                            tuple(differences(record, design, run_counts(merged_path))))
        table = saved.read()
        table['names'] = table['names'].astype(str)
        tables.insert(0, _standard(MERGED_ID, MERGED_ID, table, genes))
        sources.insert(0, MethodSource(MERGED_ID, method_label(MERGED_ID), merged_path,
                                       "Read from the atlas's saved run, its FDR corrected "
                                       "over the meta-analysis genes."))
        merged.update({'path': str(merged_path), 'fdr_scope': record.get('fdr_scope'),
                       'saved_design': record.get('design'),
                       'design_differences': list(saved.differences)})
        files.append(merged_path)

    order = method_order([s.id for s in sources])
    sources.sort(key=lambda s: order.index(s.id))
    if len(sources) < 2:
        found = ', '.join(s.label for s in sources) or 'none'
        raise SkippedCellType(f"Fewer than two methods have saved results (found: {found}).")
    calls = pd.concat(tables, ignore_index=True)
    calls['method'] = pd.Categorical(calls['method'], categories=order, ordered=True)
    calls = calls.sort_values(['method'], kind='mergesort').reset_index(drop=True)
    calls['method'] = calls['method'].astype(str)

    up = pd.to_numeric(base['n_up'], errors='coerce').fillna(0).astype(int).to_numpy()
    down = pd.to_numeric(base['n_down'], errors='coerce').fillna(0).astype(int).to_numpy()
    votes = pd.DataFrame({'n_up': up, 'n_down': down,
                          'level': vote_level(up, down, len(names)).to_numpy()},
                         index=pd.Index(genes, name='gene'))

    studies, absent = study_tables(project, names, de_method='deseq2', counts=counts)
    files.extend(p for p in paths.values() if p not in files)
    if absent:
        merged['study_tables_missing'] = list(absent)
    return CellTypeInputs(counts=counts, cell_type=cell_type,
                          folder=f"{counts}/{folder}", study_names=names, genes=genes,
                          votes=votes, calls=calls, sources=sources, missing=missing,
                          merged=merged, files=[Path(f) for f in files],
                          reml_table=reml_table, study_tables=studies)
