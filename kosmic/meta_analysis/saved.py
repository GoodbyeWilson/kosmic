"""A project's saved meta-analysis runs, read back for Figure Export (ADR-014).

Every pooling run is saved in its selection's folder,
``meta_analysis/<counts>/<selection>/`` (ADR-015; ``meta_analysis/<selection>/``
before it):

- a gene-level run as ``consensus_{methods}_{calibration}.csv`` with a
  ``.json`` sidecar whose parameters name the DE method and the studies
  pooled (``study_names``, each a study's DE accession such as
  ``Chaffin_Endothelial_Cell``);
- the Enrichment step's runs on the pooled gene list: one
  ``<run>_gsea_{library}.csv`` per pooling run and library (``<run>`` the
  gene-level run's stem; ``gsea_library_results_{library}.csv`` before),
  with its running-enrichment curves beside it (:mod:`kosmic.de.saved`).

:func:`list_meta_runs` lists them and :func:`figure_inputs` builds, from
one run, the mapping the Meta-Analysis workspace's ``figure_inputs()``
gives Figure Export, so the Meta figures draw a saved run the same way
as one held in memory. Each study's DE table is loaded as the workspace
loads it (:func:`kosmic.meta_analysis.io.load_study_de`). The mapping
reads each part when it is first asked for, and :meth:`MetaFigureInputs.available`
says whether a part exists without reading a table.
"""
from __future__ import annotations

import json
import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional, Sequence

import pandas as pd

from kosmic import DEFAULT_FDR
from kosmic.paths import meta_output_dir

_GENE_RUN = re.compile(r'^consensus_(.+)_(analytical|ccexact|ccvec|cc)\.csv$')


def _own_gsea(run_stem: str, name: str) -> bool:
    """Whether *name* is a library GSEA of the run saved as *run_stem*
    ('consensus_reml_analytical_gsea_<library>.csv', Enrichment step)."""
    return name.startswith(f'{run_stem}_gsea_') and name.endswith('.csv')
_CALIBRATION_TEXT = {'analytical': 'analytical', 'cc': 'calibrated',
                     'ccexact': 'calibrated, exact permutation',
                     'ccvec': 'calibrated, vectorised permutation'}


@dataclass(frozen=True)
class MetaRun:
    """One saved meta-analysis run: a selection's gene-level run."""

    project: Path
    selection: str
    gene_path: Optional[Path]

    @property
    def folder(self) -> Path:
        return meta_output_dir(self.project, self.selection)

    @property
    def label(self) -> str:
        """'Endothelial Cell, decontX counts: reml + vote count (analytical)'."""
        return f"{self.cell_type_label}: {self.analysis_label}"

    @property
    def cell_type_label(self) -> str:
        """The selection the run pooled: 'Endothelial Cell, decontX counts'."""
        from kosmic.meta_analysis.io import selection_label
        return selection_label(self.selection)

    @property
    def analysis_label(self) -> str:
        """The run's methods and calibration: 'reml + vote count (analytical)'."""
        m = _GENE_RUN.match(self.gene_path.name)
        methods = m.group(1).replace('vote_count', 'vote count').replace('_', ' + ')
        return f"{methods} ({_CALIBRATION_TEXT[m.group(2)]})"


def _newest(paths) -> Optional[Path]:
    paths = list(paths)
    return max(paths, key=lambda p: p.stat().st_mtime) if paths else None


def list_meta_runs(project_folder) -> list[MetaRun]:
    """The project's saved meta-analysis runs, by selection and then newest
    first.

    Selections are the folders ``meta_analysis/<counts>/<selection>/``
    (ADR-015)."""
    root = meta_output_dir(project_folder)
    if not root.is_dir():
        return []
    folders = []
    for child in sorted(p for p in root.iterdir() if p.is_dir()):
        folders.extend((sub, f"{child.name}/{sub.name}")
                       for sub in sorted(p for p in child.iterdir() if p.is_dir()))
    runs = []
    for folder, selection in folders:
        files = [p for p in folder.iterdir() if p.is_file()]
        genes = sorted((p for p in files if _GENE_RUN.match(p.name)),
                       key=lambda p: p.stat().st_mtime, reverse=True)
        runs.extend(MetaRun(Path(project_folder), selection, gene) for gene in genes)
    return runs


def read_parameters(csv_path) -> dict:
    """The parameters in a run's ``.json`` sidecar ({} without one)."""
    try:
        data = json.loads(Path(csv_path).with_suffix('.json').read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return data.get('parameters') or {}


_ANY_COUNTS = object()


def study_tables(project_folder, names, *,
                 de_method: Optional[str] = None,
                 counts=_ANY_COUNTS) -> tuple[list, list]:
    """The DE tables of the studies a run pooled.

    Parameters
    ----------
    project_folder : path
    names : list of str
        The run's ``study_names``.
    de_method : str, optional
        The gene-level run's DE method; a study without a table of that
        method uses another, as the Meta-Analysis workspace does.
    counts : str or None, optional
        The counts folder the run's study results were made on, None for
        results whose counts are not known (ADR-015). Left out, a study's
        table on any counts is used, as for a run saved before KOSMIC
        recorded them.

    Returns
    -------
    (tables, missing)
        ``tables`` is ``[(name, DataFrame)]`` in the run's order;
        ``missing`` the names with no readable table in the project (an
        external CSV imported for the run, or a study since removed).
    """
    loaders, missing = _study_loaders(project_folder, names, de_method, counts)
    tables = []
    for name in names:
        if name in missing:
            continue
        try:
            tables.append((name, loaders[name]()))
        except (OSError, ValueError):
            missing.append(name)
    return tables, missing


def _study_paths(project_folder, names, de_method, counts=_ANY_COUNTS) -> dict:
    """{name: its DE table's path} for the names with one in the project,
    from the project's file listing only; gene tables on 'counts' only,
    unless it is left out."""
    from kosmic.meta_analysis.io import discover_de_results, select_de_entries
    discovered = discover_de_results(Path(project_folder))
    if counts is not _ANY_COUNTS:
        discovered = [e for e in discovered if e['file_type'] != 'de_results'
                      or e.get('counts') == counts]
    chosen, _missing, _skipped = select_de_entries(
        discovered, [de_method or 'deseq2'], allowed=names)
    return {entry['accession']: Path(entry['path']) for entry in chosen}


def _study_loaders(project_folder, names, de_method, counts=_ANY_COUNTS):
    """({name: function loading its table}, names without a table)."""
    from kosmic.meta_analysis.io import load_study_de
    paths = _study_paths(project_folder, names, de_method, counts)
    found = {name: (lambda p=path: load_study_de(p)) for name, path in paths.items()}
    return found, [n for n in names if n not in found]


def _run_counts(run: MetaRun, params: dict):
    """The counts folder of the study tables a run pooled (ADR-015); a run
    saved before they were recorded takes any."""
    counts = params['counts'] if 'counts' in params else _ANY_COUNTS
    if counts is None:
        # Runs saved before a fix to the Gene Meta-Analysis step's reload
        # recorded None although the run's folder names its counts.
        from kosmic.meta_analysis.io import UNSPECIFIED_COUNTS, split_selection
        folder_counts = split_selection(run.selection)[0]
        if folder_counts and folder_counts != UNSPECIFIED_COUNTS:
            counts = folder_counts
    return counts


def run_study_paths(run: MetaRun) -> tuple[dict, list]:
    """({study name: its DE table's path}, names without one) for a run.

    The meta-analysis pools DESeq2 tables only (the workspace's rescan). A
    run's 'de_method' is the permutation engine ('analytical' unless
    calibrated by permutation), not the studies' DE method, so it is not
    read here.
    """
    params = read_parameters(run.gene_path) if run.gene_path is not None else {}
    names = [str(n) for n in params.get('study_names') or []]
    if not names:
        return {}, []
    paths = _study_paths(run.project, names, 'deseq2', _run_counts(run, params))
    return paths, [n for n in names if n not in paths]


def nuclei_analysed(run: MetaRun) -> Optional[int]:
    """The cells (nuclei) the run's study results were made from: the sum,
    over its studies, of the cells in each DE table's pseudobulk donors.
    None when a study's donors file is missing."""
    paths, missing = run_study_paths(run)
    if missing or not paths:
        return None
    total = 0
    for path in paths.values():
        cells = de_table_cells(path)
        if cells is None:
            return None
        total += cells
    return total


def de_table_cells(path) -> Optional[int]:
    """The cells (nuclei) one DE table was made from: the sum of 'n_cells'
    in its pseudobulk donors file. None when that file is missing."""
    from kosmic.paths import pseudobulk_donors_path
    path = Path(path)
    stem = path.name.rsplit('_DE_', 1)[0]
    donors = pseudobulk_donors_path(path.with_name(f'{stem}_pseudobulk.csv'))
    try:
        return int(pd.read_csv(donors, usecols=['n_cells'])['n_cells'].sum())
    except (OSError, ValueError, KeyError):
        return None


def runs_by_cell_type(run: MetaRun, same_analysis: bool = True) -> list[MetaRun]:
    """The project's saved runs like 'run', one per cell type, on the same
    counts, the mixed selection left out. Ordered by the nuclei each
    analysed, most first (runs without that number last, by name).

    Parameters
    ----------
    run : MetaRun
    same_analysis : bool
        True: the same file (methods and calibration) in each selection; a
        cell type without that run is not included. False, for counts that
        do not depend on one run's pooling methods (direction agreement, and
        study agreement, which takes every saved method of a cell type,
        :func:`every_method_results`): that run where the cell type has it,
        otherwise the cell type's newest run that pooled the same number of
        studies.
    """
    from kosmic.meta_analysis.io import MIXED, split_selection
    if run.gene_path is None:
        return []
    counts = split_selection(run.selection)[0]
    candidates = [r for r in list_meta_runs(run.project)
                  if r.gene_path is not None
                  and split_selection(r.selection)[0] == counts
                  and split_selection(r.selection)[1] != MIXED]
    runs = [r for r in candidates if r.gene_path.name == run.gene_path.name]
    if not same_analysis:
        def n_studies(r):
            return len(read_parameters(r.gene_path).get('study_names') or [])
        n = n_studies(run)
        found = {r.selection for r in runs}
        for r in candidates:                 # newest first within a selection
            if r.selection not in found and n_studies(r) == n:
                runs.append(r)
                found.add(r.selection)
    nuclei = {r: nuclei_analysed(r) for r in runs}
    return sorted(runs, key=lambda r: (nuclei[r] is None, -(nuclei[r] or 0), r.selection))


def calibration(run: MetaRun) -> str:
    """The run's calibration as its file names it: 'analytical', 'cc', ..."""
    return _GENE_RUN.match(run.gene_path.name).group(2)


def method_key(method: str, calibration_: str) -> str:
    """A method's key in :func:`every_method_results`: the method alone for
    analytical p-values ('reml'), else with its calibration ('reml:cc'),
    because a calibrated run of a method gives other FDRs."""
    return method if calibration_ == 'analytical' else f'{method}:{calibration_}'


def split_method_key(key: str) -> tuple[str, str]:
    """'reml:cc' -> ('reml', 'cc'); 'reml' -> ('reml', 'analytical')."""
    method, _, calib = key.partition(':')
    return method, calib or 'analytical'


def calibration_text(calibration_: str) -> str:
    """'cc' -> 'calibrated'."""
    return _CALIBRATION_TEXT.get(calibration_, calibration_)


def runs_of_cell_type(run: MetaRun) -> list[MetaRun]:
    """The saved runs of the run's selection that pooled the same studies,
    the run first, then newest first."""
    names = read_parameters(run.gene_path).get('study_names') or []
    others = [r for r in list_meta_runs(run.project)
              if r.selection == run.selection and r.gene_path is not None
              and r.gene_path != run.gene_path
              and (read_parameters(r.gene_path).get('study_names') or []) == names]
    return [run] + others


def every_method_results(run: MetaRun) -> pd.DataFrame:
    """The run's pooled table with the FDR of every pooling method saved for
    its cell type, for the Study Agreement 'Significant by' list.

    Every saved run of the cell type that pooled the same studies tested the
    same genes, so their methods can be counted over one table: the run's
    genes and study calls ('n_up', 'n_down'), with one 'fdr_<key>' column
    per method (:func:`method_key`), taken from the first run that has it
    (the run itself, then the newest). Vote counting is a rule rather than an
    FDR and is not included. The run's own 'fdr_<method>' columns are
    replaced by these.
    """
    base = pd.read_csv(run.gene_path)
    out = base[[c for c in base.columns if not str(c).startswith('fdr_')]].copy()
    names = out['names']
    for r in runs_of_cell_type(run):
        table = base if r is run else pd.read_csv(r.gene_path)
        indexed = table.drop_duplicates('names', keep='last').set_index('names')
        for column in table.columns:
            if not str(column).startswith('fdr_') or column == 'fdr_vote_count':
                continue
            key = 'fdr_' + method_key(column[len('fdr_'):], calibration(r))
            if key not in out.columns:
                out[key] = indexed[column].reindex(names).to_numpy()
    return out


#: The 'significant_by' key of merged pseudobulk: the atlas's (``_master``)
#: own DE run, not a pooling method of the meta-analysis run.
MERGED = 'merged'


def saved_merged_path(project, selection: str) -> Optional[Path]:
    """The atlas's (``_master``) saved DESeq2 run on a selection's counts and
    cell type, when its FDR was corrected over the genes the meta-analysis
    tested (``fdr_scope`` 'meta_genes'); None otherwise.

    Only such a run is offered beside the pooling methods, so that its FDR
    and theirs are corrected over the same genes. The run is read as saved:
    nothing is fitted (:mod:`kosmic.comparison.merged`).

    Parameters
    ----------
    project : path
    selection : str
        A meta-analysis selection, '<counts>/<cell type>' (ADR-015).
    """
    from kosmic.de.saved import list_gene_de_runs, read_run_record
    from kosmic.meta_analysis.io import UNSPECIFIED_COUNTS, split_selection
    from kosmic.paths import master_study_dir

    folder = master_study_dir(project)
    counts, cell_type = split_selection(selection)
    if not folder.is_dir() or not cell_type:
        return None
    counts = None if counts == UNSPECIFIED_COUNTS else counts
    want = cell_type.replace('_', ' ').lower()
    for run in list_gene_de_runs(folder, counts=counts):
        if run.method != 'deseq2' or (run.cell_type or '').replace('_', ' ').lower() != want:
            continue
        scope = (read_run_record(run.path) or {}).get('fdr_scope') or ''
        if 'meta_genes' in scope:
            return run.path
    return None


def merged_significant(project, selection: str, names, fdr: float = DEFAULT_FDR):
    """The genes merged pseudobulk calls significant, in the shape of
    :func:`~kosmic.meta_analysis.pooling.vote_count.significant_by`.

    Parameters
    ----------
    project : path
    selection : str
        The meta-analysis run's selection.
    names : sequence of str
        The run's genes ('names' of its pooled table).
    fdr : float

    Returns
    -------
    array of bool aligned with 'names' (True where the merged run's
    'pvals_adj' is below 'fdr'; a gene absent from the merged table is not
    called), or None when there is no merged run on the meta-analysis
    genes (:func:`saved_merged_path`).
    """
    path = saved_merged_path(project, selection)
    if path is None:
        return None
    table = pd.read_csv(path, usecols=['names', 'pvals_adj'])
    called = pd.to_numeric(table['pvals_adj'], errors='coerce') < fdr
    hits = set(table.loc[called, 'names'].astype(str))
    return pd.Index(names).astype(str).isin(hits)


def _called_by(run: MetaRun, results: pd.DataFrame, choice: tuple):
    """The genes a 'significant_by' choice calls: pooling methods of the
    run, or merged pseudobulk (``(MERGED,)``). None when the run or the
    project lacks it."""
    from kosmic.meta_analysis.pooling.vote_count import significant_by
    if choice == (MERGED,):
        return merged_significant(run.project, run.selection, results['names'])
    return significant_by(results, choice)


#: The two Study Agreement views.
VOTES, DIRECTION = 'votes', 'direction'

#: The suffix of :func:`agreement_by_cell_type`'s columns that count, per
#: level, the genes a pooling method calls significant.
BY_METHOD = ' by method'

#: The direction view's column of genes significant in one study only that
#: another study has no fold change for (not counted in the levels).
NOT_IN_EVERY_STUDY = 'not in every study'


def agreement_by_cell_type(runs: list[MetaRun], view: str, n_studies: int,
                           significant_by: Sequence[str] = ()) -> pd.DataFrame:
    """The Study Agreement counts of several saved runs, one row per cell type.

    Parameters
    ----------
    runs : list of MetaRun
        From :func:`runs_by_cell_type`, in the order to show.
    view : 'votes' or 'direction'
        'votes': the run's genes by vote level, '0/k' ... 'k/k' then
        'conflict'
        (:func:`~kosmic.meta_analysis.pooling.vote_count.vote_levels`);
        'significant' is the genes significant in at least one study (every
        level but '0/k'), so 'genes' is the sum of the levels.
        'direction': the genes significant in one study only
        ('significant'), by how many of the other studies change them in the
        same direction, '0/m' ... 'm/m'
        (:func:`~kosmic.meta_analysis.direction.direction_agreement`). The
        genes are the run's: those the meta-analysis tested. 'not in every
        study' is the genes significant in one study only that another study
        has no fold change for, which are not in the levels.
    n_studies : int
        Only runs that pooled this many studies are counted, so that every
        row has the same levels; ``attrs['left_out']`` names the others.
    significant_by : sequence of str
        Pooling methods, such as ('reml', 'stouffer'), for the 'votes' view
        (keys of :func:`every_method_results`: a method saved in any run of
        the cell type that pooled the same studies): the genes every one of
        them calls significant (pooled FDR below the default threshold;
        :func:`~kosmic.meta_analysis.pooling.vote_count.significant_by`) are
        counted per level, in a column '<level> by method' after each level
        and in 'by method' for all levels. A cell type without one of the
        methods saved is left out. ``(MERGED,)`` counts the genes merged
        pseudobulk calls significant instead (:func:`merged_significant`);
        a cell type without a merged run on the meta-analysis genes is left
        out.

    Returns
    -------
    DataFrame
        Indexed by cell type, with 'genes' (the run's genes), 'significant'
        and one column per level, and with 'significant_by' the method's
        columns described above.
    """
    choice = tuple(significant_by)
    return agreement_by_method_choices(runs, view, n_studies, [choice])[choice]


def agreement_by_method_choices(runs: list[MetaRun], view: str, n_studies: int,
                                choices: Sequence[Sequence[str]]) -> dict:
    """:func:`agreement_by_cell_type` for several 'significant_by' choices,
    reading each run once.

    Parameters
    ----------
    runs, view, n_studies
        As for :func:`agreement_by_cell_type`.
    choices : sequence of sequences of str
        Each a 'significant_by' value; an empty one counts no method.

    Returns
    -------
    dict
        The table of each choice, keyed by the choice as a tuple.
    """
    from kosmic.meta_analysis.direction import direction_agreement
    from kosmic.meta_analysis.io import split_selection
    from kosmic.meta_analysis.pooling.vote_count import vote_levels
    choices = [tuple(c) for c in choices]
    rows = {c: [] for c in choices}
    left_out = {c: [] for c in choices}
    for run in runs:
        cell_type = split_selection(run.selection)[1].replace('_', ' ')
        inputs = MetaFigureInputs(run)
        names = read_parameters(run.gene_path).get('study_names') or []
        results = inputs['gene_results']
        if len(names) != n_studies or results is None:
            for c in choices:
                left_out[c].append(cell_type)
            continue
        if view != DIRECTION:
            results = every_method_results(run)
        if view == DIRECTION:
            tables, missing = inputs._studies()
            if missing:
                for c in choices:
                    left_out[c].append(cell_type)
                continue
            levels = direction_agreement(results, [t for _, t in tables])
            counts = levels['total']
            row = {'cell_type': cell_type, 'genes': len(results),
                   'significant': int(counts.sum()),
                   NOT_IN_EVERY_STUDY: int(levels.attrs.get('not_in_every_study', 0)),
                   **counts.to_dict()}
            for c in choices:
                rows[c].append(row)
            continue
        for c in choices:
            by = _called_by(run, results, c) if c else None
            if c and by is None:
                left_out[c].append(cell_type)
                continue
            levels = vote_levels(results, n_studies, significant=by)
            counts = levels['total']
            row = {'cell_type': cell_type, 'genes': len(results),
                   'significant': int(counts.sum() - counts[f'0/{n_studies}'])}
            if by is not None:
                row['by method'] = int(levels['significant'].sum())
            for lv in counts.index:
                row[lv] = int(counts[lv])
                if by is not None:
                    row[f'{lv}{BY_METHOD}'] = int(levels.loc[lv, 'significant'])
            rows[c].append(row)
    out = {}
    for c in choices:
        table = (pd.DataFrame(rows[c]).set_index('cell_type') if rows[c]
                 else pd.DataFrame())
        table.attrs['left_out'] = left_out[c]
        out[c] = table
    return out


def agreement_counts_and_percent(table: pd.DataFrame, view: str,
                                 method_label: str = 'method') -> pd.DataFrame:
    """:func:`agreement_by_cell_type` with each level as a count and a
    percentage, for export.

    Each level becomes a count, '<level> n', and the percentage the bar
    chart draws. In the 'votes' view that is '<level> % of genes', of all
    the run's genes; every level but '0/k' also has '<level> % of
    significant', of the genes significant in at least one study, and
    'significant % of genes' is added. In the 'direction' view it is
    '<level> % of significant', of the genes significant in one study only,
    and 'not in every study' (genes significant in one study only that are
    not counted, because another study has no fold change for them) is
    kept after 'significant'.

    When the table counts a method's significant genes, each level also has
    '<level> <method> n', '<level> <method> % of <method>' (the share of the
    method's significant genes in the level, as the bar chart draws them
    with a method chosen) and '<level> <method> % of level' (the share of the
    level's genes the method calls significant); '<method> n' and
    '<method> % of genes' give them for all levels.

    Parameters
    ----------
    table : DataFrame
        From :func:`agreement_by_cell_type`.
    view : 'votes' or 'direction'
    method_label : str
        The method's name in the column names, such as 'REML'.

    Returns
    -------
    DataFrame
        Indexed by cell type: 'genes', 'significant', then the percentages
        and levels described above, rounded to two decimals.
    """
    if table.empty:
        return table.copy()
    genes = table['genes'].astype(float)
    significant = table['significant'].astype(float)

    def _percent(counts, of):
        return (counts / of.where(of > 0) * 100).round(2)

    out = pd.DataFrame(index=table.index)
    out['genes'] = table['genes']
    out['significant'] = table['significant']
    if view == VOTES:
        out['significant % of genes'] = _percent(significant, genes)
    if NOT_IN_EVERY_STUDY in table.columns:
        out[NOT_IN_EVERY_STUDY] = table[NOT_IN_EVERY_STUDY]
    if 'by method' in table.columns:
        out[f'{method_label} n'] = table['by method']
        out[f'{method_label} % of genes'] = _percent(table['by method'], genes)
    levels = [c for c in table.columns
              if c not in ('genes', 'significant', 'by method', NOT_IN_EVERY_STUDY)
              and not str(c).endswith(BY_METHOD)]
    for level in levels:
        out[f'{level} n'] = table[level]
        if view == VOTES:
            out[f'{level} % of genes'] = _percent(table[level], genes)
        if view != VOTES or not str(level).startswith('0/'):
            out[f'{level} % of significant'] = _percent(table[level], significant)
        by = f'{level}{BY_METHOD}'
        if by in table.columns:
            out[f'{level} {method_label} n'] = table[by]
            out[f'{level} {method_label} % of {method_label}'] = _percent(
                table[by], table['by method'].astype(float))
            out[f'{level} {method_label} % of level'] = _percent(
                table[by], table[level].astype(float))
    return out


def method_counts_and_percent(table: pd.DataFrame, method_label: str) -> pd.DataFrame:
    """The genes a meta-analysis method calls significant, from an
    :func:`agreement_by_cell_type` table counted with 'significant_by': only
    the method's numbers, for a sheet of their own beside the vote levels.

    Parameters
    ----------
    table : DataFrame
        From :func:`agreement_by_cell_type` in the 'votes' view, with its
        'by method' columns.
    method_label : str
        The method's name in the first two columns, such as 'REML'.

    Returns
    -------
    DataFrame
        Indexed by cell type: '<method> n' (the genes the method calls
        significant) and '<method> % of genes' (of the run's genes), then
        for each level '<level> n', the level's genes the method calls
        significant, and '% of <level>', their share of the level's genes.
        Percentages are rounded to two decimals.
    """
    if table.empty or 'by method' not in table.columns:
        return pd.DataFrame(index=table.index)

    def _percent(counts, of):
        of = of.astype(float)
        return (counts / of.where(of > 0) * 100).round(2)

    out = pd.DataFrame(index=table.index)
    out[f'{method_label} n'] = table['by method']
    out[f'{method_label} % of genes'] = _percent(table['by method'], table['genes'])
    for by in [c for c in table.columns if str(c).endswith(BY_METHOD)]:
        level = by[:-len(BY_METHOD)]
        out[f'{level} n'] = table[by]
        out[f'% of {level}'] = _percent(table[by], table[level])
    return out


#: The Study Agreement workbook's first sheet, which the others divide by.
VOTES_SHEET = 'Vote levels'


def write_agreement_workbook(path, votes: pd.DataFrame, methods: dict) -> Path:
    """The Study Agreement tables for all cell types as an Excel workbook.

    The first sheet, 'Vote levels', holds 'votes' as values: the genes in
    each level, which the other sheets are calculated from. Each method
    then has a sheet of :func:`method_counts_and_percent`, whose counts are
    values and whose percentages are formulas dividing them by the same
    cell type's count on the Vote levels sheet, so every percentage can be
    traced to the numbers it comes from. A formula's result is computed
    when the workbook is opened in a spreadsheet program.

    Parameters
    ----------
    path : path
    votes : DataFrame
        :func:`agreement_counts_and_percent` of the 'votes' view, without a
        method.
    methods : dict
        Sheet name ('REML', 'REML + Stouffer') -> that method's
        :func:`agreement_by_cell_type` table, counted with 'significant_by'.

    Returns
    -------
    Path
    """
    from openpyxl import Workbook
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter

    def _write(ws, frame):
        bold = Font(bold=True)
        headers = [frame.index.name or 'cell_type'] + [str(c) for c in frame.columns]
        ws.append(headers)
        for cell in ws[1]:
            cell.font = bold
        for name, row in frame.iterrows():
            ws.append([name] + [None if pd.isna(v) else v.item() if hasattr(v, 'item') else v
                                for v in row])
        # Wide enough for the header; the first column for the cell types too.
        widths = [max([len(headers[0])] + [len(str(n)) for n in frame.index])]
        widths += [len(h) for h in headers[1:]]
        for i, width in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(i)].width = width + 2
        return {h: get_column_letter(i) for i, h in enumerate(headers, start=1)}

    book = Workbook()
    ws = book.active
    ws.title = VOTES_SHEET
    vote_columns = _write(ws, votes)
    vote_rows = {name: i for i, name in enumerate(votes.index, start=2)}
    master = f"'{VOTES_SHEET}'"
    for sheet_name, table in methods.items():
        frame = method_counts_and_percent(table, sheet_name)
        ws = book.create_sheet(sheet_name[:31])        # Excel's limit on a sheet name
        columns = _write(ws, frame)
        # Each percentage: this sheet's count over the Vote levels count it is a share of.
        shares = {f'{sheet_name} % of genes': (f'{sheet_name} n', 'genes')}
        shares.update({c: (f'{c[len("% of "):]} n', f'{c[len("% of "):]} n')
                       for c in frame.columns if str(c).startswith('% of ')})
        for r, name in enumerate(frame.index, start=2):
            v = vote_rows.get(name)
            for share, (count, of) in shares.items():
                if v is None or share not in columns or of not in vote_columns:
                    continue
                den = f"{master}!{vote_columns[of]}{v}"
                ws[f'{columns[share]}{r}'] = (
                    f'=IF({den}=0,"",ROUND({columns[count]}{r}/{den}*100,2))')
    path = Path(path)
    book.save(path)
    return path


class MetaFigureInputs(Mapping):
    """The Meta-Analysis workspace's ``figure_inputs()`` keys for a saved
    run. Each value is read the first time it is asked for."""

    def __init__(self, run: MetaRun):
        self.run = run
        self._values: dict = {
            'selection': run.selection, 'project_folder': str(run.project)}
        self._loaders: dict[str, Callable] = {
            'gene_results': lambda: self._csv(run.gene_path),
            'gene_studies': lambda: self._studies()[0],
            'missing_gene_studies': lambda: self._run_studies()[1],
            'gsea_library_results': lambda: self._csv(self._gsea_path()),
            'gsea_library_details': lambda: self._gsea_details()[0],
            'gsea_library_name': lambda: self._gsea_details()[1],
            'enrichment_ranking': lambda: self['gene_results'],
        }
        self._study_cache: dict = {}
        self._loader_cache: dict = {}

    # -- Mapping ------------------------------------------------------------------

    def __getitem__(self, key):
        if key not in self._values:
            if key not in self._loaders:
                raise KeyError(key)
            self._values[key] = self._loaders[key]()
        return self._values[key]

    def __iter__(self):
        return iter([*self._values.keys() - self._loaders.keys(), *self._loaders])

    def __len__(self):
        return len(self._values.keys() | self._loaders.keys())

    # -- Cheap availability ----------------------------------------------------

    def available(self, key: str) -> bool:
        """Whether 'key' has a value, from which files exist."""
        run = self.run
        if key in ('gene_results', 'gene_studies', 'enrichment_ranking'):
            return run.gene_path is not None and run.gene_path.is_file()
        if key == 'gsea_library_results':
            return self._gsea_path() is not None
        if key == 'gsea_library_details':
            from kosmic.de.saved import gsea_details_path
            path = self._gsea_path()
            return path is not None and gsea_details_path(path).is_file()
        return self.get(key) is not None

    # -- Readers -----------------------------------------------------------------

    @staticmethod
    def _csv(path) -> Optional[pd.DataFrame]:
        if path is None:
            return None
        try:
            return pd.read_csv(path)
        except (OSError, ValueError):
            return None

    def _run_studies(self):
        """({name: loader}, missing names, names) of the run's studies, from
        the run's sidecar and the project's file listing."""
        if 'gene' not in self._loader_cache:
            from kosmic.meta_analysis.io import load_study_de
            path = self.run.gene_path
            params = read_parameters(path) if path is not None else {}
            names = [str(n) for n in params.get('study_names') or []]
            paths, missing = run_study_paths(self.run)
            loaders = {name: (lambda p=p: load_study_de(p)) for name, p in paths.items()}
            self._loader_cache['gene'] = (names, loaders, missing)
        names, loaders, missing = self._loader_cache['gene']
        return loaders, missing, names

    def _studies(self):
        """([(name, table)], missing names) of the run's studies."""
        if 'gene' not in self._study_cache:
            loaders, missing, names = self._run_studies()
            missing = list(missing)
            tables = []
            for name in names:
                if name in missing:
                    continue
                try:
                    tables.append((name, loaders[name]()))
                except (OSError, ValueError):
                    missing.append(name)
            self._study_cache['gene'] = (tables, missing)
        return self._study_cache['gene']

    def _gsea_path(self) -> Optional[Path]:
        """The run's own library GSEA ('<run>_gsea_<library>.csv'), newest
        library first; None when the run has none."""
        folder = self.run.folder
        if not folder.is_dir() or self.run.gene_path is None:
            return None
        return _newest(p for p in folder.iterdir()
                       if _own_gsea(self.run.gene_path.stem, p.name))

    def _gsea_details(self):
        path = self._gsea_path()
        if path is None:
            return None, None
        from kosmic.de.saved import read_gsea_details
        details, library = read_gsea_details(path)
        return details, library or path.stem.split('_gsea_', 1)[-1]


def figure_inputs(run: MetaRun) -> MetaFigureInputs:
    """The Meta figures' inputs for a saved run (see the module header)."""
    return MetaFigureInputs(run)
