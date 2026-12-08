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
from typing import Callable, Optional

import pandas as pd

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


def runs_by_cell_type(run: MetaRun) -> list[MetaRun]:
    """The project's saved runs like 'run', one per cell type: the same
    file (methods and calibration) in each selection on the same counts,
    the mixed selection left out. Ordered by the nuclei each analysed,
    most first (runs without that number last, by name)."""
    from kosmic.meta_analysis.io import MIXED, split_selection
    if run.gene_path is None:
        return []
    counts = split_selection(run.selection)[0]
    runs = [r for r in list_meta_runs(run.project)
            if r.gene_path is not None and r.gene_path.name == run.gene_path.name
            and split_selection(r.selection)[0] == counts
            and split_selection(r.selection)[1] != MIXED]
    nuclei = {r: nuclei_analysed(r) for r in runs}
    return sorted(runs, key=lambda r: (nuclei[r] is None, -(nuclei[r] or 0), r.selection))


#: The two Study Agreement views.
VOTES, DIRECTION = 'votes', 'direction'


def agreement_by_cell_type(runs: list[MetaRun], view: str,
                           n_studies: int) -> pd.DataFrame:
    """The Study Agreement counts of several saved runs, one row per cell type.

    Parameters
    ----------
    runs : list of MetaRun
        From :func:`runs_by_cell_type`, in the order to show.
    view : 'votes' or 'direction'
        'votes': the genes significant in at least one study
        ('significant'), by vote level: 'conflict', then '1/k' ... 'k/k'
        (:func:`~kosmic.meta_analysis.pooling.vote_count.vote_levels`).
        'direction': the genes significant in one study only
        ('significant'), by how many of the other studies change them in the
        same direction, '0/m' ... 'm/m'
        (:func:`~kosmic.meta_analysis.direction.direction_agreement`).
    n_studies : int
        Only runs that pooled this many studies are counted, so that every
        row has the same levels; ``attrs['left_out']`` names the others.

    Returns
    -------
    DataFrame
        Indexed by cell type, with 'genes' (the run's genes), 'significant'
        and one column per level.
    """
    from kosmic.meta_analysis.direction import direction_agreement
    from kosmic.meta_analysis.io import split_selection
    from kosmic.meta_analysis.pooling.vote_count import vote_levels
    rows, left_out = [], []
    for run in runs:
        cell_type = split_selection(run.selection)[1].replace('_', ' ')
        inputs = MetaFigureInputs(run)
        names = read_parameters(run.gene_path).get('study_names') or []
        results = inputs['gene_results']
        if len(names) != n_studies or results is None:
            left_out.append(cell_type)
            continue
        if view == DIRECTION:
            tables, missing = inputs._studies()
            if missing:
                left_out.append(cell_type)
                continue
            counts = direction_agreement(results, [t for _, t in tables])['total']
            row = {'significant': int(counts.sum()), **counts.to_dict()}
        else:
            counts = vote_levels(results, n_studies)['total']
            row = {'significant': int(counts.sum() - counts[f'0/{n_studies}']),
                   'conflict': int(counts['conflict']),
                   **{lv: int(counts[lv]) for lv in counts.index[1:-1]}}
        rows.append({'cell_type': cell_type, 'genes': len(results), **row})
    out = pd.DataFrame(rows).set_index('cell_type') if rows else pd.DataFrame()
    out.attrs['left_out'] = left_out
    return out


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
