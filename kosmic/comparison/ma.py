"""The four meta-analysis methods of the comparison (ADR-017 §3).

REML, SumRank, Stouffer and vote counting are read from saved
single-method runs of the Meta-Analysis workspace, with the FDR each run
saved (ADR-017 §9). Nothing is pooled or corrected here: a method without
a matching saved run is reported as missing, with where to make it.

All four use one set of settings: those of the newest saved run of the
selection's studies (minimum studies, the expression filter, the gene-set
settings and, for vote counting, the minimum votes), else the
Meta-Analysis defaults. A saved run made with other settings is not read,
so the methods compared were always pooled the same way.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

import pandas as pd

#: Comparison method id -> pooling key (``pooling_dispatch``).
MA_METHODS = {'ma_reml': 'reml', 'ma_sumrank': 'sumrank', 'ma_stouffer': 'stouffer',
              'ma_vote': 'vote_count'}

_SINGLE_RUN = re.compile(r'^consensus_([a-z_]+?)_analytical\.csv$')


@dataclass(frozen=True)
class MASettings:
    """How the four methods are pooled."""

    min_studies: int
    filter_active: bool
    filter_threshold: Optional[float]
    filter_stat: Optional[str]
    min_votes: Optional[int] = None
    source: str = 'defaults'   # 'defaults' or the saved run's file name
    current_symbols_only: bool = False
    drop_inconsistent_merges: bool = False

    def as_dict(self) -> dict:
        return {'min_studies': self.min_studies,
                'independent_filter': {'active': self.filter_active,
                                       'threshold': self.filter_threshold,
                                       'stat': self.filter_stat},
                'current_symbols_only': self.current_symbols_only,
                'drop_inconsistent_merges': self.drop_inconsistent_merges,
                'min_votes': self.min_votes, 'settings_from': self.source}


@dataclass
class MAResult:
    """One method's pooled table and where it came from."""

    method: str
    key: str
    table: Optional[pd.DataFrame]
    source: str          # 'saved' or 'missing'
    note: str = ''
    path: Optional[Path] = None
    settings: dict = field(default_factory=dict)


def default_settings() -> MASettings:
    from kosmic import (
        META_IF_DEFAULT_PCT, META_IF_FILTER_STAT, META_IF_ON_BY_DEFAULT, MIN_STUDIES,
    )
    active = bool(META_IF_ON_BY_DEFAULT)
    return MASettings(min_studies=int(MIN_STUDIES), filter_active=active,
                      filter_threshold=(META_IF_DEFAULT_PCT / 100.0) if active else None,
                      filter_stat=META_IF_FILTER_STAT if active else None)


def _settings_from(params: dict, source: str) -> Optional[MASettings]:
    if 'min_studies' not in params:
        return None
    filt = params.get('independent_filter') or {}
    return MASettings(min_studies=int(params['min_studies']),
                      filter_active=bool(filt.get('active')),
                      filter_threshold=filt.get('threshold'),
                      filter_stat=filt.get('stat'),
                      min_votes=params.get('min_votes'), source=source,
                      current_symbols_only=bool(params.get('current_symbols_only')),
                      drop_inconsistent_merges=bool(params.get('drop_inconsistent_merges')))


def _same_pooling(a: MASettings, b: MASettings, key: str, n_studies: int) -> bool:
    """Whether two runs pooled ``key`` the same way. No minimum votes means
    every study (``vote_count_fast``), so it equals ``n_studies``."""
    same = (a.min_studies == b.min_studies and a.filter_active == b.filter_active
            and a.filter_threshold == b.filter_threshold and a.filter_stat == b.filter_stat
            and a.current_symbols_only == b.current_symbols_only
            and a.drop_inconsistent_merges == b.drop_inconsistent_merges)
    votes = (a.min_votes or n_studies) == (b.min_votes or n_studies)
    return same and (key != 'vote_count' or votes)


def saved_runs(project, selection: str, names) -> list:
    """``[(path, parameters)]`` of the selection's saved analytical runs that
    pooled exactly ``names``, newest first."""
    from kosmic.meta_analysis.saved import read_parameters
    from kosmic.paths import meta_output_dir

    folder = meta_output_dir(project, selection)
    if not folder.is_dir():
        return []
    want = sorted(map(str, names))
    out = []
    for path in sorted(folder.glob('consensus_*_analytical.csv'),
                       key=lambda p: p.stat().st_mtime, reverse=True):
        params = read_parameters(path)
        if sorted(map(str, params.get('study_names') or [])) == want:
            out.append((path, params))
    return out


def choose_settings(runs: list) -> MASettings:
    """The settings of the newest saved run, else the defaults; the minimum
    votes from the newest run that included vote counting."""
    from dataclasses import replace
    settings = next((s for s in (_settings_from(p, path.name) for path, p in runs)
                     if s is not None), None) or default_settings()
    votes = next((p.get('min_votes') for _path, p in runs
                  if 'vote_count' in (p.get('method_keys') or [])), None)
    return replace(settings, min_votes=votes)


def _fdr_column(path: Path, key: str) -> Optional[str]:
    """The column holding a saved run's own FDR for ``key``, or None."""
    cols = set(pd.read_csv(path, nrows=0).columns)
    return next((c for c in (f'fdr_{key}', 'fdr') if c in cols), None)


def where_to_run(key: str, n_studies: int, settings: MASettings) -> str:
    """Where the user makes the missing saved run of ``key``."""
    from kosmic.comparison.standard import METHOD_LABELS
    label = METHOD_LABELS[next(m for m, k in MA_METHODS.items() if k == key)]
    how = ("the Meta-Analysis defaults" if settings.source == 'defaults'
           else f"the settings of {settings.source}")
    return (f"Run it in Meta-analysis > Gene Meta-Analysis: these {n_studies} studies, "
            f"{label} ticked on its own, analytical p-values, with {how}.")


def locate_ma(project, selection: str, names, method_ids) -> dict:
    """``{method id: MAResult}`` without tables: where each method's saved
    run is (``source='saved'``), or why it is missing (``'missing'``, with
    :func:`where_to_run` in the note). Only file headers are read.

    ``names`` are the pooled datasets' names ('Chaffin_Ventricular_Cardiomyocyte'),
    as the Meta-Analysis workspace records them in ``study_names``. A
    method is found in the selection's saved single-method run made with
    the comparison's settings (:func:`choose_settings`) that saved an FDR
    (vote counting needs none).
    """
    runs = saved_runs(project, selection, names)
    settings = choose_settings(runs)
    single = {}
    for path, params in runs:
        m = _SINGLE_RUN.match(path.name)
        if m and m.group(1) in MA_METHODS.values() and m.group(1) not in single:
            single[m.group(1)] = (path, params)
    out = {}
    for mid in method_ids:
        key = MA_METHODS[mid]
        saved = single.get(key)
        hint = where_to_run(key, len(names), settings)
        if saved is None:
            note = f"No saved single-method run for these {len(names)} studies. {hint}"
        else:
            path, params = saved
            saved_settings = _settings_from(params, path.name)
            if saved_settings is None or not _same_pooling(saved_settings, settings, key,
                                                           len(names)):
                note = (f"The saved run {path.name} used other settings than "
                        f"{settings.source}. {hint}")
            elif key != 'vote_count' and _fdr_column(path, key) is None:
                note = (f"The saved run {path.name} has no FDR column (saved by an "
                        f"earlier KOSMIC). {hint}")
            else:
                out[mid] = MAResult(mid, key, None, 'saved',
                                    f"Read from the saved run {path.name}.", path,
                                    settings.as_dict())
                continue
        out[mid] = MAResult(mid, key, None, 'missing', note, None, settings.as_dict())
    return out


def load_ma(project, selection: str, names, method_ids,
            progress: Optional[Callable[[str], None]] = None) -> dict:
    """:func:`locate_ma` with each saved run's table read, ``fdr`` being the
    FDR that run saved. Nothing is pooled or corrected (ADR-017 §9)."""
    say = progress or (lambda _m: None)
    out = locate_ma(project, selection, names, method_ids)
    for res in out.values():
        if res.source != 'saved':
            say(f"{res.key}: not available. {res.note}")
            continue
        table = pd.read_csv(res.path)
        column = _fdr_column(res.path, res.key)
        if column is not None:
            table['fdr'] = table[column]
        res.table = table
        say(f"{res.key}: read from {res.path.name}")
    return out
