# Pseudobulk-path discovery for the meta-analysis pages.
#
# The gene meta-analysis page needs to locate '*_pseudobulk.csv' files
# alongside (or under) the user's DE result CSVs, for the permutation
# calibration. Discovery lives here as a free function.
#
# Caching: results are cached in-memory keyed on the dataset-path tuple,
# and persisted across sessions via 'QSettings' so re-opening the app
# on a slow/SMB share doesn't re-walk the filesystem.
from __future__ import annotations

import json
from pathlib import Path
from typing import Callable, Optional, Sequence

from PyQt6.QtCore import QSettings


_QSETTINGS_KEY = "consensus/pb_paths_cache_v2"

# Process-local cache, keyed on tuple-of-dataset-paths. Survives the
# duration of a single app run; the QSettings persistence below covers
# cross-restart caching.
_memory_cache: dict[tuple, list[str]] = {}


def clear_memory_cache() -> None:
    """
    Drop the in-process discovery cache.

    Call this when the meaning of "the same dataset path tuple" has
    changed -- for example, when the user picks a different DE method
    so the project-folder fallback layout shifts. The persisted
    QSettings cache is left untouched (it's keyed on absolute paths).
    """
    _memory_cache.clear()


def _emit(log_cb: Optional[Callable[[str], None]], msg: str) -> None:
    if log_cb is not None:
        log_cb(msg)


def _load_persisted_cache() -> dict:
    settings = QSettings("KOSMIC", "KOSMIC")
    try:
        raw = settings.value(_QSETTINGS_KEY, "{}")
        return json.loads(raw) if raw else {}
    except Exception:
        return {}


def _save_persisted_cache(cache: dict) -> None:
    settings = QSettings("KOSMIC", "KOSMIC")
    try:
        settings.setValue(_QSETTINGS_KEY, json.dumps(cache))
    except Exception:
        pass


def find_pseudobulk_paths(
    datasets: Sequence,
    project_folder: Optional[str],
    *,
    log_cb: Optional[Callable[[str], None]] = None,
) -> list[str]:
    """
    Return one '*_pseudobulk.csv' path per entry in 'datasets'.

    Each dataset dict must have 'path' (DE-stats CSV) and 'name' (study
    label). The pseudobulk is the run's own, beside its DE table. Returns
    '[]' if any study can't be resolved -- the consensus pipeline needs a
    complete set.
    """
    cache_key = tuple(
        d.get('path', '') for d in datasets if isinstance(d, dict))

    if cache_key in _memory_cache:
        return list(_memory_cache[cache_key])

    persisted = _load_persisted_cache()
    cache_key_str = "|".join(cache_key)
    if cache_key_str in persisted:
        cached_paths = persisted[cache_key_str]
        # Trust the cache without re-validating with os.path.exists,
        # because exists() returns False on a dead SMB connection
        # which would defeat the cache. load_pseudobulk has its own
        # retry/re-auth logic for the actual reads.
        _emit(log_cb,
              f"Pseudobulk: using {len(cached_paths)} cached paths "
              "from previous session")
        _memory_cache[cache_key] = list(cached_paths)
        return list(cached_paths)

    _emit(log_cb, f"  project_folder = {project_folder}")

    pb_paths: list[str] = []
    for d in datasets:
        if not isinstance(d, dict) or 'path' not in d:
            continue
        name = d.get('name', '?')

        # The run's own pseudobulk beside its DE table: one per cell-type
        # folder in the ADR-015 layout, found by the DE file's accession.
        from kosmic.meta_analysis.io import _DE_RESULTS_PATTERN
        de_file = Path(str(d['path']))
        m = _DE_RESULTS_PATTERN.match(de_file.name)
        own = de_file.with_name(f"{m.group(1)}_pseudobulk.csv") if m else None
        if own is not None and own.is_file():
            pb_paths.append(str(own))
            continue

        _emit(log_cb, f"  no pseudobulk beside {de_file.name} for {name}: "
                      "run its DE again to write one")

    if len(pb_paths) != len(datasets):
        return []

    _memory_cache[cache_key] = list(pb_paths)
    persisted[cache_key_str] = list(pb_paths)
    _save_persisted_cache(persisted)
    return pb_paths
