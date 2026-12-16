"""Finding what can be compared, and running a comparison (ADR-021).

:func:`available_selections` lists the project's counts and cell types
with a per-study DESeq2 run in at least two studies, the shared atlas
excluded. :func:`counts_sources` lists the counts sources with a saved
per-cell-type meta-analysis run. :func:`run_every_cell_type` reads the
saved results of every cell type on a counts source, makes the comparison
tables (:mod:`kosmic.comparison.tables`) and saves them
(:mod:`kosmic.comparison.saving`).

Nothing is fitted, pooled or corrected here (ADR-017 §9). A method with no
usable saved result is left out and recorded with where to make it; a
cell type with fewer than two methods is skipped.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional


@dataclass(frozen=True)
class Selection:
    """One counts source and cell type with per-study runs to compare.

    ``runs`` maps each study to its gene DE table; ``names`` are the
    tables' dataset names ('Chaffin_Ventricular_Cardiomyocyte'), which the
    Meta-Analysis workspace records as ``study_names``.
    """

    counts: str
    cell_type: str
    path: str                 # '<counts>/<cell type folder>'
    runs: tuple               # ((study, Path), ...)
    names: tuple

    @property
    def de_paths(self) -> dict:
        return dict(self.runs)

    @property
    def studies(self) -> list:
        return [s for s, _ in self.runs]

    @property
    def label(self) -> str:
        return (f"{self.cell_type}, {self.counts.replace('_', ' ')} "
                f"({len(self.runs)} studies)")

    def restricted(self, studies) -> 'Selection':
        """The same selection with only ``studies``."""
        keep = [i for i, (s, _) in enumerate(self.runs) if s in set(studies)]
        return Selection(self.counts, self.cell_type, self.path,
                         tuple(self.runs[i] for i in keep), tuple(self.names[i] for i in keep))


def available_selections(project, method: str = 'deseq2') -> list:
    """The project's comparable selections, by cell type then counts."""
    from kosmic.de.batch import slugify_cell_type
    from kosmic.de.saved import list_gene_de_runs
    from kosmic.meta_analysis.io import meta_selection_folder, meta_selection_path
    from kosmic.paths import MASTER_ACCESSION, list_studies, study_dir

    groups: dict = {}
    for study in list_studies(project):
        if study == MASTER_ACCESSION:
            continue
        for run in list_gene_de_runs(study_dir(project, study)):
            if run.method != method or not run.cell_type or not run.counts:
                continue
            key = (run.counts, run.cell_type)
            groups.setdefault(key, {}).setdefault(study, run)
    out = []
    for (counts, cell_type), runs in groups.items():
        if len(runs) < 2:
            continue
        studies = sorted(runs)
        out.append(Selection(
            counts=counts, cell_type=cell_type,
            # The Meta-Analysis workspace names the folder by the tables'
            # cell type part, the slug ('Ventricular_Cardiomyocyte').
            path=meta_selection_path(counts, meta_selection_folder(
                [slugify_cell_type(cell_type)])),
            runs=tuple((s, runs[s].path) for s in studies),
            names=tuple(runs[s].name for s in studies)))
    out.sort(key=lambda s: (s.cell_type.lower(), s.counts))
    return out


def counts_sources(project) -> list:
    """The counts folders with a saved per-cell-type meta-analysis run."""
    from kosmic.meta_analysis.io import ALL_CELLS, MIXED, split_selection
    from kosmic.meta_analysis.saved import list_meta_runs
    found = set()
    for run in list_meta_runs(project):
        counts, folder = split_selection(run.selection)
        if counts and folder not in (MIXED, ALL_CELLS):
            found.add(counts)
    return sorted(found)


def run_every_cell_type(project, counts: str,
                        progress: Optional[Callable[[str], None]] = None) -> Path:
    """Make and save the comparison of every cell type on ``counts``;
    returns the counts folder (:func:`kosmic.comparison.saving.counts_folder`).

    Raises
    ------
    ValueError
        When no cell type on ``counts`` can be compared.
    """
    from kosmic.comparison.saving import save_all
    from kosmic.comparison.tables import all_cell_type_tables
    say = progress or (lambda _m: None)
    tables = all_cell_type_tables(project, counts, progress=say)
    if not tables.tables:
        raise ValueError("No cell type on these counts could be compared:\n"
                         + '\n'.join(f"{r.cell_type}: {r.reason}"
                                      for r in tables.skipped.itertuples()))
    out = save_all(project, tables)
    say(f"Comparison of {len(tables.tables)} cell types saved in {out}")
    return out
