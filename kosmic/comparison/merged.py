"""Merged pseudobulk: one DESeq2 model on the shared atlas (ADR-017 §3, §9).

The merged result is the atlas's (``_master``) saved gene DE run for the
selection's counts and cell type. Its design is compared with the
per-study designs (:func:`kosmic.comparison.design.differences`). Nothing
is fitted here: when there is no saved run, :func:`where_to_fit` says how
to make one in the DE workspace, with the design the studies used.

:func:`fdr_scope_note` says when the saved run's FDR was corrected over
every gene rather than the meta-analysis genes, so its FDR and the
meta-analysis methods' FDRs have different denominators.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import pandas as pd

from kosmic.comparison.design import STUDY_COLUMN, Design, differences

#: The atlas as the DE workspace lists it.
MASTER = '_master'
#: The Gene DE option that corrects the atlas's FDR over the meta-analysis genes.
META_GENES_OPTION = "Per cell type: only the genes its meta-analysis tested"

#: Shown when the per-study runs did not record their gene filters.
DEFAULT_FILTERS_NOTE = (
    "The per-study runs did not record their gene filters, so the saved merged "
    "run's filters could not be checked against them.")


@dataclass(frozen=True)
class SavedMerged:
    """The atlas's saved gene DE run for a selection, and how it differs
    from the design (empty ``differences`` when it matches)."""

    path: Path
    record: Optional[dict]
    counts: Optional[str]
    differences: tuple

    @property
    def matches(self) -> bool:
        return not self.differences

    def read(self) -> pd.DataFrame:
        from kosmic.meta_analysis.io import load_de_results
        return load_de_results(str(self.path))


def find_saved_merged(project, design: Design, method: str = 'deseq2') -> Optional[SavedMerged]:
    """The atlas's saved run on the design's counts and cell type, or None."""
    from kosmic.de.saved import list_gene_de_runs, read_run_record
    from kosmic.paths import master_study_dir

    folder = master_study_dir(project)
    if not folder.is_dir():
        return None
    want = (design.cell_type or '').replace('_', ' ').lower()
    for run in list_gene_de_runs(folder, counts=design.counts):
        if run.method != method or (run.cell_type or '').replace('_', ' ').lower() != want:
            continue
        if design.counts and run.counts not in (None, design.counts):
            continue
        record = read_run_record(run.path)
        return SavedMerged(path=run.path, record=record, counts=run.counts,
                           differences=tuple(differences(record, design, run.counts)))
    return None


def where_to_fit(design: Design) -> str:
    """How the user makes the merged run the comparison reads."""
    covs = ', '.join([*design.covariates, STUDY_COLUMN])
    counts = (design.counts or "the studies' counts").replace('_', ' ')
    return (f"Run it in Differential expression > Gene DE on the atlas ({MASTER}) with "
            f"Run per cell type: cell type {design.cell_type}, {counts}, covariates "
            f"{covs} ({design.formula}), and \"{META_GENES_OPTION}\" ticked.")


def fdr_scope_note(record: Optional[dict]) -> str:
    """A note when the saved merged run's FDR was not corrected over the
    meta-analysis genes, else ''."""
    scope = (record or {}).get('fdr_scope')
    if scope and 'meta_genes' in scope:
        return ''
    return ("The saved merged run corrected its FDR over "
            + ("every gene it tested" if scope in (None, 'genome') else f"'{scope}'")
            + ", not over the meta-analysis genes, so its FDR and the meta-analysis "
            "methods' FDRs have different denominators. To correct over the same "
            f"genes, run Gene DE on the atlas again with \"{META_GENES_OPTION}\" ticked.")
