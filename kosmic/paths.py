"""Canonical project/study/meta path helpers for KOSMIC.

KOSMIC uses a consistent on-disk layout that's spread across three
workspaces (scRNA / DE / Meta).  The helpers here centralise it so
every caller builds paths the same way.

Layout
------

::

    project_dir/                     <- Meta workspace root
        meta_analysis/               <- meta-analysis outputs
            <counts>/                <- the counts the pooled results used
                <selection>/         <- a cell type, all_cells or mixed
        {accession_1}/               <- one study; a "study_dir"
            raw_data/                <- downloaded source files
            processed_data/          <- pipeline intermediate h5ad files
            figures/                 <- scRNA figure outputs
            results/
                figures/             <- DE workspace figure exports
                de_analysis/
                    statistics/
                        <counts>/    <- original_counts, decontX_counts
                            {accession_1}_by_cell_type_summary.csv
                            {accession_1}_DE_deseq2.csv     <- whole-study run
                            <cell type>/
                                {accession_1}_{cell type}_DE_deseq2.csv
                                {accession_1}_{cell type}_DE_deseq2.json
                                {accession_1}_{cell type}_pseudobulk.csv
                                {accession_1}_{cell type}_significant_genes.csv
                    pathway_scoring/
                        <counts>/
                            pathway_de_results.csv, gsea_library_results.csv, ...
                                                     <- the whole-study run's
                            <cell type>/
                                pathway_de_results.csv, ...  <- a cell type's run
        {accession_2}/
            ...

DE outputs are kept per counts and cell type (ADR-015): ``<counts>`` is
``original_counts`` for a study's original counts and the layer name for
corrected counts, so runs on both are kept side by side.
:func:`de_run_dir` builds a run's folder and :func:`de_output_dirs`
lists every folder that may hold runs, including ``statistics/`` itself,
where earlier versions wrote every file.
The analyses made on one gene DE run (enrichment, GSEA, pathway DE) are
kept in the same way under ``pathway_scoring/`` (ADR-016);
:func:`de_downstream_dir` builds the folder, and files written directly
in ``pathway_scoring/`` by earlier versions stay readable. Meta-analysis outputs follow
the same rule (``kosmic.meta_analysis.io.meta_selection_path``);
``meta_analysis/<selection>/`` folders of earlier versions stay readable.

The DE workspace operates on a single study at a time -- its
'project_dir' is one of the '{accession}' folders (a "study_dir").
The Meta workspace's ``project_dir`` is the *parent* of many study_dirs.
These two concepts have the same variable name in callers today; the
helpers disambiguate via typed function names (``study_dir`` argument
for per-study paths; ``project_dir`` for the meta-level root).

Filename conventions
--------------------

DE-result CSVs follow ``{accession}_DE_{method}.csv`` where ``method``
is ``deseq2`` (files from earlier versions may name ``welch_cpm``,
``welch_cpm_eb``, ``welch_raw``, ``welch_ttest`` or ``welch_ttest_eb``).  The regex that
parses this lives in :mod:`kosmic.meta_analysis.io`; helpers here
produce paths that match it.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Union

PathLike = Union[str, Path]


# ---------------------------------------------------------------------------
# Per-study (DE workspace / scRNA workspace)
# ---------------------------------------------------------------------------

def raw_data_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/raw_data`` -- downloaded source files."""
    return Path(study_dir) / "raw_data"


def processed_data_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/processed_data`` -- pipeline intermediate h5ad files."""
    return Path(study_dir) / "processed_data"


def scrna_figures_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/figures`` -- scRNA figure outputs.

    Distinct from :func:`de_figures_dir` (the DE workspace exports
    under ``results/figures/``).
    """
    return Path(study_dir) / "figures"


def results_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/results`` -- parent of DE + figures + metabolic CSVs."""
    return Path(study_dir) / "results"


def de_analysis_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/results/de_analysis`` -- DE analysis root."""
    return results_dir(study_dir) / "de_analysis"


def de_stats_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/results/de_analysis/statistics`` -- per-method CSVs."""
    return de_analysis_dir(study_dir) / "statistics"


#: Folder under ``statistics/`` for runs on a study's original counts (ADR-015).
ORIGINAL_COUNTS_FOLDER = "original_counts"


def counts_folder_name(counts_source: Optional[str] = None) -> str:
    """The ``statistics/`` folder for a run's counts (ADR-015).

    ``counts_source`` is what :func:`kosmic.scrna.counts.loaded_count_source`
    reports: ``'raw'`` (or None) for the original counts, giving
    ``original_counts``, else a layer name, which is the folder name
    (``decontX_counts``).
    """
    source = str(counts_source or "raw")
    return ORIGINAL_COUNTS_FOLDER if source in ("raw", "counts", ORIGINAL_COUNTS_FOLDER) else source


def de_run_dir(study_dir: PathLike, counts_source: Optional[str] = None,
               cell_type: Optional[str] = None) -> Path:
    """Where a DE run's files go (ADR-015).

    ``{study_dir}/results/de_analysis/statistics/<counts>/`` for a
    whole-study run, and ``.../<counts>/<cell type>/`` for a run on one
    cell type, the cell type made file-safe as in its file names.
    """
    base = de_stats_dir(study_dir) / counts_folder_name(counts_source)
    if not cell_type:
        return base
    from kosmic.de.batch import slugify_cell_type
    return base / slugify_cell_type(cell_type)


def de_output_dirs(stats_root: PathLike) -> list:
    """Every folder under a ``statistics/`` root that can hold DE outputs:
    the root itself (the flat layout of earlier versions), each counts
    folder and each cell-type folder within it (ADR-015). Existing folders
    only, root first."""
    root = Path(stats_root)
    if not root.is_dir():
        return []
    dirs = [root]
    for counts in sorted(p for p in root.iterdir() if p.is_dir()):
        dirs.append(counts)
        dirs.extend(sorted(p for p in counts.iterdir() if p.is_dir()))
    return dirs


def counts_folder_of(path: PathLike) -> Optional[str]:
    """The counts folder a DE output file sits in (``'decontX_counts'``,
    ``'original_counts'``), or None for a file directly in ``statistics/``
    (the flat layout of earlier versions) or outside it."""
    p = Path(path)
    for parent in p.parents:
        if parent.name == "statistics":
            rel = p.relative_to(parent).parts
            return rel[0] if len(rel) >= 2 else None
    return None


def de_pathway_scoring_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/results/de_analysis/pathway_scoring`` -- pathway DE CSVs."""
    return de_analysis_dir(study_dir) / "pathway_scoring"


def de_downstream_dir(study_dir: PathLike, counts_source: Optional[str] = None,
                      cell_type: Optional[str] = None) -> Path:
    """Where the analyses made on one gene DE run save their outputs (ADR-016).

    ``{study_dir}/results/de_analysis/pathway_scoring/<counts>/`` for a
    whole-study run, and ``.../<counts>/<cell type>/`` for a run on one
    cell type: the folder names :func:`de_run_dir` uses under
    ``statistics/``. ``counts_source`` is a count source ('raw', a layer
    name) or a counts folder name.
    """
    base = de_pathway_scoring_dir(study_dir) / counts_folder_name(counts_source)
    if not cell_type:
        return base
    from kosmic.de.batch import slugify_cell_type
    return base / slugify_cell_type(cell_type)


def de_result_path(study_dir: PathLike, accession: str, method: str) -> Path:
    """Path to one DE-method result CSV for a study, in the flat layout of
    the versions before ADR-015; new runs are written to :func:`de_run_dir`.

    Produces ``{study_dir}/results/de_analysis/statistics/{accession}_DE_{method}.csv``.
    ``method`` must match the regex in
    :data:`kosmic.meta_analysis.io._DE_RESULTS_PATTERN` for the
    Meta workspace to discover it.
    """
    return de_stats_dir(study_dir) / f"{accession}_DE_{method}.csv"


def significant_path(study_dir, accession):
    """``{study_dir}/results/de_analysis/statistics/{accession}_significant_genes.csv``.

    Deliberately not named ``*_DE_*``: the meta-analysis discovers study
    inputs by that pattern, and a significant-only table is a summary for
    reading, not a pooling input.
    """
    return de_stats_dir(study_dir) / f"{accession}_significant_genes.csv"


#: Columns of a pseudobulk CSV that describe the donor. Every other column
#: before the genes is a covariate (written with the prefix below), and
#: every column after them is a gene.
PSEUDOBULK_META_COLUMNS = ('sample', 'condition', 'n_cells', 'total_counts', 'role')

#: Prefix of a covariate column in a pseudobulk CSV (ADR-018). A gene
#: symbol does not contain a colon, so a reader that treats unrecognised
#: columns as genes can still exclude covariates by this prefix.
PSEUDOBULK_COVARIATE_PREFIX = 'cov:'


def pseudobulk_path(study_dir: PathLike, accession: str) -> Path:
    """Path to the per-study pseudobulk counts CSV, in the flat layout of
    the versions before ADR-015 (see :func:`de_result_path`).

    Produces ``{study_dir}/results/de_analysis/statistics/{accession}_pseudobulk.csv``.
    """
    return de_stats_dir(study_dir) / f"{accession}_pseudobulk.csv"


def de_figures_dir(study_dir: PathLike) -> Path:
    """``{study_dir}/results/figures`` -- DE workspace figure exports.

    Distinct from :func:`scrna_figures_dir` (``{study_dir}/figures``).
    """
    return results_dir(study_dir) / "figures"


def metabolic_de_all_path(study_dir: PathLike) -> Path:
    """``{study_dir}/results/metabolic_DE_results_all.csv`` -- default export path."""
    return results_dir(study_dir) / "metabolic_DE_results_all.csv"


def metabolic_de_significant_path(study_dir: PathLike) -> Path:
    """``{study_dir}/results/metabolic_DE_results_significant.csv`` -- default export path."""
    return results_dir(study_dir) / "metabolic_DE_results_significant.csv"


def processed_h5ad_path(study_dir: PathLike, name: str) -> Path:
    """``{study_dir}/processed_data/{name}`` -- canonical h5ad slot.

    ``name`` is typically ``"annotated.h5ad"`` / ``"clustered.h5ad"`` /
    ``"pca.h5ad"`` for the three scRNA pipeline checkpoints.
    """
    return processed_data_dir(study_dir) / name


# ---------------------------------------------------------------------------
# Project-level (Meta workspace)
# ---------------------------------------------------------------------------

def study_dir(project_dir: PathLike, accession: str) -> Path:
    """``{project_dir}/{accession}`` -- one study inside a meta project."""
    return Path(project_dir) / accession


def meta_output_dir(project_dir: PathLike, selection: Optional[str] = None) -> Path:
    """``{project_dir}/meta_analysis[/{selection}]`` -- meta-analysis output.

    ``selection`` is the folder of what was pooled,
    ``<counts>/<cell type>`` (``kosmic.meta_analysis.io.meta_selection_path``):
    the counts the study results were made on (ADR-015) and the cell type,
    ``all_cells`` or ``mixed`` (ADR-007), so each cell type's results and
    methods record are kept apart, and so are the results on original and
    corrected counts. A folder of the layout before ADR-015 is the cell
    type alone. Without ``selection``, the top-level folder earlier
    versions wrote to.
    """
    base = Path(project_dir) / "meta_analysis"
    return base / selection if selection else base


def comparison_output_dir(project_dir: PathLike, selection: Optional[str] = None) -> Path:
    """``{project_dir}/methods_comparison[/{selection}]`` -- Methods Comparison output.

    ``selection`` is ``<counts>/<cell type>``, as for :func:`meta_output_dir`,
    so each counts source and cell type keeps its own comparison (ADR-017).
    """
    base = Path(project_dir) / "methods_comparison"
    return base / selection if selection else base


MASTER_ACCESSION = "_master"


def master_study_dir(project_dir: PathLike) -> Path:
    """``{project_dir}/_master`` -- synthetic study holding the Combine output."""
    return Path(project_dir) / MASTER_ACCESSION


def master_h5ad_path(project_dir: PathLike) -> Path:
    """``{project_dir}/_master/processed_data/master.h5ad``."""
    return processed_data_dir(master_study_dir(project_dir)) / "master.h5ad"


# ---------------------------------------------------------------------------
# Helpers for the Meta workspace that crosses study boundaries
# ---------------------------------------------------------------------------

def meta_de_result_path(project_dir: PathLike, accession: str, method: str) -> Path:
    """DE-result path for ``accession`` inside a meta project.

    Equivalent to ``de_result_path(study_dir(project_dir, accession), accession, method)``.
    """
    return de_result_path(study_dir(project_dir, accession), accession, method)


def meta_pseudobulk_path(project_dir: PathLike, accession: str) -> Path:
    """Pseudobulk path for ``accession`` inside a meta project."""
    return pseudobulk_path(study_dir(project_dir, accession), accession)


# ---------------------------------------------------------------------------
# Scaffolding -- create the canonical layout on disk
# ---------------------------------------------------------------------------

def scaffold_project(project_dir: PathLike) -> None:
    """Create the project root and its ``meta_analysis/`` subdir if missing.

    Idempotent. Safe to call on existing projects.
    """
    Path(project_dir).mkdir(parents=True, exist_ok=True)
    meta_output_dir(project_dir).mkdir(parents=True, exist_ok=True)


def scaffold_study(study_dir: PathLike) -> None:
    """Create a study folder and all its canonical subdirectories.

    Creates ``raw_data/``, ``processed_data/``, ``figures/``,
    ``results/figures/``, ``results/de_analysis/statistics/``, and
    ``results/de_analysis/pathway_scoring/``. Idempotent.
    """
    study_dir = Path(study_dir)
    study_dir.mkdir(parents=True, exist_ok=True)
    raw_data_dir(study_dir).mkdir(parents=True, exist_ok=True)
    processed_data_dir(study_dir).mkdir(parents=True, exist_ok=True)
    scrna_figures_dir(study_dir).mkdir(parents=True, exist_ok=True)
    de_figures_dir(study_dir).mkdir(parents=True, exist_ok=True)
    de_stats_dir(study_dir).mkdir(parents=True, exist_ok=True)
    de_pathway_scoring_dir(study_dir).mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Discovery -- enumerate studies and report their status
# ---------------------------------------------------------------------------

# Reserved subfolder names inside a project_dir that are not studies.
_PROJECT_RESERVED_DIRS = frozenset({"meta_analysis", "methods_comparison"})


def _looks_like_study(path: Path) -> bool:
    """Heuristic: does ``path`` contain any of a study's canonical subdirs?

    Required because users may pick a study folder by mistake instead of
    its parent project. Studies that have been scaffolded (or populated)
    will have at least one of raw_data/, processed_data/, or results/.
    """
    return (
        (path / "raw_data").is_dir()
        or (path / "processed_data").is_dir()
        or (path / "results").is_dir()
    )


def list_studies(project_dir: PathLike) -> list[str]:
    """Return accession names of study subfolders inside ``project_dir``.

    A direct subdirectory counts as a study only if it (a) is not
    ``meta_analysis``, (b) does not start with a dot, and (c) contains
    at least one of ``raw_data/``, ``processed_data/``, or ``results/``
    (so a study folder accidentally opened as a project shows zero
    studies, not three pseudo-studies named after its subdirs).
    Result is sorted lexicographically.
    """
    root = Path(project_dir)
    if not root.is_dir():
        return []
    return sorted(
        child.name for child in root.iterdir()
        if child.is_dir()
        and child.name not in _PROJECT_RESERVED_DIRS
        and not child.name.startswith(".")
        and _looks_like_study(child)
    )


def study_status(study_dir: PathLike) -> dict[str, bool]:
    """Return per-stage completion flags for a study folder.

    Keys: ``raw_data`` (any file in raw_data/), ``processed`` (any
    .h5ad in processed_data/), ``de_results`` (any *_DE_*.csv in
    de_analysis/statistics/), ``pseudobulk`` (any *_pseudobulk.csv in
    de_analysis/statistics/). Filename-based checks tolerate accession
    prefixes that include a cell-type suffix (e.g. ``GSE123_DCMEC``)
    that doesn't match the folder name.
    """
    study = Path(study_dir)
    raw = raw_data_dir(study)
    processed = processed_data_dir(study)
    dirs = de_output_dirs(de_stats_dir(study))
    return {
        "raw_data": raw.is_dir() and any(raw.iterdir()),
        "processed": processed.is_dir() and any(processed.glob("*.h5ad")),
        "de_results": any(any(d.glob("*_DE_*.csv")) for d in dirs),
        "pseudobulk": any(any(d.glob("*_pseudobulk.csv")) for d in dirs),
    }


__all__ = [
    # study-level
    "raw_data_dir",
    "processed_data_dir",
    "scrna_figures_dir",
    "results_dir",
    "de_analysis_dir",
    "de_stats_dir",
    "ORIGINAL_COUNTS_FOLDER",
    "counts_folder_name",
    "de_run_dir",
    "de_output_dirs",
    "counts_folder_of",
    "de_pathway_scoring_dir",
    "de_downstream_dir",
    "de_result_path",
    "pseudobulk_path",
    "de_figures_dir",
    "metabolic_de_all_path",
    "metabolic_de_significant_path",
    "processed_h5ad_path",
    # meta-level
    "study_dir",
    "meta_output_dir",
    "meta_de_result_path",
    "meta_pseudobulk_path",
    # combine-level
    "MASTER_ACCESSION",
    "master_study_dir",
    "master_h5ad_path",
    # scaffolding
    "scaffold_project",
    "scaffold_study",
    # discovery
    "list_studies",
    "study_status",
]
