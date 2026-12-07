"""The Project overview's rules: where a project stands, the next steps
it could take, and what the atlas's files say.

Qt-free. The Project page renders these rules; this module owns them so
they can be tested and so the documentation can state them exactly
(ADR-002, ADR-020 section 5).

A project folder holds three kinds of subfolder that look alike on
disk:

- a **study** -- one published dataset, named by accession
- the **atlas** -- ``_master``, the Combine output
- a **subset** -- a cell-type slice of a study or of the atlas, written
  by the scRNA Subset step as a new sibling folder

The kind is read from the provenance record (``source`` points at the
parent h5ad for a subset), never guessed from the name. The studies
table lists studies and subsets; the atlas has its own section.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from kosmic import provenance
from kosmic.paths import MASTER_ACCESSION, processed_data_dir

# Two studies is the floor for both pooling and the shared-gene count.
MIN_STUDIES = 2

# The atlas's annotation, and where propagation writes it in a study.
ATLAS_LABEL_COL = "cell_type"
PROPAGATED_LABEL_COL = "cell_type_atlas"


def study_kind(study_dir) -> tuple[str, str | None]:
    """Classify a study folder as ``('study'|'atlas'|'subset', parent)``.

    ``parent`` is the accession a subset was cut from, else None.
    """
    study = Path(study_dir)
    if study.name == MASTER_ACCESSION:
        return "atlas", None
    rec = provenance.load(processed_data_dir(study)) or {}
    source = rec.get("source")
    if source:
        # source is '<project>/<parent>/processed_data/<file>.h5ad'
        return "subset", Path(source).parent.parent.name
    return "study", None


@dataclass
class AtlasFacts:
    """What the atlas's files say; read by ``read_atlas_facts``."""

    annotated: bool = False            # the atlas has cell-type labels
    unlabelled: tuple[str, ...] = ()   # studies without its labels yet


@dataclass
class ProjectProgress:
    """What the page and the next action see, computed from per-folder
    status flags."""

    project_open: bool = False
    n_studies: int = 0            # real datasets only (kind == 'study')
    n_rows: int = 0               # studies and subsets: the table's rows
    missing_data: list[str] = field(default_factory=list)
    unconfigured: list[str] = field(default_factory=list)  # no sample/condition set
    not_analysed: list[str] = field(default_factory=list)  # no DE + pseudobulk
    has_atlas: bool = False
    atlas: AtlasFacts = field(default_factory=AtlasFacts)
    n_ready: int = 0              # rows with DE results + pseudobulk

    @property
    def status(self) -> tuple[str, str]:
        """One line for the status bar: ``(text, state)``. Where the
        project stands, with no route assumed: one study is a project too."""
        if not self.project_open:
            return "Open or create a project to begin", "warning"
        if self.n_studies == 0:
            return "No studies yet: add one to begin", "warning"
        if self.missing_data:
            k = len(self.missing_data)
            return (f"{k} {'study' if k == 1 else 'studies'} without data",
                    "warning")
        n = self.n_rows
        text = (f"{n} {'study' if n == 1 else 'studies'} · "
                f"{self.n_ready} with differential expression results")
        return text, "success" if self.n_ready == n else "info"


def project_progress(rows: dict[str, dict] | None,
                     project_open: bool = True,
                     atlas: AtlasFacts | None = None) -> ProjectProgress:
    """Compute the project's readiness.

    ``rows`` maps accession -> ``{'kind': str, 'status': study_status dict,
    'configured': bool}``, the atlas included; pass None (or
    ``project_open=False``) for no project. ``atlas`` is what the atlas's
    files say (``read_atlas_facts``).
    """
    if rows is None or not project_open:
        return ProjectProgress()

    def flags(a):
        return rows[a].get("status") or {}

    studies = [a for a, r in rows.items() if r.get("kind") == "study"]
    listed = [a for a, r in rows.items() if r.get("kind") != "atlas"]
    missing = [a for a in studies if not flags(a).get("processed")]
    unconfigured = [a for a in studies
                    if flags(a).get("processed") and not rows[a].get("configured", True)]
    not_analysed = [a for a in studies
                    if flags(a).get("processed")
                    and not (flags(a).get("de_results") and flags(a).get("pseudobulk"))]
    ready = sum(1 for a in listed
                if flags(a).get("de_results") and flags(a).get("pseudobulk"))
    has_atlas = bool((rows.get(MASTER_ACCESSION, {}).get("status") or {})
                     .get("processed"))

    n_studies = len(studies)
    return ProjectProgress(
        project_open=True,
        n_studies=n_studies,
        n_rows=len(listed),
        missing_data=missing,
        unconfigured=unconfigured,
        not_analysed=not_analysed,
        has_atlas=has_atlas,
        atlas=atlas or AtlasFacts(),
        n_ready=ready,
    )


@dataclass(frozen=True)
class NextAction:
    """A step the Project overview suggests."""

    key: str            # what to do; the page maps it to a handler
    label: str          # the button's text
    accession: str | None = None   # the study it applies to, if one


def suggested_actions(p: ProjectProgress, limit: int = 3) -> list[NextAction]:
    """The next steps the project's state allows, most pressing first, at
    most ``limit``; empty when no project is open.

    Suggestions, not a route: what is missing (data, a study's setup)
    comes first, then what each part of the project can go on to. No step
    is required by another that the project does not need: one study is
    a project, the atlas is optional, and meta-analysis is offered only
    once two studies can be pooled."""
    if not p.project_open:
        return []
    if p.n_studies == 0:
        return [NextAction("add_study", "Add a study")]
    out: list[NextAction] = []
    if p.missing_data:
        a = p.missing_data[0]
        out.append(NextAction("add_data", f"Add data to {a}", a))
    if p.unconfigured:
        a = p.unconfigured[0]
        out.append(NextAction("open_scrna", f"Set up {a}", a))
    if p.has_atlas and not p.atlas.annotated:
        out.append(NextAction("open_atlas", "Name the atlas's cell types",
                              MASTER_ACCESSION))
    elif p.has_atlas and p.atlas.unlabelled:
        out.append(NextAction("propagate", "Copy the atlas's labels to the studies",
                              MASTER_ACCESSION))
    behind = [a for a in p.not_analysed if a not in p.unconfigured]
    if behind:
        a = behind[0]
        out.append(NextAction("open_de", f"Compare groups in {a}", a))
    if p.has_atlas and p.atlas.annotated:
        out.append(NextAction("open_atlas_de", "Compare groups on the atlas",
                              MASTER_ACCESSION))
    if p.n_ready >= MIN_STUDIES:
        out.append(NextAction("continue_meta", "Meta-analysis"))
    return out[:limit]


# -- The atlas's facts, read from its files -----------------------------------

# path -> (mtime_ns, obs column names): a refresh reads only changed files.
_COLUMN_CACHE: dict[str, tuple[int, tuple[str, ...]]] = {}


def _obs_columns(h5ad: Path | None) -> tuple[str, ...]:
    if h5ad is None:
        return ()
    try:
        mtime = h5ad.stat().st_mtime_ns
    except OSError:
        return ()
    key = str(h5ad)
    hit = _COLUMN_CACHE.get(key)
    if hit and hit[0] == mtime:
        return hit[1]
    from kosmic.scrna.load.h5ad_meta import read_obs_columns
    try:
        cols = tuple(read_obs_columns(h5ad))
    except Exception:
        cols = ()
    _COLUMN_CACHE[key] = (mtime, cols)
    return cols


def read_atlas_facts(project_dir, studies) -> AtlasFacts:
    """Whether the atlas is annotated, and which of ``studies`` lack its
    labels. Reads obs column names only, and only from files that changed
    since the last call; the studies are not read until the atlas is
    annotated."""
    from kosmic.scrna.load.h5ad_meta import registered_h5ad
    project = Path(project_dir)
    master = project / MASTER_ACCESSION
    if not master.is_dir():
        return AtlasFacts()
    annotated = ATLAS_LABEL_COL in _obs_columns(registered_h5ad(master))
    if not annotated:
        return AtlasFacts()
    unlabelled = tuple(
        a for a in studies
        if PROPAGATED_LABEL_COL not in _obs_columns(registered_h5ad(project / a)))
    return AtlasFacts(annotated=True, unlabelled=unlabelled)


# -- The atlas's summary, for the overview -------------------------------------

@dataclass(frozen=True)
class AtlasSummary:
    """What the overview shows about the atlas, from files already written:
    nothing here is computed for the page."""

    n_cells: int | None = None
    n_genes: int | None = None
    studies: tuple[str, ...] = ()       # the studies it was combined from
    n_cell_types: int | None = None     # None until it is annotated
    preview: Path | None = None         # a UMAP picture saved by Figures


# path -> (mtime_ns, number of cell types)
_TYPE_CACHE: dict[str, tuple[int, int | None]] = {}


def _n_cell_types(h5ad: Path | None) -> int | None:
    if h5ad is None or ATLAS_LABEL_COL not in _obs_columns(h5ad):
        return None
    try:
        mtime = h5ad.stat().st_mtime_ns
    except OSError:
        return None
    hit = _TYPE_CACHE.get(str(h5ad))
    if hit and hit[0] == mtime:
        return hit[1]
    from kosmic.scrna.load.h5ad_meta import read_obs_categories
    try:
        n = len(read_obs_categories(h5ad, ATLAS_LABEL_COL))
    except Exception:
        n = None
    _TYPE_CACHE[str(h5ad)] = (mtime, n)
    return n


def _atlas_preview(master: Path) -> Path | None:
    """The UMAP Figures saved for the atlas, coloured by cell type if there
    is one, else the newest; None when none was saved."""
    figures = master / "figures"
    by_type = figures / "embedding_cell_type.png"
    if by_type.is_file():
        return by_type
    saved = sorted(figures.glob("embedding_*.png"), key=lambda p: p.stat().st_mtime)
    return saved[-1] if saved else None


def read_atlas_summary(project_dir) -> AtlasSummary | None:
    """The atlas's size, its studies, its number of cell types and a saved
    UMAP picture; None when the project has no atlas. Reads the provenance
    record, the obs categories of the label column (not the cells) and the
    figures folder."""
    from kosmic.scrna.load.h5ad_meta import registered_h5ad
    master = Path(project_dir) / MASTER_ACCESSION
    h5ad = registered_h5ad(master) if master.is_dir() else None
    if h5ad is None:
        return None
    record = provenance.load(processed_data_dir(master)) or {}
    combine = provenance.last_stage(record, "combine") or {}
    params = combine.get("params") or {}
    fingerprint = record.get("fingerprint") or {}
    return AtlasSummary(
        n_cells=params.get("n_cells") or fingerprint.get("n_obs"),
        n_genes=params.get("n_genes") or fingerprint.get("n_vars"),
        studies=tuple(params.get("studies") or ()),
        n_cell_types=_n_cell_types(h5ad),
        preview=_atlas_preview(master),
    )
