"""Project setup: its stages, when each is done, and the next action.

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

(STAGE_PROJECT, STAGE_STUDIES, STAGE_DATA, STAGE_ATLAS, STAGE_ANALYSIS,
 STAGE_REVIEW) = range(6)

# (name, help page) for the Project page's workflow, in order. Each step
# has its own guidance and actions on the page. The atlas is optional, so it
# never holds up the steps after it.
STAGES = (
    ("Project", "project/project"),
    ("Studies", "project/studies"),
    ("Data", "project/data"),
    ("Shared atlas", "project/atlas"),
    ("Study analysis", "project/analysis"),
    ("Review", "project/review"),
)
OPTIONAL_STAGES = frozenset({STAGE_ATLAS})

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
    """What the stages and the next action see, computed from per-folder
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
    complete: tuple[bool, ...] = (False,) * 6

    @property
    def current_stage(self) -> int | None:
        """The first stage not done, skipping the optional atlas; None
        when every required stage is done."""
        return next((i for i, done in enumerate(self.complete)
                     if not done and i not in OPTIONAL_STAGES), None)

    @property
    def status(self) -> tuple[str, str]:
        """One line for the status bar: ``(text, state)``."""
        if not self.project_open:
            return "Open or create a project to begin", "warning"
        if self.n_studies < MIN_STUDIES:
            n = self.n_studies
            return (f"{n} {'study' if n == 1 else 'studies'} — add at least "
                    f"{MIN_STUDIES} to compare", "warning")
        if self.missing_data:
            k = len(self.missing_data)
            return (f"{k} {'study' if k == 1 else 'studies'} without data",
                    "warning")
        if self.n_ready < MIN_STUDIES:
            return (f"{self.n_ready} of {self.n_rows} ready for "
                    f"meta-analysis", "info")
        return (f"{self.n_ready} of {self.n_rows} ready for meta-analysis",
                "success")


def project_progress(rows: dict[str, dict] | None,
                     project_open: bool = True,
                     atlas: AtlasFacts | None = None) -> ProjectProgress:
    """Compute stage completion.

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
    has_data = n_studies >= 1 and not missing
    complete = (
        True,                             # a project is open
        n_studies >= MIN_STUDIES,
        has_data,                         # every study has a processed dataset
        has_atlas,
        has_data and not not_analysed,    # every study has DE + pseudobulk
        ready >= MIN_STUDIES,             # enough to pool
    )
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
        complete=complete,
    )


@dataclass(frozen=True)
class NextAction:
    """The one action the Project page recommends."""

    key: str            # what to do; the page maps it to a handler
    label: str          # the button's text
    accession: str | None = None   # the study it applies to, if one


def next_action(p: ProjectProgress) -> NextAction | None:
    """The recommended next action for the project's state (ADR-020
    section 5), or None when no project is open.

    Once two studies are ready they can be pooled, so that comes before
    the atlas: the atlas is optional, and its labels only matter to DE
    that has not been run yet."""
    if not p.project_open:
        return None
    if p.n_studies < MIN_STUDIES:
        return NextAction("add_study", "Add study")
    if p.missing_data:
        a = p.missing_data[0]
        return NextAction("add_data", f"Add data to {a}", a)
    if p.unconfigured:
        a = p.unconfigured[0]
        return NextAction("open_scrna", f"Open {a} in scRNA", a)
    # Two ready studies can be pooled; the table shows any still behind.
    if p.n_ready >= MIN_STUDIES:
        return NextAction("continue_meta", "Continue to Meta-analysis")
    if p.has_atlas and not p.atlas.annotated:
        return NextAction("open_atlas", "Open atlas in scRNA", MASTER_ACCESSION)
    if p.has_atlas and p.atlas.unlabelled:
        return NextAction("propagate", "Propagate atlas labels", MASTER_ACCESSION)
    if p.not_analysed:
        a = p.not_analysed[0]
        return NextAction("open_de", f"Open {a} in DE", a)
    return None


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
