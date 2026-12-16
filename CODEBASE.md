# KOSMIC codebase

KOSMIC is a PyQt6 desktop application for the analysis and comparison
of single-cell and single-nucleus RNA-seq datasets. The codebase is
divided into two layers: a Qt-independent analysis package and a
graphical user interface.

The core `kosmic/` package implements the analysis functionality —
data loading, quality control, clustering, cell-type annotation,
differential expression, meta-analysis and dataset integration. These
modules operate on standard Python objects such as AnnData and pandas
DataFrames and do not depend on the GUI. They can be used
programmatically.

The graphical interface is implemented in `kosmic/gui/`. It organises
KOSMIC's functionality into a set of workspaces for managing projects
and carrying out the stages of an analysis. GUI components call
functions from the core package rather than implementing analysis logic
themselves.

A KOSMIC project can contain multiple studies. Each study has its own
data, metadata, provenance and analysis results, while project-level
operations can act across several studies. The distinction between a
project, a study and the current workspace is central to the structure
of the application and is defined below.

Documentation for individual modules is in their docstrings and is
rendered in the Developer Reference section of the documentation site.

## Core concepts

**Project.** The top-level working directory for an analysis. A project
contains one or more study folders, and `meta_analysis/` and
`methods_comparison/` folders for project-level outputs. `AppWindow` holds the open project as
`current_project_dir`.

**Study.** One dataset within a project, stored as a folder named by
its accession. A study owns its raw import (`raw_data/`), its processed
AnnData file and provenance record (`processed_data/`), and its
analysis results (`results/`). Two further kinds of folder appear in a
project and are treated as studies by the application: the shared atlas
(`_master/`), produced by combining studies, and subsets, produced by
extracting cell types from a study or from the atlas. A subset's
provenance record points at its parent dataset; the kind of a folder is
determined from that record, not from its name.

**Workspace.** One major area of the application: Project, scRNA
Analysis, Differential Expression, Meta-Analysis, Methods Comparison or
Figures, plus the Home page. A workspace operates either on a single study (scRNA,
Differential Expression) or on the project as a whole (Project,
Meta-Analysis, Methods Comparison). Figures draws one study's figures, from the workspace
that holds it or else from its folder, and the project's meta-analysis
figures (ADR-014).

**Step.** One stage within a workspace. Steps are listed in the
workflow sidebar, have completion state, and are what F1 resolves to a
help page.

**Selected and active study.** The study highlighted in the Project
workspace's table is the selected study; it is what the Project
workspace's actions apply to. When a per-study workspace is opened from
the Project page, the selected study becomes the active study — the one
that scRNA Analysis and Differential Expression are currently holding
(`current_accession`). There is no separate user action for making a
study active.

## Repository structure

```
main.py                 AppWindow: top bar, workflow sidebar, page stack, output panel, status bar
config.toml             analysis defaults, bound to constants in kosmic/__init__.py
kosmic/                 the installable package
  paths.py              project and study folder layout
  manifest.py           per-study study.json (dataset identity and semantics)
  provenance.py         per-study provenance.json and methods.md
  project_workflow.py   the Project workspace's steps and their completion rules
  scrna/                loading, gene names, roles, QC, clustering, annotation
  de/                   pseudobulk DE, pathway scoring, enrichment, per-cell-type batch runs
  meta_analysis/        pooling methods, consensus, leave-one-out, permutation calibration
  comparison/           merged pseudobulk against meta-analysis: inputs, tables, saving (ADR-017, ADR-021)
  combine/              shared atlas: concatenation, gene merging, label propagation
  visualisation/        matplotlib figures; style.py writes every exported figure (ADR-009)
  reference/            bundled reference data (HGNC, MGI, MSigDB Hallmark, gene sets, markers, GO, GWAS, Olink)
  gui/                  the PyQt6 layer
    shared/             theme, widgets, page archetypes, top bar, workflow sidebar, plot widgets
    project/            Project workspace
    scrna/              scRNA Analysis workspace
    de_analysis/        Differential Expression workspace
    meta_analysis/      Meta-Analysis workspace
    comparison/         Methods Comparison workspace
    figure_export/      Figures workspace
    home/               Home page
    intake/             the Add Data dialog and import workers (opened from Project)
    combine/            the Combine and Propagate dialogs (opened from Project)
    help/content/       the user documentation, served by F1 and built into the website
tests/                  pytest suite
dev/                    benchmarks, simulations, screenshot capture, smoke drive (not shipped)
docs/                   architecture decision records
```

## Architectural boundaries

These rules are enforced by `tests/test_architecture.py`.

1. **The analysis package does not import Qt.** Nothing under `kosmic/`
   outside `kosmic/gui/` may import PyQt6.
2. **Shared GUI code does not import workspaces.** `kosmic/gui/shared/`
   provides widgets, page archetypes and the theme, and must not depend
   on any workspace package.
3. **Every page subclasses a page archetype.** Concrete pages inherit
   from `SimplePage`, `TabbedPage`, `SidebarPage`, `SidebarTabbedPage`
   or `ModeChooserPage` in `kosmic/gui/shared/widgets/` (Figures pages
   inherit from their own `FigurePage`).

Two further conventions are not enforced by tests but are relied on
throughout:

- All project and study paths are constructed through
  `kosmic/paths.py`. Other modules should not build these paths
  themselves.
- Every analysis stage records the parameters it ran with through
  `kosmic/provenance.py`. The provenance record is the only description
  of what was run; the Methods steps are rendered from it.

## Data flow between workspaces

The user selects a study in the Project workspace. Opening a per-study
workspace makes that study active, and the workspace loads the study's
processed AnnData file from `processed_data/`.

**scRNA Analysis** processes one study. Each step writes the updated
AnnData back to the study's processed file and records a provenance
stage.

**Differential Expression** operates on one study. When the workspace
is opened it first checks whether the scRNA workspace holds the same
study and whether that dataset is ready for differential expression
(sample and condition columns and roles set, normalised). It then reads
its own copy of the study from the processed file -- obs, var and one
count matrix -- and the scRNA workspace releases its copy; only a
dataset with no file is shared in memory. The count matrix is the
original counts, or the DecontX-corrected counts
(`layers['decontX_counts']`) when they are chosen on the Dataset page,
and `uns['counts_loaded_from']` records which. An atlas combined from each study's DecontX counts holds those counts as its own, with no layer; its `combine` provenance stage records the layer, and `uns['counts_combined_from']` carries it so the atlas's DE runs are named and filed as DecontX counts. Every DE step, pathway
score and export reads that matrix. The hand-off is one-way:
Differential Expression never modifies the scRNA workspace's state, and
writes to the study's file only an obs column it adds (Combine
Conditions). Results are written to the study's
`results/de_analysis/statistics/<counts>/` folder (ADR-015), where
`<counts>` is `original_counts` or the corrected layer's name
(`decontX_counts`), so runs on both counts are kept side by side. A
whole-study run is saved there as `{accession}_DE_{method}.csv`, and a
per-cell-type run in a folder for its cell type, with the run's `.json`
record, its pseudobulk count matrix and its significant genes beside the
table; the per-cell-type run's summary table is in the counts folder.
Each run records the significance rule it was made with (FDR and
minimum |log2FC|, Off by default), and the DE pages, Enrichment and the
DE figures start from that rule when the run is shown. Since ADR-017, a
run also records its gene filters (`filters`) and the genes its FDR
correction covered (`fdr_scope`).
`kosmic/paths.py` (`de_run_dir`, `de_output_dirs`) defines the layout;
results that earlier versions wrote directly in `statistics/` are still
read.
The workspace holds the study's gene DE runs and the one chosen in the
run bar above its pages (ADR-016): `DEWorkspace.cell_type_runs`,
`run_index` and the `run_changed` signal. Gene DE, Pathway DE,
Enrichment and Methods use that run. For a cell type's run, pathway
scoring and the expression views use only that cell type's cells
(`DEWorkspace.run_adata`, from the column in the run's record) and the
donor floors the run recorded. The analyses made on a run save their
outputs in `results/de_analysis/pathway_scoring/<counts>/` for a
whole-study run and `.../<counts>/<cell type>/` for a cell type
(`de_downstream_dir` in `kosmic/paths.py`); files that earlier versions
wrote directly in `pathway_scoring/` are read as the whole-study run's.
Their provenance stages record the run's cell type and counts.

**Meta-Analysis** operates on the project. It discovers each study's
differential expression results and pseudobulk files on disk, pools
them, and writes its outputs to the project's `meta_analysis/` folder.
It pools results made on one counts source, chosen on Select Studies,
and writes them under a folder for those counts (ADR-015):
`meta_analysis/<counts>/`, or `meta_analysis/unspecified_counts/` when
the selection includes an imported table or results whose counts were
not recorded. Inside it there is one subfolder per selection (ADR-007):
`<cell type>/` when the selected results are one cell type across
studies, `all_cells/` for whole-study results and `mixed/` when the
selection spans cell types. Each subfolder holds that selection's
result tables and its meta-analysis `provenance.json` and `methods.md`. It does not read anything from the
per-study workspaces in memory.

Pooled p-values can be calibrated by case–control permutation
(`kosmic/meta_analysis/cc_permutation.py`, ADR-018, ADR-019). Two engines
re-fit each study's own model on every shuffle. The exact engine,
`deseq2_exact`, runs `fit_deseq2_wald` in `kosmic/de/de_analysis.py`, the
function the DE workspace's `_run_deseq2` also calls. The fast engine,
`deseq2_vec`, fits the same model by array code over genes
(`kosmic/meta_analysis/vec_deseq2.py`, with scipy's L-BFGS-B driven in
lockstep by `vec_lbfgsb.py`, which checks at run time that scipy's private
interface still behaves as expected) and returns the same estimates in about
a fifth to a tenth of the time. Both shuffle the roles within the covariate groups of
the study's design, read the covariates from the pseudobulk file, and save
each permutation in the selection's `cc_permutation/` (exact) or
`cc_permutation_vec/` folder so a stopped run continues. The approximation,
`deseq2_fast` (`kosmic/meta_analysis/deseq2_fast.py`), is used where the
vectorised engine cannot run, by leave-one-study-out and by the pathway
permutation. Fisher, Stouffer, gwOP, WOP and the permutation null combine the
raw per-study `pvals`; vote counting and the direction counts use
`pvals_adj`.

**Figures** renders figures for one study, the active study or the one
opened with the Project page's *Open in Figures*, and for the project's
meta-analysis (ADR-014). Its pages read the study through one object,
`StudySource` (`kosmic/gui/figure_export/shared/study_source.py`): the
scRNA or DE workspace's data when that workspace holds the study,
otherwise the study's folder. From the folder it reads the processed
file in parts (below) and the DE outputs through `kosmic/de/saved.py`,
which lists a study's saved gene DE runs and reads each run's table and
its `.json` record (count source, gene sets, columns), and the pathway
scoring, fgsea, library GSEA and over-representation results from the
folder of the run chosen in its Run list (ADR-016). The DE workspace's
values are used only when its chosen run is the one shown. It
reads the Methods Comparison's saved tables under `methods_comparison/`
(`kosmic/comparison/saving.py`), opening on the ones the Methods
Comparison workspace shows (`ComparisonWorkspace.figure_inputs()`); the
Comparison figures draw those tables and compute nothing (ADR-021). It
reads the Meta-Analysis workspace only through
`MetaAnalysisWorkspace.figure_inputs()` (ADR-010): the pooled gene and
pathway tables of the latest runs, the studies' own DE tables for the
current selection and the Enrichment step's last runs on the pooled gene
list. When that workspace holds no run, `kosmic/meta_analysis/saved.py`
builds the same keys from a run saved under `meta_analysis/`, loading
each pooled study's table with the workspace's own loader
(`load_study_de`). The DE Genes by Study figure also reads every
study's saved per-cell-type DESeq2 table on the selection's counts
directly from the project (`kosmic/meta_analysis/across_studies.py`), so
it covers cell types that have no meta-analysis run.
Figures loads no matrix whole and starts no load in
another workspace, and it never writes a study's dataset file.

**Methods Comparison** operates on the project (ADR-017, ADR-021). One
run compares, for every cell type on a counts source, the genes called by
merged pseudobulk with the genes called by each meta-analysis method saved
for the cell type; the page shows one cell type at a time. Merged pseudobulk is a
single DESeq2 model on the shared atlas (`_master`).

- **Saved results only.** The workspace reads results the DE and
  Meta-Analysis workspaces saved; it fits, pools and corrects nothing. A
  method or cell type with no usable saved result is left out, and the
  page says why and where to make it.
- **Meta-analysis input.** Every run saved under `meta_analysis/` for the
  cell type that pooled the same studies as its newest run, with the FDR
  each saved (`kosmic/comparison/inputs.py`). The genes compared are the
  genes the newest run tested.
- **Merged pseudobulk input.** `_master`'s saved DE run for the counts
  and cell type, read only when its FDR was corrected over the
  meta-analysis genes. Its design is compared with the per-study designs
  plus `study`, after mapping each study's sex column to the atlas's
  `sex` (`kosmic/comparison/design.py`); differences are recorded and
  shown. It is never counted as a study.
- **Output.** `kosmic/comparison/tables.py` makes every table and
  `kosmic/comparison/saving.py` writes the tables of every cell type on a
  counts source to `methods_comparison/<counts>/`: CSV files with one row
  per cell type, `comparison.xlsx` (percentages as formulas),
  `params.json` (every input file with its modification time) and
  `provenance.json`. Each cell type's gene-level tables (`calls.csv`,
  `genes.csv`) and its `params.json` go to
  `methods_comparison/<counts>/cell_types/<cell type>/`.
- **Consumers.** Figure Export's Comparison figures draw the saved tables,
  and Study Agreement's **Significant by** reads the cell type's rows of
  `study_support.csv`. Their exports write the figure only.
- It does not change the Meta-Analysis workspace's results.

**Combine** is a dialog opened from the Project workspace. It reads the
selected studies' processed files, writes the shared atlas to
`_master/processed_data/`, and the atlas then appears in the project as
a study. Label propagation is a second dialog that writes atlas labels
into each study's processed file.

## Data contracts

**Raw counts are required and preserved.** Import accepts only a matrix
that passes two tests in `kosmic/scrna/load/matrices.py`: integer
values, and row sums that are consistent with the per-cell totals the
depositor recorded in `obs` (equal, or at or below for every cell; a
rescaled matrix such as SCT corrected counts is refused). The Seurat
route exports the `RNA` assay, never the default assay. A 10x matrix
that holds every whitelist barcode is the one exception to keeping
every barcode: `kosmic/scrna/load/large_10x.py` reads it in chunks and
keeps the barcodes that pass a UMI and gene threshold, recording the
rule in the 'load' provenance stage (ADR-013); an unfiltered 10x `.h5`
gets the same rule after it is read (`keep_cells`). A file holding
several samples is split by the tag in its cell names, or by the
barcode suffix of an aggregated run (`kosmic/scrna/load/samples.py`),
and the rule used is recorded in the same stage. ERCC spike-in rows are
removed on every import route (`kosmic/scrna/load/spike_ins.py`), with
the number removed recorded there too; they are not genes, and would
otherwise count toward cell totals, normalisation and differential
expression. Quality control
then stores the original counts in `adata.layers['counts']` before
normalising. That layer is the one copy of the counts a study keeps;
every reader resolves the counts through `kosmic/scrna/counts.py`
(`layers['counts']`, else `.raw` for files from older versions or other
tools, else `X` for a file QC has not touched). `X` is never subset to
highly variable genes, so `adata.var_names` is always the full gene
list.
Differential expression is computed from those counts, never from the
normalised matrix. DecontX writes its output to
`adata.layers['decontX_counts']` and leaves the originals unchanged; by
default it then removes the cells that fall below the study's recorded
QC minimums on the corrected counts (`qc_recheck` stage, ADR-011).
The one exception is a shared atlas that Combine built from the
studies' DecontX counts: its `layers['counts']` are those corrected
counts, and only the `combine` provenance stage
(`provenance.combined_counts_layer()`) says so (ADR-011).

Because the counts live in a layer, anndata's backed mode is not a cheap
read of a study: `read_h5ad(path, backed='r')` keeps only `X` on disk
and loads every layer, so it costs the whole counts matrix. Code that
needs only the cells, the shape or the gene names reads them through
`kosmic/scrna/load/h5ad_meta.py` (`read_obs`, `read_shape`,
`write_obs`) and `read_var_names` in `kosmic/scrna/load/gene_overlap.py`,
which touch nothing else. Figures reads a study in parts through the
same module (ADR-014): `read_figure_meta` (obs, var, uns and the
embeddings), `read_genes` (a few genes for every cell) and `read_cells`
(every gene for some cells), a chunk of the matrix at a time, with the
log-normalised values `kosmic/scrna/counts.py` gives on the loaded
study. Every save of a study's file goes through `save_h5ad`, which
shares a per-file readers-writer lock with these readers: on Windows a
file open for reading can be neither overwritten nor replaced, and a
reader that opened a file mid-save would read half of it. The DE workspace loads a study from disk
through `read_counts_adata` in the same module: obs, var and the counts
as `X`, never the normalised matrix, the embeddings or the graph, so a
study costs half of a full load there.

**One dataset in memory at a time.** When the DE workspace loads a
study from disk, the scRNA workspace releases the study it holds
(`ScRNAWorkspace.release_dataset`, which also clears every tab's
reference and the UMAP widget's), and the reverse when scRNA loads one
while DE holds a hand-loaded study (`main.py`). Setting the workspace's
`current_adata` to None is not a release: tabs keep their own
references, and a study stayed resident until the next one overwrote
them. Activating a study only loads it into the workspace that is on
screen: the scRNA Load Data step defers its automatic load while the
workspace is hidden (`download_tab._run_auto_detect`), and
`_activate_scrna` starts it when the workspace is opened; the DE
Dataset page does the same through its `on_activated` hook.

**The processed file holds the study's state.** Every workspace reads and writes
the study's `processed_data/*.h5ad`. Metadata that other workspaces
depend on — the sample and condition columns, the role of each
condition value, the sex column (recorded, or `sex_inferred` written by
the Inspect step from XIST and Y-gene expression), cell-type labels — is
stored in that file and in the study's `study.json` manifest, not in
application settings.

**Differential expression output.** Meta-Analysis requires, for each
study it pools, a `{accession}_DE_{method}.csv` and a
`{accession}_pseudobulk.csv` containing a `role` column. The role
column is how Meta-Analysis identifies disease and control samples. The
pseudobulk file's other leading columns, `condition`, `n_cells` and
`total_counts` (the donor's summed transcripts), are per-donor metadata.
The sample-level covariates of the DE run, such as `sex_inferred`, follow
`role` as `cov:<name>` columns (ADR-018); `load_pseudobulk` leaves them
out of the genes and `load_pseudobulk_covariates` reads them, returning
`None` for a file written before ADR-018. Every other column is a gene.
Which donors appear is decided once, by `profile_table` in
`kosmic/de/de_analysis.py`, from the cell-count and transcript-depth
floors.

**Subsets are studies.** Extracting a cell type in the scRNA Subset
step creates a new study folder whose provenance record's `source`
field points at the parent's processed file. Embeddings and clusterings
are not carried into the subset, because they were computed over the
full dataset.

**Subclusters are labels, not studies.** The Cluster step's focus mode
(ADR-008) gives one population of a study its own embedding and
clustering without making it a study. The population is a working
subset held in memory (`kosmic/scrna/cluster/subcluster.py`), and the
Annotate panel works on it through a `SubsetSource`, which never writes
the file. Applying the result writes `obs['leiden_sub']` and the changed
`obs['cell_type']` labels onto the study, matched by cell name, saves the
study and records a `subcluster` stage. It never changes `leiden` or the
study's embedding; re-running clustering removes `leiden_sub`, whose ids
name the previous clusters. Label propagation carries `leiden_sub` only
as `leiden_sub_atlas`, because its ids belong to the atlas's clusters.

**Provenance.** Study stages append to the study's record, so the
record is a lineage. Meta-analysis stages replace the previous entry
for the same stage, because a re-run overwrites its output file; so
does the manual-relabel stage, which lists the hand edits present in
the saved file. Each applied subclustering appends a `subcluster`
stage, and the methods document lists every one, because each refines a
different population; for other stages it reports the last run.
Propagating atlas labels adds a stage to each receiving study's record,
naming the atlas and the annotation and subclusterings the labels came
from.

## GUI state and navigation

- **Workspace state persists during navigation.** Each workspace owns
  its own dataset, results and step-completion state. Switching to
  another workspace must not reset the state of the workspace being
  left.
- **Views refresh on dataset version.** A workspace increments a
  version counter whenever its AnnData object changes. Each page
  compares that counter against the version it last rendered when it is
  activated, and refreshes if they differ. A page that does not follow
  this pattern will display stale data.
- **Step completion.** In the Project workspace, completion is derived
  from what exists on disk each time the project is scanned. In the
  scRNA and Differential Expression workspaces, completion is session
  state and resets when the active study changes.
- **The workflow sidebar reflects the visible workspace.** Its steps,
  completion indicators, the status line and the folder link are
  re-installed whenever a workspace is activated. Inactive workspaces
  must not modify them. The sidebar does not show files: KOSMIC manages
  them, and "Open study folder" (or "Open project folder") opens the
  folder in the file manager.
- **Selection versus active study.** See *Core concepts*. Navigating
  from the Project page to a per-study workspace adopts the selected
  study; navigating between two per-study workspaces keeps whatever
  study they already hold.

## Where to change what

| To change… | Look in |
|---|---|
| where a file lives within a project or study | `kosmic/paths.py` |
| an analysis default | `config.toml`, then the constant bound in `kosmic/__init__.py` |
| what is recorded for a stage | the `record_stage` call in that stage's worker or page |
| when a Project stage is done, and the Project page's next action | `kosmic/project_workflow.py` |
| what a scRNA or DE step considers complete | the workspace's `mark_step_complete` calls |
| the page F1 opens for a screen | the page's `help_id` and the matching file under `kosmic/gui/help/content/` |
| a screenshot in the documentation | re-run `dev/scripts/capture_help_screenshots.py` |
| a user-facing explanation | `kosmic/gui/help/content/` (serves both F1 and the website) |
| colours, fonts, widget styling | `kosmic/gui/shared/theme.py` |
| the layout of a dataset overview screen | `kosmic/gui/shared/widgets/dataset_overview.py` |

## Further documentation

- `CONTRIBUTING.md` — setting up, development conventions, Qt pitfalls, the PR process.
- The documentation site's Developer Reference — one page per module,
  generated from docstrings on every build.
- `docs/` — architecture decision records.
- `kosmic/gui/help/content/` — the user documentation.
