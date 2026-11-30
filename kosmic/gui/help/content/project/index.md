# The Project workspace

The Project workspace is where datasets are organised and prepared for
analysis. A KOSMIC **project** is one cross-study analysis — for
example, a meta-analysis of human heart single-nucleus datasets
comparing dilated cardiomyopathy with non-failing donors.

Within a project, each published dataset is a separate **study**.
Studies are processed independently through the scRNA and Differential
Expression workspaces, and only then are their results pooled in
Meta-Analysis. Keeping them separate is deliberate: a meta-analysis
needs per-study results, and combining raw data first would throw that
away.

The Project workspace is one page. From it you add studies, get data
into them, see how far each has got, and check they are ready to pool.
With no project open it shows the welcome page: open a project, create
one, or pick a recent one. The project menu at the top right of the
window does the same from anywhere.

## The page

![The Project page: the workflow with the selected step's guidance, the studies table, and on the right the selected study and the shared atlas](img/project_page.png)

- The **workflow** under the header has six steps. Each is ticked when
  done; ticks are computed from what is on disk, so they stay right if
  you change files outside KOSMIC. The next step to do has a blue
  number.
- **Click a step** to show its guidance just below: what the step is
  for, where the project stands on it, and its buttons. When a project
  opens, the first step not yet done is shown. *Help on this step* opens
  the step's help page.
- The **studies table** lists the project's studies and their subsets,
  with what each has: raw data, a processed dataset, DE results and
  pseudobulk counts. Its **Status** column says *Active*, *Ready*, *Needs
  data* or *Not analysed*. The chips above it filter it.
- On the right, the **selected study**: its details (Overview, Data,
  Mapping), its next steps, and the workspaces to open it in. *More*
  holds Add data, Open folder and Remove.
- Below it, the **shared atlas**, if you built one: its size, the genes
  the studies share, and how many studies carry its labels. See
  [Shared atlas](atlas.md).
- The **foot** says where the project stands and offers the one
  recommended next action, or *Continue to meta-analysis* once two
  studies are ready.

| Step | What you do | Ticked when |
|---|---|---|
| [Project](project.md) | Open or create the folder for this analysis | a project is open |
| [Studies](studies.md) | Add each dataset as a study, named by its accession | at least two studies |
| [Data](data.md) | Import or download data for each study | every study has a processed dataset |
| [Shared atlas](atlas.md) *(optional)* | Combine studies so cell types are annotated consistently | the atlas exists |
| [Study analysis](analysis.md) | Analyse each study in scRNA and DE | every study has DE results and pseudobulk counts |
| [Review](review.md) | Check the studies are ready to pool | at least two studies or subsets have DE results and pseudobulk counts |

The recommended next action follows the same order: add studies until
there are two, add data to the first study without any, set the samples
and conditions of a study that has none, then (once two studies are
ready) continue to Meta-analysis. If you built an atlas and fewer than two
studies are ready, it asks you to annotate the atlas and propagate its
labels before running DE.

## What is in a project folder

```
my_project/
  GSE183852/            a study
    raw_data/           files as imported — h5ad, Seurat .rds, matrices
    processed_data/     the working h5ad KOSMIC produces and analyses
    results/            DE tables, pathway scoring, figures
  GSE298023/            another study
  _master/              the shared atlas, if you built one
  GSE183852_ECs/        a subset — endothelial cells cut from GSE183852
  meta_analysis/        cross-study output
```

*Open project folder* (in the Project step, or the *…* menu by the
studies table) opens this folder in the file manager; *More › Open
folder* in the study card opens one study's folder.

Three kinds of folder look alike on disk:

- A **study** is one published dataset. It is what you add, import into,
  and analyse.
- The **shared atlas** (`_master`) is every study combined. It exists to
  be clustered and annotated once; it is never itself pooled, so it is
  not a row of the table but has its own card and its own step.
- A **subset** is one cell type carved out of a study (or of the atlas)
  by the scRNA *Subset* step. It becomes a study in its own right — with
  its own DE results — and it is usually the subsets, not the full
  studies, that go into the meta-analysis. In the table a subset follows
  the study it was cut from, marked *subset of GSE183852*.

KOSMIC reads which kind a folder is from the study's provenance record,
not from the folder name.

## The selected study

The row highlighted in the table is the selected study. Its card on the
right acts on it: *Single-cell analysis* and *Differential expression*
open it there, as does clicking those tabs at the top while this page is
showing; *Samples and conditions* opens it in scRNA Inspect, where its
sample and condition columns are set; *More › Add data* imports into it.
The Data and Study analysis steps' buttons act on it too. No separate step
is needed to make a study active.

*Results and figures* opens the Figures workspace on the selected study's
figures, drawn from its saved dataset and results. It does not make the
study active and loads nothing, so you can export the figures of any
study while another study stays open in scRNA or DE.

The **Active** chip marks the study the scRNA and DE workspaces are
currently holding. It follows your selection when you open one of them.

The card's **Next steps for this study** ticks what the selected study
has done: data, samples and conditions, QC with DE and pseudobulk, and
inclusion in the meta-analysis.
