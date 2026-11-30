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

![The Project page: header, stages, the studies table with the shared atlas under it, and the selected study's panel](img/project_page.png)

- The **header** names the page and shows how many studies are ready for
  meta-analysis.
- The **stages** under it are ticked when done. Ticks are computed from
  what is on disk, so they stay right if you change files outside
  KOSMIC. Click a stage for its help page.
- The **studies table** lists the project's studies and their subsets,
  with what each has: raw data, a processed dataset, DE results and
  pseudobulk counts. The chips above it filter it: all studies, studies
  without data, studies not yet analysed, and studies ready.
- The **shared atlas** section under the table is optional; see
  [Shared atlas](atlas.md).
- The panel on the right shows the **selected study**: its actions and
  its details.
- The **action bar** at the foot offers the one recommended next action
  for the project, and *Continue to Meta-analysis* once two studies are
  ready.

| Stage | What you do | Ticked when |
|---|---|---|
| [Add studies](studies.md) | Add each dataset as a study, named by its accession | at least two studies |
| [Import data](data.md) | Import or download data for each study | every study has a processed dataset |
| [Shared atlas](atlas.md) *(optional)* | Combine studies so cell types are annotated consistently | the atlas exists |
| Study analysis | Analyse each study in scRNA and DE | every study has DE results and pseudobulk counts |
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

*Open project folder* in the action bar opens this folder in the file
manager; *Open folder* in the study panel opens one study's folder.

Three kinds of folder look alike on disk:

- A **study** is one published dataset. It is what you add, import into,
  and analyse.
- The **shared atlas** (`_master`) is every study combined. It exists to
  be clustered and annotated once; it is never itself pooled, so it is
  not a row of the table but has its own section under it.
- A **subset** is one cell type carved out of a study (or of the atlas)
  by the scRNA *Subset* step. It becomes a study in its own right — with
  its own DE results — and it is usually the subsets, not the full
  studies, that go into the meta-analysis. In the table a subset follows
  the study it was cut from, marked *subset of GSE183852*.

KOSMIC reads which kind a folder is from the study's provenance record,
not from the folder name.

## The selected study

The row highlighted in the table is the selected study. The panel on the
right acts on it: *Add data* imports into it, *Samples and conditions*
opens it in scRNA Inspect, where its sample and condition columns are
set, and *Open in scRNA* and *Open in DE* open it, as does clicking
Single-cell analysis or Differential expression in the bar at the top
while this page is showing. No separate step is needed to make a study
active.

*Open in Figures* opens the Figures workspace on the selected study's
figures, drawn from its saved dataset and results. It does not make the
study active and loads nothing, so you can export the figures of any
study while another study stays open in scRNA or DE.

The **Active** chip marks the study the scRNA and DE workspaces are
currently holding. It follows your selection when you open one of them.

The panel's **Next step** box says what the selected study needs.
Broadly: a study with data but no conditions goes to **scRNA →
Inspect**; a study that has been through QC goes to **Differential
Expression**; once two or more studies have DE results, the action bar
offers *Continue to Meta-analysis*.
