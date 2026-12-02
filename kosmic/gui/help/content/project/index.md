# The Project overview

The Project overview (the tab after the current project, in the top bar) is where a project's
datasets are organised and prepared for analysis. A KOSMIC **project** is one cross-study analysis — for
example, a meta-analysis of human heart single-nucleus datasets
comparing dilated cardiomyopathy with non-failing donors.

Within a project, each published dataset is a separate **study**.
Studies are processed independently through the scRNA and Differential
Expression workspaces, and only then are their results pooled in
Meta-Analysis. Keeping them separate is deliberate: a meta-analysis
needs per-study results, and combining raw data first would throw that
away.

Projects themselves are started, opened and switched on **Home** (the
first tab in the top bar, or the KOSMIC logo): **New project…**, **Open
project…** and your recent projects. KOSMIC opens on Home. Going to Home
leaves the open project open. **Current project**, next to Home, names
the open project; click it to switch, open or create one from anywhere,
and its **All projects…** goes to Home.

## The page

![The Project overview: the project's name, the studies table, the shared atlas line, and where the project stands](img/project_page.png)

- At the top, the project's **name** and how many studies and subsets
  it has.
- **Studies**: *Add study*, and the *…* menu (*Refresh*, *Open project
  folder*). The chips above the table filter it: all studies, studies
  without data, studies not yet analysed, and studies ready. The table
  lists the studies and, under each, its subsets, with what each has: raw
  data, a processed dataset, DE results and pseudobulk counts. Its
  **Status** says *Active*, *Ready*, *Needs data* or *Not analysed*.
- **Shared atlas**: its UMAP, if one was saved from Figures; its cells,
  the genes its studies share, its number of cell types, the studies it
  was made from, and whether its cell-type labels are named and copied to
  the studies. *Manage atlas* rebuilds it, copies its labels to the
  studies, or opens it. Before it is built, the section says what an atlas
  is for and offers *Create atlas*. Nothing is computed to fill it: it
  shows what the atlas's files already hold. See [Shared atlas](atlas.md).
- At the foot, **Suggested next**: up to three steps the project's state
  allows (for example *Add data to GSE183852*, *Compare groups on the
  atlas*, *Meta-analysis*). They are suggestions, not a required order.

## A study's menu

Right-click a row, or use the *…* at its end:

| Item | What it does |
|---|---|
| Open in single-cell analysis | Opens the study there (it becomes the active study) |
| Open in differential expression | The same, in DE |
| Open results and figures | Figures on the study's saved results; nothing is loaded and the active study does not change |
| Samples and conditions… | scRNA Inspect, where its sample and condition columns are set |
| Add data | Import a file, download from GEO, or assemble from parts; see [Import data](data.md) |
| Details… | The study's dataset, data, sample and condition mapping, and what it still needs (also a double-click on the row) |
| Open folder | The study's folder in the file manager |
| Remove study… | Deletes its folder, after asking |

## What is suggested next

What is missing comes first: data for a study that has none, then the
samples and conditions of a study that has none set. Then what the
project can go on to: naming the atlas's cell types, or copying them to
the studies; comparing the groups in a study not yet analysed; comparing
the groups on the atlas, once its cell types are named; and
Meta-analysis, once two studies have differential expression results.
One study is a project too, and the atlas is optional; nothing is
suggested only to lead to meta-analysis. Each study's own analysis is
described in [Study analysis](analysis.md).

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

Three kinds of folder look alike on disk:

- A **study** is one published dataset. It is what you add, import into,
  and analyse.
- The **shared atlas** (`_master`) is every study combined. It exists to
  be clustered and annotated once; it is never itself pooled, so it is
  not a row of the table but has its own line under it.
- A **subset** is one cell type carved out of a study by an earlier
  version of KOSMIC. It is listed as a study of its own, after the study
  it was cut from and marked *subset of GSE183852*. KOSMIC no longer
  makes subsets: DE runs per cell type within a study instead.

KOSMIC reads which kind a folder is from the study's provenance record,
not from the folder name.

The **Active** status marks the study the scRNA and DE workspaces are
currently holding. It follows your choice when you open a study in one
of them.
