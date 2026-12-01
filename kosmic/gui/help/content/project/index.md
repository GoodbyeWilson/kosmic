# The Overview

The Overview (the first tab in the top bar) is where a project's
datasets are organised and prepared for analysis. A KOSMIC **project** is one cross-study analysis — for
example, a meta-analysis of human heart single-nucleus datasets
comparing dilated cardiomyopathy with non-failing donors.

Within a project, each published dataset is a separate **study**.
Studies are processed independently through the scRNA and Differential
Expression workspaces, and only then are their results pooled in
Meta-Analysis. Keeping them separate is deliberate: a meta-analysis
needs per-study results, and combining raw data first would throw that
away.

Projects themselves are started, opened and switched on **Home** (click
the KOSMIC logo): **New project…**, **Open project…** and your recent
projects. KOSMIC opens on Home when no project is open. The project menu
after the logo (the open project's name) does the same from anywhere,
and its **All projects…** goes to Home.

## The page

![The Overview: the project's name, the studies table, the shared atlas line, and where the project stands](img/project_page.png)

- At the top, the project's **name** and one line: how many studies and
  subsets it has, and whether it has a shared atlas.
- **Studies**: *Add study*, and the *…* menu (*Refresh*, *Open project
  folder*). The chips above the table filter it: all studies, studies
  without data, studies not yet analysed, and studies ready. The table
  lists the studies and, under each, its subsets, with what each has: raw
  data, a processed dataset, DE results and pseudobulk counts. Its
  **Status** says *Active*, *Ready*, *Needs data* or *Not analysed*.
- **Shared atlas**: one line with its size, the genes the studies share,
  and whether its labels are on the studies. *Manage* rebuilds it,
  propagates its labels, or opens it. See [Shared atlas](atlas.md).
- At the foot, **where the project stands**, with the one recommended
  next action (for example *Add data to GSE183852*), or *Continue to
  meta-analysis* once two studies are ready.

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

## What the next action is

It follows the project through: add studies until there are two, add
data to the first study without any, set the samples and conditions of a
study that has none, then, once two studies are ready, continue to
Meta-analysis. If you built a shared atlas and fewer than two studies are
ready, it asks you to annotate the atlas and propagate its labels before
running DE. Each study is analysed on its own first; see
[Study analysis](analysis.md).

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
- A **subset** is one cell type carved out of a study (or of the atlas)
  by the scRNA *Subset* step. It becomes a study in its own right — with
  its own DE results — and it is usually the subsets, not the full
  studies, that go into the meta-analysis. In the table a subset follows
  the study it was cut from, marked *subset of GSE183852*.

KOSMIC reads which kind a folder is from the study's provenance record,
not from the folder name.

The **Active** status marks the study the scRNA and DE workspaces are
currently holding. It follows your choice when you open a study in one
of them.
