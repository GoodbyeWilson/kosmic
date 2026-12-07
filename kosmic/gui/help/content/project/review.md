# Review

Meta-analysis pools studies that have **DE results** and **pseudobulk
counts**. The Project overview shows who has them, and sends you on to
Meta-Analysis once two do.

## The table as a progress view

Each row's ticks say what exists on disk for that study:

| Column | Meaning |
|---|---|
| Raw | something in `raw_data/` |
| Processed | a working h5ad in `processed_data/` |
| DE | a differential-expression table in `results/de_analysis/` |
| Pseudobulk | the per-sample count matrix DE was run on |
| Conditions | the roles you assigned in Inspect — `2 (control, disease)` |
| Modified | last change to the study folder |

Reading left to right, a row tells you where a study stopped. Raw but
not Processed: the import did not finish. Processed with no Conditions:
Inspect has not been done. Processed and Conditions but no DE: it is
ready for the Differential Expression workspace.

The chips above the table — *All*, *Without data*, *Not analysed*,
*Ready* — show one group at a time, with counts. They only narrow the
table: *Ready (5)* means five rows.

## What each study needs

A study's **Details…** (in its menu, or a double-click on its row) says
what it needs, in order:

| Status | Do next |
|---|---|
| No data | Add data |
| Raw only: convert in scRNA Load Data | Open it in single-cell analysis, Load Data |
| Samples and conditions not set | *Samples and conditions*: set sample, condition and roles |
| Needs DE and pseudobulk | Open it in differential expression and run Gene DE |
| Ready for meta-analysis | Nothing: it is offered in Meta-analysis |

The shared atlas is never "ready": it exists to be annotated, not
pooled, so it is not a row of the table.

## DE per cell type is what usually gets pooled

A full study's DE result across all its cells is rarely what a
meta-analysis wants; it wants DE *within one cell type* — endothelial
cells in each study, say. Differential Expression runs the contrast once
per cell type within each study, and Meta-Analysis offers each cell type
the studies share.

## Meta-analysis

Once two or more rows are ready, *Meta-analysis* is among the steps
suggested at the foot of the page (the top bar's Meta-analysis tab works
too). It opens the Meta-Analysis workspace on this project; Load Data
there offers every study with DE results, and you choose which to pool.

The status line at the bottom left gives the count in one line —
`9 studies · 4 with differential expression results`.
