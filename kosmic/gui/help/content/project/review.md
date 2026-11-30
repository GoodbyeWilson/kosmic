# Review

Meta-analysis pools studies that have **DE results** and **pseudobulk
counts**. The Project page shows who has them, and sends you on to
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

Select a row and the **Status** on the study card's Overview says what it
needs, in order:

| Status | Do next |
|---|---|
| No data | Add data (Data step) |
| Raw only: convert in scRNA Load Data | Open it in single-cell analysis, Load Data |
| Samples and conditions not set | *Samples and conditions*: set sample, condition and roles |
| Needs DE and pseudobulk | Open it in differential expression and run Gene DE |
| Ready for meta-analysis | Nothing: it is offered in Meta-analysis |

The shared atlas is never "ready": it exists to be annotated, not
pooled, so it is not a row of the table.

## Subsets are what usually gets pooled

A full study's DE result is genome-wide across all its cells. What a
meta-analysis usually wants is DE *within one cell type* — endothelial
cells in each study, say — and that is what the scRNA **Subset** step
produces: a new study (`GSE183852_ECs`) with its own DE results. Those
subset rows, listed under their study, are what will tick here, and
what Meta-Analysis will offer.
The parent studies can sit at Processed indefinitely; that is normal.

## Continue to Meta-analysis

In the Review step and at the foot of the page, once two or more rows
are ready. It opens the
Meta-Analysis workspace on this project; Select Studies there offers
every study with DE results, and you choose which to pool.

The workflow's summary at the right of the steps and the status line at
the bottom left say the same thing in one line — `4 of 9 ready for meta-analysis`.
