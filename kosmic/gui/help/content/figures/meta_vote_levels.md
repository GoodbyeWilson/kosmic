# Study agreement

How far the studies of a gene-level meta-analysis agree on each gene's
direction of change. **Show** chooses between two views, and **Cell
types** between the cell type chosen above the figure list and all cell
types at once. Every saved analysis of a cell type gives the same
agreement figures: they use the studies' calls, not the pooled result.
Only the **Significant by** hatching depends on the methods.

## Vote levels

Each bar is a level: the number of studies that call a gene significant
(study FDR < 0.05) in the same direction, from 0 of k to k of k, split
into up-regulated (red) and down-regulated (blue). Genes called up in one study and down in another form a
separate grey **conflict** bar, as do genes no study calls (0 of k).

The levels come from the per-study calls that every gene-level run
records, so the figure is available after any gene-level run, with or
without vote counting.

**Significant by** hatches, in each bar, the genes that one pooling
method of the run calls significant (FDR < 0.05), for example REML. It
lists the methods of the run currently open in the Meta-Analysis
workspace; run REML, or REML with vote counting, to choose it. It is
**None** by default, and applies to the vote levels of one cell type only.

## Direction agreement

The genes significant in one study only (the 1 of k level above), by how
many of the other studies change them in the same direction, whether or
not the change is significant there: from 0 of k−1 to k−1 of k−1. Each
bar is split by the gene's direction in the study where it is
significant. A single study's finding that most other studies share,
below their significance threshold, is a different result from one they
do not share.

A study calls a gene as for the vote levels (study FDR < 0.05 and a
non-zero log2 fold change). Only genes with a fold change in every study
are counted, so each has the same number of other studies; any others are
named under the title. The figure reads the studies' DE tables, so it is
unavailable when a study's table is not in the project.

## All cell types

One bar per cell type, each split into the levels as a percentage of its
genes: for vote levels, the genes significant in at least one study (the
conflict genes first, as **Opposite directions**); for direction
agreement, the genes significant in one study only. The number of those
genes is in brackets after the cell type.

The bars come from the project's saved runs with the same analysis
(methods, calibration and counts) as the one chosen, one per cell type (the mixed
selection is left out), and pooling the same number of studies. Cell
types are ordered by the nuclei each analysed, most first: the cells in
the studies' pseudobulk donor tables. Choose a saved cell type above the
figure list to use it.

## Export

Exporting also writes a CSV next to the figure with the counts: per level
for one cell type (up, down, total and, with a method chosen, the
significant genes), or per cell type and level for all cell types.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
