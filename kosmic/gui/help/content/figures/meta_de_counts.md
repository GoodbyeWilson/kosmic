# DE genes by study

The number of genes each study calls differentially expressed in each
cell type, as a heatmap: one row per cell type, one column per study.
It shows how far the studies differ in what they detect before any of
their results are pooled.

The figure reads every study's saved DESeq2 results on the counts of the
cell type chosen above the figure list (for example decontX counts). It
includes every cell type with per-study DE on those counts, whether or
not a meta-analysis has been run for it. A study with no result for a
cell type has a grey cell marked with a dash. The atlas (`_master`) is
not a study and is not shown.

Cell types are ordered by the nuclei they were analysed from over all
studies, most first (the cells in each result's pseudobulk donor table).
Studies are in the order of the chosen meta-analysis run, followed by
any others by name.

## Options

**Show** chooses what is counted for each study and cell type:

- **Significant genes**: genes with an adjusted p-value (FDR) below 0.05
  and a non-zero log2 fold change.
- **Up-regulated** and **Down-regulated**: the significant genes with a
  positive or a negative log2 fold change (higher or lower in the disease
  group).
- **Genes tested**: genes with an adjusted p-value. DESeq2 gives no
  adjusted p-value to genes removed by its independent filtering.

**Write the number in each cell** prints the count on the heatmap.

## Export

Exporting also writes a CSV next to the figure with, for every study and
cell type, the genes tested, significant, up and down, and the nuclei
analysed.

See [Study agreement](meta_vote_levels.md) for how far the studies agree
on each gene.
