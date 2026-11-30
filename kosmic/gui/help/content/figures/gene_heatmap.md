# Gene Heatmap

Expression of a list of genes in every sample (donor), as a heatmap with
genes as rows and samples as columns.

## Genes

The **Genes** list offers, from the DE run shown:

- each pathway of the run's gene sets, when gene sets were chosen;
- **Top 20, 30, 50 or 100 by FDR**: the run's genes with the smallest
  adjusted p-value;
- **Leading edge: <gene set>**: the leading-edge genes of each gene set
  with FDR < 0.05 in the run's library GSEA (the DE workspace's
  Enrichment page), most significant first;
- **Genes listed below**: the genes typed in **Your genes**, separated by
  commas or spaces.

## Values

Each cell is the sample's mean log-normalised expression of the gene
(counts scaled to 10,000 per cell, then log1p), z-scored per gene across
samples. Only genes tested in Gene DE are shown, and samples with fewer
cells than the DE minimum are left out.

For a run on one cell type, only that cell type's cells are used, taken
from the cell-type column the run was made with.

## Sample order and colours

Samples are ordered control first, then disease; the grey strip under the
columns marks the group. The default colour map is blue-white-red, centred
on zero, so white is the gene's average across samples. **Min / Max
percentile** clip the colour scale; other colour maps can be chosen.
