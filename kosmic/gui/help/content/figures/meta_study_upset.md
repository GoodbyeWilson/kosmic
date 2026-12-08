# Study UpSet

The genes each study of a gene meta-analysis calls significant, and how
the studies' calls overlap, as an UpSet plot. It shows which genes only
one study finds and which several studies find together.

A study calls a gene when its adjusted p-value (FDR) is below 0.05, in
the direction of its log2 fold change. Only the genes of the chosen
meta-analysis run are counted, and the calls come from the studies' own
DE tables.

Each column is one combination of studies, marked by the filled dots
below it. The bar above a column is the number of genes called by
exactly those studies and by none of the others, so each gene is counted
in one column only. The bars on the left are the number of genes each
study calls.

## Options

**Genes** chooses the direction:

- **Up-regulated** and **Down-regulated**: the genes each study calls in
  that direction (higher or lower in the disease group), in red or blue.
- **Any direction**: both. A gene called up in some studies and down in
  others is counted once among the up-regulated genes and once among the
  down-regulated ones, so a column never mixes the two.

The three views share one column order, that of **Any direction** (the
most studies first, then the most genes), so a column is the same
combination of studies in each and the three can be placed one above
another. A combination with no genes in one direction keeps its empty
column.

The figure reads each pooled study's DE table from the project, so it is
unavailable when one of them is not in the project.

## Export

Exporting also writes a CSV next to the figure with every gene a study
calls in the direction shown: the direction and the studies calling it.

The plot follows the UpSet design of Lex et al. (2014) and the
conventions of the R package UpSetR (Conway et al., 2017). See
[Study agreement](meta_vote_levels.md) for the number of genes by how
many studies agree.
