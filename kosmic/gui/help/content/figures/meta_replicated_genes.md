# Replicated genes

Each study's log2 fold change for the genes that most studies call
significant in the same direction, as a heatmap: one row per gene, one
column per study, red for up-regulated and blue for down-regulated in the
disease group. It shows which changes the studies find in common and how
large each study finds them.

A gene is on the list when at least the chosen number of studies call it
significant (study FDR < 0.05, non-zero log2 fold change) in one
direction and no study calls it significant in the other. This is the
vote-counting rule; no pooling method is used. Only the genes of the
chosen meta-analysis run are considered, and the fold changes come from
the studies' own DE tables. A study with no fold change for a gene has a
grey cell marked with a dash.

The number of genes on the list is given under the heatmap.

## Options

- **Significant in at least**: the number of studies that must call a
  gene significant in the same direction. It starts at one fewer than
  the studies in the run.
- **Genes per direction**: the number of up-regulated and of
  down-regulated genes shown. Genes called by the most studies come
  first; among those, the genes with the largest median log2 fold change
  across the studies.
- **Genes**: type gene names, separated by commas or spaces, to show
  those genes in that order instead. Typed genes that are not on the list
  are named under the heatmap.
- **Colour limit**: the log2 fold change at the ends of the colour scale.
  **Auto** uses the largest absolute value shown, rounded up to a whole
  number.

The figure reads each pooled study's DE table from the project, so it is
unavailable when one of them is not in the project.

## Export

Exporting also writes a CSV next to the figure with every gene on the
list: its direction, the number of studies calling it, its median log2
fold change, each study's log2 fold change and whether the figure shows
it.

See [Study agreement](meta_vote_levels.md) for the number of genes at
each level of agreement.
