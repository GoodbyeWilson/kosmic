# Direction agreement

The genes significant in one study only, in the cell type chosen above the
figure list, by how many of the other studies change them in the same
direction: from 0 of k−1 to k−1 of k−1. The gene is not significant in
those other studies, since it is significant in one study only, so the
direction there is the sign of a log2 fold change below the significance
threshold. Each bar is split by the gene's direction in the study where
it is significant. A single study's finding that most other studies share,
below their significance threshold, is a different result from one they do
not share.

These genes are the 1 of k level of the [study agreement](meta_vote_levels.md)
figure. A study calls a gene as for the vote levels: study FDR < 0.05 and a
non-zero log2 fold change. The direction in another study is the sign of
its log2 fold change. The genes counted are the genes the cell type's
meta-analysis tested. Only genes with a fold change in every study are
counted, so each has the same number of other studies; the number of any
others is given under the title.

The figure reads the studies' DE tables, so it is unavailable when a
study's table is not in the project. The figure does not depend on the
pooling method: every saved analysis of a cell type tests the same genes
and gives the same figure. The **Analysis** list is therefore hidden on
this page, and the figure has no **Significant by** list.

## Export

Exporting also writes a CSV next to the figure with the counts per level:
up, down and total, where up and down are the gene's direction in the
study where it is significant.

[Direction agreement by cell type](meta_direction_agreement_by_cell_type.md)
draws the same counts for every cell type at once.
