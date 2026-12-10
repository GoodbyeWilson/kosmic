# Study agreement

How many studies of a gene-level meta-analysis call each gene significant
in the same direction, in the cell type chosen above the figure list.
Every saved analysis of a cell type gives the same levels: they use the
studies' calls, not the pooled result. Only the **Significant by**
hatching depends on the methods.

## Vote levels

Each bar is a level: the number of studies that call a gene significant
(study FDR < 0.05) in the same direction, from 0 of k to k of k, split
into up-regulated (red) and down-regulated (blue). Genes called up in one study and down in another form a
separate grey **conflict** bar, as do genes no study calls (0 of k).

The levels come from the per-study calls that every gene-level run
records, so the figure is available after any gene-level run, with or
without vote counting.

**Significant by** chooses the genes that the meta-analysis calls
significant (FDR < 0.05): one pooling method of the run, such as REML, or a
combination of them, such as REML + Stouffer. A gene counts for a
combination only when every method in it calls the gene significant, the
rule of the methods' consensus; a method that did not test the gene does
not call it. The list holds the methods of the run chosen under
**Analysis**, and every combination of them; choose a run with several
methods, such as REML, SumRank and Stouffer, to combine them. It is
**None** by default. The genes are hatched in each bar.

## Export

Exporting also writes a CSV next to the figure with the counts per level:
up, down, total and, with a method chosen, the significant genes.

[Study agreement by cell type](meta_vote_levels_by_cell_type.md) draws the
vote levels for every cell type at once. [Direction
agreement](meta_direction_agreement.md) takes the genes significant in one
study only and asks whether the other studies change them in the same
direction.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
