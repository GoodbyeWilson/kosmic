# Study agreement

How many studies of a gene-level meta-analysis call each gene significant
in the same direction, in the cell type chosen above the figure list.
Every saved analysis of a cell type gives the same levels: they use the
studies' calls, not the pooled result. Only the **Significant by**
hatching depends on the methods, and its list comes from the cell type's
saved Methods Comparison, so the **Analysis** list is hidden on this page.

## Vote levels

Each bar is a level: the number of studies that call a gene significant
(study FDR < 0.05) in the same direction, from 0 of k to k of k, split
into up-regulated (red) and down-regulated (blue). Genes called up in one study and down in another form a
separate grey **conflict** bar, as do genes no study calls (0 of k).

The levels come from the per-study calls that every gene-level run
records, so the figure is available after any gene-level run, with or
without vote co**Significant by** chooses genes that a method calls significant (FDR <
0.05), hatched in each bar. The list and the numbers come from the cell
type's saved [Methods Comparison](../comparison/index.md), from its
`study_support.csv`; this page counts no method's genes itself. The list
holds each method the comparison read, such as REML, and each combination
of pooling methods, such as REML + Stouffer, in which every method must
call the gene significant. A method run with calibrated p-values is listed
with its calibration, as in **REML (calibrated)**, and is combined only
with methods of the same calibration. Vote counting is not in the list: it
is a rule whose genes are whole levels of the figure. The list is **None**
by default.

**Merged pseudobulk** is in the list when the comparison read a merged
pseudobulk run for the cell type: the DESeq2 run on the combined atlas
(`_master`), its FDR corrected over the genes the meta-analysis tested (see
[What is read](../comparison/index.md#what-is-read)). It is not combined
with the pooling methods, and it is not counted as a study in the levels,
because the atlas holds every study's nuclei.

With no Methods Comparison saved for the cell type, or one that pooled
other studies than the run shown, **Significant by** lists only **None**,
and its tooltip says to run Methods Comparison.

## Export

With **None** chosen, exporting also writes a CSV next to the figure with
the counts per level: up, down and total. With a method chosen, exporting
saves the figure only: its numbers are in the comparison's
`study_support.csv` and `comparison.xlsx`.

 genes.

[Study agreement by cell type](meta_vote_levels_by_cell_type.md) draws the
vote levels for every cell type at once. [Direction
agreement](meta_direction_agreement.md) takes the genes significant in one
study only and asks whether the other studies change them in the same
direction.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
