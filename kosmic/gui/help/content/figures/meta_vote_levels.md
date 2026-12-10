# Study agreement

How many studies of a gene-level meta-analysis call each gene significant
in the same direction, in the cell type chosen above the figure list.
Every saved analysis of a cell type gives the same levels: they use the
studies' calls, not the pooled result. Only the **Significant by**
hatching depends on the methods, and its list holds every method saved for
the cell type, so the **Analysis** list is hidden on this page.

## Vote levels

Each bar is a level: the number of studies that call a gene significant
(study FDR < 0.05) in the same direction, from 0 of k to k of k, split
into up-regulated (red) and down-regulated (blue). Genes called up in one study and down in another form a
separate grey **conflict** bar, as do genes no study calls (0 of k).

The levels come from the per-study calls that every gene-level run
records, so the figure is available after any gene-level run, with or
without vote counting.

**Significant by** chooses the genes that the meta-analysis calls
significant (FDR < 0.05): one pooling method, such as REML, or a
combination of them, such as REML + Stouffer. A gene counts for a
combination only when every method in it calls the gene significant, the
rule of the methods' consensus; a method that did not test the gene does
not call it. The list holds every pooling method saved for the cell type,
from any of its runs that pooled the same studies, and every combination
of them. Vote counting is not in the list: it is a rule whose genes are
whole levels of the figure. A method run with calibrated p-values gives
other FDRs than with analytical ones, so it is listed with its calibration,
as in **REML (calibrated)**, and is combined only with methods of the same
calibration. The list is **None** by default. The genes are hatched in each
bar.

**Merged pseudobulk** follows the methods in the list when the project has
a merged pseudobulk run for the cell type: the DESeq2 run on the combined
atlas (`_master`) in Differential expression > Gene DE, with "Per cell
type: only the genes its meta-analysis tested" ticked (see [the merged
pseudobulk design](../comparison/index.md#the-merged-pseudobulk-design)).
With it chosen, the hatched genes are those the merged run calls
significant (FDR < 0.05) among the genes the meta-analysis tested; a gene
the merged run did not test is not counted. A merged run whose FDR was
corrected over every gene is not offered, because its FDR and the pooling
methods' FDRs would have different denominators. Merged pseudobulk is not
combined with the pooling methods, and it is not counted as a study in the
levels, because the atlas holds every study's nuclei.

## Export

Exporting also writes a CSV next to the figure with the counts per level:
up, down, total and, with a method or merged pseudobulk chosen, the
significant genes.

[Study agreement by cell type](meta_vote_levels_by_cell_type.md) draws the
vote levels for every cell type at once. [Direction
agreement](meta_direction_agreement.md) takes the genes significant in one
study only and asks whether the other studies change them in the same
direction.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
