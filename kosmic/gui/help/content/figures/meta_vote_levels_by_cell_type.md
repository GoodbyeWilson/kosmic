# Study agreement by cell type

The [study agreement](meta_vote_levels.md) of every cell type at once: one
bar per cell type, each split into the vote levels as a percentage of its
genes. [Direction agreement by cell
type](meta_direction_agreement_by_cell_type.md) draws the other agreement
figure in the same way.

The bars come from the project's saved runs on the same counts as the cell
type chosen above the figure list, one per cell type (the mixed selection is
left out), each pooling the same number of studies. The levels do not
depend on the pooling methods, and **Significant by** reads each cell type's
saved Methods Comparison, so the **Analysis** list is hidden on this page. Cell types are ordered by the nuclei each analysed, most first: the
cells in the studies' pseudobulk donor tables. The figure is available when
a cell type with a saved run is chosen above the figure list.

## Vote levels

A bar is all the genes of the cell type's run, from 0 of k
(significant in no study) to k of k, followed by the conflict genes as
**Opposite directions**. Each segment of at least 4% of its bar is labelled
with its percentage; the numbers of genes, and the percentages of the
narrower segments, are in the exported table.

**Significant by** chooses genes that a method calls significant (FDR <
0.05). The list holds the methods and combinations of the cell types' saved
[Methods Comparisons](../comparison/index.md), merged pseudobulk among them
when a comparison read a merged run (see [study
agreement](meta_vote_levels.md) for how the list is made). With a method
chosen, each bar is the genes the method calls significant, as a
percentage by vote level, read from the cell type's `study_support.csv`:
the 0 of k segment is the genes the method calls significant although no
study does on its own. **Opposite directions** is drawn only when the
method calls such a gene in some cell type. The method is named under the
figure. A cell type without a saved comparison holding the method, or whose
comparison pooled other studies, is left out and named under the title.

## Export

The save dialog opens in `meta_analysis/<counts>/All_Cell_Types/`, beside
the cell types' folders rather than in the folder of the cell type chosen.
The folder is created on the first export.

With **None** chosen, exporting also writes a CSV next to the figure. It has one row per cell type, with the genes of
its run (`genes`) and the genes significant in at least one study
(`significant`). Each level then has the number of genes (`3/5 n`) and its
percentage. The levels run from 0 of k to k of k followed by `conflict`,
and their numbers add up to the run's genes. Each level is given as a
percentage of the run's genes, as the bars show it (`3/5 % of genes`), and
every level but 0 of k also as a percentage of the genes significant in at
least one study (`3/5 % of significant`); `significant % of genes` gives
the share significant in at least one study.

With a method chosen under **Significant by**, exporting saves the figure
only. Its numbers are in the Methods Comparison's tables in
`methods_comparison/<counts>/`: `study_support.csv`, and the workbook
`comparison.xlsx`, whose *Vote levels* sheet and one sheet per method give
every option for every cell type.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
