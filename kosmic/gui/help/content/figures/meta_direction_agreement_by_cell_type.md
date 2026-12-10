# Direction agreement by cell type

The [direction agreement](meta_direction_agreement.md) of every cell type
at once: one horizontal bar per cell type, each the genes significant
(study FDR < 0.05) in one study only, split by how many of the other
studies change them in the same direction. The gene is not significant in
those other studies, so the direction there is the sign of a log2 fold
change below the significance threshold. The levels run from 0 to k−1, the other studies; the
more of them agree, the darker the segment. Each segment of at least 4% of
its bar is labelled with its percentage, and a note under the axis states
what each bar counts.

The bars come from the project's saved runs on the same counts as the run
chosen under **Analysis**, one per cell type (the mixed selection is left
out). For each cell type the figure uses its run with the same analysis
(methods and calibration) when there is one, and otherwise its newest run
that pooled the same number of studies. The counts do not depend on the
pooling method, so every cell type with a saved run is drawn, whichever
analysis is chosen. Each bar counts the genes that cell type's
meta-analysis tested: the list saved beside the run, which the merged
pseudobulk DE also uses when it is run on the meta-analysis genes. A cell
type with no saved run that pooled the same number of studies is not drawn;
one whose studies' DE tables are not all in the project is left out and
named under the title. Cell types are ordered by the nuclei each analysed,
most first.

## Export

The save dialog opens in `meta_analysis/<counts>/All_Cell_Types/`, beside
the cell types' folders. The folder is created on the first export.

Exporting also writes a CSV next to the figure, with one row per cell
type:

- `genes`: the genes of the cell type's run.
- `significant`: the genes significant in one study only that have a fold
  change in every study, which the bar shows.
- `not in every study`: the genes significant in one study only that
  another study has no fold change for. They are not in the bar. With a
  run that pooled only genes tested in every study, this is 0.
- For each level, the number of genes (`3/4 n`) and its percentage of
  `significant` (`3/4 % of significant`). The numbers add up to
  `significant`.

See [Vote counting](../meta/statistics.md#vote-counting) for how a study
calls a gene.
