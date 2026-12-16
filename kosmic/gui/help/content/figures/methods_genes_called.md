# Genes called by cell type

A heatmap of the genes each method calls in each cell type, from the
[Methods Comparison](../comparison/index.md) of a counts source. It reads
that comparison's `summary.csv` and computes nothing.

- Each row is a cell type, labelled with the number of genes compared, for
  example *Fibroblast (n = 8,081)*: the genes the cell type's meta-analysis
  tested.
- Each column is a method, in this order: merged pseudobulk, Stouffer,
  REML, SumRank, then vote counting and any method run with calibrated
  p-values.
- A cell shows the genes the method calls (FDR < 0.05; vote counting: its
  vote pass), up and down together. The numbers up and down are in
  `summary.csv`.
- A method with no saved result for a cell type is a dash on a grey cell.
  A cell type or method left out of the comparison is named, with the
  reason, in a line under the title.

The note under the colour bar states the call rule and what n is.

| Control | What it does |
|---|---|
| **Value** | **% of genes compared** (default): the genes called as a percentage of the cell type's n. **Genes called (n)**: the number of genes. The colours, the numbers in the cells and the colour bar all use the value chosen. |
| **Methods** | The methods drawn, one column each. Vote counting starts unticked, because it is a rule rather than a statistical test. A method that is not ticked is also left out of the **Not shown** line. |

The figure draws every cell type, so the **Cell type** list above the
figure list is hidden on this page. When the project has more than one
counts source, it draws the counts of the comparison last chosen in that
list on the Venn or UpSet page.

Exporting saves the figure only, in `methods_comparison/<counts>/`,
beside the tables it draws.
