# Genes called (UpSet)

The genes each method of a comparison calls, and how the methods'
calls overlap, as an UpSet plot. It shows every combination of methods,
so it is easier to read than a Venn diagram when more than three methods
are compared.

Each column is one combination of methods, marked by the filled dots
below it. The bar above a column is the number of genes called by
exactly those methods and by none of the others shown, so each gene is
counted in one column only. The bars on the left are the number of genes
each method calls. Columns are ordered by the number of methods, most
first, then by the number of genes.

The calls and directions are those saved by the
[Methods Comparison](../comparison/index.md) of the cell type chosen in the
**Cell type** list, over the genes the cell type's meta-analysis tested, as
for the [Venn diagram](methods_venn.md). It draws one cell type.

## Options

- **Genes**: **Any direction** counts every gene a method calls;
  **Up-regulated** and **Down-regulated** count only the genes a method
  calls with that direction (higher or lower in the disease group). The
  bars are dark grey, red or blue.
- **Methods**: the methods shown, at least two. Vote counting starts
  unticked, because it is a rule rather than a statistical test.

## Export

Exporting saves the figure only, in the cell type's folder of the
comparison, `methods_comparison/<counts>/cell_types/<cell type>/`. The genes
behind it are in the comparison's saved tables: each method's call and
direction per gene in that folder's `calls.csv`, and the genes called by
exactly each combination of methods in `method_groups.csv`.

The plot follows the UpSet design of Lex et al. (2014) and the
conventions of the R package UpSetR (Conway et al., 2017).
