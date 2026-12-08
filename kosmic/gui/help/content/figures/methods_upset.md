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

Calls follow the comparison's call rule, among the genes every method of
the comparison tested, as for the [Venn diagram](methods_venn.md).

## Options

- **Genes**: **Any direction** counts every gene a method calls;
  **Up-regulated** and **Down-regulated** count only the genes a method
  calls with that direction (higher or lower in the disease group). The
  bars are dark grey, red or blue.
- **Methods**: the methods shown, at least two. Vote counting starts
  unticked, because it is a rule rather than a statistical test.
- **Colour by method group** (any direction only, when merged pseudobulk
  is shown): genes called by merged pseudobulk and at least one
  meta-analysis method in brown, by merged pseudobulk only in orange, and
  by meta-analysis methods only in dark grey.

## Export

Exporting also writes, next to the figure, a CSV with every gene called
and the methods that call it, and a JSON file with the comparison's
parameters, the methods shown and the direction.

The plot follows the UpSet design of Lex et al. (2014) and the
conventions of the R package UpSetR (Conway et al., 2017).
