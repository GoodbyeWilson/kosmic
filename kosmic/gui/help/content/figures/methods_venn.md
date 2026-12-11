# Genes called (Venn)

An area-proportional Venn diagram of the genes that two to four methods of a
[Methods Comparison](../comparison/index.md) call.

- Each shape's area is proportional to the number of genes its method
  calls, so the diagram shows how many genes each method calls relative to
  the others. A method that calls few genes is drawn small.
- Each overlap's area is proportional to the genes the methods share. A
  method whose calls are all called by another method is drawn inside it.
  In the DCM ventricular cardiomyocytes, for example, vote counting lies
  inside REML, which lies almost entirely inside merged pseudobulk.
- The number in each region is the number of genes called by exactly those
  methods.

Two or three methods are drawn as circles, and four as ellipses. The
layout is the one the Meta-Analysis workspace's Venn diagram uses: the
shapes are fitted so that each region's area approaches its share of the
genes. With four methods the fit is approximate, so read the overlaps from
the numbers. A region too thin to hold its number is drawn without it; the
comparison's `method_groups.csv` gives the genes of every region of the
methods compared.

The key beside the diagram names each method and the number of genes it
calls. The note under the diagram gives:

- the call rule: the adjusted p-value each method saved below 0.05 (for
  vote counting, its vote pass), with no log2 fold change threshold;
- the number of genes compared (the genes the cell type's meta-analysis
  tested), and how many of them none of the methods shown calls.

| Control | What it does |
|---|---|
| **First method**, **Second method** | The two methods always drawn. They open on merged pseudobulk and REML. |
| **Third method**, **Fourth method** | Further methods, or **None**. They open on Stouffer and vote counting, when the comparison includes them. |

The diagram draws the saved comparison of the cell type chosen in the
**Cell type** list above the figure list.

Exporting saves the figure only, in the cell type's folder of the
comparison, `methods_comparison/<counts>/cell_types/<cell type>/`. The
numbers it draws are in the comparison's saved tables: each method's calls
in that folder's `calls.csv`, the genes called by exactly each combination
of methods in `method_groups.csv`, and the parameters in `params.json` (see
[Methods Comparison](../comparison/index.md#saved-output)).
