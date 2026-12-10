# Study agreement by cell type

The [study agreement](meta_vote_levels.md) of every cell type at once: one
bar per cell type, each split into the vote levels as a percentage of its
genes. [Direction agreement by cell
type](meta_direction_agreement_by_cell_type.md) draws the other agreement
figure in the same way.

The bars come from the project's saved runs on the same counts as the cell
type chosen above the figure list, one per cell type (the mixed selection is
left out), each pooling the same number of studies. The levels do not
depend on the pooling methods, and **Significant by** takes each method from
any saved run of a cell type, so the **Analysis** list is hidden on this
page. Cell types are ordered by the nuclei each analysed, most first: the
cells in the studies' pseudobulk donor tables. The figure is available when
a cell type with a saved run is chosen above the figure list.

## Vote levels

A bar is all the genes of the cell type's run, from 0 of k
(significant in no study) to k of k, followed by the conflict genes as
**Opposite directions**. Each segment of at least 4% of its bar is labelled
with its percentage; the numbers of genes, and the percentages of the
narrower segments, are in the exported table.

**Significant by** chooses the genes that the meta-analysis calls
significant (FDR < 0.05): one pooling method saved for the cell type chosen,
such as REML, or a combination of them, such as REML + Stouffer, in which
every method must call the gene significant (see [study
agreement](meta_vote_levels.md) for how the list is made). With a method
chosen, each bar is the genes the
method calls significant, as a percentage by vote level: the 0 of k segment
is the genes the meta-analysis calls significant although no study does on
its own. **Opposite directions** is drawn only when the method calls such a
gene in some cell type. The methods are named under the figure. A cell type
with none of its runs holding one of the methods is left out and named
under the title.

**Merged pseudobulk** follows the methods in the list when the project has
a merged pseudobulk run, its FDR corrected over the genes the meta-analysis
tested, for the cell type chosen above the figure list (see [study
agreement](meta_vote_levels.md)). With it chosen, each bar is the genes the
merged run calls significant (FDR < 0.05) among the genes the cell type's
meta-analysis tested, as a percentage by vote level; the 0 of k segment is
the genes merged pseudobulk calls significant although no study does on its
own. The note under the figure names merged pseudobulk. A cell type without
such a merged run is left out and named under the title.

## Export

The save dialog opens in `meta_analysis/<counts>/All_Cell_Types/`, beside
the cell types' folders rather than in the folder of the cell type chosen.
The folder is created on the first export.

Exporting also writes a CSV next to the figure. It has one row per cell type, with the genes of
its run (`genes`) and the genes significant in at least one study
(`significant`). Each level then has the number of genes (`3/5 n`) and its
percentage. The levels run from 0 of k to k of k followed by `conflict`,
and their numbers add up to the run's genes. Each level is given as a
percentage of the run's genes, as the bars show it (`3/5 % of genes`), and
every level but 0 of k also as a percentage of the genes significant in at
least one study (`3/5 % of significant`); `significant % of genes` gives
the share significant in at least one study.

With a method chosen under **Significant by**, the table also gives, for
each cell type, the genes the method calls significant (`REML n`) and
their share of the run's genes (`REML % of genes`), and for each level the
genes it calls significant (`0/5 REML n`), their share of the method's
significant genes as the bars show it (`0/5 REML % of REML`), and their
share of that level's genes (`0/5 REML % of level`). The 0 of k columns are the genes the
meta-analysis calls significant although no study does on its own. A
combination is named by its methods, as in `REML + Stouffer n`, and merged
pseudobulk as `Merged pseudobulk n`. A cell type whose runs lack one of the
methods, or that has no merged run, is left out and named under the title.

Exporting also writes an Excel workbook next
to the CSV, with the same name. The **Vote levels** sheet holds the table
with no method chosen: the genes in each level, which the
other sheets are calculated from. It is followed by a sheet for each
**Significant by** option, each method and each combination, then merged pseudobulk when it is in the list, named
as in the list. A method's sheet holds only
its own numbers: the genes it calls significant and their share of the
run's genes (`REML n`, `REML % of genes`), and for each level the genes it
calls significant (`0/5 n`) and their share of the genes in that level on
the Vote levels sheet (`% of 0/5`). Each of these percentages is a formula
that divides the sheet's count by the same cell type's count on the Vote
levels sheet, so it can be traced in the spreadsheet; it is calculated when
the workbook is opened. The CSV holds the option currently chosen.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
