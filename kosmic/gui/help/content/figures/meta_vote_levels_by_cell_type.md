# Study agreement by cell type

The [study agreement](meta_vote_levels.md) of every cell type at once: one
bar per cell type, each split into the levels as a percentage of its genes.
**Show** chooses between vote levels and direction agreement, as on the
Study Agreement page.

The bars come from the project's saved runs with the same analysis
(methods, calibration and counts) as the run chosen under **Analysis**, one
per cell type (the mixed selection is left out), and pooling the same number
of studies. Cell types are ordered by the nuclei each analysed, most first:
the cells in the studies' pseudobulk donor tables. The figure is available
when a cell type with a saved run is chosen above the figure list.

## Vote levels

For vote levels a bar is all the genes of the cell type's run, from 0 of k
(significant in no study) to k of k, followed by the conflict genes as
**Opposite directions**. Each segment of at least 4% of its bar is labelled
with its percentage; the numbers of genes, and the percentages of the
narrower segments, are in the exported table.

**Significant by** chooses the genes that the meta-analysis calls
significant (FDR < 0.05): one pooling method of the run, such as REML, or a
combination of them, such as REML + Stouffer, in which every method must
call the gene significant. With a method chosen, each bar is the genes the
method calls significant, as a percentage by vote level: the 0 of k segment
is the genes the meta-analysis calls significant although no study does on
its own. **Opposite directions** is drawn only when the method calls such a
gene in some cell type. The methods are named under the figure. A cell type
whose run lacks one of the methods is left out and named under the title.

## Direction agreement

For direction agreement a bar is the genes significant in one study only,
by how many of the other studies change them in the same direction.

## Export

The save dialog opens in `meta_analysis/<counts>/All_Cell_Types/`, beside
the cell types' folders rather than in the folder of the cell type chosen.
The folder is created on the first export.

Exporting also writes a CSV next to the figure. It has one row per cell type, with the genes of
its run (`genes`) and the genes significant in at least one study
(`significant`, for vote levels) or in one study only (for direction
agreement). Each level then has the number of genes (`3/5 n`) and its
percentage. For vote levels the levels run from 0 of k to k of k followed
by `conflict`, and their numbers add up to the run's genes. Each level is
given as a percentage of the run's genes, as the bars show it
(`3/5 % of genes`), and every level but 0 of k also as a percentage of the
genes significant in at least one study (`3/5 % of significant`);
`significant % of genes` gives the share significant in at least one
study. For direction agreement each level is a percentage of the genes
significant in one study only (`1/4 % of significant`).

With a method chosen under **Significant by**, the table also gives, for
each cell type, the genes the method calls significant (`REML n`) and
their share of the run's genes (`REML % of genes`), and for each level the
genes it calls significant (`0/5 REML n`), their share of the method's
significant genes as the bars show it (`0/5 REML % of REML`), and their
share of that level's genes (`0/5 REML % of level`). The 0 of k columns are the genes the
meta-analysis calls significant although no study does on its own. A
combination is named by its methods, as in `REML + Stouffer n`. A cell type
whose run lacks one of the methods is left out and named under the title.

Exporting vote levels also writes an Excel workbook next
to the CSV, with the same name. The **Vote levels** sheet holds the table
with no method chosen: the genes in each level, which the
other sheets are calculated from. It is followed by a sheet for each
**Significant by** option of the run chosen under **Analysis**, each method
and each combination, named as in the list. A method's sheet holds only
its own numbers: the genes it calls significant and their share of the
run's genes (`REML n`, `REML % of genes`), and for each level the genes it
calls significant (`0/5 n`) and their share of the genes in that level on
the Vote levels sheet (`% of 0/5`). Each of these percentages is a formula
that divides the sheet's count by the same cell type's count on the Vote
levels sheet, so it can be traced in the spreadsheet; it is calculated when
the workbook is opened. The CSV holds the option currently chosen.

See [Vote counting](../meta/statistics.md#vote-counting) for how the
levels are counted.
