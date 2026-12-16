# Methods Comparison

The Methods Comparison workspace compares the genes called by merged
pseudobulk with the genes called by each meta-analysis method saved for a
cell type. One run compares every cell type on a counts source, and the
page shows the comparison of one cell type at a time.

- **Merged pseudobulk** fits one DESeq2 model to the donors of every study
  in the shared atlas (`_master`). It adjusts for the covariates the
  per-study models used, plus study.
- **REML**, **Stouffer**, **SumRank** and **vote counting** analyse each
  study separately and combine the study-level results. They are the
  methods of the Meta-Analysis workspace; see
  [Statistical approach](../meta/statistics.md). A run with calibrated
  p-values is a method of its own, for example *REML (calibrated)*.

The comparison reads saved results only. It does not fit merged
pseudobulk, pool a meta-analysis method or correct a p-value, so every
number it shows is one that the DE or Meta-Analysis workspace saved, or a
count of them.

## The page

The results are in tabs on the left: **Genes Called**, **Agreement**,
**Method Groups** and **Inputs** (below). The panel on the right holds:

| Control | What it does |
|---|---|
| **Counts** | The counts source the DE and meta-analysis results were made on. Shown when the project has more than one. |
| **Cell type** | The cell type whose saved comparison the tabs show. It lists the cell types with saved tables; choosing one only changes what is shown. |
| **Comparison** | When the comparison on these counts was saved, and the cell types and methods it left out, with the reason. |
| **Run Comparison** | Reads the saved results of every cell type on the counts, makes every table and saves them in the counts folder (see Saved output). The tabs show the rows of the cell type chosen. |

The header shows **Not run** until a comparison is saved on the counts, and
then the number of cell types compared.

## What is read

| Method | Read from | Where to make it when it is missing |
|---|---|---|
| REML, Stouffer, SumRank, vote counting | Every meta-analysis run saved for the cell type that pooled the same studies as its newest run. A run of one method alone is read in preference to a combined run. | **Meta-analysis** → **Gene Meta-Analysis**. |
| Merged pseudobulk | The atlas's saved DESeq2 run for the counts and cell type, when its FDR was corrected over the genes the meta-analysis tested | **Differential expression** → **Gene DE** on the atlas (`_master`), **Run per cell type...**, with the covariates of the studies' design plus study, and **Per cell type: only the genes its meta-analysis tested** ticked. |

A cell type needs at least two methods with saved results; otherwise it is
left out, with the reason. Merged pseudobulk is left out of a cell type when
the atlas has no run for it, or when its run corrected its FDR over every
gene it tested: its FDR then has a larger denominator than the
meta-analysis methods'. The **Inputs** tab lists where each method's
result came from and everything left out, with the reason and where to
make the missing result.

## The merged pseudobulk design

Running a comparison reads each study's DE run record and the atlas, and
the results show the design merged pseudobulk uses, for example
`~sex + study + condition`.

The studies and the atlas can name the same variable differently. A study's
model may adjust for `sex_inferred`, while the atlas holds `sex`, which
Combine writes from each study's designated sex column. The page maps each
per-study covariate to an atlas column and shows the mapping
(`sex_inferred → sex`). It then checks the values, not the names:

- a sex covariate is accepted when it agrees, for every donor, with the
  column the atlas's `sex` was written from;
- a study that identifies its donors by another column (`donor_id`) is
  accepted when that column names the same donors as the atlas's `sample`.

A warning is shown on the **Inputs** tab in each of these cases. No
covariate is removed from the design because of a warning.

- The studies used different covariates.
- A study's sex covariate differs from the atlas's `sex` for some donors.
- A study's donors are not the atlas's donors.
- A covariate has no column in the atlas, varies within one study only, does
  not vary within any study (it is confounded with study), or is confounded
  with condition.
- The studies' runs differ in their counts, gene filters or minimum cells or
  counts per donor.
- The atlas holds donors of studies that the meta-analysis did not pool (a
  study with no run for this cell type), or a pooled study has no donors of
  the cell type in the atlas. A merged pseudobulk run includes the atlas's
  studies, so the two sides then do not compare the same studies.

The comparison also checks whether the atlas's saved merged pseudobulk run
for the cell type has a matching design. A saved run matches when it
adjusts for the mapped covariates and study, on the same counts, with the
same minimum cells and counts per donor and, where the runs recorded them,
the same gene filters and multiple-testing scope. DE runs made before
KOSMIC recorded their gene filters cannot be checked on them; the results
say so. A saved run whose design differs is still read: its differences are
recorded with the comparison and listed on the **Inputs** tab.

## The genes compared and the calls

The genes compared for a cell type are the genes its meta-analysis tested
(its newest run). The same genes are used in every table, for every method.
A gene a method has no result for, such as a gene DESeq2's filtering
removed from the merged run, is counted as a gene that method does not
call.

A method calls a gene when the adjusted p-value the method saved is below
0.05. Vote counting calls the genes its vote rule passed. No log2 fold
change threshold is applied.

A gene's direction is its method's own: the sign of the log2 fold change
for merged pseudobulk and REML, the sign of the pooled z for Stouffer, and
for SumRank the direction, up or down, whose rank sum is the more
significant. A method read from a combined run takes the sign of that
run's pooled log2 fold change; the notes say so.

## The tables

**Genes Called** gives, for each method, the genes compared, the genes
with a result, the genes called and their percentage of the genes
compared, the genes called up and down in disease, and **Same direction
in all studies (%)**: the percentage of the genes called whose log2 fold
change has the same sign in every study's own DE result (a gene missing
from a study's result does not count), and **Median |log2FC| (REML)**: the
median absolute REML pooled log2 fold change of the genes called, read from
a saved run of REML alone. `summary.csv` also gives the number of genes
with the same direction.

Under it, **Compare two methods** compares two methods chosen in the
**Method A** and **Method B** lists. It opens on REML and SumRank when the
cell type has both. Its three rows are the genes both methods call, the
genes A calls but B does not, and the genes B calls but A does not, with
the same columns as the table above. Up and Down follow the calling
method's direction; a gene the two methods call in opposite directions is
counted in neither for the first row. The rows are read from the saved
`two_methods.csv`, which holds them for every pair of methods in every cell
type; a comparison saved before that table existed shows none until it is
run again.

**Agreement** gives, for each pair of methods:

| Column | Meaning |
|---|---|
| A calls, B calls, Both call | Genes each method calls, and genes both call. |
| A in B (%), B in A (%) | The percentage of the genes one method calls that the other also calls (nesting). 100% means every gene A calls is also called by B. |
| Jaccard | Genes both call divided by genes either calls. |
| Same direction | Of the genes both call, the percentage that change in the same direction in both. |
| Rank correlation | Spearman correlation of the two methods' ranks over the genes compared. |

The saved tables hold these rows for every cell type (below).

**Method Groups** groups the genes called by at least one method by
exactly which methods call them. Each row counts the genes called by the
methods it names and by no other method, so a gene is counted in one row
only. The genes two or three methods all call are the sum of every row
that names them; the **Agreement** tab gives that number for each pair.

| Column | Meaning |
|---|---|
| Called by exactly these methods | The methods that call the row's genes. |
| Genes | Genes in the group. |
| Same direction | The percentage whose log2 fold change has the same sign in every study's own DE result. |
| Median \|log2FC\| (REML) | The median absolute REML pooled log2 fold change. |
| Median I² | The median REML I², τ² / (τ² + s²) with s² the typical within-study variance: the share of the total variation that comes from heterogeneity between studies. |
| No single study | The percentage that no study's own analysis calls (study FDR below the threshold). |

The REML columns are read from a saved run of REML alone; without one they
are left empty, and the run's log says so.

## Saved output

A run saves the comparison of every cell type on the counts in
`methods_comparison/<counts>/`:

```
methods_comparison/<counts>/
  comparison.xlsx
  summary.csv, pairwise.csv, method_groups.csv, two_methods.csv,
  study_support.csv, skipped.csv
  params.json, provenance.json, methods.md
  cell_types/
    <cell type>/
      calls.csv, genes.csv, params.json
```

| File | Contents |
|---|---|
| `summary.csv` | The **Genes Called** table, one row per cell type and method. |
| `pairwise.csv` | The **Agreement** table, one row per cell type and pair of methods, with the nesting percentages. |
| `method_groups.csv` | The **Method Groups** table, one row per cell type and group. |
| `two_methods.csv` | **Compare two methods** for every pair of methods: per cell type and pair, the genes both call, the genes only the first calls and the genes only the second calls. |
| `study_support.csv` | For each cell type and each method, and each combination of pooling methods with the same calibration, the genes it calls by the number of studies calling them significant in the same direction (vote level), as counts and percentages. Each cell type's first row is every gene compared. |
| `skipped.csv` | The cell types and methods left out, and why. |
| `comparison.xlsx` | The tables as a workbook (below). |
| `params.json` | The counts, cell types, gene set, call rule, methods, what was left out, and every file read with its modification time. |
| `provenance.json`, `methods.md` | The comparison's methods record. A new run replaces it. |
| `cell_types/<cell type>/calls.csv` | Per gene: its vote level and each method's call, direction and adjusted p-value. |
| `cell_types/<cell type>/genes.csv` | Per gene: the studies' agreement and REML's effect and I². |
| `cell_types/<cell type>/params.json` | The cell type's studies, the methods and where each was read from, and the merged design and its warnings. |

A run removes the folders an earlier comparison left in the counts
folder, and the folders of cell types it did not compare. It deletes only
files a comparison writes; a folder that holds any other file is kept.

`comparison.xlsx` starts with an *About* sheet stating the gene set, the
call rule, the methods and what was left out. Every percentage in it is an
Excel `ROUND` formula over the counts it is a share of:

- *Summary* and *Pairwise*: the percentages over the same row;
- *Method groups* and *Method group range*: every cell type's method
  groups, and one row per group with the number of
  cell types that have it and the minimum and maximum across them of the
  same-direction percentage, the median |log2FC| (REML), the median I² and
  the no-single-study percentage (`MINIFS` and `MAXIFS` formulas over
  *Method groups*). A group is the genes called by exactly those methods
  among the methods compared for the cell type: in a cell type without a
  vote counting run, a group cannot exclude vote counting;
- *Two methods* and *Two method range*: `two_methods.csv`, its
  same-direction percentage a formula over the same row, and one row per
  row label (for example *REML, not SumRank*) with the number of cell types
  and the minimum and maximum across them of the same-direction
  percentage, the median |log2FC| (REML) and the percentage of genes
  compared;
- *Nesting*: one row per cell type and one column per ordered pair of
  methods (A in B), followed by the minimum and maximum
  across cell types;
- *Vote levels*: the genes compared by vote level, one row per cell type;
- one sheet per method and combination: its genes by level, with its share
  of the genes compared and of each level, and each level's share of its
  genes.

A comparison saved by an earlier KOSMIC, in another layout, is not read;
the page says so, and running the comparison again replaces it.

The [Comparison figures](../figures/index.md) in Figure Export draw these
tables: the [Venn diagram](../figures/methods_venn.md), the
[UpSet plot](../figures/methods_upset.md) and
[Genes called by cell type](../figures/methods_genes_called.md). Study
Agreement's **Significant by** reads `study_support.csv`
([Study agreement](../figures/meta_vote_levels.md)).
