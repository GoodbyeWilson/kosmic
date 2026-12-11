# ADR-021: Methods Comparison makes every comparison table; figures only draw them

- Status: Accepted (Kirk, 2026-12-10).
- Amends: ADR-017 (Methods Comparison workspace) §4, §5 and §6.
- Extends: ADR-010 and ADR-014 (Figures reads a workspace, else saved
  results).

## Problem

KOSMIC compares merged pseudobulk with the meta-analysis methods in three
places, and none of them answers the whole question.

1. **The Methods Comparison workspace covers one cell type at a time.** For
   one counts source and cell type it reads the saved merged and
   meta-analysis runs, applies a call rule and saves the calls, the pairwise
   measures and the genes by method group. A project with eleven cell types
   needs eleven runs, and there is no table across cell types.
2. **Other comparisons are made by Figure Export.** How much single-study
   support each method's genes have (Study Agreement with **Significant
   by**, vote levels by method) is counted when the figure is drawn, and its
   CSV and Excel workbook are written only when the figure is exported. The
   numbers therefore depend on the figure's controls, and a table exists
   only if someone exported that figure with that option.
3. **No output gives the nesting of the methods' calls** (the percentage of
   one method's genes that another method also calls), per cell type or as
   a range across cell types. A paper's description of how the methods'
   calls relate needs these numbers, and they were computed outside KOSMIC
   from the saved comparisons.

## Decision

**The Methods Comparison workspace reads the saved DE and meta-analysis
results and makes every methods-comparison table for every cell type on a
counts source, in one run. It saves the tables, as CSV files and one Excel
workbook per folder, in the project, and shows one cell type at a time. The Comparison figures in Figure Export
read only these saved tables, and exporting a figure writes the figure
only.**

### 1. What is read

The workspace reads saved results only (ADR-017 §9 is unchanged): nothing
is fitted, pooled or corrected again.

- **The studies' DE tables** on the counts source (`discover_de_results`,
  `_master` excluded): each gene's study calls and fold changes, for the
  vote levels.
- **The meta-analysis methods:** every pooling method saved for the cell
  type, in any run that pooled the same studies
  (`saved.every_method_results`). A method run with calibrated p-values is a
  separate method ("REML (calibrated)"). Vote counting is read from its
  `vote_pass`.
- **Merged pseudobulk:** the atlas's (`_master`) saved DESeq2 run for the
  counts and cell type, only when its FDR was corrected over the genes the
  meta-analysis tested (`fdr_scope: meta_genes`). A run corrected over
  every gene is reported as missing, with where to make it, so every
  method's FDR has the same denominator. This replaces the note of ADR-017
  §9 for such a run.

A cell type without a saved meta-analysis run, or with fewer than two
methods, is skipped and listed with the reason.

### 2. The genes compared and a call

- **Genes:** the genes the cell type's meta-analysis tested (its saved
  run's genes). A gene missing from the merged table, or one the merged
  run gave no adjusted p-value, is not called by merged pseudobulk. Every
  table, the pairwise and nesting measures included, uses this one gene
  set. ADR-017 compared only the
  genes every method tested, and in `New_QC_DecontX` the merged run has no
  FDR for a few meta-analysis genes (6 in Mast Cell, 3 in Smooth Muscle
  Cell), so the share of REML's genes that merged pseudobulk also calls is
  94.5% rather than 97.2% in Mast Cell and 98.6% rather than 98.9% in
  Smooth Muscle Cell.
- **A call:** FDR < 0.05 for every method with an FDR; `vote_pass` for vote
  counting. There is no log2 fold change gate. The top-N and
  same-direction rules of ADR-017 §5 are removed.
- **Study calls:** a study calls a gene at study FDR < 0.05 with a
  non-zero log2 fold change, as in the Meta figures (`vote_levels`).

### 3. The comparisons

One run compares every cell type on a counts source. The tables of every
cell type are saved together in `methods_comparison/<counts>/`, one row per
cell type and method (or pair, group or level):

| Table | Contents |
|---|---|
| `summary.csv` | Per cell type and method: genes compared, tested, called (n and % of genes compared), up, down, the called genes with the same direction in every study, and their median absolute REML log2 fold change |
| `pairwise.csv` | Per cell type and pair of methods: genes each calls (`n_a`, `n_b`), genes both call, Jaccard index, direction concordance of the shared calls, rank correlation, and the nesting percentages `pct_a_in_b` and `pct_b_in_a` |
| `method_groups.csv` | Per cell type and group of methods: the genes called by exactly those methods, and their study agreement and REML effect (ADR-017 §8) |
| `two_methods.csv` | Per cell type and pair of methods, three rows: the genes both call, the genes only the first calls and the genes only the second calls, with the summary's measures |
| `study_support.csv` | Per cell type and method: its called genes by vote level, `0/k` ... `k/k` then `conflict`, as n and % |
| `skipped.csv` | Cell types and methods left out, and why |

Each cell type's gene-level tables are saved in
`methods_comparison/<counts>/cell_types/<cell type>/`:

| Table | Contents |
|---|---|
| `calls.csv` | Per gene: each method's call, direction and adjusted p-value, the gene's vote level, its study calls up and down |
| `genes.csv` | Per gene: the studies' agreement, REML's effect and I² |
| `params.json` | The cell type's studies, the inputs read and the merged design |

The page and the figures of one cell type read its rows of the counts
folder's tables with its gene-level tables. Why one folder: a first layout
saved every table per cell type and again for every cell type, which
wrote 130 files for eleven cell types, twelve workbooks, and twelve copies
of the run's parameters and provenance. Saving removes the folders of an
earlier layout and of cell types the run did not compare; only files a
comparison writes are deleted, and a folder holding anything else is kept.

**Nesting.** The nesting of two methods' calls is the percentage of one
method's called genes that the other method also calls:
`pct_a_in_b = n_both / n_a × 100` and `pct_b_in_a = n_both / n_b × 100`,
empty when the denominator is zero. Both are columns of every pairwise
table, and the workspace's
**Agreement** tab shows both. Why: nesting shows how the
methods differ and agree. Whether one method's calls are contained in
another's shows that the methods rank the same genes but differ in how many
they call, which the Jaccard index alone does not show. The change was
prompted by a script outside KOSMIC that computed these percentages from
saved comparisons for a paper; they belong in KOSMIC's own output.

The counts folder also holds `comparison.xlsx`: one sheet per table, and,
for study support, a master sheet of the vote levels and one sheet per
method, whose percentages are `ROUND` formulas over the master sheet (the
layout of the Study Agreement workbook). It also holds a *Nesting* sheet: one row per cell type and one column per ordered pair of
methods (A in B), each cell a `ROUND(100*n_both/n_a,1)` formula over the
master pairwise sheet, then `MIN` and `MAX` rows giving the range across
cell types, and *Method group range*: per group, the minimum and maximum
across cell types of its measures, as `MINIFS` and `MAXIFS` formulas over
*Method groups*. *Two methods* and *Two method range* do the same for the
two-method table, one range row per row label ("REML, not SumRank"). Why
the two-method table is saved: a paper sentence such as "67% of the genes
REML calls but SumRank does not" needs a number that can be traced to an
output, and the page's **Compare two methods** reads these rows rather
than counting them. The counts folder's `params.json` records the inputs read
(each file and its modification time), the rule and the gene set compared
(the genes the cell type's meta-analysis tested, §2, and their number);
each cell type's records its merged design and its warnings. The
workbook's first sheet, *About*, states the gene set and the call rule, and
`summary.csv` gives the number of genes compared for each cell type. A run
records a `methods_comparison` stage in the counts folder's
`provenance.json`, replacing the previous one.

### 4. The merged design check

The merged design is still resolved and compared with the per-study designs
(ADR-017 §4). A mismatch no longer opens a dialog: the comparison uses the
saved run, and the differences are written to `params.json` and shown on
the page's Inputs tab for that cell type. Why: with every cell type in one run, a
dialog per cell type would stop the run eleven times.

### 5. Figure Export

- The Comparison section reads the workspace's tables (`figure_inputs()`
  when it holds a comparison, else the saved folder). A figure computes
  nothing.
- The section's list is labelled **Cell type:**, as in the Meta section. It
  holds each cell type with a saved comparison, and is shown whenever at
  least one exists. A page that covers every cell type hides it and reads
  the counts folder's tables.
- The figures look and work as they do now; only where their numbers are
  made changes.
- Figures:
  - Genes called (Venn), Genes called (UpSet): one cell type, as now.
  - **Genes called by cell type** (new): a heatmap of the genes each
    method calls in each cell type. It extends the DE Genes by Study
    heatmap (`create_de_counts_heatmap`) and reads only
    the counts folder's `summary.csv`.
    - One row per cell type, labelled with the genes compared ("Fibroblast
      (n = 8,081)"). One column per method, in this order: Merged
      pseudobulk, Stouffer, REML, SumRank, roughly from most genes called
      to fewest, then vote counting and any calibrated methods, analytical
      before calibrated. Merged pseudobulk is an ordinary column.
    - A **Value** control chooses "% of genes compared" (the default) or
      "Genes called (n)". The colour, the printed numbers and the colour
      bar label use the unit chosen, on one `sequential_cmap()` scale.
      Calls are counted in both directions together; up and down are in
      `summary.csv`.
    - A method not saved for a cell type is a dash on `MISSING_COLOR`. A
      method or cell type left out is named, with the reason, in a line
      under the title.
    - A note under the axis, at most two lines, states the call rule (FDR
      < 0.05), the gene set (the genes the cell type's meta-analysis
      tested) and that n is the genes compared, the denominator of the %
      view.
    - The Cell type list is hidden on this page; Value is its only control.
- **Study Agreement and Study Agreement by Cell Type** (Meta) keep
  **Significant by**. The vote levels are still drawn from the studies, but
  the by-method numbers (each method's genes by vote level) are read from
  the saved comparison's study-support table. There is no separate study
  support page in the Comparison section. With no saved comparison for the
  cell type, **Significant by** lists only **None**, and its tooltip says to
  run Methods Comparison to compare methods; by cell type, a cell type
  without a comparison is named under the title.
- **Exports:** a figure that draws Methods Comparison numbers (Venn, UpSet,
  Genes called by cell type, Study Agreement with a method chosen) writes
  the figure only. Every other figure keeps the table it writes on export.

### 6. The workspace page

The page has the layout of the DE and Meta-Analysis pages: the results in
tabs on the left (Genes Called, Agreement, Method Groups, Inputs) and, on
the right, a settings panel with the counts source (shown only when the
project has more than one), the **Cell type** list, the saved run's date
and the cell types or methods it left out, and **Run Comparison** at its
foot. Run Comparison always compares every cell type. The Cell type list
holds the cell types with saved tables and only chooses which one is shown.
The tables of every cell type are read by Figure Export and the workbook,
and are not shown together on the page. Why: the tables of every cell
type, stacked on one page, were too long to read, and a run of every cell
type takes seconds, so a run of one cell type saves nothing.

## Consequences

- One run of the workspace makes every comparison table for a counts
  source, and every number in a comparison figure comes from a saved table
  whose inputs are recorded.
- The Comparison figures need a comparison run first. The section says so
  when there is none, and where to make it.
- The method list, merged pseudobulk's FDR rule and the study-support
  counts that Study Agreement built for itself (`every_method_results`,
  `merged_significant`, `agreement_by_method_choices` in
  `kosmic/meta_analysis/saved.py`) are removed. `kosmic/comparison/inputs.py`
  and `tables.py` make them once, and Study Agreement reads the saved
  `study_support.csv`.
- The ADR-017 comparison code that only the old workspace used
  (`kosmic/comparison/bundle.py`, `ma.py` and the call rules in
  `agreement.py`) is removed.
- Comparisons saved under ADR-017 are not read. The workspace says so for
  a folder that holds one, and running the comparison again replaces its
  `results.csv` with the new tables.
- Exports of figures that do not draw comparison numbers are unchanged.

## Decided in planning

1. The measures are those in §3 only. Effect agreement (merged log2 fold
   change against each method's), direction agreement by method and I² of
   each method's genes are not added.
2. One call rule: FDR < 0.05, and `vote_pass` for vote counting. The top-N
   and same-direction rules are removed.
3. The pairwise measures stay a table, on the page and in the workbook,
   with no figure. This includes the nesting percentages.
4. Study Agreement keeps **Significant by**, reading the saved comparison;
   there is no separate study support page (§5).
5. Only figures that draw comparison numbers stop writing tables on export.
