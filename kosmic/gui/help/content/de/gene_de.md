# Gene DE

Pseudobulk differential expression on the active dataset. Aggregates
cells to one value per (sample, gene) before testing, so the unit of
analysis is the donor / sample rather than the cell.

> **Tip:** Set disease / control roles on the Inspect tab before
> running. KOSMIC reads ``adata.obs['_role']`` here, not the raw
> condition label.

## The screen

One screen: the results on the left, the settings in an outlined panel
on the right. The results' views are tabs (Volcano Plot, DE Results,
Gene Heatmap, Gene Expression, and with gene sets Pathway Genes and Top
DE Genes); **Results for**, in the same row, chooses which run they
show. The panel holds the settings a run is decided by, as on the
single-cell analysis stages, with **Run DE Analysis** at its foot. Run is
the screen's one blue button until there are results it would not
change; then *Continue* is.

## Settings (panel)

| Setting | Effect |
|---|---|
| **Gene sets** | Optional. **All genes** by default: every gene is tested. The button opens the [gene-set picker](gene_set.md) and then shows the sets chosen. With gene sets chosen, the DESeq2 fit stays genome-wide but the FDR is corrected over the sets' genes only, the results show those genes, the Pathway Genes and Top DE Genes tabs appear, and Pathway DE scores each pathway. **Clear**, under it, returns to every gene. Changing them flags the run for re-running. |
| **Adjust for** | Sample-level columns to add to the DESeq2 design, before condition (sex, or study on a pooled dataset). Shown only when the study has a column the design could fit; 'study' is ticked by default when there are several. A pooled dataset not adjusted for study says so here. |
| **Significant when** | The significance rule. A gene is significant when its FDR is below **FDR below** and, if **\|log2FC\| above** is set, its \|log2FC\| exceeds it. \|log2FC\| above is off by default, so significance rests on FDR alone. Both values are recorded with each run: the per-cell-type summary and the Methods text use them, and a saved run reopens with them. A new run starts from FDR < 0.05 with no minimum, not from the values of a saved run shown before it, unless you change them yourself; the output log says when it resets them. Changing them after a run does not run the test again: press **Apply filters** under the volcano to update the shown results and the run's files: its .json record and, for a run of one cell type, its row of the summary table. The DE Results tab states the rule its count uses. A run saved before KOSMIC recorded them reopens with \|log2FC\| > 0.25, the setting of the time, and the output log says the value is assumed. |
| **Test** | Three rows: **Donors** (disease and control; on a pooled dataset, how many studies), **Method** (DESeq2, cells summed per donor) and **Counts** (original or DecontX-corrected; chosen under *Counts* on the Load Data page). Any advanced setting not at its standard value is named under them ("Changed from standard: MT genes excluded."). |

## Advanced settings

**Advanced settings...**, under Test, opens one window with the settings
an ordinary run leaves at their standard values. Every run records them,
whatever they are. **Reset to standard values** puts them all back; **Done**
closes the window.

| Setting | Effect |
|---|---|
| **Replicate unit** | Donor (pseudobulk), the standard. Cell (Wilcoxon) treats each cell as a replicate, which inflates significance; use it only when there are too few donors for pseudobulk. |
| **Method** | DESeq2. limma-voom is planned and listed, not yet available. |
| **Donors: Min cells** | A donor contributing fewer cells is dropped. 10 by default. |
| **Donors: Min transcripts** | A donor whose cells sum to fewer transcripts is dropped. Off (0) by default. |
| **Only genes in the shared atlas** | Correct and report over the gene list of the project's shared atlas. Enabled only when the project has an atlas; the label shows how many genes that is. |
| **Per cell type: only the genes its meta-analysis tested** | Runs within each cell type only. Correct and report each cell type over the genes its newest meta-analysis tested -- see below. |
| **Filter genes within each study** | Pooled datasets only -- see below. On by default. |
| **Leave out mitochondrial genes (MT-)** | Removes MT- genes before testing. In single-nucleus data, mitochondrial transcripts come from cytoplasmic carry-over or ambient RNA, so differences between conditions are technical. Off by default. |
| **Leave out ribosomal protein genes (RPL/RPS)** | Removes cytosolic ribosomal protein genes before testing; mitochondrial ribosomal genes (MRPL/MRPS) are kept. These genes are transcribed in the nucleus, so exclude them only if you treat their changes as technical. Off by default. |
| **Test a gene with at least ... counts in ... donors** | The gene filter, as one line -- see below. On a pooled dataset filtered within each study, a line under it gives each study's own requirement. |
| **Extra gene filter** | Optional and not standard: a gene counts as present in a donor only when it is detected in at least this share of the donor's cells, in at least this share of a group's donors. Off by default. |
| **DESeq2: Independent filtering**, **Cook's outlier filtering** | DESeq2's own filtering, both on by default as in DESeq2. Genes removed by either get a blank FDR and a tag in the results. |

Excluded genes take no part in normalisation or the FDR correction, and
the exclusion is recorded in provenance and on the Methods page. The
per-cell-type run uses the same settings.

## One gene universe for both arms

The shared atlas is an inner join: it holds only the genes every study
carries (on the DCM project 21,828 of a study's 32,000-36,000, the rest
being unnamed loci one deposit lacks). A mega-analysis on the atlas is
therefore tested over that list. With **Only genes in the shared atlas**
ticked, each per-study run is corrected and reported over the same
list, so the meta-analysis of the per-study results and the
mega-analysis are comparable gene for gene. The DESeq2 fit still uses
every gene the study has -- size factors and the dispersion trend want
the whole transcriptome -- and the study's own expression filter still
applies within the list. The methods text records the choice.

The meta-analysis may test fewer genes than the atlas holds, when its
gene-set settings are used (see [Gene Meta-Analysis](../meta/gene_ma.md#gene-set)).
For the merged analysis to test the same genes, tick **Per cell type: only
the genes its meta-analysis tested** and run within each cell type on the
atlas. Each cell type is then corrected and reported over the genes its
newest meta-analysis tested, read from
`meta_analysis/<counts>/<cell type>/consensus_*_genes.csv` for the counts
loaded here. The output log names the file used for each cell type. A
cell type with no saved meta-analysis is skipped, not run over every gene.
The fit still uses every gene, and this run's own expression filter still
applies within the list, so a few genes near its threshold can drop out.

The [Methods Comparison](../comparison/index.md) workspace makes the same
comparison itself. With its **FDR over the genes compared** unticked, it
gives what comparing these results with the meta-analysis's by hand gives.

## The two filters

Pseudobulk gives a **donors x genes** table, and there is one filter per
axis. Both are at the values a standard DESeq2 pseudobulk analysis uses,
and only the first is worth changing.

**Min cells per donor (drops donors).** A donor who contributed three
cells produces a profile summed from three cells, and it then enters the
model weighted like a donor with two thousand. DESeq2 sees counts, not
how many cells made them, so a thin donor inflates the gene-wise
dispersion -- which is shared across samples -- and costs power on
*every* gene. 10 is the convention.

The count is over whatever is loaded. On a whole dataset that is all of
a donor's cells; in a per-cell-type run it is only their cells of that
type. That is why this setting decides which cell types are testable: a
donor with 5,000 cells but 30 adipocytes fails it for the adipocyte run.

**Min transcripts per donor (drops donors).** The cell-count filter
does not guard depth. Ten shallow nuclei clear it and can still sum to a
few thousand transcripts, which is too thin a profile for a count model
for the same reason a three-cell profile is. This setting drops a donor
whose cells sum, over every gene, to fewer transcripts than the value.
It is off by default; Gao et al. use 50,000 for heart snRNA-seq. The two
filters count the same cells, so in a per-cell-type run both apply to
the donor's cells of that type.

Before setting a floor, look at where it would fall. Each donor's summed
depth is written to the pseudobulk's donors file
(`{accession}_pseudobulk_donors.csv`, column `total_counts`) beside the
cell count, and donors dropped by
either filter are named in the output log when the analysis runs. In
shallow datasets the floor mostly removes donors from rare cell types
(mast cells, neurons, lymphatics); it rarely touches the abundant ones.
In a small study losing one donor can leave an arm with a single
replicate, which stops that study being testable at all.

**The gene filter (drops genes).** A gene is kept when it reaches roughly
10 counts in a donor of median depth, in at least the smaller arm's
number of donors. The threshold is converted to CPM once, using the
median donor library, so a deeply sequenced donor needs more raw counts
than a shallow one to clear the same bar.

The donor count is set to the *smaller* arm deliberately: a gene
expressed only in disease should still be testable, and a higher bar
would filter out exactly the on/off genes worth finding. The count is
then taken across all donors, so any six of fourteen will do -- it does
not have to be six within an arm.

## Filtering within each study

This appears only when the dataset holds more than one study, and it is a
methodological choice rather than a tuning knob.

**Off** is the conventional setting: the gene filter is applied once to
the pooled table. That is what a standalone mega-analysis normally does,
and it keeps genes that only one cohort measures well.

**On** (the default here) runs the filter inside each study and requires
a gene to pass in all of them.

Turn it on when the pooled result will be compared against per-study DE.
A pooled cohort hides a problem: with 12 disease and 12 control donors
the filter asks for 11.4 samples, so a gene present in exactly one
study's 12 donors clears it and gets tested as though both cohorts could
see it. On the DCM endothelial data that was 592 genes -- genes the
pooled arm tested and the per-study arm was never offered, which would
have shown up as findings unique to pooling.

Turn it off for a standalone atlas analysis, where losing
cohort-specific biology costs more than the comparison is worth.

Either setting is recorded in the run's provenance as
`gene_filter_per_study`, so the methods text says which was used.

**Run DE Analysis**, at the foot of the panel, runs the analysis. When
the study holds several cell types it first asks how to compare disease
with control:

- **Within each cell type** (the default): one result per cell type, each
  cell type's cells summed per donor and tested on their own. A table
  lists the cell types with their cells and their disease and control
  donors, all ticked; those with too few donors to test are greyed, with
  the reason. **Cell types from** chooses the column the labels come from.
  Run names how many it will run, and greys out when none is ticked. Meta-analysis pools these results, cell type by cell
  type, and **Results for** switches between them.
- **All cells as one group**: one result, every cell of a donor summed
  into one profile. A change in the cell-type mix between disease and
  control then reads as a change in expression; the popup names the cell
  types that would be summed.

With one cell type there is nothing to choose, and Run runs. Progress shows in the output log; the results appear in the views
on the left when it finishes. **Transcriptome size check...**, beside
it, reopens the check that runs after every DE.

## Reading the results

### Volcano

Each dot is a gene. X = pooled log2 fold change (disease vs control),
Y = -log10 FDR. Dots above the horizontal line and beyond the vertical
lines pass the current significance thresholds. Click a dot to select
the gene in the table and other tabs.

Once the study has a DE run, **Results for** appears on Gene DE (in the
views' row), Pathway DE, Enrichment and Methods. Its list holds the study's
runs of the chosen method on the loaded counts: the whole-study run
first, if there is one, then each cell type with its significant genes
and donors. A cell type that a per-cell-type run skipped, or whose
run failed, is listed with the reason but cannot be chosen. The line
under the list (on Gene DE, the list's tooltip) gives the chosen run's
method, counts, donors per arm and significant genes under its rule. The run chosen there is shown in the
volcano and the DE Results table, and is the run that Pathway DE and
Enrichment use; changing it on one page changes it on all of them. For a
cell type's run, the Heatmap and Gene Expression tabs show that cell
type's cells and the donors its run kept. After a
run of each cell type the first cell type that ran is chosen; after a
run of all cells together, the whole-study run.

### DE Results table

Sortable, filterable. The display filters under the volcano apply to
this tab *and* the volcano simultaneously.

> **Note:** The display filters (find gene, raw p-values, pathway genes
> only) change what is shown, never the FDR: it is the one the DE run
> computed, over its gene sets' genes when gene sets were chosen, else
> over every gene it tested.

### Gene Heatmap

Per-sample expression heatmap of the top 20, 30, 50 or 100 genes by FDR,
of a pathway of the chosen gene sets, or of the genes typed in the box
beside the list.

### Gene Expression

Per-condition mean expression with per-sample dots, for the gene(s)
typed in the input field. Comma-separate to plot a panel.

### Pathway Genes

With gene sets chosen: the same per-gene bars as **Gene Expression**,
for the genes of the pathway chosen in the list.

### Top DE Genes

With gene sets chosen: the strongest genes of each pathway; click a
pathway to open its genes.

## Methods

### DESeq2

Cells are summed to one count profile per donor. DESeq2 (Love et al.,
*Genome Biology* 2014) fits a negative-binomial GLM to those counts,
with median-of-ratios size factors, the covariates you choose, and a
Wald test for disease versus control. It shrinks each gene's dispersion
toward a trend fitted across genes (empirical Bayes), which is what
makes it stable with few donors. KOSMIC always runs it on the full
transcriptome, so the size factors are estimated from every gene, then
reports your gene set if you chose one.

Independent filtering and Cook's outlier filtering are DESeq2's own
defaults: genes with too low a mean count to reach significance are
left out of the FDR correction, and a gene whose result rests on one
extreme donor has its p-value left blank.

> **Note:** median-of-ratios normalisation assumes most genes are
> unchanged. If disease cells make less RNA overall, that difference is
> normalised away and genes are reported relative to it. The check on
> the Gene DE page compares the two arms' library sizes.

### limma-voom (coming soon)

limma-voom, the standard method for testing pseudobulk log-CPM, is
planned. KOSMIC's earlier log-CPM option, a Welch t-test, has been
removed: it could not adjust for covariates and did not weight for the
noise of low counts. Runs made with it still open.

## Multiple testing

BH FDR at 5%. The displayed scope depends on which display filters are
active -- see the **DE Results table** note above.

## Where results are saved

Each run is saved in the study's `results/de_analysis/statistics/`
folder, in a folder for the counts it used: `original_counts/` for the
original counts and `decontX_counts/` for the DecontX counts. Runs on
the two counts are therefore kept side by side and can be compared.

```
statistics/
    original_counts/
        {study}_DE_deseq2.csv                       a whole-study run
        {study}_by_cell_type_summary.csv
        Endothelial_Cell/
            {study}_Endothelial_Cell_DE_deseq2.csv
            {study}_Endothelial_Cell_DE_deseq2.json
            {study}_Endothelial_Cell_pseudobulk.csv
            {study}_Endothelial_Cell_pseudobulk_donors.csv
    decontX_counts/
        ...
```

Each cell type's run is four files:

- **`…_DE_deseq2.csv`**: the results, one row per gene DESeq2 tested.
- **`…_pseudobulk.csv`**: the summed raw counts the test used, one row
  per gene and one column per donor.
- **`…_pseudobulk_donors.csv`**: one row per donor: disease or control,
  the cells summed, the total counts, and the covariates of the design.
- **`…_DE_deseq2.json`**: the run's record: the design, the filters, the
  counts and the significance rule.

The results table's columns, and the DESeq2 output each one is:

| Column | What it is (DESeq2's name) |
|---|---|
| `names` | the gene |
| `baseMean` | mean of the normalised counts over all donors (`baseMean`) |
| `logfoldchanges`, `se` | log2 fold change, disease vs control, and its standard error (`log2FoldChange`, `lfcSE`), unshrunk: what the meta-analysis pools |
| `logfoldchanges_shrunk`, `se_shrunk` | the same, shrunk (apeGLM): what the plots and gene ranking use |
| `statistic` | Wald statistic (`stat`) |
| `pvals`, `pvals_adj` | p-value and Benjamini-Hochberg FDR (`pvalue`, `padj`) |
| `filter_status` | `tested`; `independent_filter` (FDR left blank by DESeq2's independent filtering); or `cooks_outlier` (p-value left blank because one donor is an extreme outlier) |
| `disease_samples`, `control_samples` | the donors in each group (Stouffer's method weights studies by them) |
| `pct_disease`, `pct_control` | the share of each group's cells in which the gene is detected (not a DESeq2 output) |
| `pathways` | with gene sets chosen only: the sets the gene belongs to |

A value DESeq2 could not estimate is left blank, never 0. Which genes
are significant is not saved separately: it is the rule in the `.json`
applied to the table.

The summary table of a run of each cell type has one row per cell
type: whether it ran and why not, the method, counts, design and
minimum cells per donor; the donors in each group, those left out
for having too few cells, and those with none of the cell type's cells
(together, every donor in the contrast); the cells tested and the median per donor;
the genes tested, significant, up and down; the FDR and minimum
|log2FC| used; and when the run was saved. Each cell type's files are in
the folder named after it beside the summary.

Results saved directly in `statistics/` by earlier versions are still
listed and opened.

## Exporting

Use the export buttons to save the full table and the analysis
settings JSON. They are saved
in the folder for the counts loaded. The DE tables are the inputs the
meta-analysis workspace looks for.
