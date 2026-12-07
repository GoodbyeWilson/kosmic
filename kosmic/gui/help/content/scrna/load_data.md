# Load Data

Shows the study's working dataset and its basic properties. Getting
data *into* a study happens on the Project overview ([Data](../project/data.md));
this step is where you look at what arrived and confirm it is what you
think it is.

When you open a study in this workspace, KOSMIC loads its working h5ad
in the background. Until it is in, the page shows a spinner, the file's
size and how long it has taken so far; then the dataset appears in the
same place. A study activated while another workspace is in front
(from the Project overview, or from the study selector in Differential
Expression) is not loaded here until you open this workspace, so only
one dataset is held in memory at a time.

## One dataset in memory

KOSMIC keeps one dataset in memory at a time. Differential expression
reads the study's counts from disk, so when it loads them single-cell
analysis frees its copy; loading in single-cell analysis frees DE's.
Before either happens KOSMIC asks, naming the file that would be freed:
**Load** goes ahead, **Stay** keeps you where you were. Everything each
step saved is kept, and the freed workspace reloads its dataset when you
go back to it, saying why. The one thing a switch can lose is a change
to the sample and condition setup in Inspect that has not been saved;
the question says so and offers to take you to Inspect first.

A quality-control job that is still running (Scrublet, the cell
filter, normalisation) cannot be stopped, and its result is discarded
if the dataset is freed before it finishes. Opening another study,
loading in Differential Expression, **Restore imported data…** and
closing KOSMIC all name the running job first, so you can wait for
it to finish; going on means running that step again.

![Load Data with a dataset loaded: the dataset's cells, genes and file size, then its checks](img/load_data.png)

## Reading the page

**The dataset** — the study, where its file is, and its cells, genes
and file size.

**Checks** — what matters before the analysis, one line each, with a ✓
when it passes and a ⚠ when it needs attention (hover over the value for
what to do). *Raw counts* says where the original integer counts are;
*Main matrix* whether the main matrix looks like counts or
log-normalised values; *Cell metadata* how many `obs` columns there are.
*Genes detected*, *Median genes per cell* and *Mitochondrial reads* are
the numbers to compare against the paper's methods section: a median of
400 genes per cell where the paper reports 1,900 means you have the
wrong matrix or the wrong file.

**File details** (click to open) — the file's path, when it was
imported, its layers, the `var` columns, how it is stored, the total
counts and the anndata version reading it.

**Restore imported data…**, at the foot of the page, copies the
originally imported file back as the working dataset; it is shown once
the working dataset has been processed.

> **Note:** A processed h5ad from a repository has usually already been
> filtered by its authors. Cells and genes here are what *they* kept.
> QC in KOSMIC filters further; it does not restore anything.

## What you might see instead

- **A raw import waiting to be converted.** If the study's `raw_data/`
  holds something that is not yet an h5ad — a 10x `matrix.mtx` folder,
  a 10x `.h5`, a text matrix, a tarball of per-sample archives — the
  page names the format and offers **Convert to h5ad**. The conversion
  runs in the background and the result becomes the working dataset.
  Imports made from the Project overview do this automatically; this
  button is for files that were dropped into `raw_data/` by hand.
  Several files merged into one dataset, or files lying loose in
  `raw_data/`, are saved under the study's name (`GSE229373.h5ad`), and
  so is a single file that holds several samples (a counts table of
  three plates); a file of one sample converted on its own keeps its
  sample name. The methods start
  with the import: the files that were read and the cells and genes
  they gave.
- **A 10x matrix with every barcode.** Some deposits contain every
  barcode of the 10x whitelist, not only the cells: an unfiltered
  Cell Ranger matrix, or several samples combined with `cellranger aggr`
  (GSE234052 has 40.8 million barcodes and about 22,000 cells). Such a
  matrix is read in chunks, and only the barcodes with at least 500 UMIs
  and 200 detected genes are imported; the log and the methods state how
  many barcodes were kept and dropped. If the barcodes end in more than
  one suffix (`-1`, `-2`, …), each suffix is a sample, named after the
  file with the suffix number (`GSE234052_1` … `GSE234052_6`). The
  series' GEO page says which sample each number is; rename the samples
  and set their conditions in the next steps. The empty droplets are not
  imported, so ambient RNA cannot be estimated from them in KOSMIC. An
  unfiltered 10x `.h5` (`raw_feature_bc_matrix.h5`) gets the same test
  and the same thresholds. When a sample is deposited both filtered and
  raw (`..._filtered_feature_bc_matrix.tar.gz` and
  `..._raw_feature_bc_matrix.tar.gz`), only the filtered archive is
  imported.
- **Several samples in one matrix.** A combined deposit often records a
  cell's sample only in the cell's name: `453_GAAGGGTAGCGCTGAA-1` (mouse
  453), `AD-1-19-Hip_TGGATCATCGCTTGCT-1`, or a plate and well such as
  `P209_A1`. When every cell name has such a tag in front of (or after)
  its barcode or well, and there are at least two different tags, each
  tag becomes a sample. The rule is recorded in the methods; check the
  samples on the Inspect step. Per-cell labels that are not in the names
  (genotype, region) can be added from a table there.
- **ERCC spike-ins.** Plate-based protocols add 92 synthetic ERCC RNAs
  to every well, and deposits keep them as rows beside the genes
  (`ERCC-00002` …). They are not expression of the sample, so every
  import removes them before quality control; the log and the methods
  state how many were removed.
- **Pipeline output rather than a matrix folder.** An archive that holds
  a whole pipeline run (DNBelab C4: `01.data/`, `02.count/`,
  `04.report/`) is searched for its matrix, and of a raw and a filtered
  matrix the filtered one is imported. Matrices of spliced and unspliced
  reads for RNA velocity (`output/attachment/`) are not candidates, and
  identical copies of the filtered matrix (`02.count/filter_matrix` and
  `output/filter_matrix`) count as one; the copy with gene IDs is read.
  A sample that cannot be read is named in the log with the reason,
  rather than skipped.
- **Name files written by R.** Barcode and feature lists written with R's
  `write.csv` (a `"","x"` header, then `"1","Xkr4"`) are read as lists of
  names. A matrix whose size does not match its barcode and feature
  lists stops the import with both sizes, rather than importing genes
  and cells under placeholder names.
- **An h5ad in `raw_data/`.** Its matrix of raw counts is imported: `X`
  when it holds counts, otherwise `.raw` or a layer. When `raw_data/`
  holds more than one h5ad, you choose which to import. When the file
  holds more than one matrix of raw counts — a Broad Single Cell Portal
  file keeps CellBender-corrected counts in `X` and Cell Ranger counts in
  `layers['cellranger_raw']` — you choose which, with the median counts
  per cell of each; the corrected one has fewer. Import the uncorrected
  counts if ambient RNA is to be removed in Decontaminate, so it is
  removed once. The file and the matrix used are recorded in the methods.
- **No data registered.** Nothing in `raw_data/` or `processed_data/`.
  Go to Project → Data.

## Other datasets

If `processed_data/` holds more than one h5ad — an older version, or a
file you copied in — they are listed under *Other datasets* and you can
switch to one. The newest file is loaded by default.

## Restore imported data…

Copies the originally imported file back as the working dataset,
discarding QC, clustering and annotation. It is the way back if a QC
cut turned out too aggressive. It asks first; the imported file itself
is never modified.

## Continue

**Continue to Gene Names →** appears once the dataset is loaded. The
step is complete when a working h5ad exists.
