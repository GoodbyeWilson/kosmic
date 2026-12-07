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
  imported, so ambient RNA cannot be estimated from them in KOSMIC.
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
