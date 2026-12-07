# Cluster

Turns a normalised matrix into cell types, in three stages chosen from
the bar across the top: **PCA**, **Clustering**, **Annotate**. A fourth,
**Subcluster** (optional), refines the labels of one population at a
time. Each stage has its own screen, built around what you decide from,
with its settings beside it: PCA shows the elbow plot; Clustering shows
the UMAP with a strip of resolution thumbnails underneath; Annotate
shows the cluster table; Subcluster shows the UMAP again. The stage's
action is at the foot of its settings (**Run PCA**, **Run clustering**,
**Annotate**, **Subcluster selection**); it is blue while the stage
still needs doing. Buttons stay where they are: one that cannot be used
yet is greyed, and hovering it says why. When you arrive, the next stage to do
is shown; after a stage runs it stays on screen so you can look at the
result, and **Next**, in the bar at the bottom of the page, takes you on.
Subcluster is reached from the stage bar only; once Annotate is done,
**Continue** goes to Marker Check. The study's methods record is in its
**Details** on the Project overview, under **Methods**.

![Cluster: the stage bar across the top; the UMAP coloured by cell type with the clustering settings beside it](img/cluster.png)

## PCA

**HVG count** (2,000) — how many highly variable genes to keep. The
method follows the matrix: on raw counts KOSMIC uses Seurat v3's
mean–variance model; on log-normalised data it uses the dispersion-based
method, because v3 gives nonsense on log values.

**Compute PCs** (50) — how many components to compute. You will use
fewer; computing more costs little and lets the elbow plot show the
tail.

Two options that matter more than they look:

- **Ignore cells marked 'exclude'** — cells whose condition you set to
  Exclude in Inspect are left out of HVG selection, PCA, the neighbour
  graph, clustering and the UMAP. They stay in the file with their
  metadata; they get no coordinates and no cluster. Untick to embed
  every cell (Exclude then applies to the DE contrast only).
- **Scale genes before PCA** — z-scores each gene so PCA weighs a
  lowly-expressed transcription factor as heavily as a ribosomal gene.
  Off by default because it makes the matrix dense, which on a large
  dataset costs more memory than everything else together. HVG
  selection has already removed most of what scaling would help with.

**Run PCA**, then look at the elbow plot beside the settings. KOSMIC marks the elbow —
the knee of the variance curve on a log scale, which is where the decay
slows rather than the corner of the first few PCs' steep drop — with a
floor of 10, and puts it in *PCs to use*; you can change it. On the DCM
studies the elbow falls at PC 12–18 with 30–50 % of the variance in the
computed PCs; single-cell data never gets near 80 % of total variance
within 80 PCs, so cumulative variance is shown for information, not
used as a rule. If the curve has no knee within the PCs computed, the
plot says so and the floor is used.

## Batch correction

**Harmony batch correction** adjusts the PCA space so cells from
different batches overlap where they are the same type. **Batch key**
is the grouping to correct for:

- On a **shared atlas** it is `study`. Without it the clusters will
  substantially *be* the studies. This is the one place Harmony is not
  optional.
- Within **one study** it is the sample or donor column. Every
  multi-donor study has the donor as its dominant technical batch — each
  donor is its own nuclei preparation and 10x lane — so Harmony is on by
  default whenever a sample column is set, correcting on it.

**Merge across** — an optional second variable, so its groups land in
the same clusters. It is blank by default and stays blank unless you
set it: putting the condition column here pulls disease and control
cells into shared clusters, which hides disease-specific states in the
embedding. Set it only when you want one cardiomyocyte cluster rather
than a diseased one and a healthy one.

This affects clustering and the UMAP only. Differential expression runs
on the raw counts and never sees the corrected embedding — so Harmony
cannot create or remove a DE result.

## Clustering

**PCs to use** (from the elbow), **Neighbors (k)** (15) and
**Resolution** (0.5) → Leiden clustering on the neighbour graph
(igraph flavour, two iterations), then a UMAP. **Keep existing
embeddings** skips recomputing the UMAP when you only changed the
resolution.

The step also ranks marker genes per cluster (Wilcoxon) for the
Annotate and Marker Check tabs. Above 5,000 cells in a cluster the
ranking uses a random 5,000 of them — ranking every cell of a large
study needs more memory than the study itself — and the result records
how many cells it used. `marker_max_cells_per_cluster` in `config.toml`
changes the cap; 0 ranks every cell. On a combined atlas, whose
expression matrix holds raw counts, the ranked cells are
log-normalised (counts per 10,000, then log1p) for the ranking, so the
log fold changes in the marker lists are on the same scale as for a
single study; the atlas file itself is not changed.

Both the PCA and the clustering step work on one matrix for the
included cells and write their results back onto the study, so a study
costs its own size in memory plus the graph, not a second copy of
itself.

Resolution is the knob you will actually turn. Higher splits clusters,
lower merges them; there is no right value, only the one that matches
the cell-type level you want to annotate at. Two tools for choosing:

- **Resolution Sweep** — runs Leiden from *Min* to *Max* in *Step*s
  (0.1 to 0.8 by 0.1) and shows a thumbnail UMAP for each. Click one to
  adopt it.
- **Stability Analysis** — a clustree: how clusters split as resolution
  rises. A cluster that keeps its members across several resolutions is
  real; one that appears at one resolution and dissolves at the next is
  noise.

Colour the UMAP by `study` or `sample` before you go further. If the
clusters are the batches, fix that first.

The interactive UMAP draws at most 100,000 cells (a fixed random subset
when the study is larger; the caption says how many of how many). The
legend counts, the hover tooltip and every exported figure still use
every cell. The cap is `embedding_max_points` in `config.toml`; 0 draws
everything.

## Annotate

Gives each cluster a cell-type name, written to `obs['cell_type']`.
Four methods, picked from *Method*:

| Method | What it is | When |
|---|---|---|
| **CellTypist** | Trained classifiers per tissue; per-cell labels, *Majority voting* gives one label per cluster, *Broad labels* collapses subtypes | the default for human tissues CellTypist has a model for |
| **Reference Atlas** | Label transfer from an annotated h5ad you supply (*Build from h5ad…*) | you have a trusted atlas of the same tissue |
| **CellMarker 2.0** | Marker-gene scoring against the CellMarker database, by species and tissue | a tissue without a good classifier |
| **PanglaoDB** | Marker-gene scoring against PanglaoDB; *Canonical markers only* tightens it | the same; the two databases disagree usefully |

With CellTypist's *Broad labels*, the model's subtypes are grouped into
broad types: the ventricular cardiomyocyte states into Ventricular
Cardiomyocyte, the T-cell subsets into T Cell, NK and innate lymphoid
cells into NK Cell, the macrophage subsets into Macrophage and the
monocytes into Monocyte. The mouse whole-brain model's 334 subclasses
are grouped the same way: its 311 neuron subclasses into Neuron (two
immature-neuron subclasses into Neuroblast), and its non-neuronal ones
into Astrocyte, Ependymal Cell, Choroid Plexus Cell, Oligodendrocyte
Precursor Cell, Oligodendrocyte, Olfactory Ensheathing Cell, Fibroblast
(arachnoid barrier cells and VLMC), Pericyte, Smooth Muscle Cell,
Endothelial Cell, Microglia, Macrophage (border-associated macrophages),
Monocyte, Dendritic Cell and Lymphoid Cell, named as in the heart model
where the type is the same. Neurons are not split by transmitter at
this level: a cluster of neurons holds many subclasses, and a vote
between excitatory and inhibitory would mislabel whichever half lost.
*Majority voting* then gives each cluster the
broad type most of its cells were predicted as, so a type the model
splits into several subtypes is not outvoted by one it does not. Each
cell's own fine label is kept in `cell_type_fine`, for a cluster you
want to name more finely by hand.

*Run ORA* on the marker methods adds an over-representation test per
cluster, which is more robust than a raw score when a cluster is small.

The cluster table shows each cluster's cell type, how sure the method
is, and any flags, in that order, with the evidence after them; columns
with nothing in them are hidden. The line above it counts the flagged
clusters. **Show top genes** opens the selected cluster's top
differential genes under the table. Change a label by hand by
double-clicking it, or right-click a row to rename, merge or mark it
Unknown; then **Save changes**, beside Annotate, writes it to the file.
**Undo my changes** goes back to the labels the last annotation gave.
Continue stays plain while there are unsaved changes.
Once a study has been subclustered, the table lists the subclusters
(`7.0`, `7.1`, …) in place of the clusters they were split from, with
every other cluster under its own number, so each subcluster can be
checked and relabelled on its own; its top genes are ranked against the
other rows the first time you click one.
When the file came with the authors' own labels (kept in
`obs['cell_type_author']`), the *Authors' label* column shows the label
that dominates each cluster and the share of the cluster's labelled
cells it covers; hover for the full breakdown. The line above the table
gives the overall figure: the percentage of author-labelled cells that
carry their cluster's dominant label. It measures how cleanly the
clustering reproduces the authors' partition, not whether the names
agree, and cells the authors left unlabelled are counted separately. In
a combined atlas each study's authors named the types their own way, so
the comparison is made within each study: a cell agrees when it carries
the most common label of its own study in its cluster, and the hover
text lists that label for each study.
Labels that came with the dataset are kept until you annotate; the
line at the top of the methods says so. Annotating replaces them.
Only labels the file came with are kept as the authors': labels from an
earlier annotation in KOSMIC, or atlas labels propagated into a study
that had none, are not.

The **Flags** column is where to look first. The QC step filters cells
one at a time, and a doublet or a damaged nucleus passes every per-cell
threshold: a doublet has more genes than a real cell and ordinary
mitochondrial content, and a stressed nucleus at 0.7% mitochondrial reads
clears a 10% cut-off. They show up only after clustering, as a small
cluster that matches no reference type well. A cluster is flagged, with
the reasons in the cell and on hover, when any of these hold:

- *Weak reference match* or *Close second type*: its best reference
  correlation is below 0.85, or the runner-up is within 0.10 of it
  (**Confidence** says *Weak* or *Ambiguous* for the same reasons);
- *Mixed*: with CellTypist, 80% or fewer of its cells were predicted, one cell at
  a time, as the label they carry. **Confidence** shows that share
  (*High* above 80%, *Ambiguous* above 50%, *Below threshold* otherwise)
  and **Runner-up** the most common prediction among the cells that
  disagree. Majority voting gives every cell in a cluster the same
  label, so this share is the only sign that a cluster is a mix of
  types, and such a cluster is a candidate for subclustering. It is
  computed for the clusters and labels as they are now; cells with a
  label you named by hand are left out of it, and a cluster of only
  such cells shows none;
- *Stressed or damaged*: three or more of its top ten marker genes are
  mitochondrial or ribosomal;
- *Possible doublets*: a doublet-score column is present (the authors'
  Scrublet scores, or KOSMIC's) and the cluster's median is at least
  twice the dataset's;
- *Authors left most of its cells unlabelled*, or *Authors' labels
  split*: the dominant author label covers under 60% of the labelled
  cells, within each study in a combined atlas.

A higher gene count than the other clusters of the same type is added as
supporting evidence but never flags on its own; two clusters of one type
can differ in depth for honest reasons. On the five DCM studies these
rules picked out every doublet and low-quality cluster (2–3% of cells
per study) and nothing else. A flagged cluster is not removed for you:
open Marker Check, and if the markers confirm it, right-click the row
and mark it *Unknown* so it stays out of the per-cell-type analyses.

Whatever the method, go to **Marker Check** next and look. Automated
annotation is right often enough to be trusted and wrong often enough
that you must not.

## Subcluster

Refines the labels of one population — the cardiomyocyte or fibroblast
states within a cell type, or a cluster whose markers look mixed. The
population is given its own highly variable genes, PCA, Harmony,
neighbour graph, UMAP and Leiden clusters, because the genes and
components chosen over every cell are the ones that separate the major
cell types, not the states within one of them.

1. On the **Subcluster** screen, colour the UMAP by the column that
   defines the population, usually `leiden` or `cell_type`, and click a
   cell of it, or its row in the legend. The other groups turn grey, the
   selected rows in the legend turn bold, and the top of the settings
   says what is selected and how many cells. Ctrl-click adds or removes
   groups of the same column, so two clusters of one cell type can be
   subclustered together; **Clear**, or clicking empty space, clears the
   selection. The legend is the easier way to pick a small cluster, or
   one that overlaps others on the plot; with many clusters it scrolls.
   Groups are picked only on this screen.
2. Check the settings. They start from how the study itself was
   embedded and clustered: HVG count, Harmony and its batch key, PCs,
   neighbours and resolution. Click **Subcluster selection**.
3. The plot and the Annotate screen now show only the population, and
   the top of the settings names it. PCA and Clustering are greyed out
   in the stage bar, because they act on the whole study. Name the
   subclusters as you would name clusters: from the top differential
   genes, by hand, or with any of the annotation methods. **Re-run with
   these settings** with only a new resolution keeps the population's
   UMAP and the labels given so far; changing any other setting
   subclusters it afresh.
4. **Apply** writes the result onto the study and saves it. **Discard**
   closes the population and leaves the study as it was. Switching study
   or closing KOSMIC with a population open asks which.

Applying writes two columns:

- `obs['leiden_sub']` — every cell's cluster, with the population's
  cells split as `<group>.<subcluster>`: `7.0` and `7.1`, `7+12.0` when
  clusters 7 and 12 were taken together, or `Fibroblast.0` when the
  population was a cell type. Every other cell keeps its `leiden` id.
  Colour by `leiden_sub` and click a subcluster to refine it further,
  which gives ids such as `7.1.0`.
- `obs['cell_type']` — the labels the population's cells were given.
  A cell whose label you did not change keeps it.

`leiden` and the study's UMAP are not changed. Cells marked 'exclude'
are left out of the population, as in PCA and Clustering, and keep their
labels. A population needs at least 50 cells, and Harmony is skipped
when its cells come from a single batch. Running clustering on the whole
study again removes `leiden_sub`, because its ids name the old clusters;
the cell types it gave are kept. An automated annotation of the whole
study, or *Undo my changes*, replaces those cell types too, and asks first.

## What is saved

`obs['leiden']`, `obs['cell_type']`, the PCA and UMAP coordinates, the
neighbour graph, and the settings for all of it in provenance. The
counts are untouched.

Each automated annotation is recorded in provenance as its own stage:
the method, the model or reference with its version (for CellTypist,
the model's name, version and source), whether majority voting was
used, and each cluster's label. Relabels you make by hand in the
cluster table are recorded when you save, as a separate stage listing
each change (cluster, old label, new label, number of cells), so the
Methods page can say which labels were assigned automatically and which
were changed by hand.

Each applied subclustering is recorded as a *Subclustering* stage: the
column and the groups taken, the number of cells from each group and of
excluded cells left out, the settings the population was embedded and
clustered with, the annotation method and any hand relabels (each with
the resolution it was made at), and each subcluster's id, label and
size, with the groups its cells came from when there were several. The
report lists every subclustering, not only the last.
