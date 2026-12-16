# Figures

Figures drawn from the analyses in the other workspaces, with a preview, size controls and export to PNG, PDF or SVG.

## Which study and which results

The scRNA and DE figures show one study, named above the switch (*Study: Chaffin*). It is the active study when Figures is opened from the bar at the top, or the study you chose with **Open in Figures** on the Project overview. Open in Figures does not change the active study and does not load the study into any workspace.

Each figure draws on the workspace that holds the study when one does, so a change not yet saved, such as an open subclustering, is shown. Otherwise it reads the study's folder: the processed dataset file and the results the DE steps saved. You do not need to open the scRNA or DE workspace, or keep a study loaded, to export its figures. A large study's file takes a few seconds to read; until then its scRNA figures are greyed with *Reading* followed by the file name.

When a study has more than one saved DE run, for example one per cell type, a **Run** list appears above the DE figures. It lists the run chosen under **Results for** in the DE workspace, named by its cell type, when that workspace holds this study, and then each saved run by cell type, method and counts. The enrichment, GSEA and pathway figures draw the results made on the run chosen here: those held in the DE workspace for its run, else the ones saved in that run's folder (`results/de_analysis/pathway_scoring/<counts>/<cell type>/`). The Meta figures choose their run in two lists: **Cell type** (the run in the Meta-Analysis workspace, then each cell type with a meta-analysis saved in the project, with its counts) and **Analysis** (that cell type's saved runs, by methods and calibration). **Analysis** is hidden on the figures that do not depend on it, because they are drawn from the studies' own DE tables over the genes the meta-analysis tested, which are the same in every saved run of a cell type: Study Agreement and Study Agreement by Cell Type (whose **Significant by** list holds the methods of the cell type's saved Methods Comparison), Direction Agreement, Direction Agreement by Cell Type, DE Genes by Study, Replicated Genes and Study UpSet. The analysis chosen is kept for the other figures. The Comparison figures have a **Cell type** list too: each cell type with a comparison saved in the project (named with its counts when the project has more than one counts source). It opens on the comparison shown in the Methods Comparison workspace, and is shown whenever a comparison is saved. The Venn and UpSet figures draw one cell type; Genes Called by Cell Type draws every cell type and hides the list.

A DE figure drawn from saved results that are older than the study's dataset file carries the note *These results were made before the study's file was last saved*, with the date. A later step, such as relabelling cell types, may have changed the data since; run the DE step again to update the figure.

Some results are saved only by DE runs made with this version or later: the gene set selection of a gene DE run (needed by DE Genes by Pathway and Dataset Summary, and for the Gene Heatmap's pathway lists) and the running-enrichment curves of a library GSEA run. For an earlier run these figures stay greyed until the step is run again.

## Available figures

The switch above the figure list shows the figures of one workspace at a time: **scRNA**, **DE**, **Meta** or **Comparison**. Figure Export opens on the section of the workspace you came from. Within a section the figures are grouped by the analysis they draw on, as in the table below; the enrichment figures are listed in the DE section, where they draw the study's enrichment runs, and again in the Meta section under Pooled Enrichment, where they draw the runs of the Meta-Analysis Enrichment step.

A figure whose results are not available is greyed in the list, and its tooltip names the step to run, or says why the saved results cannot be used; selecting it shows the same message. Tick **Show available only** to hide these figures.

| Group | Figures | Draws on |
|---|---|---|
| Embeddings | [UMAP / t-SNE](umap.md) | The study's dataset, with an embedding |
| Cell Types | [Marker Dot Plot](marker_dotplot.md), [Marker Score UMAPs](marker_scores.md), [Cell-Type Composition](composition.md), [Label Agreement](label_agreement.md) | The study's dataset and its cell-type labels; Label Agreement also needs a second label column |
| Single-cell QC | [QC Violins](qc_violins.md), [Variable Genes](variable_genes.md) | The study's dataset; QC Violins also reads the QC limits from the study's provenance record |
| Single-cell QC | [Cell Filtering](cell_filtering.md) | The study's provenance record, which holds the cells removed at each step |
| Clustering | [PCA Elbow](elbow.md) | The study's dataset, after PCA |
| Differential Expression | [Volcano Plot](volcano.md), [Gene Heatmap](gene_heatmap.md), [DE Genes by Pathway](topde_summary.md), [Dataset Summary](dataset_summary.md) | A gene DE run of the study |
| Pathway Activity | [Pathway Bubble](pathway_bubble.md), [Patient Dotplot](patient_dotplot.md) | The study's pathway DE (scoring) |
| Enrichment | Pathway Enrichment (GSEA) | Preranked GSEA on the Pathway DE page of the DE workspace |
| Enrichment | Library Enrichment (GSEA), Library GSEA (running enrichment), [Leading-Edge Heatmap](leading_edge.md) | A preranked GSEA run of the study against a library, from the DE workspace's Enrichment page |
| Meta-Analysis | [Gene Meta-Analysis Volcano](meta_volcano.md), [Gene Forest Plot](meta_forest.md), [Leave-One-Out Sensitivity](meta_loo.md), [Study Agreement](meta_vote_levels.md), [Study Agreement by Cell Type](meta_vote_levels_by_cell_type.md), [Direction Agreement](meta_direction_agreement.md), [Direction Agreement by Cell Type](meta_direction_agreement_by_cell_type.md), [DE Genes by Study](meta_de_counts.md), [Replicated Genes](meta_replicated_genes.md) | A gene meta-analysis, in the Meta-Analysis workspace or saved in the project |
| Meta-Analysis | [Study UpSet](meta_study_upset.md) | A gene meta-analysis whose studies' DE tables are in the project |
| Pooled Enrichment | Library Enrichment (GSEA), Library GSEA (running enrichment), Leading-Edge Heatmap | A preranked GSEA run of the Meta-Analysis Enrichment step on the pooled genes, in the Meta-Analysis workspace or saved in the project |
| Methods Comparison | [Genes Called (Venn)](methods_venn.md), [Genes Called (UpSet)](methods_upset.md), [Genes Called by Cell Type](methods_genes_called.md) | A comparison of merged pseudobulk with meta-analysis saved in the project by the Methods Comparison workspace |

The forest, leave-one-out, replicated-genes and Study UpSet figures of a saved meta-analysis run read each pooled study's DE table from the project. When one of those tables is no longer in the project, these figures are greyed and the tooltip names the study.

## Making figures on another computer

The figures can be made on a computer other than the one that ran the analysis, for example a laptop at home after the analysis ran on a workstation in the lab. Copy the project folder to the other computer and open it in KOSMIC; nothing is computed again. The `raw_data/` folders are not needed and can be left out of the copy. The figures read:

| Section | Reads |
|---|---|
| scRNA | The study's `processed_data/` (its dataset file and `provenance.json`) and `study.json` |
| DE | The study's `results/de_analysis/` and its dataset file (the Gene Heatmap reads the counts of its gene sets' genes) |
| Meta | The project's `meta_analysis/` and each pooled study's `results/de_analysis/statistics/` |
| Comparison | The project's `methods_comparison/` |

Only the parts of a dataset file that a figure needs are read, so a large atlas can be exported on a computer with 16 GB of memory.

## Exporting

**Export figure…** saves the current figure as PNG, PDF or SVG. The save dialog opens in the study's `figures/` folder for the scRNA figures, its `results/figures/` folder for the DE figures, the selection's folder under `meta_analysis/<counts>/` for the Meta figures (a folder `All_Cell_Types` in `meta_analysis/<counts>/` for a figure of every cell type: DE Genes by Study, Study Agreement by Cell Type and Direction Agreement by Cell Type), and the comparison's folder under `methods_comparison/<counts>/` for the Comparison figures (`All_Cell_Types` for Genes Called by Cell Type). Choose the format in the **Format** list above the button; the save dialog opens with that format selected, and a different file type chosen in the dialog takes precedence. The format applies to every figure page and is remembered between sessions.

**Size** sets the figure's width and height in inches. With **Auto** ticked, each figure takes a size suited to its content (for example, more height for more studies), and the boxes show that size. Text sizes are fixed in points, so the same text takes up more of a smaller figure: untick **Auto** and change the size to fit the figure to a panel. The figure stays the same until a size is changed.

Exported figures have a white background in both the light and dark themes. Text is set in Arial; on a computer without Arial, Helvetica or Liberation Sans is used instead. Text in PDF and SVG files stays editable in a vector graphics editor. Axis lines and tick marks are black at 1 pt in every figure, and in PDF and SVG files each tick mark is a single stroked line with no fill. Text is black, except white text on dark bars or cells and text drawn in a colour. In PDF and SVG files, points, bars and lines that lie inside the plot area are written without a clipping mask, so a vector graphics editor opens each as an ordinary path; only parts that extend past the plot area, such as a curve cut off by an axis limit, keep one. A volcano plot with an axis limit leaves out the points beyond it. Scatter plots with 20,000 points or more, such as UMAPs, are embedded as an image inside PDF and SVG files so that the files remain small; axes, labels and other text stay vector. The resolution of PNG files and of these embedded images is the export DPI in Plot Settings (default 300).
