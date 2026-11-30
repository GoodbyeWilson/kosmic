# Gene sets

Choose which pathways or gene sets to test, from the **Gene sets** card
on the Gene DE page (**Choose gene sets...**). Nothing changes until you
press **Use these gene sets**; **Clear** on the card returns to a
genome-wide analysis.

With gene sets chosen, Gene DE corrects its FDR over their genes (the
DESeq2 fit stays genome-wide) and Pathway DE scores each pathway.

## Built-in gene sets

KOSMIC includes curated metabolic pathway gene sets. 'Comprehensive Metabolic' covers 13 major metabolic pathways (~240 genes). 'Kirk Core' is a smaller focused set of 6 pathways.

## Custom gene sets

You can import your own gene sets from GMT, JSON, or CSV files. GMT is the standard format used by MSigDB and Enrichr. You can also search Enrichr's 225+ gene set libraries directly.

## What is saved

The gene sets selected here are saved with each gene DE run, in a settings file next to its results table, together with the run's count source and its sample and condition columns. The Figures workspace reads them to draw DE Genes by Pathway, the Dataset Summary and the Gene Heatmap for a study that is not loaded.

## Coverage table

The coverage table shows how many genes from each pathway are present in your dataset. Low coverage (<50%) may indicate species mismatch or that genes were filtered during QC. KOSMIC automatically converts between human and mouse gene naming conventions.
