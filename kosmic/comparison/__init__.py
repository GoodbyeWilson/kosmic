"""Comparison of merged pseudobulk with meta-analysis (ADR-017, ADR-021).

The Methods Comparison workspace compares the genes called by one DESeq2
model fitted to every study's donors in the shared atlas (``_master``,
merged pseudobulk) with the genes called by each saved meta-analysis
method (REML, Stouffer, SumRank, vote counting and their calibrated runs).
This package holds the parts that do not depend on Qt:

- ``design``: the merged model's design, built from the per-study DE run
  records, and the checks that it matches them.
- ``merged``: the atlas's saved merged pseudobulk run, and where to make
  one.
- ``standard``: one long table for every method's result.
- ``inputs``: what one cell type's comparison reads: the saved runs, the
  genes compared and each method's calls.
- ``agreement``: the pairwise measures, nesting and the genes each group
  of methods calls.
- ``tables``: every comparison table, for one cell type or every cell type
  on a counts source.
- ``saving``: the tables as saved in the project (CSV files,
  ``comparison.xlsx``, ``params.json``) and read back by the workspace and
  Figure Export.
- ``run``: the cell types that can be compared, and running a comparison.

Nothing in the package fits, pools or corrects a result: every number is
read from a saved result or counted from them, and a result that is not
saved is reported as missing, with where to make it.
"""
