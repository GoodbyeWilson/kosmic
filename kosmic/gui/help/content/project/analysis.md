# Study analysis

Each study is analysed on its own before anything is pooled. A
meta-analysis combines per-study results, so every study needs its own
differential expression first.

## For each study

1. **Single-cell analysis.** Open the study (select it in the table, then
   *Open in single-cell analysis*). Harmonise its gene names, set its
   sample and condition columns in **Inspect**, run **Quality control**,
   then cluster and annotate it. If you built a shared atlas, propagate
   its labels first, so the cell types match across studies.
2. **Differential expression.** Open the study in *differential
   expression* and run **Gene DE**. Besides the DE table, the run writes
   the per-sample pseudobulk counts that Meta-analysis pools.

A study is done when the table ticks both **DE** and **Pseudobulk**. The
*Not analysed* chip above the table lists the studies still to do.

## Subsets

To compare one cell type across studies, cut it out of each study with
the single-cell **Subset** step. Each subset becomes a row of its own,
under its study, with its own DE. It is usually the subsets that go into
the meta-analysis; the parent studies can stay unanalysed.
