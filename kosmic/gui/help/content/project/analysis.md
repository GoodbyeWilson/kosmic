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

## One cell type across studies

To compare one cell type across studies, run DE per cell type in each
study (Differential Expression runs the same contrast once per cell
type). The meta-analysis then offers each cell type the studies share.
Subset folders made by earlier versions of KOSMIC still appear, each
under the study it was cut from.
