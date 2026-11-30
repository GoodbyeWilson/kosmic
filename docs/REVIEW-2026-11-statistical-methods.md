# KOSMIC statistical methods review, November 2026

A review of KOSMIC's statistical methods against their published definitions
and standard practice. The rule: a method in KOSMIC is the textbook method, and
any departure from it is either removed or shown to the user and documented.

## Already fixed

| Commit | What |
|---|---|
| 21c57a1 | Stouffer, Fisher and gwOP floored each study's p at 1/n genes and dropped p = 1 studies. Removed: each p is used as it is (1e-300 only to keep an underflow finite). SumRank's z now takes its sign from SumRank's own direction. |
| 168564c | DE-page GSEA can rank by the Wald statistic (log2FC / SE), the usual choice for DESeq2 results. Meta GSEA files are saved per pooling run, so methods no longer overwrite each other's. |
| 46e1f80 | REML I² is tau² / (tau² + s²) with the REML tau², as metafor computes it (was the DerSimonian-Laird (Q - df) / Q). Methods Comparison takes Stouffer's direction from its z. Preranked GSEA tests sets with 15-500 genes in the ranking (GSEA's defaults; was a hidden 3-5000), now a setting. `bh_fdr` counts a p of 0 instead of giving it FDR 1. |
| ee00a55 | SumRank top-50%: the Monte Carlo p is (count + 1) / (n + 1) (Phipson & Smyth 2010), never 0. Before, a gene could get p = 0, which BH, now counting p = 0, would have called significant. HKSJ and REML comments corrected (the truncation is metafor's `adhoc`). Help: GO elim no longer described as topGO's; the claim that DL and REML coincide for two studies removed. |
| 149f12b | Local GO enrichment removed: its "elim" was not topGO's (it removed a significant term's genes from every later term, not only its ancestors, and never shrank the background). GO stays available as the Enrichr GO libraries, with the same Fisher + BH ORA and preranked GSEA as every library. `kosmic/de/go_enrichment.py`, the 37 MB of bundled GO files and the goatools dependency are gone. |
| e14ef49 (#116) | Gene DE runs DESeq2 only: the log-CPM Welch t-test (no covariates, no weighting for low counts) and its home-made empirical Bayes moderation are removed; limma-voom is listed as coming. The Welch test kept for per-donor pathway scores reports the real Welch SE (NaN where undefined), with no SE cap, floor or substituted value. |
| d26f396 (#117) | The Enrichment page runs preranked GSEA only (library, gene-set size, FDR threshold). Over-representation analysis is removed from it, which settles its background problem (it counted genes DESeq2 never tested); so are the log2FC ranking choice and the detection filter that recomputed the FDR after DE. |
| f4192f2 (#118) | (Workflow fixes; no method changes.) |
| 5a0bdba (#119) | Pathway DE scores each donor with DESeq2-normalised log2 expression averaged over the pathway's genes and compares groups with Welch's t-test; the seven other scores (VST, z-scored VST, CPM and four per-cell scores chosen by Shapiro / Levene pre-tests, which wrote Cohen's d as log2FC) are removed, settling item 7. Size factors (`deseq2_fast._compute_size_factors`, used by the pathway scores, the plots' normalised counts and the fast permutation engine) are now pydeseq2's own median-of-ratios; the hand-written version treated zeros as missing and fell back to total counts. The pathway plot no longer draws mean expression for a pathway it could not score. The pathway GSEA ranks by the Wald statistic with 15-500 genes per set and lists the pathways it could not test, settling item 11. |
| #120 | Pathway meta-analysis pools each study's Pathway DE effects (per-donor score, Welch) by REML, and only tables made with that score and test (recorded beside each table); 'DESeq2 + VIF' (fixed rho 0.1, silent fallback to Welch) and the unused helpers that put p = 0.5 in place of an unusable p-value are removed, settling item 2. |
| #121 and after (2026-11-27) | The meta-analysis has four methods: REML, SumRank (with its best-N%-of-studies setting), Stouffer and vote counting. DerSimonian-Laird, Fisher, gwOP, rOP, wOP, the sign test, HKSJ and the effect-size Top 50% are removed from the code (REML keeps the method-of-moments tau² only as its starting value). CC permutation has the exact and the vectorised engines only; the approximate (fixed-dispersion) engine and the Welch engines are removed, and an unknown engine is refused. Leave-one-study-out uses analytical p-values. Settles items 3 (HKSJ removed), 4 (gwOP removed), 6 (fast and Welch permutation engines removed) and 12 (the DESeq2 engine's Welch fallback removed with them). |

## Still to fix (Kirk to decide how)

Rule: no substitution. Where a method cannot be computed, KOSMIC stops with a clear message or leaves the value blank; it never falls back to another method or a made-up value. Item 9 contains such a fallback, to be removed.

None of these is used in the DCM paper.

| # | Area | Where | Problem | Textbook version |
|---|---|---|---|---|
| 9 | Imported tables | `methods_page.py:981-985`, `enrichment_step.py:53`, `reproducibility.py:49` | Missing raw p-values silently fall back to adjusted ones. edgeR (`PValue`, `FDR`, `logFC`) and limma (`P.Value`, `adj.P.Val`) column names are not recognised. | Map the column names; refuse a table with no raw p. |
| 10 | Consensus FDR scope | `kosmic/meta_analysis/pooling_dispatch.py:213-222` | Each method's consensus FDR is computed over the first method's genes; genes the method did not test count as p = 1. (The Methods Comparison has its own FDR over the genes each method tested, and is what the paper uses.) | BH over the genes each method tested. |
| 13 | pandas 3 deprecations | across `kosmic/` (`inplace=`, `mode.chained_assignment`) | Work today but are removed in pandas 4; the test suite shows about 3,000 warnings under pandas 3.1. | Replace before pandas 4. |

## Meanwhile in the app

- (Pathway DE + VIF, HKSJ, the t-test's empirical Bayes moderation and gwOP,
  listed here before, are removed from the app.)
