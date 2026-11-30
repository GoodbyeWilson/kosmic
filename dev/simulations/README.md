# Simulations

Benchmarking scripts for KOSMIC's meta-analysis pooling methods.

## Scripts

The gene-method benchmarks (`compare_gene_methods.py`,
`compare_top_methods*.py`, `compare_de_methods.py`, `sweep_k_tau.py` and
their `simulation_benchmark.py` harness) were removed on 2026-11-30: they
compared pooling methods KOSMIC no longer has (DL, Fisher, gwOP and
others). The methods are compared on real data in the Methods Comparison
workspace.

## Documentation

- **`METHODS.md`** -- detailed writeup of each pooling method, permutation
  strategies (gene-label vs case-control), benchmark results, novel
  contributions, and limitations. Read this first.

## Key files

| File | Purpose |
|------|---------|
| `src/meta_analysis/pooling.py` | Per-gene helpers (hartung_knapp, wop_analytical, etc.) |
| `src/meta_analysis/pooling_core.py` | Shared matrix cores used by every per-method file |
| `src/meta_analysis/dl.py` / `reml.py` / `sumrank.py` / `rop.py` / `fisher.py` / `stouffer.py` | Per-method entry points |
| `src/meta_analysis/pooling_benchmark.py` | In-app benchmark dialog support |
| `src/meta_analysis/random_effects.py` | Core DL + SE estimation |

## Simulation parameters

- 15,000 genes, 500 truly DE (3.3%)
- 6 studies, 3-8 samples/condition, 80-400 cells/sample
- Negative binomial counts, 5% dropout
- Between-study heterogeneity tau = 0.15
- DE via KOSMIC's actual DESeq2 pipeline
