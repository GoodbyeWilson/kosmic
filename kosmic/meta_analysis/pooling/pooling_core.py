# Shared vectorised helpers for gene-level meta-analysis pooling.
#
# Per-method entry points live in their own files ('reml.py',
# 'sumrank.py', 'stouffer.py', 'vote_count.py') and import the shared
# cores defined here:
#
# - '_build_effect_matrices': list of DataFrames → gene × study matrices
# - '_prediction_interval': random-effects prediction interval
# - '_build_result_df': assemble the standard output DataFrame
#
# '_vectorized_reml' lives in 'reml.py'; Stouffer and vote counting call
# it for the pooled effect they display.

import numpy as np
import pandas as pd


# Matrix construction helpers

def _build_effect_matrices(datasets):
    """Build (n_genes, n_datasets) matrices of effects, variances, and metadata.

    Parameters
    ----------
    datasets : list of DataFrames
        Each with columns: names, logfoldchanges, se, dataset (optional),
        pathways (optional), pvals/pvals_adj (optional).

    Returns
    -------
    gene_names : list of str
        Sorted unique gene names.
    effects_matrix : ndarray (n_genes, n_datasets)
        Log fold changes; NaN where gene absent or invalid.
    var_matrix : ndarray (n_genes, n_datasets)
        Variances (SE^2); NaN where gene absent or invalid.
    valid_mask : ndarray bool (n_genes, n_datasets)
        True where both effect and variance are finite and SE > 0.
    pathway_map : dict
        gene name -> pathway string (first non-null found).
    study_info : dict
        gene name -> list of per-study dicts for study_effects column.
    dataset_names : list of str
        Dataset name per column.
    """
    # Collect all gene names and build index
    gene_to_idx = {}
    for df in datasets:
        for g in df['names'].unique():
            if g not in gene_to_idx:
                gene_to_idx[g] = len(gene_to_idx)

    n_genes = len(gene_to_idx)
    n_ds = len(datasets)

    effects_matrix = np.full((n_genes, n_ds), np.nan)
    var_matrix = np.full((n_genes, n_ds), np.nan)
    pval_matrix = np.full((n_genes, n_ds), np.nan)
    pathway_map = {}
    study_info = {}  # gene -> list of per-study dicts
    dataset_names = []

    for ds_i, df in enumerate(datasets):
        # Determine dataset name
        if 'dataset' in df.columns and len(df) > 0:
            ds_name = df['dataset'].iloc[0]
        else:
            ds_name = f'Study_{ds_i + 1}'
        dataset_names.append(ds_name)

        # Raw per-study p-values: Stouffer, SumRank and the permutation
        # null all assume p-values that are uniform under the null, which
        # adjusted ones are not (ADR-018). 'pvals_adj' only stands in for a
        # table that has no raw column.
        pval_col = None
        for col in ('pvals', 'pvals_adj'):
            if col in df.columns:
                pval_col = col
                break

        # Vectorized extraction per dataset
        names = df['names'].values
        logfcs = df['logfoldchanges'].values.astype(float)
        ses = df['se'].values.astype(float) if 'se' in df.columns else np.full(len(df), np.nan)
        pvals = df[pval_col].values.astype(float) if pval_col else np.ones(len(df))

        # Per-row dataset names
        if 'dataset' in df.columns:
            row_ds_names = df['dataset'].values
        else:
            row_ds_names = np.full(len(df), ds_name, dtype=object)

        has_pathways = 'pathways' in df.columns
        if has_pathways:
            pathways_col = df['pathways'].values

        # Vectorized: map gene names to matrix indices
        gene_indices = np.array([gene_to_idx[g] for g in names])

        # Valid mask for this dataset. A gene the study's own DE gave no raw
        # p-value (a DESeq2 Cook's outlier: the fold change is reported but
        # the test is withheld) is not a valid estimate for any method, so
        # every method pools the same genes, as the permutation null already
        # does (cc_permutation). Only the raw column decides: an adjusted
        # p-value is also missing for genes DESeq2's independent filter set
        # aside, whose tests are valid.
        valid = np.isfinite(logfcs) & np.isfinite(ses) & (ses > 0)
        if pval_col == 'pvals':
            valid &= np.isfinite(pvals)
        valid_idx = np.where(valid)[0]

        # Bulk assign into matrices
        gi_valid = gene_indices[valid_idx]
        effects_matrix[gi_valid, ds_i] = logfcs[valid_idx]
        var_matrix[gi_valid, ds_i] = ses[valid_idx] ** 2
        pval_matrix[gi_valid, ds_i] = pvals[valid_idx]

        # Build study_info for forest plots (needs per-entry dicts)
        for j in valid_idx:
            gene = names[j]
            if gene not in study_info:
                study_info[gene] = []
            study_info[gene].append({
                'logfc': float(logfcs[j]),
                'se': float(ses[j]),
                'dataset': str(row_ds_names[j]),
                'pval': float(pvals[j]),
            })

        # Pathway map (first non-null per gene)
        if has_pathways:
            for j in range(len(df)):
                gene = names[j]
                if gene not in pathway_map and pd.notna(pathways_col[j]):
                    pathway_map[gene] = pathways_col[j]

    # Build ordered gene_names list
    gene_names = [''] * n_genes
    for g, idx in gene_to_idx.items():
        gene_names[idx] = g

    valid_mask = np.isfinite(effects_matrix) & np.isfinite(var_matrix) & (var_matrix > 0)

    return (gene_names, effects_matrix, var_matrix, valid_mask,
            pathway_map, study_info, dataset_names, pval_matrix)


def _prediction_interval(pooled, se_pooled, tau2, k, level=0.95):
    """Prediction interval for the effect in a new study (random effects).

    The interval is pooled +/- t * sqrt(se_pooled**2 + tau2), where t is the
    two-sided Student-t quantile with k - 2 degrees of freedom and k is the
    number of studies pooled for that gene (Higgins, Thompson and
    Spiegelhalter 2009; Riley et al. 2011; metafor 'predict(pi.type="Riley")').
    The t quantile allows for the uncertainty in the estimates of the pooled
    effect and of tau2, which a normal quantile ignores. It is 3.18 for five
    studies, 2.31 for ten and approaches 1.96 as k grows. The degrees of
    freedom are floored at 1, as in metafor, so a gene pooled from two
    studies gets a very wide interval.

    Parameters
    ----------
    pooled, se_pooled, tau2 : ndarray (n_genes,)
        Pooled effect, its standard error and the between-study variance.
    k : ndarray (n_genes,)
        Number of studies pooled per gene.
    level : float, default 0.95

    Returns
    -------
    (pi_lower, pi_upper) : tuple of ndarray (n_genes,)
    """
    from scipy.stats import t as _t

    df = np.maximum(np.asarray(k, dtype=float) - 2.0, 1.0)
    crit = _t.ppf(0.5 + level / 2.0, df)
    half = crit * np.sqrt(np.asarray(se_pooled, dtype=float) ** 2 + np.asarray(tau2, dtype=float))
    return pooled - half, pooled + half


# Helper: build output DataFrame from vectorized results

def _build_result_df(gene_names, pooled, se_pooled, I2, k_arr,
                     valid_mask, pathway_map, study_info,
                     min_studies, pooling_method,
                     k_filter=None):
    """Build the standard output DataFrame from vectorized arrays.

    Parameters
    ----------
    gene_names : list of str
    pooled, se_pooled, I2 : ndarray (n_genes,)
    k_arr : ndarray (n_genes,) int
        Number of studies pooled for this gene ('n_studies' column).
    valid_mask : ndarray bool (n_genes, n_datasets)
    pathway_map : dict
    study_info : dict gene -> list of dicts
    min_studies : int
    pooling_method : str
        The method key written to the 'pooling_method' column.
    k_filter : ndarray (n_genes,) int, optional
        If provided, used for the 'k >= min_studies' admission filter
        instead of 'k_arr' (the number of studies that report the gene,
        where a method counts fewer of them, e.g. those with a p-value).

    Returns
    -------
    DataFrame with standard columns.
    """
    from scipy import stats as scipy_stats

    k_for_filter = k_arr if k_filter is None else k_filter
    mask = k_for_filter >= min_studies
    indices = np.where(mask)[0]

    _STANDARD_COLS = [
        'names', 'logfoldchanges', 'se', 'z_stat', 'ci_lower',
        'ci_upper', 'pvals_pooled', 'n_studies', 'pathways',
        'study_effects', 'heterogeneity_i2', 'pooling_method']
    if len(indices) == 0:
        return pd.DataFrame(columns=_STANDARD_COLS)

    se_idx = se_pooled[indices]
    pooled_idx = pooled[indices]

    # Wald test against the normal distribution.
    z_stat = np.where(se_idx > 0, pooled_idx / np.where(se_idx > 0, se_idx, 1.0), np.nan)
    pvals = np.clip(2 * scipy_stats.norm.sf(np.abs(z_stat)),
                    1e-300, 1.0)
    ci_lower = pooled_idx - 1.96 * se_idx
    ci_upper = pooled_idx + 1.96 * se_idx

    results = []
    for j, i in enumerate(indices):
        gene = gene_names[i]
        results.append({
            'names': gene,
            'logfoldchanges': float(pooled[i]),
            'se': float(se_pooled[i]),
            'z_stat': float(z_stat[j]),
            'ci_lower': float(ci_lower[j]),
            'ci_upper': float(ci_upper[j]),
            'pvals_pooled': float(pvals[j]),
            'n_studies': int(k_arr[i]),
            'pathways': pathway_map.get(gene),
            'study_effects': study_info.get(gene, []),
            'heterogeneity_i2': float(I2[i]),
            'pooling_method': pooling_method,
        })

    return pd.DataFrame(results)

