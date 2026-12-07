# Stouffer's Z-score method, weighted by each study's size (Liptak 1958;
# Whitlock 2005; the sample-size scheme of METAL, Willer et al. 2010).
#
# Per-study signed Z::
#
#     zᵢ = Φ⁻¹(1 − pᵢ/2) · sign(logFCᵢ)
#
# Weight: the square root of the study's effective number of donors, for a
# disease/control comparison (METAL's N_eff)::
#
#     wᵢ = √N_effᵢ,   N_effᵢ = 4 / (1/n_diseaseᵢ + 1/n_controlᵢ)
#
# Pooled, over the studies that tested the gene::
#
#     Z = Σᵢ wᵢ·zᵢ / √(Σᵢ wᵢ²)    ∼ N(0, 1) under H0
#
# If each study's z grows with √n for a common effect, these weights give
# the most powerful combination; equal weights (Σ zᵢ / √k) are optimal only
# when the studies are the same size. Weights of 1/SE would make the method
# the fixed-effect inverse-variance meta-analysis, so they are not used.
# Direction-aware (uses the sign of logFC).
from __future__ import annotations
from kosmic import MIN_STUDIES

import numpy as np

from .pooling_core import (
    _build_effect_matrices,
    _build_result_df,
)


def effective_n(n_disease, n_control):
    """METAL's effective sample size of a disease/control comparison,
    4 / (1/n_disease + 1/n_control): the total for a balanced study, less
    for an unbalanced one."""
    n_d = np.asarray(n_disease, dtype=float)
    n_c = np.asarray(n_control, dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        return 4.0 / (1.0 / n_d + 1.0 / n_c)


def study_weights(datasets) -> np.ndarray:
    """√N_eff per study, from the donors its DE compared ('disease_samples'
    and 'control_samples', which the DE result writes on every row).

    Raises ValueError, naming the study, when a table does not say how many
    donors it compared: Stouffer cannot weight a study it cannot size."""
    weights = []
    for i, df in enumerate(datasets):
        name = (str(df['dataset'].iloc[0]) if 'dataset' in df.columns and len(df)
                else f"study {i + 1}")
        if not {'disease_samples', 'control_samples'} <= set(df.columns):
            raise ValueError(
                f"Stouffer weights each study by its donors, but the result "
                f"table of {name} does not give them (no 'disease_samples' and "
                f"'control_samples' columns). Run its DE again in KOSMIC.")
        n_d = np.nanmedian(df['disease_samples'].to_numpy(float))
        n_c = np.nanmedian(df['control_samples'].to_numpy(float))
        if not (np.isfinite(n_d) and np.isfinite(n_c) and n_d > 0 and n_c > 0):
            raise ValueError(
                f"Stouffer weights each study by its donors, but the result "
                f"table of {name} gives no disease or no control donors.")
        weights.append(float(np.sqrt(effective_n(n_d, n_c))))
    return np.array(weights, dtype=float)


def weighted_z(z_signed, p_valid, weights):
    """Σ wᵢzᵢ / √(Σ wᵢ²) per gene over the studies in 'p_valid'; blank (NaN)
    where no study tested the gene. 'weights' is one weight per study (column)."""
    w = np.where(p_valid, np.asarray(weights, dtype=float)[None, :], 0.0)
    norm = np.sqrt((w ** 2).sum(axis=1))
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(norm > 0, (w * z_signed).sum(axis=1) / np.where(norm > 0, norm, 1.0),
                        np.nan)


def stouffer_fast(datasets, min_studies=MIN_STUDIES, progress_callback=None):
    """Stouffer's Z meta-analysis, weighted by √N_eff (vectorised).

    Parameters
    ----------
    datasets : list of DataFrames
        Each with columns: names, logfoldchanges, se, pvals (or pvals_adj),
        disease_samples and control_samples (the donors its DE compared).
    min_studies : int
        Admission criterion on the raw per-gene study count.
    progress_callback : callable, optional

    Returns
    -------
    DataFrame
        Standard meta-analysis columns. Pooled logFC / SE / I² are REML's,
        for the volcano and CI display.
        'z_stat' is the actual Stouffer pooled Z (the real test
        statistic); 'pvals_pooled' is the two-sided normal tail of
        '|Z|'. 'attrs["study_weights"]' holds each study's weight.
    """
    from scipy.stats import norm

    if progress_callback:
        progress_callback(0, 1)

    weights = study_weights(datasets)
    (gene_names, effects_matrix, var_matrix, valid_mask,
     pathway_map, study_info, _dataset_names, pval_matrix) = \
        _build_effect_matrices(datasets)

    # Every study with a p-value counts, p = 1 included (z = 0). Each p is
    # used as it is: the only limit is 1e-300, which keeps a p of 0 (an
    # underflow) finite, so no study's evidence is capped.
    p_valid = (valid_mask & np.isfinite(pval_matrix)
               & (pval_matrix >= 0) & (pval_matrix <= 1))
    k_arr = p_valid.sum(axis=1).astype(int)
    p_safe = np.where(p_valid, np.clip(pval_matrix, 1e-300, 1.0), 1.0)
    z_mag = norm.isf(p_safe / 2.0)
    signs = np.where(effects_matrix > 0, 1.0,
                     np.where(effects_matrix < 0, -1.0, 0.0))
    z_signed = np.where(p_valid, z_mag * signs, 0.0)

    pooled_z = weighted_z(z_signed, p_valid, weights)

    pvals = np.where(k_arr > 0,
                     2.0 * norm.sf(np.abs(pooled_z)), 1.0)
    pvals = np.clip(pvals, 1e-300, 1.0)

    # For reference beside the Stouffer Z: REML's pooled effect, SE and I²
    # (the effect-size method's own estimate), labelled as REML's where shown.
    from .reml import _vectorized_reml
    mean_lfc, se_pooled, _tau2, I2, _wre = _vectorized_reml(
        effects_matrix, var_matrix, valid_mask)

    result = _build_result_df(
        gene_names, mean_lfc, se_pooled, I2, k_arr,
        valid_mask, pathway_map, study_info, min_studies,
        pooling_method='stouffer')
    if not result.empty:
        pval_by_gene = dict(zip(gene_names, pvals))
        result['pvals_pooled'] = result['names'].map(pval_by_gene).astype(float)
        # Override z_stat with the actual Stouffer pooled Z (the real
        # test statistic). _build_result_df computed effect/se = 0/0 = 0
        # because Stouffer doesn't have a per-gene SE.
        z_by_gene = dict(zip(gene_names, pooled_z))
        result['z_stat'] = result['names'].map(z_by_gene).astype(float)
    result.attrs['study_weights'] = dict(zip(_dataset_names, weights.tolist()))

    if progress_callback:
        progress_callback(1, 1)

    return result
