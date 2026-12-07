# Case-control permutation calibration for meta-analysis p-values.
#
# Public entry points:
#     'consensus_cc_permutation' -- gene-level, one observed table per method
#     'load_pseudobulk'          -- read a pseudobulk CSV written by the DE tab
#     'load_pseudobulk_covariates' -- the DE run's covariates from that CSV
#
# Pipeline: shuffle the disease/control labels of each study's donors, re-fit
# the study's DE on the shuffled labels, pool across studies with each method
# of the run, and build an empirical null of '-log10(p)' to calibrate the
# observed analytical p-values with the permutation p-value
# '(1 + n_extreme) / (1 + n_null)' ('permutation_p').
#
# DE engine per permutation, 'de_method' (ADR-018, ADR-019):
#     'deseq2_exact'     -- the study's own DE ('fit_deseq2_wald') re-run on
#                           every permutation, with its covariates, on roles
#                           shuffled within the covariate groups. Slow: about
#                           30-40 s per study per core. Each permutation is
#                           saved so a stopped run resumes.
#     'deseq2_vec'       -- the same model and the same shuffles as the exact
#                           engine, fitted by array code over genes
#                           ('kosmic/meta_analysis/vec_deseq2.fit_study'):
#                           the same fold changes, standard errors and p-values
#                           (tests/test_vec_deseq2.py) five to ten times
#                           faster. Needs scipy's private L-BFGS-B interface,
#                           which 'vec_lbfgsb.available()' checks; without it
#                           the run raises rather than use another engine.
#
# Pooling is dispatched via '_matrix_pooler' (the '_MATRIX_POOLERS' table,
# plus SumRank over any best share of studies, 'sumrank_top<NN>').

from __future__ import annotations
from kosmic import MIN_STUDIES, CC_N_PERMS

import numpy as np
import pandas as pd


OLD_LAYOUT_MESSAGE = (
    "{name} is in KOSMIC's old pseudobulk layout (one row per donor). "
    "Run this study's DE again to write it in the current layout: one row "
    "per gene, with the donors in '{donors}' beside it.")


def _read_donors(filepath):
    """The donors file beside a pseudobulk CSV, after checking the layout.

    Stops with a clear message for a file in the old layout (one row per
    donor, the donor details in its first columns) rather than reading it
    the wrong way round, and for a counts file without its donors file.
    """
    from pathlib import Path
    from kosmic.paths import pseudobulk_donors_path
    path = Path(filepath)
    header = pd.read_csv(path, nrows=0)
    donors_path = pseudobulk_donors_path(path)
    if 'condition' in header.columns:
        raise ValueError(OLD_LAYOUT_MESSAGE.format(
            name=path.name, donors=donors_path.name))
    if not donors_path.is_file():
        raise ValueError(
            f"{path.name} has no donors file beside it ({donors_path.name}). "
            "Run this study's DE again to write both.")
    # As text: a donor id such as '001' must stay as written to match the
    # counts' column headers; numbers are converted where they are used.
    donors = pd.read_csv(donors_path, dtype=str, keep_default_na=False)
    return donors.set_index(donors.columns[0])


def load_pseudobulk(filepath: str):
    """Load a pseudobulk saved by the DE workspace ('write_pseudobulk').

    Returns
    -------
    expression : ndarray (n_samples, n_genes)
        Sum counts per sample.
    conditions : ndarray of str (n_samples,)
    gene_names : list of str
    sample_names : list of str
    n_cells : ndarray of int (n_samples,) or None
        Number of cells per sample, if the donors file records it.
    roles : ndarray of str (n_samples,) or None
        Per-sample role assignment ('disease' / 'control' / 'exclude').
        'None' if the donors file has no 'role' column, in which case
        downstream pooling raises a clear error prompting the user to set
        roles on the Inspect tab and re-run DE.
    """
    donors = _read_donors(filepath)
    counts = pd.read_csv(str(filepath), index_col=0)
    counts.index = counts.index.astype(str)
    sample_names = [str(s) for s in donors.index]
    counts.columns = [str(c) for c in counts.columns]
    missing = [s for s in sample_names if s not in counts.columns]
    if missing:
        raise ValueError(f"{filepath}: donors {missing[:5]} are in the donors "
                         "file but not in the counts")
    expression = counts[sample_names].to_numpy(float).T
    conditions = donors['condition'].astype(str).values
    n_cells = (donors['n_cells'].values.astype(int)
               if 'n_cells' in donors.columns else None)
    roles = donors['role'].astype(str).values if 'role' in donors.columns else None
    gene_names = [str(g) for g in counts.index]
    return expression, conditions, gene_names, sample_names, n_cells, roles


def load_pseudobulk_covariates(filepath: str):
    """The sample-level covariates of the DE run, from the donors file.

    Returns
    -------
    pandas.DataFrame or None
        One row per donor (index: the donor id, in the file's order), one
        column per covariate, as text. 'None' for a run whose design had
        no covariates.
    """
    from kosmic.paths import PSEUDOBULK_META_COLUMNS
    donors = _read_donors(filepath)
    cov_cols = [c for c in donors.columns if c not in PSEUDOBULK_META_COLUMNS]
    if not cov_cols:
        return None
    out = donors[cov_cols].astype(str)
    out.index = [str(i) for i in out.index]
    return out

def _pool_reml_pvals(effects, var_matrix, valid_mask):
    """REML pooling, per-gene two-sided Wald p-values."""
    from scipy.stats import norm
    from kosmic.meta_analysis.pooling.reml import _vectorized_reml
    pooled, se_pooled, _, _, _ = _vectorized_reml(
        effects, var_matrix, valid_mask)
    # No pooled SE (no study to pool): no z and no p-value, never z = 0.
    z = np.where(se_pooled > 0, pooled / np.where(se_pooled > 0, se_pooled, 1.0), np.nan)
    pvals = 2 * norm.sf(np.abs(z))
    return np.clip(pvals, 1e-300, 1.0)


# --- Rank-based matrix poolers ---

def _irwin_hall_cdf_vec(x_arr, n):
    """Vectorized Irwin-Hall CDF for an array of x values at fixed n.

    Parameters
    ----------
    x_arr : ndarray (m,)
    n : int

    Returns
    -------
    cdf : ndarray (m,)
    """
    from math import comb, factorial
    x = np.asarray(x_arr, dtype=np.float64)
    result = np.zeros_like(x)
    result[x >= n] = 1.0

    mask = (x > 0) & (x < n)
    if not mask.any():
        return result

    xm = x[mask]
    total = np.zeros_like(xm)
    fn = factorial(n)
    for k_val in range(n + 1):
        diff = xm - k_val
        contrib = np.where(diff > 0, diff, 0.0) ** n
        sign = (-1) ** k_val * comb(n, k_val)
        total += sign * contrib
    result[mask] = total / fn
    return np.clip(result, 0.0, 1.0)


def _pool_sumrank_pvals(pval_matrix, effects_matrix, valid_mask, proportion_top=1.0):
    """SumRank pooling at the matrix level (no DataFrames).

    First ranks genes within each study (fractional rank 0-1),
    then sums ranks across studies and applies Irwin-Hall CDF.

    Parameters
    ----------
    pval_matrix : ndarray (n_genes, n_datasets)
    effects_matrix : ndarray (n_genes, n_datasets)  -- logFCs for direction
    valid_mask : ndarray of bool (n_genes, n_datasets)
    proportion_top : float

    Returns
    -------
    pvals : ndarray (n_genes,)
    """
    from scipy.stats import rankdata

    n_genes, n_ds = pval_matrix.shape
    pvals_out = np.ones(n_genes)

    rank_up = np.full((n_genes, n_ds), np.nan)
    rank_down = np.full((n_genes, n_ds), np.nan)

    for ds_i in range(n_ds):
        vmask = valid_mask[:, ds_i]
        n_valid = vmask.sum()
        if n_valid < 2:
            continue

        p_col = pval_matrix[vmask, ds_i]
        lfc_col = effects_matrix[vmask, ds_i]

        # One-sided directional p: small p + positive lfc -> small up-rank.
        p_up = np.where(lfc_col > 0, p_col / 2, 1.0 - p_col / 2)
        p_down = np.where(lfc_col <= 0, p_col / 2, 1.0 - p_col / 2)

        r_up = rankdata(p_up) / (n_valid + 1)
        r_down = rankdata(p_down) / (n_valid + 1)

        rank_up[vmask, ds_i] = r_up
        rank_down[vmask, ds_i] = r_down

    k_per_gene = valid_mask.sum(axis=1)

    # Group by k so the Irwin-Hall null can be vectorised per group.
    for k in range(2, n_ds + 1):
        gmask = k_per_gene == k
        if not gmask.any():
            continue

        k_eff = k
        if proportion_top < 1.0:
            from kosmic.meta_analysis.pooling.sumrank import top_r
            k_eff = top_r(k, proportion_top)

        ru_group = np.where(np.isnan(rank_up[gmask]), 1.0, rank_up[gmask])
        rd_group = np.where(np.isnan(rank_down[gmask]), 1.0, rank_down[gmask])

        if k_eff < k:
            ru_sorted = np.sort(ru_group, axis=1)[:, :k_eff]
            rd_sorted = np.sort(rd_group, axis=1)[:, :k_eff]
            su = ru_sorted.sum(axis=1)
            sd = rd_sorted.sum(axis=1)
        else:
            su = ru_group.sum(axis=1)
            sd = rd_group.sum(axis=1)

        su = np.minimum(su, k_eff / 2.0)
        sd = np.minimum(sd, k_eff / 2.0)

        if proportion_top < 1.0:
            from kosmic.meta_analysis.pooling.sumrank import _top_r_sum_cdf
            p_up_arr = np.array([_top_r_sum_cdf(s, k, k_eff) for s in su])
            p_down_arr = np.array([_top_r_sum_cdf(s, k, k_eff) for s in sd])
            pvals_out[gmask] = np.minimum(2.0 * np.minimum(p_up_arr, p_down_arr), 1.0)
        else:
            p_up = _irwin_hall_cdf_vec(su, k_eff)
            p_down = _irwin_hall_cdf_vec(sd, k_eff)
            pvals_out[gmask] = np.minimum(2.0 * np.minimum(p_up, p_down), 1.0)

    return np.clip(pvals_out, 1e-300, 1.0)


def _pool_stouffer_pvals(effects, var_matrix, valid_mask, pval_matrix=None,
                         study_weights=None, **kw):
    """Stouffer's Z for CC permutation, weighted as the observed run is
    (pooling.stouffer: √N_eff per study). The shuffle keeps each study's
    numbers of disease and control donors, so the weights are the same on
    every permutation."""
    from scipy.stats import norm
    from kosmic.meta_analysis.pooling.stouffer import weighted_z
    if study_weights is None:
        raise ValueError("Stouffer's permutation needs each study's weight.")
    if pval_matrix is None:
        with np.errstate(divide='ignore', invalid='ignore'):
            z = np.where(var_matrix > 0,
                         effects / np.sqrt(var_matrix), 0.0)
        pval_matrix = 2 * norm.sf(np.abs(z))
    p_valid = (valid_mask & np.isfinite(pval_matrix)
               & (pval_matrix >= 0) & (pval_matrix <= 1))
    k_arr = p_valid.sum(axis=1).astype(int)
    p_safe = np.where(p_valid, np.clip(pval_matrix, 1e-300, 1.0), 1.0)
    z_mag = norm.isf(p_safe / 2.0)
    signs = np.where(effects > 0, 1.0,
                     np.where(effects < 0, -1.0, 0.0))
    z_signed = np.where(p_valid, z_mag * signs, 0.0)
    pooled_z = weighted_z(z_signed, p_valid, study_weights)
    pvals = np.where(k_arr > 0, 2.0 * norm.sf(np.abs(pooled_z)), 1.0)
    return np.clip(pvals, 1e-300, 1.0)


def state_weights(states) -> np.ndarray:
    """√N_eff per study from the donors each study's model compares (the
    roles the permutation shuffles), as pooling.stouffer.study_weights
    takes them from the DE tables."""
    from kosmic.meta_analysis.pooling.stouffer import effective_n
    return np.array([
        float(np.sqrt(effective_n((np.asarray(st['role']) == 'disease').sum(),
                                  (np.asarray(st['role']) == 'control').sum())))
        for st in states], dtype=float)


# Dispatch: pooling_key -> (pool_fn, calling_convention).
# Rule methods (pooling_dispatch.RULE_METHODS, vote counting) have no
# p-value to calibrate and are not listed. SumRank over a best share of
# studies ('sumrank_top<NN>') is built by '_matrix_pooler'.
_MATRIX_POOLERS = {
    'reml':     (_pool_reml_pvals, 'effect'),
    'sumrank':  (lambda pv, eff, mask: _pool_sumrank_pvals(pv, eff, mask, 1.0), 'rank'),
    'stouffer': (_pool_stouffer_pvals, 'pvals'),
}


def _matrix_pooler(key):
    """(pool_fn, kind) for a pooling key, including SumRank over any best
    share of studies ('sumrank_top<NN>'); None for a key not calibrated."""
    if key in _MATRIX_POOLERS:
        return _MATRIX_POOLERS[key]
    from kosmic.meta_analysis.pooling_dispatch import sumrank_proportion
    prop = sumrank_proportion(key)
    if prop is None:
        return None
    return (lambda pv, eff, mask, _p=prop: _pool_sumrank_pvals(pv, eff, mask, _p), 'rank')


# Worker-process state, populated once by '_worker_init'. Reading from
# globals avoids re-pickling pseudobulk / precomputed / perm-indices on
# every per-perm submit.
_W_STATE = None


# ---------------------------------------------------------------------------
# Exact engine (ADR-018)
#
# 'deseq2_exact' re-runs the study's own DE on every permutation: the same
# function the DE workspace calls ('fit_deseq2_wald'), with the design the
# run used, on labels shuffled within the covariate groups. It costs about
# 30-40 s per study per permutation on one core. The vectorised engine
# fits the same model by array code (ADR-019).

CC_ENGINE_EXACT = 'deseq2_exact'
CC_ENGINE_VEC = 'deseq2_vec'

#: The engines that re-fit each study's own model on every permutation, with its
#: covariates and the covariate-stratified shuffle. They share the per-study state,
#: the saved permutations and the refusals of the exact engine.
_REFIT_ENGINES = (CC_ENGINE_EXACT, CC_ENGINE_VEC)


class CCPermutationCancelled(RuntimeError):
    """The caller's 'cancelled' check turned true during the run. Every
    permutation finished before that is kept on disk and is reused when the
    run is started again with the same settings."""


def shuffle_roles(role, strata, rng):
    """Permute the disease/control roles of one study.

    Only donors with a role of 'disease' or 'control' take part: an excluded
    donor is not in the analysis, so it is neither moved into the contrast
    nor given a role. With 'strata' (one integer per donor) the roles are
    permuted within each stratum, so the covariate-by-condition table of the
    study is the same on every permutation; without it, among all donors in
    the contrast.
    """
    role = np.asarray(role)
    out = role.copy()
    in_model = np.isin(role, ('disease', 'control'))
    if strata is None:
        groups = [np.flatnonzero(in_model)]
    else:
        strata = np.asarray(strata)
        groups = [np.flatnonzero(in_model & (strata == s))
                  for s in np.unique(strata[in_model])]
    for g in groups:
        if len(g) > 1:
            out[g] = role[g][rng.permutation(len(g))]
    return out


def exact_study_state(pb, seed, study_index, stratify=True):
    """Everything the exact engine needs about one study, built once.

    Raises ValueError, naming the study, when the permutation cannot
    reproduce the study's DE: its run adjusted for covariates its pseudobulk
    file does not carry, or no donor can change role.
    """
    import math
    from kosmic.de.de_analysis import usable_covariates

    name = pb.get('dataset_name') or f'study {study_index + 1}'
    role = pb.get('role')
    if role is None:
        raise ValueError(f"Exact CC perm: study '{name}' has no 'role' column.")
    role = np.asarray(role).astype(str)
    missing = list(pb.get('missing_covariates') or ())
    if missing:
        raise ValueError(
            f"Exact CC perm: the DE run of study '{name}' adjusted for "
            f"{', '.join(missing)}, but its pseudobulk file does not carry "
            "them. Repeat that study's DE run so the file is written with "
            "its covariates (ADR-018).")
    samples = pb.get('samples')
    samples = ([str(s) for s in samples] if samples is not None
               else [f'{name}_{i}' for i in range(len(role))])

    sample_df = pd.DataFrame({'sample': samples, 'role': role})
    covariates = []
    cov = pb.get('covariates')
    if cov is not None:
        cov = cov.reindex(samples)
        for c in cov.columns:
            sample_df[c] = cov[c].astype(str).to_numpy()
            covariates.append(str(c))

    in_model = np.isin(role, ('disease', 'control'))
    n_dis = int((role == 'disease').sum())
    n_ctl = int((role == 'control').sum())
    if n_dis < 1 or n_ctl < 1:
        raise ValueError(
            f"Exact CC perm: study '{name}' needs at least one disease and "
            "one control donor.")
    usable = (usable_covariates(sample_df[in_model].reset_index(drop=True),
                                covariates, role[in_model])
              if covariates else [])

    strata, n_labelings = None, math.comb(n_dis + n_ctl, n_dis)
    if stratify and usable:
        keys = sample_df[usable].astype(str).agg('|'.join, axis=1).to_numpy()
        strata = pd.factorize(keys)[0]
        n_labelings = 1
        movable = False
        for s in np.unique(strata[in_model]):
            sel = in_model & (strata == s)
            k = int((role[sel] == 'disease').sum())
            n_labelings *= math.comb(int(sel.sum()), k)
            movable = movable or (0 < k < int(sel.sum()))
        if not movable:
            raise ValueError(
                f"Exact CC perm: in study '{name}' no donor can change role "
                f"within the {', '.join(usable)} groups, so the permutation "
                "has nothing to shuffle.")

    return {
        'name': name, 'study_index': study_index, 'seed': seed,
        'expr': np.asarray(pb['expression'], dtype=float),
        'genes': list(pb['gene_names']),
        'gene_pos': {g: i for i, g in enumerate(pb['gene_names'])},
        'sample_df': sample_df, 'covariates': covariates, 'usable': usable,
        'role': role, 'strata': strata, 'n_labelings': int(n_labelings),
    }


def _exact_de(state, perm_i):
    """The study's DE on the labels of permutation 'perm_i'.

    The shuffle is seeded by (run seed, permutation, study), so a run that
    is stopped and started again, or extended, uses the same shuffles.
    Returns (log2 fold change, p-value, standard error) over the study's
    genes -- the unshrunk estimates the pooling reads -- and whether the fit
    ran. A fit that fails leaves the study missing from that permutation.
    """
    from kosmic.de.de_analysis import fit_deseq2_wald

    n = len(state['genes'])
    lfc, pvals, ses = (np.full(n, np.nan) for _ in range(3))
    rng = np.random.default_rng(
        [state['seed'], perm_i, state['study_index']])
    sample_df = state['sample_df'].copy()
    sample_df['role'] = shuffle_roles(state['role'], state['strata'], rng)
    # None = the study's usual expression filter. 0 = its CPM rule off: the
    # pseudobulk came from a DE run whose genes already passed it, and with
    # only those genes the library sizes are smaller, so the rule would drop
    # more. The summed-count rule is unchanged by a shuffle.
    fmc = state.get('filter_min_count')
    fmc_kw = {} if fmc is None else {'filter_min_count': fmc}
    if state.get('engine') == CC_ENGINE_VEC:
        # The same model and shuffle as below, fitted by array code (ADR-019).
        from kosmic.meta_analysis.vec_deseq2 import fit_study
        try:
            fit = fit_study(state['expr'], sample_df, state['genes'],
                            covariates=state['covariates'], **fmc_kw)
        except Exception:  # noqa: BLE001 -- one failed fit must not end a run
            return lfc, pvals, ses, False
        if fit is None:
            return lfc, pvals, ses, False
        lfc, ses, pvals = fit
        return lfc, pvals, ses, True
    try:
        fit = fit_deseq2_wald(state['expr'], sample_df, state['genes'],
                              covariates=state['covariates'],
                              n_cpus=1, quiet=True, **fmc_kw)
    except Exception:  # noqa: BLE001 -- one failed fit must not end a run
        return lfc, pvals, ses, False
    if fit is None:
        return lfc, pvals, ses, False
    res = fit.ds.results_df
    pos = np.array([state['gene_pos'].get(g, -1) for g in res.index])
    ok = pos >= 0
    lfc[pos[ok]] = res['log2FoldChange'].to_numpy(float)[ok]
    ses[pos[ok]] = res['lfcSE'].to_numpy(float)[ok]
    pvals[pos[ok]] = res['pvalue'].to_numpy(float)[ok]
    return lfc, pvals, ses, True


def _worker_init(precomputed, ds_gene_indices, n_genes, n_ds,
                 min_studies, method_keys, universe_mask=None):
    """Push static-per-run data into the worker process's globals.

    Used as 'ProcessPoolExecutor(initializer=...)' (also called inline
    in the single-worker path). 'precomputed' holds each study's state
    for the re-fitting engine ('exact_study_state').
    """
    global _W_STATE
    import functools
    method_specs = []
    for key in method_keys:
        entry = _matrix_pooler(key)
        if entry is None:
            continue
        pool_fn, mode = entry
        if key == 'stouffer':
            pool_fn = functools.partial(pool_fn, study_weights=state_weights(precomputed))
        method_specs.append((key, pool_fn, mode))

    _W_STATE = {
        'precomputed': precomputed,
        'ds_gene_indices': ds_gene_indices,
        'n_genes': n_genes,
        'n_ds': n_ds,
        'min_studies': min_studies,
        'method_specs': method_specs,
        # Boolean over the unified gene index, or None: when set, the null
        # keeps only these genes (the observed table's gene universe).
        'universe_mask': universe_mask,
    }


def _cc_perm_core(perm_i):
    """Run a single consensus CC permutation. Reads config from '_W_STATE'.

    Returns
    -------
    (dict, int)
        The dict maps method_key -> 1-D ndarray of -log10(p) for genes
        passing the min_studies filter on this permutation (empty if none
        pass). The int is the number of study fits that failed.
    """
    s = _W_STATE
    precomputed = s['precomputed']
    ds_gene_indices = s['ds_gene_indices']
    n_genes = s['n_genes']
    n_ds = s['n_ds']
    min_studies = s['min_studies']
    method_specs = s['method_specs']

    effects_matrix = np.full((n_genes, n_ds), np.nan)
    var_matrix = np.full((n_genes, n_ds), np.nan)
    pval_matrix = np.full((n_genes, n_ds), np.nan)

    failed_fits = 0
    for ds_i in range(n_ds):
        logfcs, pvals, ses, fit_ok = _exact_de(precomputed[ds_i], perm_i)
        failed_fits += int(not fit_ok)

        gi = ds_gene_indices[ds_i]
        # A gene with no p-value (a Cook's outlier) is not a valid estimate
        # for any method, so the null and the observed table agree on it.
        valid = (np.isfinite(logfcs) & np.isfinite(ses) & (ses > 0)
                 & np.isfinite(pvals))
        effects_matrix[gi[valid], ds_i] = logfcs[valid]
        var_matrix[gi[valid], ds_i] = ses[valid] ** 2
        pval_matrix[gi[valid], ds_i] = pvals[valid]

    universe_mask = s.get('universe_mask')
    if universe_mask is not None:
        # Studies are still fitted on every gene (size factors, dispersion
        # trend); only the genes the observed table tests are pooled, so
        # rank-based methods rank among the same genes as the observed run.
        outside = ~universe_mask
        effects_matrix[outside] = np.nan
        var_matrix[outside] = np.nan
        pval_matrix[outside] = np.nan
    valid_mask = (np.isfinite(effects_matrix) &
                  np.isfinite(var_matrix) & (var_matrix > 0))
    gene_mask = valid_mask.sum(axis=1) >= min_studies

    one_result = {}
    if not gene_mask.any():
        return one_result, failed_fits

    for key, pool_fn, mode in method_specs:
        if mode == 'rank':
            pp = pool_fn(pval_matrix, effects_matrix, valid_mask)
        elif mode == 'pvals':
            pp = pool_fn(effects_matrix, var_matrix, valid_mask,
                         pval_matrix=pval_matrix)
        else:
            pp = pool_fn(effects_matrix, var_matrix, valid_mask)

        p = pp[gene_mask]
        vp = np.isfinite(p) & (p > 0)
        if vp.any():
            one_result[key] = -np.log10(p[vp])

    return one_result, failed_fits


def _cc_perm_task(perm_i):
    """Executor entry point: the permutation index with its result."""
    one, failed_fits = _cc_perm_core(perm_i)
    return perm_i, one, failed_fits


def permutation_p(null_values, observed):
    """Permutation p-value of each observed statistic against a null sample.

    '(1 + number of null values >= observed) / (1 + number of null values)':
    the observed statistic counts as one draw of its own null, so the
    p-value is never zero, and a tie with a null value counts against the
    observed one.

    Parameters
    ----------
    null_values : array-like of float
        The null statistics (here -log10 of the pooled p-values), all genes
        and permutations together.
    observed : array-like of float
    """
    null_sorted = np.sort(np.asarray(null_values, dtype=float))
    observed = np.asarray(observed, dtype=float)
    n_ge = null_sorted.size - np.searchsorted(null_sorted, observed, side='left')
    return (1.0 + n_ge) / (null_sorted.size + 1.0)


def _fingerprint(state):
    """A short hash of one study's donors, roles, genes and counts, so saved
    permutations are reused only for the data they were made from."""
    import hashlib
    h = hashlib.sha1()
    h.update('|'.join(state['sample_df']['sample']).encode())
    h.update('|'.join(state['role']).encode())
    h.update('|'.join(state['genes']).encode())
    h.update(repr(float(state['expr'].sum())).encode())
    return h.hexdigest()[:12]


def _run_exact_permutations(init_args, n_perms, method_keys, n_workers,
                            resume_dir, signature, cancelled,
                            progress_cb, status_cb):
    """Run (or resume) the exact permutations; return the null chunks.

    Each finished permutation is written to 'resume_dir/perm_<n>.npz', so a
    stopped run keeps its work. A saved permutation is reused when the
    manifest matches this run's settings and the file holds every requested
    method; otherwise the folder is cleared and the run starts again.

    Returns
    -------
    (dict, dict)
        method_key -> list of 1-D arrays of -log10(p), one per permutation;
        and a record of the run (permutations done, resumed, failed study
        fits, seconds per permutation).
    """
    import json
    import time
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from pathlib import Path

    say = status_cb or (lambda msg: None)
    label = 'Exact' if signature['engine'] == CC_ENGINE_EXACT else 'Vectorised'
    null_chunks = {k: [] for k in method_keys}
    done = set()
    failed_total = 0
    folder = Path(resume_dir) if resume_dir else None

    def take(one):
        for k in method_keys:
            if k in one:
                null_chunks[k].append(one[k])

    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)
        manifest = folder / 'manifest.json'
        stale = False
        if manifest.exists():
            try:
                stale = json.loads(manifest.read_text()) != signature
            except (OSError, ValueError):
                stale = True
        if stale:
            for f in folder.glob('perm_*.npz'):
                f.unlink()
            say("Saved permutations were made with other settings or data; "
                "starting the permutations again.")
        manifest.write_text(json.dumps(signature, indent=1, sort_keys=True))
        for i in range(n_perms):
            f = folder / f'perm_{i:05d}.npz'
            if not f.exists():
                continue
            try:
                with np.load(f) as z:
                    if not set(method_keys) <= set(z['_methods'].tolist()):
                        continue
                    take({k: z[k] for k in method_keys if k in z.files})
                    failed_total += int(z['_failed'])
            except (OSError, ValueError, KeyError):
                continue          # unreadable (e.g. cut off mid-write): redo it
            done.add(i)
    n_resumed = len(done)
    todo = [i for i in range(n_perms) if i not in done]
    if n_resumed:
        say(f"{label} CC permutation: {n_resumed} of {n_perms} permutations "
            "already saved; continuing.")

    started = time.time()
    n_now = 0

    def finished(i, one, failed):
        nonlocal failed_total, n_now
        failed_total += failed
        n_now += 1
        done.add(i)
        take(one)
        if folder is not None:
            np.savez_compressed(
                folder / f'perm_{i:05d}.npz',
                _methods=np.array(sorted(method_keys)), _failed=failed, **one)
        if failed == signature['n_studies'] and n_now == 1:
            raise RuntimeError(
                f"{label} CC permutation: every study fit failed on the first "
                "permutation; the design cannot be fitted on shuffled labels.")
        per = (time.time() - started) / n_now
        left = per * (len(todo) - n_now) / max(1, min(n_workers, len(todo)))
        if progress_cb:
            progress_cb(len(done), n_perms)
        say(f"{label} CC permutation {len(done)}/{n_perms}; about "
            f"{left / 60:.0f} min left")

    if todo:
        workers = max(1, min(n_workers, len(todo)))
        if workers <= 1:
            _worker_init(*init_args)
            for i in todo:
                if cancelled and cancelled():
                    raise CCPermutationCancelled(
                        f"stopped after {len(done)} of {n_perms} permutations")
                finished(*_cc_perm_task(i))
        else:
            cost = ("about 30-40 s per study per permutation on one core"
                    if signature['engine'] == CC_ENGINE_EXACT
                    else "about 6-14 s per study per permutation on one core")
            say(f"{label} CC permutation: {len(todo)} permutations on "
                f"{workers} processes ({cost}).")
            executor = ProcessPoolExecutor(
                max_workers=workers, initializer=_worker_init,
                initargs=init_args)
            stopped = False
            try:
                futures = [executor.submit(_cc_perm_task, i) for i in todo]
                for fut in as_completed(futures):
                    finished(*fut.result())
                    if cancelled and cancelled():
                        stopped = True
                        break
            finally:
                executor.shutdown(wait=not stopped, cancel_futures=True)
                if stopped:
                    for proc in list(getattr(executor, '_processes', {}).values()):
                        try:
                            proc.terminate()
                        except Exception:  # noqa: BLE001 -- best effort
                            pass
            if stopped:
                raise CCPermutationCancelled(
                    f"stopped after {len(done)} of {n_perms} permutations")

    return null_chunks, {
        'n_done': len(done), 'n_resumed': n_resumed,
        'failed_fits': failed_total,
        'seconds_per_permutation': ((time.time() - started) / n_now
                                    if n_now else None),
        'n_workers': n_workers,
    }


# Consensus CC permutation -- shared DE, three poolers

def consensus_cc_permutation(pseudobulk_data, method_meta_dfs,
                             n_perms=CC_N_PERMS, seed=42,
                             de_method=CC_ENGINE_VEC,
                             min_studies=MIN_STUDIES,
                             progress_cb=None,
                             status_cb=None,
                             stratify=True,
                             resume_dir=None,
                             cancelled=None,
                             n_workers=None,
                             gene_universe=None,
                             refilter=True):
    """CC permutation calibration for consensus: shares DE across all poolers.

    Parameters
    ----------
    pseudobulk_data : list of dict
        From 'load_pseudobulk_set'. Each dict must include a per-sample
        'role' ndarray ('disease' / 'control' / 'exclude'). The exact
        engine also reads 'samples' and 'covariates' (ADR-018).
    method_meta_dfs : dict[str, DataFrame]
        Observed analytical results per method key (e.g. 'reml', 'sumrank_top50').
    n_perms, seed, min_studies : standard.
    de_method : str
        The permutation DE engine. 'deseq2_exact' re-runs the study's own
        DE on every permutation. 'deseq2_vec' fits the same model on the same
        shuffles by array code, five to ten times faster (ADR-019); it raises
        RuntimeError when scipy's private L-BFGS-B interface is not usable.
        Any other value raises ValueError.
    progress_cb : callable(current, total), optional
    status_cb : callable(message), optional
        Setup-phase status (DE precompute, gene-index union, pool startup) --
        the first perm doesn't complete for ~30-60s.
    stratify : bool
        Permute within the covariate groups of the design.
    resume_dir : path, optional
        Folder where each finished permutation is saved, so a stopped run
        continues instead of starting again.
    cancelled : callable() -> bool, optional
        Polled after each permutation; when true the run stops with
        CCPermutationCancelled and keeps what it saved.
    n_workers : int, optional
        Processes to use (default: cores - 2).
    gene_universe : iterable of str, optional
        The genes the observed results test. When given, each permutation
        still fits every study on all its genes (size factors and the
        dispersion trend as in the real fit), but only these genes enter
        the null distribution, and only these genes are calibrated (rows
        outside it are dropped from the returned frames). Default: every
        gene pooled from at least *min_studies* studies.
    refilter : bool
        True (default) re-applies the DE expression filter to the
        pseudobulk on every permutation. False turns off its CPM rule
        (min_count 0), for pseudobulk saved by a DE run whose genes already
        passed the filter: with only those genes saved, library sizes are
        smaller than in the real fit and the CPM rule drops some genes the
        real fit tested. The summed-count rule stays; a shuffle cannot
        change it.

    Returns
    -------
    dict[str, DataFrame]
        Calibrated results per method key. Each frame's
        'attrs["cc_permutation"]' records how the calibration was made.
    """
    engine = de_method
    if engine not in _REFIT_ENGINES:
        raise ValueError(
            f"Unknown CC permutation engine {de_method!r}: use "
            f"{CC_ENGINE_VEC!r} or {CC_ENGINE_EXACT!r}.")

    # Role masks come from the pseudobulk's 'role' column (populated upstream
    # by load_pseudobulk_set; this function does not read settings.json).
    for pb in pseudobulk_data:
        role = pb.get('role')
        if role is None:
            raise ValueError(
                f"Consensus CC perm: study "
                f"'{pb.get('dataset_name', '?')}' has no 'role' column. "
                "Re-confirm the disease/control assignment in the "
                "Inspect tab and regenerate the pseudobulk."
            )

    obs_neglogp = {}
    for key, mdf in method_meta_dfs.items():
        pval_col = 'pvals_pooled' if 'pvals_pooled' in mdf.columns else 'pval'
        p_obs = mdf[pval_col].to_numpy(float)
        usable = np.isfinite(p_obs) & (p_obs > 0)
        obs_neglogp[key] = dict(zip(mdf['names'].to_numpy()[usable],
                                    -np.log10(p_obs[usable])))

    if engine == CC_ENGINE_VEC:
        from kosmic.meta_analysis.vec_lbfgsb import available
        if not available():
            raise RuntimeError(
                "The vectorised CC permutation engine needs scipy's private "
                "L-BFGS-B interface, which this scipy version does not provide "
                "in the form it expects. Use the exact engine instead.")
    n_ds = len(pseudobulk_data)
    exact_states = []
    if status_cb:
        if engine == CC_ENGINE_EXACT:
            import pydeseq2
            status_cb(
                f"CC perm DE engine: exact -- each study's own DE (pydeseq2 "
                f"v{pydeseq2.__version__}) re-run on every permutation")
        elif engine == CC_ENGINE_VEC:
            import pydeseq2
            status_cb(
                f"CC perm DE engine: vectorised -- each study's own DE model "
                f"(pydeseq2 v{pydeseq2.__version__}) fitted by array code on "
                "every permutation")
    for pb_i, pb in enumerate(pseudobulk_data):
        state = exact_study_state(pb, seed, pb_i, stratify=stratify)
        state['engine'] = engine
        if not refilter:
            state['filter_min_count'] = 0
        exact_states.append(state)

    # Stouffer's observed Z weighted each study by the donors its DE table
    # gives; the null weights it by the donors of its pseudobulk. They are
    # the same donors, or the null would not match the observed statistic.
    observed_w = getattr(method_meta_dfs.get('stouffer'), 'attrs', {}).get('study_weights')
    if observed_w:
        obs = np.sort(np.array(list(observed_w.values()), dtype=float))
        null_w = np.sort(state_weights(exact_states))
        if obs.size != null_w.size or not np.allclose(obs, null_w, rtol=1e-9):
            raise ValueError(
                "Stouffer's weights differ between the studies' DE tables and "
                "their pseudobulk files, so the permutation would not compare "
                "like with like. Run the studies' DE again so both are written "
                "from the same donors.")

    if status_cb:
        status_cb("Unifying gene index across studies…")
    gene_to_idx = {}
    for pb in pseudobulk_data:
        for g in pb['gene_names']:
            if g not in gene_to_idx:
                gene_to_idx[g] = len(gene_to_idx)
    n_genes = len(gene_to_idx)

    ds_gene_indices = [
        np.array([gene_to_idx[g] for g in pb['gene_names']])
        for pb in pseudobulk_data
    ]

    universe_mask = None
    universe = None
    if gene_universe is not None:
        universe = {str(g) for g in gene_universe}
        universe_mask = np.fromiter((g in universe for g in gene_to_idx),
                                    dtype=bool, count=n_genes)
        if not universe_mask.any():
            raise ValueError("gene_universe shares no gene with the pseudobulk.")
        obs_neglogp = {k: {g: v for g, v in d.items() if g in universe}
                       for k, d in obs_neglogp.items()}

    # Each permutation draws its own shuffles, seeded per permutation and
    # study, so a resumed or extended run reproduces them.
    import os

    method_keys = list(method_meta_dfs.keys())
    if n_workers is None:
        n_workers = max(1, (os.cpu_count() or 1) - 2)

    init_args = (exact_states, ds_gene_indices, n_genes, n_ds, min_studies,
                 method_keys, universe_mask)

    import pydeseq2
    signature = {
        'format': 1, 'engine': engine, 'seed': int(seed),
        'stratify': bool(stratify), 'min_studies': int(min_studies),
        'pydeseq2': pydeseq2.__version__, 'n_studies': n_ds,
        'studies': [{'name': s['name'], 'donors': len(s['role']),
                     'genes': len(s['genes']),
                     'covariates': s['covariates'], 'usable': s['usable'],
                     'fingerprint': _fingerprint(s)}
                    for s in exact_states],
    }
    if engine == CC_ENGINE_VEC:
        import scipy
        signature['scipy'] = scipy.__version__
    # Recorded only when set, so runs with the defaults keep the
    # signature their saved permutations were written under.
    if universe is not None:
        import hashlib
        signature['gene_universe'] = {
            'genes': int(universe_mask.sum()),
            'sha1': hashlib.sha1('\n'.join(sorted(universe)).encode()).hexdigest()}
    if not refilter:
        signature['refilter'] = False
    null_chunks, run_info = _run_exact_permutations(
        init_args, n_perms, method_keys, n_workers, resume_dir,
        signature, cancelled, progress_cb, status_cb)

    calibrated_dfs = {}
    for key, mdf in method_meta_dfs.items():
        chunks = null_chunks.get(key, [])
        if not chunks:
            calibrated_dfs[key] = mdf
            continue

        null_arr = np.sort(np.concatenate(chunks))
        n_null = null_arr.size
        obs = obs_neglogp[key]

        pval_col = 'pvals_pooled' if 'pvals_pooled' in mdf.columns else 'pval'
        result = mdf.copy()
        n_outside = 0
        if universe is not None:
            inside = result['names'].astype(str).isin(universe).to_numpy()
            n_outside = int((~inside).sum())
            result = result[inside]
        result['pvals_analytical'] = result[pval_col].copy()

        # The permutation p-value: (1 + null values at least as extreme as
        # the observed one) / (1 + number of null values). The observed
        # statistic counts as one draw of its own null, so a calibrated
        # p-value is never zero and never below 1 / (n + 1).
        obs_vals = np.array([obs.get(g, np.nan) for g in result['names']],
                            dtype=float)
        have = np.isfinite(obs_vals)
        calibrated = np.ones(len(result))
        calibrated[have] = permutation_p(null_arr, obs_vals[have])

        result['pvals_pooled'] = calibrated
        result = result.sort_values('pvals_pooled').reset_index(drop=True)
        result.attrs['cc_permutation'] = {
            'engine': engine, 'n_permutations_requested': int(n_perms),
            'n_permutations': int(run_info.get('n_done', len(chunks))),
            'seed': int(seed), 'stratified': bool(stratify),
            'null_values': int(n_null),
            'smallest_calibrated_p': 1.0 / (n_null + 1.0),
            'covariates': {s['name']: s['usable'] for s in exact_states},
            'fewest_distinct_labelings': min(
                s['n_labelings'] for s in exact_states),
            'failed_study_fits': int(run_info.get('failed_fits', 0)),
            'seconds_per_permutation': run_info.get('seconds_per_permutation'),
            'resumed_permutations': int(run_info.get('n_resumed', 0)),
            'gene_universe': (None if universe is None
                              else int(universe_mask.sum())),
            'rows_outside_universe_dropped': n_outside,
            'refilter': bool(refilter),
        }
        calibrated_dfs[key] = result

    return calibrated_dfs
