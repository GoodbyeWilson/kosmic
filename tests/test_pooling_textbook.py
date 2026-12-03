"""Stouffer's is the textbook method: each study's p-value is
used as it is (no floor at 1/n_genes), a study with p = 1 counts (z = 0), and a
p of 0 (an underflow) counts as the most significant value rather than being
dropped. The permutation engine pools the same way as the analytical method,
so a calibration's null matches the observed statistic. SumRank's z takes the
sign of the direction its rank test found."""
import numpy as np
import pandas as pd
from scipy import stats

from kosmic.meta_analysis.cc_permutation import _pool_reml_pvals, _pool_stouffer_pvals
from kosmic.meta_analysis.pooling.reml import reml_fast
from kosmic.meta_analysis.pooling.stouffer import stouffer_fast
from kosmic.meta_analysis.pooling.sumrank import sumrank_fast

# Gene G0: very strong in every study (p far below 1/n_genes); G1: p = 1 in one
# study; G2: p = 0 (underflow) in one study; the rest moderate.
P = np.array([
    [1e-30, 1e-25, 1e-40],
    [0.01, 1.0, 0.02],
    [0.0, 0.03, 0.04],
    [0.2, 0.5, 0.7],
    [0.04, 0.3, 0.9],
])
LFC = np.array([
    [1.0, 1.2, 0.9],
    [0.5, 0.0, 0.4],
    [0.8, 0.6, 0.5],
    [-0.2, 0.1, -0.3],
    [0.3, -0.1, 0.05],
])
NAMES = [f'G{i}' for i in range(len(P))]


# Studies of different sizes, so the weights matter: disease and control donors.
N_D = np.array([20, 6, 10])
N_C = np.array([20, 4, 8])
W = np.sqrt(4.0 / (1.0 / N_D + 1.0 / N_C))     # √N_eff: √20, √9.6, √(80/9)


def _studies():
    return [pd.DataFrame({'names': NAMES, 'logfoldchanges': LFC[:, j], 'se': 0.2,
                          'pvals': P[:, j], 'dataset': f'S{j}',
                          'disease_samples': N_D[j], 'control_samples': N_C[j]})
            for j in range(P.shape[1])]


def _textbook_stouffer(p, lfc, w=W):
    """Liptak's weighted Z: Σ wᵢzᵢ / √(Σ wᵢ²)."""
    z = np.sign(lfc) * stats.norm.isf(np.clip(p, 1e-300, 1.0) / 2)
    return (w * z).sum() / np.sqrt((w ** 2).sum())


def _row(df, g):
    return df.set_index('names').loc[g]


def test_stouffer_uses_each_p_as_it_is():
    out = stouffer_fast(_studies(), min_studies=2)
    for i, g in enumerate(NAMES):
        np.testing.assert_allclose(_row(out, g)['z_stat'], _textbook_stouffer(P[i], LFC[i]),
                                   rtol=1e-12)
    # No cap: G0's z is far above the 1/n_genes ceiling of the old floor
    # (isf(1/(2*5)) * sqrt(3) ~ 2.8).
    assert _row(out, 'G0')['z_stat'] > 15


def test_a_study_with_p_1_counts():
    out = stouffer_fast(_studies(), min_studies=2)
    assert _row(out, 'G1')['n_studies'] == 3
    # z = (w1·z1 + w2·0 + w3·z3) / √(w1² + w2² + w3²): study 2 still counts
    np.testing.assert_allclose(_row(out, 'G1')['z_stat'], _textbook_stouffer(P[1], LFC[1]))


def test_the_permutation_engine_pools_stouffer_as_the_analytical_method():
    valid = np.ones_like(P, dtype=bool)
    engine = _pool_stouffer_pvals(LFC, np.full_like(P, 0.04), valid, pval_matrix=P,
                                  study_weights=W)
    out = stouffer_fast(_studies(), min_studies=2).set_index('names').loc[NAMES]
    np.testing.assert_allclose(engine, out['pvals_pooled'].to_numpy(float), rtol=1e-9)


def test_the_permutation_engine_pools_reml_as_the_analytical_method():
    valid = np.ones_like(P, dtype=bool)
    engine = _pool_reml_pvals(LFC, np.full_like(P, 0.04), valid)
    out = reml_fast(_studies(), min_studies=2).set_index('names').loc[NAMES]
    np.testing.assert_allclose(engine, out['pvals_pooled'].to_numpy(float), rtol=1e-9)


def test_sumrank_z_takes_the_direction_of_its_test():
    # G0 ranks top in every study (up) but its mean log2FC is made negative by
    # one study's large negative fold change.
    lfc = LFC.copy()
    lfc[0] = [1.0, 1.2, -9.0]
    studies = [pd.DataFrame({'names': NAMES, 'logfoldchanges': lfc[:, j], 'se': 0.2,
                             'pvals': P[:, j], 'dataset': f'S{j}',
                             'disease_samples': N_D[j], 'control_samples': N_C[j]})
               for j in range(3)]
    out = sumrank_fast(studies, min_studies=2).set_index('names')
    assert out.at['G0', 'logfoldchanges'] < 0
    assert (out['z_stat'] > 0).equals(out['direction'] == 'up')


def test_stouffer_weights_each_study_by_root_effective_donors():
    """A hand-worked case: N_eff = 4 / (1/n_disease + 1/n_control), the
    weight its square root, and Z = Σ wz / √(Σ w²)."""
    from kosmic.meta_analysis.pooling.stouffer import effective_n, study_weights
    assert effective_n(10, 10) == 20.0                    # balanced: the total
    np.testing.assert_allclose(effective_n(6, 4), 9.6)    # unbalanced: less
    np.testing.assert_allclose(study_weights(_studies()), W)
    out = stouffer_fast(_studies(), min_studies=2)
    assert out.attrs['study_weights'] == {f'S{j}': W[j] for j in range(3)}
    # Two studies, z = 2 and z = 0, weights √20 and √5: Z = 2√20 / √25 = 1.789
    z = np.array([[2.0, 0.0]])
    from kosmic.meta_analysis.pooling.stouffer import weighted_z
    np.testing.assert_allclose(weighted_z(z, np.ones_like(z, bool), [np.sqrt(20), np.sqrt(5)]),
                               [2 * np.sqrt(20) / 5])


def test_equal_studies_give_the_unweighted_z():
    """With studies of equal size the weights cancel: Σ z / √k."""
    eq = [d.assign(disease_samples=8, control_samples=8) for d in _studies()]
    out = stouffer_fast(eq, min_studies=2).set_index('names')
    for i, g in enumerate(NAMES):
        z = np.sign(LFC[i]) * stats.norm.isf(np.clip(P[i], 1e-300, 1.0) / 2)
        np.testing.assert_allclose(out.at[g, 'z_stat'], z.sum() / np.sqrt(3), rtol=1e-12)


def test_a_table_without_donor_counts_is_refused():
    import pytest
    bare = [d.drop(columns=['disease_samples', 'control_samples']) for d in _studies()]
    with pytest.raises(ValueError, match="S0"):
        stouffer_fast(bare, min_studies=2)


def test_the_permutation_weights_studies_by_the_donors_it_shuffles():
    """The null's weights come from the roles each study's model compares,
    the same donors the DE table counts."""
    from kosmic.meta_analysis.cc_permutation import state_weights
    states = [{'role': np.array(['disease'] * d + ['control'] * c + ['exclude'])}
              for d, c in zip(N_D, N_C)]
    np.testing.assert_allclose(state_weights(states), W)
