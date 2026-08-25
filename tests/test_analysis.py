from __future__ import annotations

import numpy as np

from popstruct.analysis import cluster_stability, pca_diagnostic


def _structured_matrix() -> np.ndarray:
    generator = np.random.default_rng(7)
    group_a = generator.binomial(1, 0.10, size=(8, 30))
    group_b = generator.binomial(1, 0.90, size=(8, 30))
    return np.vstack([group_a, group_b]).astype(float)


def test_pca_is_reported_as_a_diagnostic_with_variance_ratios() -> None:
    result = pca_diagnostic(_structured_matrix(), components=4)
    assert result.scores.shape == (16, 4)
    assert np.all(result.explained_variance_ratio >= 0)
    assert result.explained_variance_ratio.sum() <= 1.0 + 1e-12


def test_cluster_stability_uses_label_invariant_ari() -> None:
    result = cluster_stability(
        _structured_matrix(), candidate_k=(2,), bootstraps=5, seed=11
    )[0]
    assert result.k == 2
    assert result.replicates == 5
    assert result.mean_ari > 0.75
