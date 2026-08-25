"""Diagnostic projections and resampling-based cluster stability."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score


@dataclass(frozen=True)
class PCAResult:
    scores: NDArray[np.float64]
    explained_variance_ratio: NDArray[np.float64]


@dataclass(frozen=True)
class StabilityResult:
    k: int
    mean_ari: float
    standard_deviation: float
    minimum_ari: float
    replicates: int


def pca_diagnostic(values: NDArray[np.float64], *, components: int = 10) -> PCAResult:
    """Fit an unscaled, column-centered PCA diagnostic to sample-by-locus data."""

    if values.ndim != 2:
        raise ValueError("values must be a two-dimensional matrix")
    maximum = min(values.shape)
    if maximum < 2:
        raise ValueError("PCA requires at least two samples and two loci")
    count = min(components, maximum)
    model = PCA(n_components=count, svd_solver="randomized", random_state=0)
    scores = model.fit_transform(values)
    return PCAResult(scores=scores, explained_variance_ratio=model.explained_variance_ratio_)


def _projection_for_clustering(
    values: NDArray[np.float64], *, seed: int
) -> NDArray[np.float64]:
    maximum = min(values.shape[0] - 1, values.shape[1], 10)
    if maximum < 1:
        raise ValueError("Clustering requires at least two samples")
    return PCA(
        n_components=maximum,
        svd_solver="randomized",
        random_state=seed,
    ).fit_transform(values)


def cluster_stability(
    values: NDArray[np.float64],
    *,
    candidate_k: tuple[int, ...] = (2, 3, 4, 5),
    bootstraps: int = 25,
    seed: int = 42,
) -> tuple[StabilityResult, ...]:
    """Assess K-means partitions by resampling loci and calculating ARI."""

    if values.ndim != 2 or values.shape[1] < 2:
        raise ValueError("At least two loci are required")
    if bootstraps < 2:
        raise ValueError("bootstraps must be at least 2")
    if any(k < 2 or k >= values.shape[0] for k in candidate_k):
        raise ValueError("Each K must be at least 2 and smaller than the sample count")

    generator = np.random.default_rng(seed)
    baseline_projection = _projection_for_clustering(values, seed=seed)
    bootstrap_projections: list[NDArray[np.float64]] = []
    for replicate in range(bootstraps):
        indices = generator.integers(0, values.shape[1], size=values.shape[1])
        bootstrap_projections.append(
            _projection_for_clustering(values[:, indices], seed=seed + replicate + 1)
        )

    results: list[StabilityResult] = []
    for k in candidate_k:
        baseline = KMeans(n_clusters=k, n_init=20, random_state=seed).fit_predict(
            baseline_projection
        )
        scores: list[float] = []
        for replicate, projection in enumerate(bootstrap_projections):
            labels = KMeans(
                n_clusters=k,
                n_init=20,
                random_state=seed + replicate + 1,
            ).fit_predict(projection)
            scores.append(float(adjusted_rand_score(baseline, labels)))
        score_array = np.asarray(scores)
        results.append(
            StabilityResult(
                k=k,
                mean_ari=float(score_array.mean()),
                standard_deviation=float(score_array.std(ddof=1)),
                minimum_ari=float(score_array.min()),
                replicates=bootstraps,
            )
        )
    return tuple(results)
