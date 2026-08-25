"""Quality control and linkage-disequilibrium pruning."""

from __future__ import annotations

from collections import deque

import numpy as np
from numpy.typing import NDArray

from popstruct.model import GenotypeMatrix, QCSummary


def _slice(
    matrix: GenotypeMatrix,
    sample_mask: NDArray[np.bool_],
    locus_mask: NDArray[np.bool_],
) -> GenotypeMatrix:
    values = matrix.values[sample_mask][:, locus_mask]
    samples = tuple(
        sample
        for sample, keep in zip(matrix.samples, sample_mask, strict=True)
        if keep
    )
    loci = tuple(locus for locus, keep in zip(matrix.loci, locus_mask, strict=True) if keep)
    return GenotypeMatrix(values=values, samples=samples, loci=loci, ploidy=matrix.ploidy)


def filter_missingness_and_maf(
    matrix: GenotypeMatrix,
    *,
    min_sample_call_rate: float = 0.90,
    min_locus_call_rate: float = 0.90,
    min_maf: float = 0.01,
) -> tuple[GenotypeMatrix, tuple[int, int]]:
    """Filter samples, then loci by call rate and minor-allele frequency."""

    for name, value in (
        ("min_sample_call_rate", min_sample_call_rate),
        ("min_locus_call_rate", min_locus_call_rate),
    ):
        if not 0 < value <= 1:
            raise ValueError(f"{name} must be in (0, 1]")
    if not 0 <= min_maf < 0.5:
        raise ValueError("min_maf must be in [0, 0.5)")

    sample_call_rate = np.mean(~np.isnan(matrix.values), axis=1)
    sample_mask = sample_call_rate >= min_sample_call_rate
    if sample_mask.sum() < 2:
        raise ValueError("Fewer than two samples remain after call-rate filtering")

    interim = _slice(matrix, sample_mask, np.ones(len(matrix.loci), dtype=bool))
    locus_call_rate = np.mean(~np.isnan(interim.values), axis=0)
    call_mask = locus_call_rate >= min_locus_call_rate
    loci_after_call_rate = int(call_mask.sum())
    if loci_after_call_rate < 2:
        raise ValueError("Fewer than two loci remain after call-rate filtering")

    called = interim.values[:, call_mask]
    allele_frequency = np.nanmean(called, axis=0) / interim.ploidy
    maf = np.minimum(allele_frequency, 1.0 - allele_frequency)
    local_maf_mask = maf >= min_maf
    full_locus_mask = np.zeros(len(interim.loci), dtype=bool)
    full_locus_mask[np.flatnonzero(call_mask)[local_maf_mask]] = True
    if full_locus_mask.sum() < 2:
        raise ValueError("Fewer than two loci remain after MAF filtering")
    filtered = _slice(interim, np.ones(len(interim.samples), dtype=bool), full_locus_mask)
    return filtered, (loci_after_call_rate, int(full_locus_mask.sum()))


def mean_impute(values: NDArray[np.float64]) -> NDArray[np.float64]:
    """Impute missing dosages with retained-locus means."""

    if values.ndim != 2:
        raise ValueError("values must be a two-dimensional matrix")
    means = np.nanmean(values, axis=0)
    if np.isnan(means).any():
        raise ValueError("At least one locus contains no called genotypes")
    return np.where(np.isnan(values), means, values)


def ld_prune(
    matrix: GenotypeMatrix,
    *,
    window_bp: int = 50_000,
    r2_threshold: float = 0.20,
) -> GenotypeMatrix:
    """Greedily retain loci not in strong local dosage correlation."""

    if window_bp < 1:
        raise ValueError("window_bp must be positive")
    if not 0 < r2_threshold < 1:
        raise ValueError("r2_threshold must be in (0, 1)")

    values = mean_impute(matrix.values)
    keep: list[int] = []
    recent_by_chromosome: dict[str, deque[int]] = {}
    for candidate in range(values.shape[1]):
        locus = matrix.loci[candidate]
        recent = recent_by_chromosome.setdefault(locus.chromosome, deque())
        if recent and locus.position < matrix.loci[recent[-1]].position:
            raise ValueError("VCF loci must be position-sorted within each chromosome")
        while recent and locus.position - matrix.loci[recent[0]].position > window_bp:
            recent.popleft()
        reject = False
        for retained in reversed(recent):
            x, y = values[:, candidate], values[:, retained]
            if np.std(x) == 0 or np.std(y) == 0:
                continue
            r = float(np.corrcoef(x, y)[0, 1])
            if r * r >= r2_threshold:
                reject = True
                break
        if not reject:
            keep.append(candidate)
            recent.append(candidate)

    if len(keep) < 2:
        raise ValueError("Fewer than two loci remain after LD pruning")
    mask = np.zeros(values.shape[1], dtype=bool)
    mask[keep] = True
    return _slice(matrix, np.ones(values.shape[0], dtype=bool), mask)


def quality_control(
    matrix: GenotypeMatrix,
    *,
    min_sample_call_rate: float = 0.90,
    min_locus_call_rate: float = 0.90,
    min_maf: float = 0.01,
    ld_window_bp: int = 50_000,
    ld_r2: float = 0.20,
) -> tuple[GenotypeMatrix, QCSummary]:
    """Apply the documented QC sequence and return aggregate counts."""

    filtered, (after_call_rate, after_maf) = filter_missingness_and_maf(
        matrix,
        min_sample_call_rate=min_sample_call_rate,
        min_locus_call_rate=min_locus_call_rate,
        min_maf=min_maf,
    )
    pruned = ld_prune(filtered, window_bp=ld_window_bp, r2_threshold=ld_r2)
    summary = QCSummary(
        samples_before=len(matrix.samples),
        samples_after=len(pruned.samples),
        loci_before=len(matrix.loci),
        loci_after_call_rate=after_call_rate,
        loci_after_maf=after_maf,
        loci_after_ld_pruning=len(pruned.loci),
    )
    return pruned, summary
