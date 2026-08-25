from __future__ import annotations

import numpy as np

from popstruct.model import GenotypeMatrix, Locus
from popstruct.qc import ld_prune, mean_impute, quality_control


def test_mean_imputation_does_not_treat_missing_as_reference() -> None:
    values = np.array([[0.0, 1.0], [1.0, np.nan], [1.0, 0.0]])
    result = mean_impute(values)
    assert result[1, 1] == 0.5


def test_ld_pruning_removes_perfectly_correlated_nearby_locus() -> None:
    values = np.array(
        [
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 1.0, 0.0],
        ]
    )
    matrix = GenotypeMatrix(
        values=values,
        samples=("sample_001", "sample_002", "sample_003", "sample_004"),
        loci=(Locus("chr1", 10), Locus("chr1", 20), Locus("chr1", 100_000)),
        ploidy=1,
    )
    pruned = ld_prune(matrix, window_bp=1_000, r2_threshold=0.8)
    assert [locus.position for locus in pruned.loci] == [10, 100_000]


def test_quality_control_reports_aggregate_counts() -> None:
    values = np.array(
        [
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0, 1.0],
            [1.0, 1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0, 1.0],
        ]
    )
    matrix = GenotypeMatrix(
        values=values,
        samples=("sample_001", "sample_002", "sample_003", "sample_004"),
        loci=(
            Locus("chr1", 10),
            Locus("chr1", 20),
            Locus("chr1", 100_000),
            Locus("chr1", 200_000),
        ),
        ploidy=1,
    )
    pruned, summary = quality_control(
        matrix,
        min_maf=0.01,
        ld_window_bp=1_000,
        ld_r2=0.8,
    )
    assert pruned.values.shape == (4, 3)
    assert summary.loci_before == 4
    assert summary.loci_after_ld_pruning == 3
