"""Typed containers shared across the analysis pipeline."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class Locus:
    """Minimal location metadata required for LD pruning."""

    chromosome: str
    position: int


@dataclass(frozen=True)
class GenotypeMatrix:
    """A sample-by-locus alternate-allele dosage matrix."""

    values: NDArray[np.float64]
    samples: tuple[str, ...]
    loci: tuple[Locus, ...]
    ploidy: int

    def __post_init__(self) -> None:
        if self.values.ndim != 2:
            raise ValueError("Genotype matrix must be two-dimensional")
        if self.values.shape != (len(self.samples), len(self.loci)):
            raise ValueError("Matrix shape does not match sample and locus metadata")
        if self.ploidy not in (1, 2):
            raise ValueError("Only haploid and diploid genotype calls are supported")


@dataclass(frozen=True)
class ParseSummary:
    """Aggregate parser counts; never includes source sample identifiers."""

    variants_seen: int
    biallelic_snps_retained: int
    variants_skipped: int
    ploidy_mismatch_calls: int


@dataclass(frozen=True)
class QCSummary:
    """Aggregate quality-control counts."""

    samples_before: int
    samples_after: int
    loci_before: int
    loci_after_call_rate: int
    loci_after_maf: int
    loci_after_ld_pruning: int
