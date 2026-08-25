"""Strict, dependency-light VCF genotype reader."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import TextIO

import numpy as np

from popstruct.model import GenotypeMatrix, Locus, ParseSummary


def _open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _dosage(gt: str, ploidy: int) -> tuple[float, bool]:
    """Return alternate-allele dosage and whether a ploidy mismatch occurred."""

    if not gt or "." in gt:
        return np.nan, False
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != ploidy:
        return np.nan, True
    try:
        parsed = [int(allele) for allele in alleles]
    except ValueError:
        return np.nan, False
    if any(allele not in (0, 1) for allele in parsed):
        return np.nan, False
    return float(sum(parsed)), False


def read_vcf(path: str | Path, *, ploidy: int) -> tuple[GenotypeMatrix, ParseSummary]:
    """Read biallelic SNP dosages without retaining source sample names in outputs."""

    if ploidy not in (1, 2):
        raise ValueError("ploidy must be 1 or 2")
    vcf_path = Path(path).expanduser().resolve()
    if not vcf_path.is_file():
        raise FileNotFoundError(f"VCF not found: {vcf_path}")

    source_sample_count: int | None = None
    columns_by_locus: list[list[float]] = []
    loci: list[Locus] = []
    variants_seen = 0
    skipped = 0
    mismatches = 0

    with _open_text(vcf_path) as handle:
        for raw_line in handle:
            if raw_line.startswith("##"):
                continue
            if raw_line.startswith("#CHROM"):
                header = raw_line.rstrip("\n").split("\t")
                source_sample_count = max(0, len(header) - 9)
                continue
            if raw_line.startswith("#"):
                continue
            if source_sample_count is None:
                raise ValueError("VCF header line beginning with #CHROM is missing")

            variants_seen += 1
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 9 + source_sample_count:
                raise ValueError(f"Malformed VCF record near variant {variants_seen}")
            chromosome, position_text, _identifier, ref, alt = fields[:5]
            if len(ref) != 1 or len(alt) != 1 or "," in alt or alt.startswith("<"):
                skipped += 1
                continue
            format_keys = fields[8].split(":")
            if "GT" not in format_keys:
                skipped += 1
                continue
            gt_index = format_keys.index("GT")
            dosages: list[float] = []
            for sample_field in fields[9 : 9 + source_sample_count]:
                parts = sample_field.split(":")
                gt = parts[gt_index] if gt_index < len(parts) else "."
                dosage, mismatch = _dosage(gt, ploidy)
                dosages.append(dosage)
                mismatches += int(mismatch)
            columns_by_locus.append(dosages)
            loci.append(Locus(chromosome=chromosome, position=int(position_text)))

    if source_sample_count is None:
        raise ValueError("VCF header line beginning with #CHROM is missing")
    if not columns_by_locus:
        raise ValueError("No biallelic SNP records with GT fields were found")

    values = np.asarray(columns_by_locus, dtype=float).T
    aliases = tuple(f"sample_{index:03d}" for index in range(1, source_sample_count + 1))
    matrix = GenotypeMatrix(values=values, samples=aliases, loci=tuple(loci), ploidy=ploidy)
    summary = ParseSummary(
        variants_seen=variants_seen,
        biallelic_snps_retained=len(loci),
        variants_skipped=skipped,
        ploidy_mismatch_calls=mismatches,
    )
    return matrix, summary
