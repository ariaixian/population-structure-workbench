# Population Structure Workbench

[![CI](https://github.com/ariaixian/population-structure-workbench/actions/workflows/ci.yml/badge.svg)](https://github.com/ariaixian/population-structure-workbench/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A privacy-first, ploidy-aware reference workflow for exploratory population-structure analysis of SNP VCF files.

This repository publishes the **method and software only**. It contains no research VCFs, sample identifiers, genotype tables, empirical figures, unpublished results, reports, or third-party publications. Researchers supply authorized input locally; generated outputs are ignored by Git.

## Why this exists

High-dimensional genotype data make attractive plots easy to produce and easy to over-interpret. This workbench makes the consequential assumptions explicit:

- the biological ploidy must be declared;
- genotype calls that do not match that ploidy are rejected as missing rather than silently recoded;
- missingness and minor-allele frequency are filtered before analysis;
- correlated loci are LD-pruned before covariance-based diagnostics;
- sample identifiers are replaced with neutral aliases;
- PCA is treated as a diagnostic projection, not proof of ancestry or population membership;
- candidate cluster counts are assessed by resampling loci and reporting adjusted Rand stability.

## Why PCA is not a reliable standalone answer here

PCA is a linear variance decomposition. It answers which orthogonal directions explain variance in the encoded matrix; it does **not** directly estimate ancestry, prove discrete populations, or validate a chosen number of clusters.

For SNP matrices, standalone PCA can be misleading when:

1. **Features vastly outnumber samples.** A solution can be visually sharp yet sensitive to a relatively small subset of loci.
2. **Linked loci are overrepresented.** Linkage disequilibrium gives dense genomic regions disproportionate influence unless pruning is performed.
3. **Ploidy is mis-specified.** Haploid biology and diploid `0/1/2` dosage encoding are different statistical objects. Re-labeling diploid-style calls after extraction does not repair the covariance matrix.
4. **Missing calls are replaced with zero.** Zero is a reference genotype, not a neutral missing value; this can manufacture similarity to the reference and move samples in PC space.
5. **Rare variants are scaled indiscriminately.** Unit-variance scaling can give very rare alleles extreme leverage.
6. **Only PC1 and PC2 are inspected.** A two-dimensional plot can omit most of the relevant variance.
7. **The matrix orientation changes.** PCA of loci and PCA of samples answer different questions; accidental transposition invalidates interpretation.
8. **A cluster count is imposed on the same projection.** K-means with a preselected `K` will always return `K` groups. That output is not independent validation.
9. **Cluster labels are correlated as numbers.** Labels are arbitrary permutations; Pearson correlation between label integers is not a valid agreement metric. This project uses adjusted Rand index instead.

Accordingly, this workbench keeps PCA only as an auditable baseline after QC and LD pruning. Any biological conclusion still requires stability checks, sensitivity analyses, metadata held outside this repository, and domain validation. See [Methodology](docs/METHODOLOGY.md).

## Quick start

Python 3.10 or newer is required.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"

popstruct run \
  --vcf /absolute/path/to/authorized-input.vcf.gz \
  --ploidy 1 \
  --output outputs/run-001
```

`--ploidy` is intentionally required. Use `1` only when each VCF genotype call is genuinely haploid; use `2` only for genuinely diploid calls. The program will not guess.

The local output directory contains aggregate QC, PCA diagnostics, and cluster-stability summaries. It is excluded from version control. Run `popstruct run --help` for all thresholds.

## Analysis contract

```text
authorized VCF (local only)
        |
        v
strict biallelic-SNP + ploidy-aware parsing
        |
        v
sample/locus missingness -> MAF -> LD pruning
        |
        v
mean imputation for retained loci
        |
        +--> PCA diagnostic (variance report, never a population claim)
        |
        +--> locus-bootstrap K-means stability (adjusted Rand index)
```

## Development

```bash
python -m pip install -e ".[dev]"
ruff check .
pytest
```

Tests generate synthetic matrices in memory. They do not contain or download biological data.

## Data governance

Before using this repository, read [DATA_POLICY.md](DATA_POLICY.md). The Git ignore rules are deliberately conservative, but ignore rules are not a substitute for reviewing staged files and Git history.

## Scope

This is research software for exploratory analysis. It is not a clinical tool, an ancestry test, or a substitute for a population-genetics model selected for the organism, sampling design, and study question.

## License and citation

Code is available under the [MIT License](LICENSE). Citation metadata are provided in [CITATION.cff](CITATION.cff).
