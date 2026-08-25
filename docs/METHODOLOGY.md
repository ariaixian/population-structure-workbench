# Methodology and interpretation

## Objective

The workflow provides an auditable baseline for exploring whether genetic samples exhibit stable structure. Its outputs are diagnostics, not biological labels.

## 1. Genotype representation

For a biallelic SNP, alternate-allele dosage is encoded from the GT field:

- haploid: 0 or 1;
- diploid: 0, 1, or 2.

The requested ploidy must equal the allele count in each non-missing genotype call. A mismatch becomes missing and is counted in QC. This prevents a haploid organism from being analyzed with an unexamined diploid covariance model.

## 2. Quality control

Filtering is performed in a fixed order:

1. retain samples meeting the call-rate threshold;
2. retain loci meeting the call-rate threshold;
3. retain loci meeting the minor-allele-frequency threshold;
4. greedily prune loci whose squared dosage correlation exceeds the LD threshold within the configured genomic window.

Missing retained dosages are imputed with the locus mean only after filtering. Mean imputation is not a biological inference; it is a conservative computational step that avoids treating missingness as the reference allele. Sensitivity to missingness thresholds should still be reported.

## 3. PCA diagnostic

The retained sample-by-locus matrix is column-centered and decomposed with PCA. Loci are not scaled to unit variance by default because doing so can make very rare variants disproportionately influential.

Interpret the explained-variance spectrum and stability under filtering changes. Do not infer a population solely because points separate on PC1 and PC2. Geographic gradients, relatedness, batches, selection, missingness, and uneven LD can all generate axes of variation.

## 4. Cluster stability

K-means is run for candidate values of `K`. Loci are resampled with replacement, PCA is re-fit, and the new partition is compared with the reference partition using adjusted Rand index (ARI). ARI is invariant to arbitrary permutations of cluster labels; correlation of numeric labels is not.

High resampling stability means the computational partition is repeatable under this perturbation. It does not prove that the clusters are biological populations or that K-means geometry is appropriate.

## 5. Required sensitivity analysis

For a defensible study, repeat the workflow across:

- plausible missingness and MAF thresholds;
- multiple LD windows and correlation thresholds;
- alternative variant filters;
- candidate `K` values;
- random seeds;
- analyses with close relatives or suspected technical batches removed.

Record preprocessing software, reference assembly, variant-calling filters, and sampling design outside the public repository when those details are restricted.

## 6. What this workflow does not establish

It does not establish ancestry proportions, gene flow, Hardy-Weinberg equilibrium, recombination history, selection, or causal biological differences. Those questions require dedicated models and organism-appropriate assumptions.
