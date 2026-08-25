# Data policy

## Public repository boundary

This repository may contain:

- source code;
- configuration examples with placeholder values;
- methodology and governance documentation;
- tests that generate synthetic values in memory;
- continuous-integration configuration.

It must not contain:

- VCF, BCF, PLINK, FASTA, FASTQ, genotype, phenotype, or metadata files;
- real sample identifiers, accessions, coordinates tied to samples, or lookup keys;
- derived tables, embeddings, figures, logs, or cached notebook outputs;
- unpublished counts or empirical results;
- credentials, tokens, private paths, or environment files;
- manuscripts, books, papers, presentations, or institutional forms.

## Local execution

Input paths are passed at runtime. Outputs belong under `outputs/` or another ignored directory. The CLI aliases samples as `sample_001`, `sample_002`, and so on; it never writes source sample names.

## Before every push

1. Review `git status` and `git diff --cached`.
2. Confirm no ignored file has been force-added.
3. Search tracked content and history for private paths, credentials, and sample identifiers.
4. Confirm that examples are synthetic and not subsets of research data.

If restricted material is committed, stop publishing immediately. Removing a file in a later commit does not remove it from Git history; rewrite the affected history and rotate any exposed secret.
