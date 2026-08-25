from __future__ import annotations

from pathlib import Path

import numpy as np

from popstruct.vcf import read_vcf


def test_reader_aliases_samples_and_enforces_haploid_calls(tmp_path: Path) -> None:
    vcf = tmp_path / "synthetic.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprivate-a\tprivate-b\n"
        "chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0\t1\n"
        "chr1\t20\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\t1\n"
        "chr1\t30\t.\tG\tGA\t.\tPASS\t.\tGT\t0\t1\n",
        encoding="utf-8",
    )

    matrix, summary = read_vcf(vcf, ploidy=1)

    assert matrix.samples == ("sample_001", "sample_002")
    assert matrix.values.shape == (2, 2)
    assert np.isnan(matrix.values[0, 1])
    assert summary.ploidy_mismatch_calls == 1
    assert summary.variants_skipped == 1
