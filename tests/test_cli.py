from __future__ import annotations

import json
from pathlib import Path

from popstruct.cli import main


def test_cli_writes_only_aliased_local_outputs(tmp_path: Path) -> None:
    vcf = tmp_path / "input.vcf"
    samples = [f"restricted-{index}" for index in range(8)]
    header = (
        "##fileformat=VCFv4.2\n"
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples)
        + "\n"
    )
    rows = []
    patterns = (
        "00001111",
        "00111100",
        "01010101",
        "11000011",
        "10101010",
        "01100110",
    )
    for index, pattern in enumerate(patterns, start=1):
        calls = "\t".join(pattern)
        rows.append(f"chr1\t{index * 10}\t.\tA\tG\t.\tPASS\t.\tGT\t{calls}\n")
    vcf.write_text(header + "".join(rows), encoding="utf-8")
    output = tmp_path / "outputs"

    status = main(
        [
            "run",
            "--vcf",
            str(vcf),
            "--ploidy",
            "1",
            "--output",
            str(output),
            "--ld-window-bp",
            "1",
            "--k",
            "2",
            "3",
            "--bootstraps",
            "2",
        ]
    )

    assert status == 0
    assert json.loads((output / "manifest.json").read_text())["ploidy"] == 1
    scores = (output / "pca_scores.csv").read_text()
    assert "sample_001" in scores
    assert "restricted-0" not in scores
    assert str(vcf) not in (output / "manifest.json").read_text()
