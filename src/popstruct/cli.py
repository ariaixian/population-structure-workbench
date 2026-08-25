"""Command-line interface for local, data-free population-structure analysis."""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from popstruct import __version__
from popstruct.analysis import cluster_stability, pca_diagnostic
from popstruct.qc import mean_impute, quality_control
from popstruct.vcf import read_vcf


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="popstruct",
        description="Run ploidy-aware SNP QC and population-structure diagnostics locally.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)
    run = subparsers.add_parser("run", help="Run the complete diagnostic workflow")
    run.add_argument("--vcf", required=True, help="Path to an authorized .vcf or .vcf.gz file")
    run.add_argument("--ploidy", required=True, type=int, choices=(1, 2))
    run.add_argument(
        "--output",
        required=True,
        help="Local output directory (normally outputs/...)",
    )
    run.add_argument("--min-sample-call-rate", type=float, default=0.90)
    run.add_argument("--min-locus-call-rate", type=float, default=0.90)
    run.add_argument("--min-maf", type=float, default=0.01)
    run.add_argument("--ld-window-bp", type=int, default=50_000)
    run.add_argument("--ld-r2", type=float, default=0.20)
    run.add_argument("--pca-components", type=int, default=10)
    run.add_argument("--k", type=int, nargs="+", default=[2, 3, 4, 5])
    run.add_argument("--bootstraps", type=int, default=25)
    run.add_argument("--seed", type=int, default=42)
    return parser


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _run(args: argparse.Namespace) -> int:
    output = Path(args.output).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)

    matrix, parse_summary = read_vcf(args.vcf, ploidy=args.ploidy)
    filtered, qc_summary = quality_control(
        matrix,
        min_sample_call_rate=args.min_sample_call_rate,
        min_locus_call_rate=args.min_locus_call_rate,
        min_maf=args.min_maf,
        ld_window_bp=args.ld_window_bp,
        ld_r2=args.ld_r2,
    )
    values = mean_impute(filtered.values)
    pca = pca_diagnostic(values, components=args.pca_components)
    stability = cluster_stability(
        values,
        candidate_k=tuple(args.k),
        bootstraps=args.bootstraps,
        seed=args.seed,
    )

    _write_json(
        output / "qc_summary.json",
        {"parser": asdict(parse_summary), "quality_control": asdict(qc_summary)},
    )
    _write_json(
        output / "pca_summary.json",
        {
            "interpretation": (
                "Diagnostic projection only; not evidence of ancestry or populations."
            ),
            "explained_variance_ratio": pca.explained_variance_ratio.tolist(),
        },
    )
    with (output / "pca_scores.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_alias", *[f"PC{i}" for i in range(1, pca.scores.shape[1] + 1)]])
        for alias, row in zip(filtered.samples, pca.scores, strict=True):
            writer.writerow([alias, *row.tolist()])
    with (output / "cluster_stability.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(stability[0])))
        writer.writeheader()
        writer.writerows(asdict(result) for result in stability)
    _write_json(
        output / "manifest.json",
        {
            "software": "population-structure-workbench",
            "version": __version__,
            "ploidy": args.ploidy,
            "thresholds": {
                "min_sample_call_rate": args.min_sample_call_rate,
                "min_locus_call_rate": args.min_locus_call_rate,
                "min_maf": args.min_maf,
                "ld_window_bp": args.ld_window_bp,
                "ld_r2": args.ld_r2,
            },
            "random_seed": args.seed,
            "note": "Input path and source sample identifiers are intentionally omitted.",
        },
    )
    print(f"Completed local analysis. Privacy-safe outputs written to {output}")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.command == "run":
        return _run(args)
    raise AssertionError("unreachable")


if __name__ == "__main__":
    raise SystemExit(main())
