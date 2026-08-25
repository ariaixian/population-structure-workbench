"""Fail CI if tracked files cross the public, code-only repository boundary."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

FORBIDDEN_ENDINGS = (
    ".vcf",
    ".vcf.gz",
    ".bcf",
    ".bed",
    ".bim",
    ".fam",
    ".ped",
    ".fstat",
    ".csv",
    ".tsv",
    ".parquet",
    ".feather",
    ".npy",
    ".npz",
    ".h5",
    ".hdf5",
    ".rdata",
    ".rds",
    ".ipynb",
    ".pdf",
    ".doc",
    ".docx",
    ".ppt",
    ".pptx",
    ".png",
    ".jpg",
    ".jpeg",
    ".gif",
)
SECRET_PATTERNS = (
    re.compile(r"gh[oprsu]_[A-Za-z0-9_]{20,}"),
    re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
    re.compile(r"/" r"Users/[^/\s]+/"),
)


def tracked_files() -> tuple[Path, ...]:
    result = subprocess.run(
        ["git", "ls-files", "-z"],
        check=True,
        capture_output=True,
    )
    return tuple(Path(item.decode()) for item in result.stdout.split(b"\0") if item)


def main() -> int:
    violations: list[str] = []
    for path in tracked_files():
        lowered = path.name.lower()
        if lowered.endswith(FORBIDDEN_ENDINGS):
            violations.append(f"forbidden tracked file type: {path}")
            continue
        if path.stat().st_size > 1_000_000:
            violations.append(f"tracked file exceeds 1 MB: {path}")
            continue
        try:
            content = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            violations.append(f"unexpected binary tracked file: {path}")
            continue
        for pattern in SECRET_PATTERNS:
            if pattern.search(content):
                violations.append(f"private path or secret-like content: {path}")
                break
    if violations:
        print("Repository boundary check failed:")
        for violation in violations:
            print(f"- {violation}")
        return 1
    print("Repository boundary check passed: tracked content is code and documentation only.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
