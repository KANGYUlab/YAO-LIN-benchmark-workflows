#!/usr/bin/env python3
"""Validate public workflow configuration without sourcing shell code."""

from __future__ import annotations

import argparse
import re
from pathlib import Path


ASSIGNMENT = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)=(.*)$")
PLACEHOLDERS = ("/path/to/", "REPLACE_ME", "CHANGEME")
REQUIRED = {
    "core": ("YAO_REF", "LIN_MAT", "LIN_PAT", "RESULTS"),
    "benchmark": (
        "YAO_REF",
        "LIN_MAT",
        "LIN_PAT",
        "LIN_MAT_MASK",
        "LIN_PAT_MASK",
        "BENCHMARK_DIR",
        "ELEMENT_BAM",
        "HIFI_BAM",
        "ONT_BAM",
        "X_NONPAR_BED",
        "Y_NONPAR_BED",
    ),
    "heterogeneity": (
        "HET_OUT_DIR",
        "LIN_DIPLOID_FAI",
        "RDNA_BED",
        "HET_ONT_SMALL_VCF",
    ),
    "stratification": ("YAO_REF", "YAO_REF_FAI", "STRAT_OUT_DIR"),
    "evaluation": (
        "YAO_REF",
        "BENCHMARK_DIR",
        "YAO_CONTIGS",
        "X_NONPAR_BED",
        "Y_NONPAR_BED",
    ),
}


def parse_config(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line_number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        match = ASSIGNMENT.match(line)
        if not match:
            raise SystemExit(f"{path}:{line_number}: unsupported configuration line")
        key, value = match.groups()
        values[key] = value.strip().strip('"').strip("'")
    return values


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--stage", choices=tuple(REQUIRED), default="core")
    parser.add_argument(
        "--check-paths",
        action="store_true",
        help="also require literal absolute paths without shell-variable expansion to exist",
    )
    args = parser.parse_args()

    values = parse_config(args.config)
    errors: list[str] = []
    for key in REQUIRED[args.stage]:
        value = values.get(key, "")
        if not value:
            errors.append(f"missing required setting: {key}")
            continue
        if any(marker in value for marker in PLACEHOLDERS):
            errors.append(f"placeholder remains in {key}: {value}")
            continue
        if args.check_paths and "$" not in value and key not in {"RESULTS", "BENCHMARK_DIR", "HET_OUT_DIR", "STRAT_OUT_DIR"}:
            candidate = Path(value).expanduser()
            if candidate.is_absolute() and not candidate.exists():
                errors.append(f"path does not exist for {key}: {candidate}")

    if errors:
        raise SystemExit("configuration validation failed:\n- " + "\n- ".join(errors))
    print(f"configuration OK for stage={args.stage}: {args.config}")


if __name__ == "__main__":
    main()
