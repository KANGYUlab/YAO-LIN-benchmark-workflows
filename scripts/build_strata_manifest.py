#!/usr/bin/env python3
"""Build a two-column stratification manifest from available BED files."""

from __future__ import annotations

import argparse
from pathlib import Path


def label_for(path: Path, root: Path) -> str:
    relative = path.relative_to(root).as_posix()
    for suffix in (".bed.gz", ".bed"):
        if relative.endswith(suffix):
            relative = relative[: -len(suffix)]
            break
    return relative.replace("/", "__")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--benchmark", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    if not args.root.is_dir():
        raise SystemExit(f"stratification root does not exist: {args.root}")
    if not args.benchmark.is_file():
        raise SystemExit(f"benchmark BED does not exist: {args.benchmark}")
    partial_warning = args.root / "difficult" / "PARTIAL_OUTPUT_WARNING.txt"
    if partial_warning.exists():
        raise SystemExit(
            "refusing to build a publication manifest from partial difficult-region outputs: "
            f"{partial_warning}"
        )

    candidates = sorted(
        (
            path
            for path in args.root.rglob("*")
            if path.is_file()
            and (path.name.endswith(".bed") or path.name.endswith(".bed.gz"))
            and path.name not in {"union.inputs.bed"}
            and not path.name.endswith(".unfiltered.bed")
        ),
        key=lambda path: path.relative_to(args.root).as_posix(),
    )
    if not candidates:
        raise SystemExit(f"no BED files found under {args.root}")

    # Workflow outputs may retain both an uncompressed BED and its .bed.gz copy.
    # Keep the compressed representation without emitting a duplicate label.
    selected: dict[str, Path] = {}
    for bed in candidates:
        label = label_for(bed, args.root)
        previous = selected.get(label)
        if previous is None or (bed.name.endswith(".bed.gz") and not previous.name.endswith(".bed.gz")):
            selected[label] = bed

    rows = [("Genome-wide", args.benchmark.resolve())]
    seen = {"Genome-wide"}
    for label, bed in sorted(selected.items()):
        seen.add(label)
        rows.append((label, bed.resolve()))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="\n") as output:
        output.write("# stratum_label\tbed_path\n")
        for label, bed in rows:
            output.write(f"{label}\t{bed}\n")
    print(f"wrote {args.output} with {len(rows)} strata")


if __name__ == "__main__":
    main()
