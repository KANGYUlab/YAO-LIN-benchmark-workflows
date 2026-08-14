#!/usr/bin/env python3
"""Partition YAO-LIN strata into Total, GIAB-lifted and YAO-only BED sets."""

from __future__ import annotations

import argparse
from pathlib import Path

from yao_lin_common import intersect_intervals, merge_intervals, read_bed, subtract_intervals


def write_bed(path: Path, data: dict[str, list[tuple[int, int]]]) -> int:
    count = 0
    with open(path, "w") as output:
        for chrom in sorted(data):
            for start, end in data[chrom]:
                output.write(f"{chrom}\t{start}\t{end}\n"); count += 1
    return count


def intersect_sets(a, b):
    return {chrom: intersect_intervals(a.get(chrom, []), b.get(chrom, [])) for chrom in a if intersect_intervals(a.get(chrom, []), b.get(chrom, []))}


def subtract_sets(a, b):
    return {chrom: subtract_intervals(a.get(chrom, []), b.get(chrom, [])) for chrom in a if subtract_intervals(a.get(chrom, []), b.get(chrom, []))}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, help="two columns: stratum label and BED path")
    parser.add_argument("--benchmark", required=True)
    parser.add_argument("--giab-lifted", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--output-tsv", required=True)
    args = parser.parse_args()
    outdir = Path(args.output_dir); outdir.mkdir(parents=True, exist_ok=True)
    benchmark, giab = read_bed(args.benchmark), read_bed(args.giab_lifted)
    manifest_rows = 0
    output_rows = 0
    with open(args.manifest) as source, open(args.output_tsv, "w") as table:
        for line_number, line in enumerate(source, 1):
            if not line.strip() or line.startswith("#"): continue
            fields = line.rstrip().split("\t")
            if len(fields) < 2:
                raise SystemExit(f"{args.manifest}:{line_number}: expected label<TAB>BED")
            label, bed_path = fields[:2]
            if not Path(bed_path).is_file():
                raise SystemExit(f"{args.manifest}:{line_number}: BED does not exist: {bed_path}")
            manifest_rows += 1
            stratum = read_bed(bed_path)
            total = intersect_sets(stratum, benchmark)
            lifted = intersect_sets(total, giab)
            yao_only = subtract_sets(total, lifted)
            for suffix, data in (("Total", total), ("GIAB-lifted", lifted), ("YAO-only", yao_only)):
                path = outdir / f"{label}__{suffix}.bed"
                if write_bed(path, data):
                    table.write(f"{label}__{suffix}\t{path.resolve()}\n")
                    output_rows += 1
    if manifest_rows == 0:
        raise SystemExit("stratification manifest contained no active rows")
    if output_rows == 0:
        raise SystemExit("all stratification partitions were empty")
    print(f"processed {manifest_rows} strata; wrote {output_rows} non-empty partitions")


if __name__ == "__main__": main()
