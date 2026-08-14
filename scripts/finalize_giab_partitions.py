#!/usr/bin/env python3
"""Build genome-wide GIAB-lifted and YAO-only partitions from a lifted GIAB BED.

Methods:
  GIAB-lifted = merge(lifted GIAB intervals) ∩ YAO-LIN benchmark
  YAO-only    = YAO-LIN benchmark − GIAB-lifted
"""

from __future__ import annotations

import argparse
from pathlib import Path

from yao_lin_common import intersect_intervals, merge_intervals, read_bed, subtract_intervals


def write_bed(path: Path, data: dict[str, list[tuple[int, int]]]) -> int:
    count = 0
    with open(path, "w") as output:
        for chrom in sorted(data):
            for start, end in data[chrom]:
                output.write(f"{chrom}\t{start}\t{end}\n")
                count += 1
    return count


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lifted", required=True, help="GIAB intervals already lifted to T2T-YAO")
    parser.add_argument("--benchmark", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    lifted_raw = read_bed(args.lifted)
    lifted = {chrom: merge_intervals(intervals) for chrom, intervals in lifted_raw.items()}
    benchmark = read_bed(args.benchmark)
    giab = {
        chrom: intersect_intervals(benchmark.get(chrom, []), lifted.get(chrom, []))
        for chrom in benchmark
    }
    giab = {chrom: intervals for chrom, intervals in giab.items() if intervals}
    yao_only = {
        chrom: subtract_intervals(benchmark.get(chrom, []), giab.get(chrom, []))
        for chrom in benchmark
    }
    yao_only = {chrom: intervals for chrom, intervals in yao_only.items() if intervals}

    giab_path = outdir / "GIAB_v4.2.1_lifted_to_YAO.intersect_benchmark.bed"
    yao_path = outdir / "YAO_only.benchmark.bed"
    write_bed(giab_path, giab)
    write_bed(yao_path, yao_only)
    print(f"Wrote {giab_path} and {yao_path}")


if __name__ == "__main__":
    main()
