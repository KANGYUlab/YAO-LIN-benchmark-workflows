#!/usr/bin/env python3
"""Scan PASS small-variant sites in fixed windows and flag mean + k*SD outliers.

This implements the second cellular-heterogeneity approach in the YAO-LIN Methods:
count variants in non-overlapping 10-kb windows and retain windows whose counts
exceed genome-wide mean + 2 SD. Manual IGV review remains a documented
downstream step and is not automated here.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict

from yao_lin_common import open_text


def load_pass_positions(vcf: str) -> dict[str, list[int]]:
    positions: dict[str, list[int]] = defaultdict(list)
    with open_text(vcf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7 or fields[6] != "PASS":
                continue
            positions[fields[0]].append(int(fields[1]) - 1)
    for chrom in positions:
        positions[chrom].sort()
    return positions


def load_fai_lengths(fai: str) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with open(fai) as handle:
        for line in handle:
            chrom, length, *_ = line.rstrip("\n").split("\t")
            lengths[chrom] = int(length)
    return lengths


def window_counts(
    positions: dict[str, list[int]],
    lengths: dict[str, int],
    window: int,
) -> list[tuple[str, int, int, int]]:
    rows: list[tuple[str, int, int, int]] = []
    for chrom, length in lengths.items():
        chrom_pos = positions.get(chrom, [])
        i = 0
        n = len(chrom_pos)
        for start in range(0, length, window):
            end = min(start + window, length)
            while i < n and chrom_pos[i] < start:
                i += 1
            j = i
            while j < n and chrom_pos[j] < end:
                j += 1
            rows.append((chrom, start, end, j - i))
            i = j
    return rows


def mean_sd(values: list[int]) -> tuple[float, float]:
    if not values:
        return 0.0, 0.0
    mean = sum(values) / len(values)
    if len(values) == 1:
        return mean, 0.0
    var = sum((value - mean) ** 2 for value in values) / len(values)
    return mean, math.sqrt(var)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, help="DeepVariant VCF/VCF.gz; PASS sites only are counted")
    parser.add_argument("--fai", required=True, help="Reference FASTA index used for diploid alignment")
    parser.add_argument("--window", type=int, default=10000)
    parser.add_argument("--sd-multiplier", type=float, default=2.0)
    parser.add_argument("--all-windows", required=True, help="TSV of chrom/start/end/count for all windows")
    parser.add_argument("--output-bed", required=True, help="Candidate heterogeneous windows as BED")
    args = parser.parse_args()

    positions = load_pass_positions(args.vcf)
    lengths = load_fai_lengths(args.fai)
    rows = window_counts(positions, lengths, args.window)
    counts = [count for *_, count in rows]
    mean, sd = mean_sd(counts)
    threshold = mean + args.sd_multiplier * sd

    retained = 0
    with open(args.all_windows, "w") as summary, open(args.output_bed, "w") as bed:
        summary.write(f"# mean={mean:.6g}\tsd={sd:.6g}\tthreshold={threshold:.6g}\twindow={args.window}\n")
        summary.write("chrom\tstart\tend\tvariant_count\n")
        for chrom, start, end, count in rows:
            summary.write(f"{chrom}\t{start}\t{end}\t{count}\n")
            if count > threshold:
                bed.write(f"{chrom}\t{start}\t{end}\n")
                retained += 1

    print(
        f"windows={len(rows)} mean={mean:.6g} sd={sd:.6g} "
        f"threshold={threshold:.6g} candidate_windows={retained}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
