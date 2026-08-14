#!/usr/bin/env python3
"""Build GC-content stratification BEDs following the GIAB v3.1 / YAO-LIN Methods.

Windows are scored for GC fraction, thresholded, extended by --extend bp on both
sides, then nested threshold sets are subtracted to produce nominal GC ranges.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from yao_lin_common import merge_intervals, open_text, subtract_intervals


def read_fasta(path: str) -> dict[str, str]:
    sequences: dict[str, str] = {}
    chrom = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if chrom is not None:
                    sequences[chrom] = "".join(chunks).upper()
                chrom = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if chrom is not None:
        sequences[chrom] = "".join(chunks).upper()
    return sequences


def gc_fraction(seq: str) -> float | None:
    bases = [base for base in seq if base in "ACGT"]
    if not bases:
        return None
    return sum(base in "GC" for base in bases) / len(bases)


def extend_and_merge(intervals: list[tuple[int, int]], length: int, extend: int) -> list[tuple[int, int]]:
    extended = [(max(0, start - extend), min(length, end + extend)) for start, end in intervals]
    return merge_intervals(extended)


def write_bed(path: Path, data: dict[str, list[tuple[int, int]]]) -> None:
    with open(path, "w") as output:
        for chrom in sorted(data):
            for start, end in data[chrom]:
                output.write(f"{chrom}\t{start}\t{end}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--window", type=int, default=100)
    parser.add_argument("--step", type=int, default=100)
    parser.add_argument("--extend", type=int, default=50)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(args.fasta)
    # Threshold labels follow the Methods broad and fine GC strata.
    below_thresholds = [0.15, 0.20, 0.25, 0.30]
    above_thresholds = [0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85]
    below_sets: dict[float, dict[str, list[tuple[int, int]]]] = {t: {} for t in below_thresholds}
    above_sets: dict[float, dict[str, list[tuple[int, int]]]] = {t: {} for t in above_thresholds}
    lengths: dict[str, int] = {}

    for chrom, seq in sequences.items():
        lengths[chrom] = len(seq)
        buckets_below = {t: [] for t in below_thresholds}
        buckets_above = {t: [] for t in above_thresholds}
        for start in range(0, len(seq) - args.window + 1, args.step):
            end = start + args.window
            frac = gc_fraction(seq[start:end])
            if frac is None:
                continue
            for threshold in below_thresholds:
                if frac <= threshold:
                    buckets_below[threshold].append((start, end))
            for threshold in above_thresholds:
                if frac >= threshold:
                    buckets_above[threshold].append((start, end))
        for threshold, intervals in buckets_below.items():
            below_sets[threshold][chrom] = extend_and_merge(intervals, len(seq), args.extend)
        for threshold, intervals in buckets_above.items():
            above_sets[threshold][chrom] = extend_and_merge(intervals, len(seq), args.extend)

    def dump_named(name: str, data: dict[str, list[tuple[int, int]]]) -> None:
        write_bed(outdir / f"{name}.bed", data)

    # Broad strata
    dump_named("gc_lt30", below_sets[0.30])
    dump_named("gc_gt65", above_sets[0.65])
    mid = {
        chrom: subtract_intervals(
            [(0, lengths[chrom])],
            merge_intervals(below_sets[0.30].get(chrom, []) + above_sets[0.65].get(chrom, [])),
        )
        for chrom in lengths
    }
    dump_named("gc_30to65", mid)

    # Fine nested ranges: more-stringent subtracted from less-stringent.
    ordered_below = [0.15, 0.20, 0.25, 0.30]
    prev = None
    labels = {0.15: "gc_lte15", 0.20: "gc_15to20", 0.25: "gc_20to25", 0.30: "gc_25to30"}
    for threshold in ordered_below:
        current = below_sets[threshold]
        if prev is None:
            dump_named(labels[threshold], current)
        else:
            nested = {
                chrom: subtract_intervals(current.get(chrom, []), prev.get(chrom, []))
                for chrom in lengths
            }
            dump_named(labels[threshold], nested)
        prev = current

    ordered_above = [0.85, 0.80, 0.75, 0.70, 0.65, 0.60, 0.55]
    # Start from most extreme (>=85), then peel nested bands downward.
    labels_above = {
        0.85: "gc_gte85",
        0.80: "gc_80to85",
        0.75: "gc_75to80",
        0.70: "gc_70to75",
        0.65: "gc_65to70",
        0.60: "gc_60to65",
        0.55: "gc_55to60",
    }
    prev = None
    for threshold in ordered_above:
        current = above_sets[threshold]
        if prev is None:
            dump_named(labels_above[threshold], current)
        else:
            nested = {
                chrom: subtract_intervals(current.get(chrom, []), prev.get(chrom, []))
                for chrom in lengths
            }
            dump_named(labels_above[threshold], nested)
        prev = current

    # Composite difficult-GC strata from Methods.
    dump_named(
        "gclt25orgtgt65",
        {
            chrom: merge_intervals(below_sets[0.25].get(chrom, []) + above_sets[0.65].get(chrom, []))
            for chrom in lengths
        },
    )
    dump_named(
        "gclt30orgtgt55",
        {
            chrom: merge_intervals(below_sets[0.30].get(chrom, []) + above_sets[0.55].get(chrom, []))
            for chrom in lengths
        },
    )
    # Nominal 30-55% after removing the more extreme tails used above.
    dump_named(
        "gc_30to55",
        {
            chrom: subtract_intervals(
                [(0, lengths[chrom])],
                merge_intervals(below_sets[0.30].get(chrom, []) + above_sets[0.55].get(chrom, [])),
            )
            for chrom in lengths
        },
    )


if __name__ == "__main__":
    main()
