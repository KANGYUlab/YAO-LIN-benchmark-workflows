#!/usr/bin/env python3
"""Finalize SegDups stratifications from haplotype-specific SD member BEDs.

Methods: sd90_hap1.bed and sd90_hap2.bed (BISER/SEDEF outputs) are combined,
sorted and merged to SegDups. Merged intervals with (end-start) > 10,000 bp are
retained to produce segdups_gt10kb. Complements are computed against the YAO
contig spans from a FASTA index.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from yao_lin_common import merge_intervals, read_bed, subtract_intervals


def load_fai(path: str) -> dict[str, list[tuple[int, int]]]:
    spans: dict[str, list[tuple[int, int]]] = {}
    with open(path) as handle:
        for line in handle:
            chrom, length, *_ = line.rstrip("\n").split("\t")
            spans[chrom] = [(0, int(length))]
    return spans


def write_bed(path: Path, data: dict[str, list[tuple[int, int]]]) -> None:
    with open(path, "w") as output:
        for chrom in sorted(data):
            for start, end in data[chrom]:
                if end > start:
                    output.write(f"{chrom}\t{start}\t{end}\n")


def load_member_beds(paths: list[str]) -> dict[str, list[tuple[int, int]]]:
    members: dict[str, list[tuple[int, int]]] = {}
    for path in paths:
        for chrom, intervals in read_bed(path).items():
            members.setdefault(chrom, []).extend(intervals)
    return members


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hap-beds", nargs="+", required=True, help="sd90_hap1.bed sd90_hap2.bed ...")
    parser.add_argument("--fai", required=True)
    parser.add_argument("--min-gt10kb", type=int, default=10000)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    members = load_member_beds(args.hap_beds)
    genome = load_fai(args.fai)

    segdups = {chrom: merge_intervals(intervals) for chrom, intervals in members.items()}
    write_bed(outdir / "SegDups.bed", segdups)

    gt10 = {
        chrom: [(s, e) for s, e in intervals if (e - s) > args.min_gt10kb]
        for chrom, intervals in segdups.items()
    }
    write_bed(outdir / "segdups_gt10kb.bed", gt10)

    notin_seg = {
        chrom: subtract_intervals(genome.get(chrom, []), segdups.get(chrom, []))
        for chrom in genome
    }
    notin_gt10 = {
        chrom: subtract_intervals(genome.get(chrom, []), gt10.get(chrom, []))
        for chrom in genome
    }
    write_bed(outdir / "notinSegDups.bed", notin_seg)
    write_bed(outdir / "notinsegdups_gt10kb.bed", notin_gt10)


if __name__ == "__main__":
    main()
