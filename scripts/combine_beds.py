#!/usr/bin/env python3
"""Concatenate, sort and merge BED files into a single mask.

Used to combine haplotype-specific telomere, rDNA, base-error and cellular-
heterogeneity intervals before dipcall maskfasta.
"""

from __future__ import annotations

import argparse
from collections import defaultdict

from yao_lin_common import merge_intervals, open_text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bed", action="append", required=True, help="repeat for each input BED")
    parser.add_argument("--contigs", default="", help="optional comma-separated contig filter")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    allowed = {name for name in args.contigs.split(",") if name} if args.contigs else None
    collected: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for path in args.bed:
        with open_text(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.rstrip("\n").split("\t")
                chrom = fields[0]
                if allowed is not None and chrom not in allowed:
                    continue
                collected[chrom].append((int(fields[1]), int(fields[2])))
    with open(args.output, "w") as output:
        for chrom in sorted(collected):
            for start, end in merge_intervals(collected[chrom]):
                output.write(f"{chrom}\t{start}\t{end}\n")


if __name__ == "__main__":
    main()
