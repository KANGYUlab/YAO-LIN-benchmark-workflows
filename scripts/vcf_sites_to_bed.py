#!/usr/bin/env python3
"""Convert VCF records to zero-based half-open BED intervals.

Used when assembling the cellular-heterogeneity mask from:
- validated heterogeneous SVs
- filtered three-platform small-variant sites
"""

from __future__ import annotations

import argparse

from yao_lin_common import open_text, parse_info


def record_interval(fields: list[str]) -> tuple[str, int, int] | None:
    chrom = fields[0]
    pos = int(fields[1])
    ref = fields[3]
    alt = fields[4].split(",")[0]
    info = parse_info(fields[7])

    if "END" in info:
        try:
            end = int(str(info["END"]))
            return chrom, pos - 1, max(end, pos)
        except ValueError:
            pass

    if "SVLEN" in info:
        try:
            svlen = abs(int(str(info["SVLEN"]).split(",")[0]))
            if alt.startswith("<") or "[" in alt or "]" in alt:
                return chrom, pos - 1, pos - 1 + max(svlen, 1)
        except ValueError:
            pass

    start = pos - 1
    end = start + max(len(ref), 1)
    return chrom, start, end


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--pass-only", action="store_true")
    args = parser.parse_args()

    with open_text(args.vcf) as source, open(args.output, "w") as output:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            if args.pass_only and fields[6] != "PASS":
                continue
            interval = record_interval(fields)
            if interval is None:
                continue
            chrom, start, end = interval
            if end <= start:
                end = start + 1
            output.write(f"{chrom}\t{start}\t{end}\n")


if __name__ == "__main__":
    main()
