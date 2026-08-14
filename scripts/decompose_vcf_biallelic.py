#!/usr/bin/env python3
"""Decompose multiallelic VCF records while preserving haplotype-aware GTs."""

from __future__ import annotations

import argparse

from classify_benchmark_vcf import subset_record
from yao_lin_common import open_text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    number_a: set[str] = set()
    with open_text(args.vcf) as source, open(args.output, "w") as output:
        for line in source:
            if line.startswith("##INFO") and "Number=A" in line:
                number_a.add(line.split("ID=", 1)[1].split(",", 1)[0])
            if line.startswith("#"):
                output.write(line); continue
            fields = line.rstrip().split("\t")
            for index in range(1, len(fields[4].split(",")) + 1):
                record = subset_record(fields, [index], number_a, gt_only=True)
                output.write("\t".join(record) + "\n")


if __name__ == "__main__": main()
