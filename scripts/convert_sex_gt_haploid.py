#!/usr/bin/env python3
"""Convert sample GTs in chromosome X/Y non-PAR intervals to haploid GTs."""

from __future__ import annotations

import argparse
import re

from yao_lin_common import contains, genotype_index, open_text, read_bed, replace_gt


def to_haploid(gt: str) -> str:
    alleles = re.split(r"[/|]", gt)
    for allele in alleles:
        if allele not in {"0", "."}:
            return allele
    return "." if all(allele == "." for allele in alleles) else "0"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--x-nonpar", required=True)
    parser.add_argument("--y-nonpar", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    nonpar = read_bed(args.x_nonpar)
    for chrom, intervals in read_bed(args.y_nonpar).items():
        nonpar.setdefault(chrom, []).extend(intervals)

    with open_text(args.vcf) as source, open(args.output, "w") as output:
        for line in source:
            if line.startswith("#"):
                output.write(line); continue
            fields = line.rstrip().split("\t")
            if len(fields) < 10 or not contains(nonpar, fields[0], int(fields[1]) - 1):
                output.write(line); continue
            gt_idx, _ = genotype_index(fields)
            for sample_index in range(9, len(fields)):
                values = fields[sample_index].split(":")
                gt = values[gt_idx] if gt_idx < len(values) else "."
                fields[sample_index] = replace_gt(fields[sample_index], gt_idx, to_haploid(gt))
            output.write("\t".join(fields) + "\n")


if __name__ == "__main__":
    main()

