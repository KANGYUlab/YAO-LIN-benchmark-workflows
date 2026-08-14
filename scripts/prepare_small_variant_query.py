#!/usr/bin/env python3
"""Apply the common PASS/contig/sex-ploidy/GT-only preprocessing for hap.py."""

from __future__ import annotations

import argparse

from convert_sex_gt_haploid import to_haploid
from yao_lin_common import contains, genotype_index, open_text, read_bed


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--x-nonpar", required=True)
    parser.add_argument("--y-nonpar", required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    contigs = set(args.contigs.split(","))
    nonpar = read_bed(args.x_nonpar)
    for chrom, intervals in read_bed(args.y_nonpar).items(): nonpar.setdefault(chrom, []).extend(intervals)
    with open_text(args.vcf) as source, open(args.output, "w") as output:
        for line in source:
            if line.startswith("##FORMAT") and not line.startswith("##FORMAT=<ID=GT,"): continue
            if line.startswith("#"):
                output.write(line); continue
            fields = line.rstrip().split("\t")
            if fields[0] not in contigs or fields[6] != "PASS" or len(fields) < 10: continue
            gt_index, _ = genotype_index(fields)
            genotypes = []
            for sample in fields[9:]:
                values = sample.split(":")
                gt = values[gt_index] if gt_index < len(values) else "."
                if contains(nonpar, fields[0], int(fields[1]) - 1): gt = to_haploid(gt)
                genotypes.append(gt)
            fields[8] = "GT"; fields[9:] = genotypes
            output.write("\t".join(fields) + "\n")


if __name__ == "__main__": main()

