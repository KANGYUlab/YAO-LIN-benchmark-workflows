#!/usr/bin/env python3
"""Compute the Het/Hom genotype-composition ratio from a dipcall-derived VCF.

Supplementary Methods, "Autosomal 31-mer relationships and reference distance":

  - biallelic records with phased genotype 1|0 or 0|1 are heterozygous;
  - biallelic records with genotype 1|1 are homozygous non-reference;
  - multiallelic records (1|2, 2|1) are excluded from the calculation;
  - Het/Hom = N_Het / N_Hom.

Run once per reference callset (GRCh38, T2T-CHM13, YAO); each input is the
single-sample dipcall VCF for that reference.
"""

from __future__ import annotations

import argparse

from yao_lin_common import genotype_index, open_text


def classify_gt(gt: str) -> str | None:
    """Return 'het', 'hom' or None for a single GT string.

    Accepts both phased (1|0) and unphased (0/1) separators. Higher-ALT and
    partially missing genotypes are excluded, matching the Methods.
    """
    if gt in {"", "."}:
        return None
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or any(allele == "." for allele in alleles):
        return None
    if any(allele not in {"0", "1"} for allele in alleles):
        return None
    non_ref = sum(allele != "0" for allele in alleles)
    if non_ref == 1:
        return "het"
    if non_ref == 2:
        return "hom"
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    counts = {"het": 0, "hom": 0}
    with open_text(args.vcf) as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            gt_idx, _ = genotype_index(fields)
            values = fields[9].split(":")
            gt = values[gt_idx] if gt_idx < len(values) else "."
            kind = classify_gt(gt)
            if kind:
                counts[kind] += 1

    het, hom = counts["het"], counts["hom"]
    ratio = het / hom if hom else float("nan")
    with open(args.output, "w") as output:
        output.write("N_Het\tN_Hom\tHet_Hom\n")
        output.write(f"{het}\t{hom}\t{ratio:.10g}\n")
    print(f"N_Het={het} N_Hom={hom} Het/Hom={ratio:.10g}")


if __name__ == "__main__":
    main()
