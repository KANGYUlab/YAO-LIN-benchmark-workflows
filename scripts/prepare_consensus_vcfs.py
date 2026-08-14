#!/usr/bin/env python3
"""Create haplotype-specific VCFs for small-variant or Sniffles virtual genomes."""

from __future__ import annotations

import argparse

from yao_lin_common import genotype_index, open_text

# DeepVariant-style heterozygous genotypes are applied to haplotype 1 only.
HET_GT = {"0/1", "0|1", "1/0", "1|0"}
HOM_ALT_GT = {"1/1", "1|1"}


def vaf(fields: list[str]) -> float | None:
    info = dict(token.split("=", 1) for token in fields[7].split(";") if "=" in token)
    if "VAF" in info:
        try:
            return float(info["VAF"].split(",")[0])
        except ValueError:
            return None
    return None


def first_alt_only(fields: list[str]) -> list[str] | None:
    """Retain only ALT1 for multiallelic records used in virtual genomes.

    Multiallelic records whose genotypes involve ALT2+ (for example 1/2) are
    excluded entirely, matching the Supplementary Methods.
    """
    if len(fields) < 10:
        return None
    result = fields.copy()
    gt_idx, _ = genotype_index(result)
    gt = result[9].split(":")[gt_idx]
    separator = "|" if "|" in gt else "/"
    for allele in gt.split(separator):
        if allele not in {"0", "1", "."}:
            return None
    alts = fields[4].split(",")
    if len(alts) > 1:
        result[4] = alts[0]
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--hap1", required=True)
    parser.add_argument("--hap2", required=True)
    parser.add_argument("--mode", choices=("small", "sv"), required=True)
    parser.add_argument("--contigs", default="", help="optional comma-separated output contig set")
    args = parser.parse_args()
    contigs = set(args.contigs.split(",")) if args.contigs else None
    with open_text(args.vcf) as source, open(args.hap1, "w") as h1, open(args.hap2, "w") as h2:
        for line in source:
            if line.startswith("#"):
                h1.write(line)
                h2.write(line)
                continue
            fields = line.rstrip().split("\t")
            if contigs is not None and fields[0] not in contigs:
                continue
            if fields[6] != "PASS":
                continue
            if args.mode == "small":
                fields = first_alt_only(fields)
                if fields is None:
                    continue
                gt_idx, _ = genotype_index(fields)
                gt = fields[9].split(":")[gt_idx]
                record = "\t".join(fields) + "\n"
                if gt in HET_GT:
                    h1.write(record)
                elif gt in HOM_ALT_GT:
                    h1.write(record)
                    h2.write(record)
            else:
                alt = fields[4]
                if "," in alt or alt.startswith("<") or "[" in alt or "]" in alt:
                    continue
                if not (len(fields[3]) != len(alt) and abs(len(fields[3]) - len(alt)) >= 50):
                    continue
                value = vaf(fields)
                if value is None:
                    continue
                record = "\t".join(fields) + "\n"
                if 0.4 <= value <= 0.6:
                    h1.write(record)
                elif value > 0.9:
                    h1.write(record)
                    h2.write(record)


if __name__ == "__main__":
    main()
