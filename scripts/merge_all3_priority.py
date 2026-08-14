#!/usr/bin/env python3
"""Collapse a three-sample merged VCF using HiFi, ONT and Element GT priority."""

from __future__ import annotations

import argparse

from yao_lin_common import genotype_index, open_text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, help="bcftools merge -m none output")
    parser.add_argument("--output", required=True)
    parser.add_argument("--priority", default="HiFi,ONT,Element")
    parser.add_argument("--sample-name", default="LIN")
    args = parser.parse_args()
    priority = args.priority.split(",")
    sample_names: list[str] = []
    with open_text(args.vcf) as source, open(args.output, "w") as output:
        for line in source:
            if line.startswith("##"):
                output.write(line); continue
            if line.startswith("#CHROM"):
                fields = line.rstrip().split("\t")
                sample_names = fields[9:]
                if len(set(sample_names)) != len(sample_names):
                    raise SystemExit("merged VCF sample names are not unique; rename samples to Element, HiFi and ONT before collapsing")
                missing = [name for name in priority if name not in sample_names]
                if missing: raise SystemExit(f"missing samples in merged VCF: {missing}")
                output.write("\t".join(fields[:9] + [args.sample_name]) + "\n"); continue
            fields = line.rstrip().split("\t")
            gt_idx, _ = genotype_index(fields)
            selected = None
            for name in priority:
                sample = fields[9 + sample_names.index(name)]
                values = sample.split(":")
                gt = values[gt_idx] if gt_idx < len(values) else "."
                if gt not in {"./.", ".|.", ".", "0/0", "0|0"}:
                    selected = sample; break
            if selected is not None:
                output.write("\t".join(fields[:9] + [selected]) + "\n")


if __name__ == "__main__": main()
