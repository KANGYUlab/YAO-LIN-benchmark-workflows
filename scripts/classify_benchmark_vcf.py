#!/usr/bin/env python3
"""Split a validated VCF into mutually exclusive SNV, indel, SV and SMVR sets."""

from __future__ import annotations

import argparse
from contextlib import ExitStack

from yao_lin_common import genotype_index, open_text, replace_gt


def variant_class(ref: str, alt: str) -> str | None:
    # Benchmark truth alleles are explicit REF/ALT sequences only.
    if alt.startswith("<") or "[" in alt or "]" in alt or alt == "*":
        return None
    if len(ref) == len(alt) == 1:
        return "SNV"
    return "SV" if abs(len(ref) - len(alt)) >= 50 else "INDEL"


def recode_gt(gt: str, old_indices: list[int]) -> str:
    mapping = {old: new for new, old in enumerate(old_indices, 1)}
    separator = "|" if "|" in gt else "/"
    return separator.join(str(mapping.get(int(x), 0)) if x.isdigit() else "." for x in gt.split(separator))


def subset_record(fields: list[str], indices: list[int], number_a: set[str], gt_only: bool = False) -> list[str]:
    result = fields.copy()
    alts = fields[4].split(",")
    result[4] = ",".join(alts[index - 1] for index in indices)
    info_out = []
    for token in fields[7].split(";"):
        if "=" not in token:
            info_out.append(token); continue
        key, value = token.split("=", 1)
        if key in number_a:
            values = value.split(",")
            value = ",".join(values[index - 1] for index in indices if index <= len(values))
        info_out.append(f"{key}={value}")
    result[7] = ";".join(info_out)
    if len(result) > 9:
        gt_idx, _ = genotype_index(result)
        for sample_index in range(9, len(result)):
            gt = result[sample_index].split(":")[gt_idx]
            result[sample_index] = replace_gt(result[sample_index], gt_idx, recode_gt(gt, indices))
        if gt_only:
            result[9:] = [sample.split(":")[gt_idx] for sample in result[9:]]
            result[8] = "GT"
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output-prefix", required=True)
    args = parser.parse_args()
    names = ("SNV", "INDEL", "SV", "SMVR")
    number_a: set[str] = set()
    header: list[str] = []

    with ExitStack() as stack:
        outputs = {name: stack.enter_context(open(f"{args.output_prefix}.{name}.vcf", "w")) for name in names}
        with open_text(args.vcf) as source:
            for line in source:
                if line.startswith("##INFO") and "Number=A" in line:
                    marker = line.split("ID=", 1)[1].split(",", 1)[0]
                    number_a.add(marker)
                if line.startswith("#"):
                    header.append(line); continue
                if header:
                    for output in outputs.values(): output.writelines(header)
                    header = []
                fields = line.rstrip().split("\t")
                grouped: dict[str, list[int]] = {}
                for index, alt in enumerate(fields[4].split(","), 1):
                    klass = variant_class(fields[3], alt)
                    if klass is None:
                        continue
                    grouped.setdefault(klass, []).append(index)
                for klass, indices in grouped.items():
                    record = "\t".join(subset_record(fields, indices, number_a)) + "\n"
                    outputs[klass].write(record)
                    if klass in {"SNV", "INDEL"}: outputs["SMVR"].write(record)


if __name__ == "__main__":
    main()
