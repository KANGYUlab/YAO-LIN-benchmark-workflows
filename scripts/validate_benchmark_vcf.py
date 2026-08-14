#!/usr/bin/env python3
"""Validate phased dipcall ALT alleles with Element, HiFi and ONT iVar output."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from yao_lin_common import allele_change, format_info, genotype_index, open_text, parse_info, replace_gt

ACCEPTED_GT = {"1|0", "0|1", "1|1", "1|2", "2|1"}


def first(row: dict[str, str], *names: str) -> str:
    upper = {key.upper(): value for key, value in row.items()}
    for name in names:
        if name.upper() in upper:
            return upper[name.upper()]
    raise KeyError(f"none of {names} found in iVar header: {list(row)}")


def ivar_key(row: dict[str, str]) -> tuple[str, int, str, str]:
    chrom = first(row, "REGION", "CHROM", "#CHROM")
    pos = int(first(row, "POS", "POSITION"))
    ref = first(row, "REF")
    alt = first(row, "ALT")
    if alt.startswith("+"):
        ref, alt = ref[0], ref[0] + alt[1:]
    elif alt.startswith("-"):
        ref, alt = ref[0] + alt[1:], ref[0]
    return allele_change(chrom, pos, ref, alt)


def load_ivar(path: str) -> tuple[dict[tuple[str, int, str, str], int], dict[tuple[str, int], int]]:
    values: dict[tuple[str, int, str, str], tuple[int, int]] = {}
    totals: dict[tuple[str, int], int] = {}
    with open_text(path) as handle:
        reader = csv.DictReader((line for line in handle if not line.startswith("##")), delimiter="\t")
        for row in reader:
            try:
                key = ivar_key(row)
                alt_dp = int(float(first(row, "ALT_DP")))
                total_dp = int(float(first(row, "TOTAL_DP")))
            except (KeyError, ValueError):
                continue
            chrom = first(row, "REGION", "CHROM", "#CHROM")
            pos = int(first(row, "POS", "POSITION"))
            totals[(chrom, pos)] = max(total_dp, totals.get((chrom, pos), 0))
            previous = values.get(key)
            if previous is None or alt_dp > previous[0]:
                values[key] = (alt_dp, total_dp)
    return {key: value[0] for key, value in values.items()}, totals


def recode(gt: str, retained: list[int]) -> str:
    new_index = {old: new for new, old in enumerate(retained, 1)}
    return "|".join(str(new_index.get(int(token), 0)) for token in gt.split("|"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--element", required=True)
    parser.add_argument("--hifi", required=True)
    parser.add_argument("--ont", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-depth", type=int, default=20)
    parser.add_argument("--min-fraction", type=float, default=0.20)
    args = parser.parse_args()

    platforms = {"Element": load_ivar(args.element), "HiFi": load_ivar(args.hifi), "ONT": load_ivar(args.ont)}
    counters = {"records_in": 0, "records_out": 0, "alleles_out": 0}
    number_a: set[str] = set()

    with open_text(args.vcf) as source, open(args.output, "w") as output:
        inserted_headers = False
        for line in source:
            if line.startswith("##"):
                if line.startswith("##INFO") and "Number=A" in line:
                    number_a.add(line.split("ID=", 1)[1].split(",", 1)[0])
                output.write(line)
                continue
            if line.startswith("#CHROM"):
                output.write('##INFO=<ID=SASVAR_PLATFORM,Number=A,Type=String,Description="Platforms meeting DP and ALT-fraction thresholds">\n')
                output.write('##INFO=<ID=SASVAR_ALT_DP,Number=A,Type=String,Description="Element|HiFi|ONT ALT depths">\n')
                output.write('##INFO=<ID=SASVAR_TOTAL_DP,Number=A,Type=String,Description="Element|HiFi|ONT total depths">\n')
                output.write(line)
                inserted_headers = True
                continue

            fields = line.rstrip().split("\t")
            counters["records_in"] += 1
            if len(fields) < 10:
                continue
            if len(fields) != 10:
                raise SystemExit("benchmark truth construction expects a single-sample dipcall VCF")
            gt_idx, _ = genotype_index(fields)
            gt = fields[9].split(":")[gt_idx]
            if gt not in ACCEPTED_GT:
                continue
            alts = fields[4].split(",")
            called = sorted({int(token) for token in gt.split("|") if token.isdigit() and int(token) > 0})
            if any(index > len(alts) for index in called):
                continue

            retained, pass_names, alt_depths, total_depths = [], [], [], []
            for index in called:
                try:
                    key = allele_change(fields[0], int(fields[1]), fields[3], alts[index - 1])
                except ValueError:
                    continue
                passed, ad, td = [], [], []
                for name, (evidence, position_totals) in platforms.items():
                    alt_dp = evidence.get(key, 0)
                    total_dp = position_totals.get((fields[0], int(fields[1])), 0)
                    ad.append(str(alt_dp)); td.append(str(total_dp))
                    if total_dp >= args.min_depth and total_dp and alt_dp / total_dp >= args.min_fraction:
                        passed.append(name)
                if passed:
                    retained.append(index)
                    pass_names.append("&".join(passed))
                    alt_depths.append("|".join(ad)); total_depths.append("|".join(td))

            if not retained:
                continue
            fields[4] = ",".join(alts[index - 1] for index in retained)
            fields[9] = replace_gt(fields[9], gt_idx, recode(gt, retained))
            info = parse_info(fields[7])
            for key in number_a & info.keys():
                values = str(info[key]).split(",")
                info[key] = ",".join(values[index - 1] for index in retained if index <= len(values))
            info["SASVAR_PLATFORM"] = ",".join(pass_names)
            info["SASVAR_ALT_DP"] = ",".join(alt_depths)
            info["SASVAR_TOTAL_DP"] = ",".join(total_depths)
            fields[7] = format_info(info)
            output.write("\t".join(fields) + "\n")
            counters["records_out"] += 1
            counters["alleles_out"] += len(retained)

    if not inserted_headers:
        raise SystemExit("input did not contain a #CHROM header")
    print(" ".join(f"{key}={value}" for key, value in counters.items()), file=sys.stderr)


if __name__ == "__main__":
    main()
