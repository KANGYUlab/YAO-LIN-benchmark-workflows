#!/usr/bin/env python3
"""Prepare a common PASS-only SV query VCF for Truvari."""

from __future__ import annotations

import argparse

from yao_lin_common import format_info, open_text, parse_info

ALLOWED = {"INS", "DEL", "DUP", "DUP:TANDEM", "DUP:INT"}


def lengths(info: dict[str, str | bool]) -> list[int]:
    raw = str(info.get("SVLEN", ""))
    result = []
    for value in raw.split(","):
        try: result.append(abs(int(value)))
        except ValueError: pass
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--contigs", default="")
    parser.add_argument("--min-size", type=int, default=50)
    args = parser.parse_args()
    contigs = set(args.contigs.split(",")) if args.contigs else None
    dup_header_seen = False
    with open_text(args.vcf) as source, open(args.output, "w") as output:
        for line in source:
            if line.startswith("##ALT=<ID=DUP,"): dup_header_seen = True
            if line.startswith("#CHROM") and not dup_header_seen:
                output.write('##ALT=<ID=DUP,Description="Duplication">\n')
            if line.startswith("#"):
                output.write(line); continue
            fields = line.rstrip().split("\t")
            if "," in fields[4]:
                raise SystemExit(f"multi-ALT SV query record is unsupported: {fields[0]}:{fields[1]}")
            if contigs is not None and fields[0] not in contigs: continue
            if fields[6] != "PASS": continue
            info = parse_info(fields[7]); svtype = str(info.get("SVTYPE", ""))
            if svtype not in ALLOWED or not any(value >= args.min_size for value in lengths(info)): continue
            if svtype in {"DUP:TANDEM", "DUP:INT"}:
                info["SVTYPE"] = "DUP"; fields[4] = "<DUP>"; fields[7] = format_info(info)
            output.write("\t".join(fields) + "\n")


if __name__ == "__main__": main()
