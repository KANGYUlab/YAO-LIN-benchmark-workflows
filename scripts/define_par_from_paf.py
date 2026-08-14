#!/usr/bin/env python3
"""Define PAR1/PAR2 and non-PAR intervals from an X–Y asm5 PAF.

Methods criteria:
- sequence identity >= 95%
- alignment length >= 50 kb
- PAR1: both X and Y segments within 3 Mb of the p-arm telomere
- PAR2: both X and Y segments within 1 Mb of the q-arm telomere
- merge blocks separated by <= 200 kb within each PAR set
"""

from __future__ import annotations

import argparse
from pathlib import Path

from yao_lin_common import merge_intervals, open_text, subtract_intervals


def parse_paf_blocks(path: str, min_identity: float, min_length: int) -> list[dict]:
    blocks = []
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            qname, qlen, qstart, qend = fields[0], int(fields[1]), int(fields[2]), int(fields[3])
            tname, tlen, tstart, tend = fields[5], int(fields[6]), int(fields[7]), int(fields[8])
            nmatch, alnlen = int(fields[9]), int(fields[10])
            if alnlen < min_length:
                continue
            identity = nmatch / alnlen if alnlen else 0.0
            if identity < min_identity:
                continue
            blocks.append(
                {
                    "qname": qname,
                    "qlen": qlen,
                    "qstart": qstart,
                    "qend": qend,
                    "tname": tname,
                    "tlen": tlen,
                    "tstart": tstart,
                    "tend": tend,
                    "identity": identity,
                    "alnlen": alnlen,
                }
            )
    return blocks


def near_p(start: int, end: int, limit: int) -> bool:
    return start < limit and end <= limit * 2  # allow partial overhang near tip


def near_q(start: int, end: int, length: int, limit: int) -> bool:
    return end > length - limit and start >= length - limit * 2


def merge_gap(intervals: list[tuple[int, int]], gap: int) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1] + gap:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def write_bed(path: Path, chrom: str, intervals: list[tuple[int, int]]) -> None:
    with open(path, "w") as output:
        for start, end in intervals:
            output.write(f"{chrom}\t{start}\t{end}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True, help="chrX_hap1 vs chrY_hap2 asm5 PAF")
    parser.add_argument("--x-name", default="chrX_hap1")
    parser.add_argument("--y-name", default="chrY_hap2")
    parser.add_argument("--min-identity", type=float, default=0.95)
    parser.add_argument("--min-length", type=int, default=50000)
    parser.add_argument("--par1-limit", type=int, default=3_000_000)
    parser.add_argument("--par2-limit", type=int, default=1_000_000)
    parser.add_argument("--merge-gap", type=int, default=200_000)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    blocks = parse_paf_blocks(args.paf, args.min_identity, args.min_length)
    x_par1, x_par2, y_par1, y_par2 = [], [], [], []
    xlen = ylen = None
    for block in blocks:
        # Accept either orientation of query/target.
        if block["qname"] == args.x_name and block["tname"] == args.y_name:
            x_s, x_e, x_len = block["qstart"], block["qend"], block["qlen"]
            y_s, y_e, y_len = block["tstart"], block["tend"], block["tlen"]
        elif block["qname"] == args.y_name and block["tname"] == args.x_name:
            y_s, y_e, y_len = block["qstart"], block["qend"], block["qlen"]
            x_s, x_e, x_len = block["tstart"], block["tend"], block["tlen"]
        else:
            continue
        xlen, ylen = x_len, y_len
        if near_p(x_s, x_e, args.par1_limit) and near_p(y_s, y_e, args.par1_limit):
            x_par1.append((x_s, x_e))
            y_par1.append((y_s, y_e))
        if near_q(x_s, x_e, x_len, args.par2_limit) and near_q(y_s, y_e, y_len, args.par2_limit):
            x_par2.append((x_s, x_e))
            y_par2.append((y_s, y_e))

    if xlen is None or ylen is None:
        raise SystemExit("no qualifying X–Y alignments found in PAF")

    x_par1 = merge_gap(x_par1, args.merge_gap)
    x_par2 = merge_gap(x_par2, args.merge_gap)
    y_par1 = merge_gap(y_par1, args.merge_gap)
    y_par2 = merge_gap(y_par2, args.merge_gap)

    write_bed(outdir / "chrX_PAR1.bed", args.x_name, x_par1)
    write_bed(outdir / "chrX_PAR2.bed", args.x_name, x_par2)
    write_bed(outdir / "chrY_PAR1.bed", args.y_name, y_par1)
    write_bed(outdir / "chrY_PAR2.bed", args.y_name, y_par2)

    x_par = merge_intervals(x_par1 + x_par2)
    y_par = merge_intervals(y_par1 + y_par2)
    write_bed(outdir / "chrX_PAR.bed", args.x_name, x_par)
    write_bed(outdir / "chrY_PAR.bed", args.y_name, y_par)
    write_bed(outdir / "chrX_nonPAR.bed", args.x_name, subtract_intervals([(0, xlen)], x_par))
    write_bed(outdir / "chrY_nonPAR.bed", args.y_name, subtract_intervals([(0, ylen)], y_par))


if __name__ == "__main__":
    main()
