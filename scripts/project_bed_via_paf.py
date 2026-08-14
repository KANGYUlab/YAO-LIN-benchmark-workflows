#!/usr/bin/env python3
"""Project assembly-coordinate BED intervals through minimap2 PAF cg:Z strings."""

from __future__ import annotations

import argparse
import re
from collections import defaultdict

from yao_lin_common import merge_intervals, open_text, read_bed

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def project_alignment(fields: list[str], masks: dict[str, list[tuple[int, int]]]) -> list[tuple[str, int, int]]:
    query, qlen, qstart, qend, strand = fields[0], int(fields[1]), int(fields[2]), int(fields[3]), fields[4]
    target, tstart = fields[5], int(fields[7])
    cg = next((tag[5:] for tag in fields[12:] if tag.startswith("cg:Z:")), None)
    if cg is None or query not in masks:
        return []
    qpos, tpos = (qstart if strand == "+" else qlen - qend), tstart
    result = []
    query_intervals = masks[query]
    if strand == "-":
        query_intervals = sorted((qlen - end, qlen - start) for start, end in query_intervals)
    for length_text, operation in CIGAR_RE.findall(cg):
        length = int(length_text)
        consumes_query = operation in "MI=X"
        consumes_target = operation in "MDN=X"
        if consumes_query and consumes_target:
            q_block = (qpos, qpos + length)
            for start, end in query_intervals:
                overlap_start, overlap_end = max(start, q_block[0]), min(end, q_block[1])
                if overlap_start < overlap_end:
                    offset_start, offset_end = overlap_start - qpos, overlap_end - qpos
                    result.append((target, tpos + offset_start, tpos + offset_end))
        elif consumes_query and not consumes_target:
            # An assembly insertion has no reference span; retain an adjacent 1-bp anchor.
            if any(start < qpos + length and end > qpos for start, end in query_intervals):
                result.append((target, tpos - 1, tpos) if tpos > 0 else (target, 0, 1))
        if consumes_query: qpos += length
        if consumes_target: tpos += length
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    masks = read_bed(args.bed)
    projected: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with open_text(args.paf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"): continue
            for chrom, start, end in project_alignment(line.rstrip().split("\t"), masks):
                projected[chrom].append((start, end))
    with open(args.output, "w") as output:
        for chrom in sorted(projected):
            for start, end in merge_intervals(projected[chrom]):
                output.write(f"{chrom}\t{start}\t{end}\n")


if __name__ == "__main__": main()
