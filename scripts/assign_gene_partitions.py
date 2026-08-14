#!/usr/bin/env python3
"""Assign each truth gene to GIAB-covered or YAO-LIN-only with GIAB priority.

A gene is GIAB-covered when any annotated interval overlaps the GIAB-lifted
partition by at least 1 bp. Those genes are removed from YAO-LIN-only so that
N_Total = N_GIAB-covered + N_YAO-LIN-only.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict

from yao_lin_common import intersect_intervals, open_text, read_bed


def load_gene_bed(path: str, gene_column: int) -> dict[str, dict[str, list[tuple[int, int]]]]:
    genes: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= gene_column:
                continue
            gene = fields[gene_column]
            genes[gene][fields[0]].append((int(fields[1]), int(fields[2])))
    return genes


def overlaps(gene_intervals: dict[str, list[tuple[int, int]]], partition: dict[str, list[tuple[int, int]]]) -> bool:
    for chrom, intervals in gene_intervals.items():
        if intersect_intervals(sorted(intervals), partition.get(chrom, [])):
            return True
    return False


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--gene-bed", required=True, help="annotation BED with gene id in --name-column")
    parser.add_argument("--giab-lifted", required=True)
    parser.add_argument("--yao-only", required=True)
    parser.add_argument("--name-column", type=int, default=3, help="0-based BED column containing the gene id")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    giab = read_bed(args.giab_lifted)
    yao_only = read_bed(args.yao_only)
    genes = load_gene_bed(args.gene_bed, args.name_column)

    with open(args.truth) as source, open(args.output, "w", newline="") as output:
        reader = csv.DictReader(source, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        if "partition" not in fieldnames:
            fieldnames.append("partition")
        writer = csv.DictWriter(output, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        counts = {"GIAB-covered": 0, "YAO-LIN-only": 0, "unassigned": 0}
        for row in reader:
            gene = row["gene_id"]
            intervals = genes.get(gene, {})
            if overlaps(intervals, giab):
                partition = "GIAB-covered"
            elif overlaps(intervals, yao_only):
                partition = "YAO-LIN-only"
            else:
                partition = "unassigned"
            row["partition"] = partition
            counts[partition] += 1
            writer.writerow(row)
    print(
        "GIAB-covered={0} YAO-LIN-only={1} unassigned={2} Total_assigned={3}".format(
            counts["GIAB-covered"],
            counts["YAO-LIN-only"],
            counts["unassigned"],
            counts["GIAB-covered"] + counts["YAO-LIN-only"],
        )
    )


if __name__ == "__main__":
    main()
