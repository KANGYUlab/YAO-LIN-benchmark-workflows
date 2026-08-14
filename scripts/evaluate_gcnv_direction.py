#!/usr/bin/env python3
"""Evaluate CNVkit gene-level gain/loss direction against the YAO-LIN truth table."""

from __future__ import annotations

import argparse
import csv
import statistics


def summarize(rows: list[tuple[str, str, str, float, str]]) -> tuple[int, int, int, float, float, float]:
    tp = sum(status == "TP" for *_, status in rows)
    fp = sum(status == "FP" for *_, status in rows)
    fn = sum(status == "FN" for *_, status in rows)
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else float("nan")
    return tp, fp, fn, precision, recall, f1


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True); parser.add_argument("--genemetrics", required=True); parser.add_argument("--output", required=True)
    parser.add_argument("--gene-column", default="gene"); parser.add_argument("--log2-column", default="log2")
    parser.add_argument("--partition", default="", help="optional GIAB-covered or YAO-LIN-only filter")
    args = parser.parse_args()
    truth = {}
    partitions = {}
    with open(args.truth) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            truth[row["gene_id"]] = row["direction"]
            partitions[row["gene_id"]] = row.get("partition", "")
    calls: dict[str, list[float]] = {}
    with open(args.genemetrics) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try: calls.setdefault(row[args.gene_column], []).append(float(row[args.log2_column]))
            except (KeyError, ValueError): continue
    rows = []
    for gene, expected in sorted(truth.items()):
        if args.partition and partitions.get(gene, "") != args.partition:
            continue
        vals = sorted(calls.get(gene, []))
        median = statistics.median(vals) if vals else 0.0
        observed = "gain" if median > 0 else "loss" if median < 0 else "none"
        status = "TP" if observed == expected else "FN" if observed == "none" else "FP"
        rows.append((gene, expected, observed, median, status, partitions.get(gene, "")))
    tp, fp, fn, precision, recall, f1 = summarize([(g, e, o, m, s) for g, e, o, m, s, _p in rows])
    with open(args.output, "w") as output:
        output.write("gene_id\texpected\tobserved\tmedian_log2\tstatus\tpartition\n")
        for row in rows: output.write("\t".join(map(str, row)) + "\n")
    label = args.partition or "all"
    print(f"partition={label} TP={tp} FP={fp} FN={fn} precision={precision:.6g} recall={recall:.6g} F1={f1:.6g}")


if __name__ == "__main__": main()
