#!/usr/bin/env python3
"""Extract PASS / Genotype=* / Subtype=* hap.py metrics from extended.csv.

Precision = QUERY.TP / (QUERY.TP + QUERY.FP)
Recall    = TRUTH.TP / (TRUTH.TP + TRUTH.FN)
F1        = 2 × Precision × Recall / (Precision + Recall)

Categories with no truth variants are reported as missing rather than zero.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def ratio(numerator: float, denominator: float) -> str:
    if denominator == 0:
        return "NA"
    return f"{numerator / denominator:.10g}"


def f1(precision: str, recall: str) -> str:
    if precision == "NA" or recall == "NA":
        return "NA"
    p, r = float(precision), float(recall)
    if p + r == 0:
        return "NA"
    return f"{2 * p * r / (p + r):.10g}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended-csv", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    rows_out = []
    with open(args.extended_csv, newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row.get("Filter") != "PASS" or row.get("Genotype") != "*" or row.get("Subtype") != "*":
                continue
            if row.get("Type") not in {"SNP", "INDEL"}:
                continue
            truth_tp = float(row.get("TRUTH.TP") or 0)
            truth_fn = float(row.get("TRUTH.FN") or 0)
            query_tp = float(row.get("QUERY.TP") or 0)
            query_fp = float(row.get("QUERY.FP") or 0)
            truth_total = truth_tp + truth_fn
            if truth_total == 0:
                precision = recall = f1_value = "NA"
            else:
                precision = ratio(query_tp, query_tp + query_fp)
                recall = ratio(truth_tp, truth_total)
                f1_value = f1(precision, recall)
            rows_out.append(
                {
                    "Type": row["Type"],
                    "Subset": row.get("Subset", "*"),
                    "TRUTH.TP": f"{truth_tp:g}",
                    "TRUTH.FN": f"{truth_fn:g}",
                    "QUERY.TP": f"{query_tp:g}",
                    "QUERY.FP": f"{query_fp:g}",
                    "Precision": precision,
                    "Recall": recall,
                    "F1": f1_value,
                }
            )

    fieldnames = ["Type", "Subset", "TRUTH.TP", "TRUTH.FN", "QUERY.TP", "QUERY.FP", "Precision", "Recall", "F1"]
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)


if __name__ == "__main__":
    main()
