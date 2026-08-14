#!/usr/bin/env python3
"""Extract native Truvari precision / recall / F1 from summary.json.

Precision_SV = TP-comp / (TP-comp + FP)
Recall_SV    = TP-base / (TP-base + FN)
F1_SV        = 2 × Precision_SV × Recall_SV / (Precision_SV + Recall_SV)

Empty evaluations (no truth variants) are reported as missing rather than zero.
"""

from __future__ import annotations

import argparse
import csv
import json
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


def load_summary(path: Path) -> dict:
    if path.is_dir():
        path = path / "summary.json"
    with open(path) as handle:
        return json.load(handle)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", nargs="+", required=True, help="summary.json files or Truvari output directories")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    rows = []
    for item in args.summary:
        path = Path(item)
        data = load_summary(path)
        tp_base = float(data.get("TP-base", data.get("TP_base", 0)) or 0)
        tp_comp = float(data.get("TP-comp", data.get("TP_comp", 0)) or 0)
        fp = float(data.get("FP", 0) or 0)
        fn = float(data.get("FN", 0) or 0)
        if tp_base + fn == 0:
            precision = recall = f1_value = "NA"
        else:
            precision = ratio(tp_comp, tp_comp + fp)
            recall = ratio(tp_base, tp_base + fn)
            f1_value = f1(precision, recall)
        rows.append(
            {
                "label": path.parent.name if path.name == "summary.json" else path.name,
                "TP-base": f"{tp_base:g}",
                "TP-comp": f"{tp_comp:g}",
                "FP": f"{fp:g}",
                "FN": f"{fn:g}",
                "Precision": precision,
                "Recall": recall,
                "F1": f1_value,
            }
        )

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as output:
        writer = csv.DictWriter(
            output,
            fieldnames=["label", "TP-base", "TP-comp", "FP", "FN", "Precision", "Recall", "F1"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
