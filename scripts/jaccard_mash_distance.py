#!/usr/bin/env python3
"""Compute pairwise Jaccard similarity and Mash distance from k-mer presence sets.

Supplementary Methods, "Autosomal 31-mer relationships and reference distance":

  J(Q, R) = |Q ∩ R| / |Q ∪ R|
  D(Q, R) = -(1/k) ln[2 J(Q, R) / (1 + J(Q, R))]
  D(Q, R) = 1.0 when J(Q, R) <= 0.

Input is a two-column TSV of set id and distinct canonical k-mer (one row per
k-mer per set, multiplicity already discarded). Diploid query sets are formed
upstream by set union of the two haplotypes (maternal + paternal for LIN;
the two HG002 haplotypes likewise). Output is a symmetric labelled distance
matrix suitable for downstream tree construction.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict

from yao_lin_common import open_text


def load_sets(path: str) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = defaultdict(set)
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            sets[parts[0]].add(parts[1])
    return dict(sets)


def jaccard(a: set[str], b: set[str]) -> float:
    union = len(a | b)
    if union == 0:
        return 0.0
    return len(a & b) / union


def mash_distance(jaccard_value: float, k: int) -> float:
    if jaccard_value <= 0.0:
        return 1.0
    if jaccard_value >= 1.0:
        return 0.0
    return -(1.0 / k) * math.log(2.0 * jaccard_value / (1.0 + jaccard_value))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="TSV: set_id<TAB>kmer")
    parser.add_argument("--k", type=int, default=31)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    sets = load_sets(args.input)
    if len(sets) < 2:
        raise SystemExit("need at least two k-mer sets to compute a distance matrix")
    ids = sorted(sets)
    with open(args.output, "w") as output:
        output.write("set\t" + "\t".join(ids) + "\n")
        for row_id in ids:
            values = [row_id]
            for col_id in ids:
                values.append(f"{mash_distance(jaccard(sets[row_id], sets[col_id]), args.k):.10g}")
            output.write("\t".join(values) + "\n")
    print(f"wrote {args.output} for {len(ids)} sets (k={args.k})", file=sys.stderr)


if __name__ == "__main__":
    main()
