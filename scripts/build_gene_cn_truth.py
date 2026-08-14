#!/usr/bin/env python3
"""Build a direction-labelled YAO-LIN gene copy-number truth table."""

from __future__ import annotations

import argparse
import csv


def load(path: str, key: str, cn: str) -> dict[str, float]:
    with open(path) as handle:
        return {row[key]: float(row[cn]) for row in csv.DictReader(handle, delimiter="\t")}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--yao", required=True); parser.add_argument("--lin-mat", required=True); parser.add_argument("--lin-pat", required=True)
    parser.add_argument("--gene-column", default="gene_id"); parser.add_argument("--cn-column", default="copy_number")
    parser.add_argument("--mode", choices=("autosome", "sex"), default="autosome")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    yao = load(args.yao, args.gene_column, args.cn_column); mat = load(args.lin_mat, args.gene_column, args.cn_column); pat = load(args.lin_pat, args.gene_column, args.cn_column)
    with open(args.output, "w") as output:
        output.write("gene_id\tyao_haploid_cn\tyao_diploid_cn\tlin_mat_cn\tlin_pat_cn\tlin_diploid_cn\tdirection\n")
        for gene in sorted(set(yao) | set(mat) | set(pat)):
            y, m, p = yao.get(gene, 0.0), mat.get(gene, 0.0), pat.get(gene, 0.0)
            yd, ld = (2 * y if args.mode == "autosome" else y), m + p
            if y <= 0 or yd == ld: continue
            direction = "gain" if ld > yd else "loss"
            output.write(f"{gene}\t{y:g}\t{yd:g}\t{m:g}\t{p:g}\t{ld:g}\t{direction}\n")


if __name__ == "__main__": main()
