#!/usr/bin/env python3
"""Build gene-family connected components from reciprocal homology edges.

Input TSV columns: query_gene, target_gene
(optionally produced after minimap2 + 95% identity + 99% reciprocal coverage
filtering described in the Methods). Self-hits should already be removed.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path


def connected_components(edges: list[tuple[str, str]]) -> list[set[str]]:
    graph: dict[str, set[str]] = defaultdict(set)
    nodes: set[str] = set()
    for a, b in edges:
        if a == b:
            continue
        graph[a].add(b)
        graph[b].add(a)
        nodes.add(a)
        nodes.add(b)
    seen: set[str] = set()
    components: list[set[str]] = []
    for node in sorted(nodes):
        if node in seen:
            continue
        stack = [node]
        comp: set[str] = set()
        while stack:
            cur = stack.pop()
            if cur in seen:
                continue
            seen.add(cur)
            comp.add(cur)
            stack.extend(graph[cur] - seen)
        components.append(comp)
    return components


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edges", required=True, help="TSV: query_gene\\ttarget_gene")
    parser.add_argument("--gene-bed", required=True, help="BED with gene_id in column 4")
    parser.add_argument("--output-prefix", required=True)
    args = parser.parse_args()

    edges: list[tuple[str, str]] = []
    with open(args.edges) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            left, right = line.rstrip("\n").split("\t")[:2]
            edges.append((left, right))
    components = connected_components(edges)
    family_of = {}
    for index, comp in enumerate(components, 1):
        for gene in comp:
            family_of[gene] = f"family_{index}"

    intervals: dict[str, list[tuple[str, int, int, str]]] = defaultdict(list)
    with open(args.gene_bed) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            gene = fields[3]
            if gene not in family_of:
                continue
            intervals[family_of[gene]].append((fields[0], int(fields[1]), int(fields[2]), gene))

    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with open(f"{prefix}.families.tsv", "w") as fam, open(f"{prefix}.gene_merge.bed", "w") as bed:
        fam.write("family_id\tgene_id\n")
        for family, members in sorted(intervals.items()):
            for chrom, start, end, gene in sorted(members):
                fam.write(f"{family}\t{gene}\n")
                bed.write(f"{chrom}\t{start}\t{end}\t{gene}\t{family}\n")


if __name__ == "__main__":
    main()
