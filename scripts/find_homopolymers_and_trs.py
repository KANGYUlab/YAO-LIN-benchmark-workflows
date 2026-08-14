#!/usr/bin/env python3
"""Detect exact homopolymers and mono/di/tri/tetranucleotide tandem repeats.

Implements the sequence-derived low-complexity strata described in the Methods.
Each interval is optionally extended by --extend bp (Methods default: 5 bp).
RepeatMasker/TRF satellite annotations remain external inputs.
"""

from __future__ import annotations

import argparse
import re
from collections import defaultdict
from pathlib import Path

from yao_lin_common import merge_intervals, open_text


def read_fasta(path: str) -> dict[str, str]:
    sequences: dict[str, str] = {}
    chrom = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if chrom is not None:
                    sequences[chrom] = "".join(chunks).upper()
                chrom = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if chrom is not None:
        sequences[chrom] = "".join(chunks).upper()
    return sequences


def extend(intervals: list[tuple[int, int]], length: int, pad: int) -> list[tuple[int, int]]:
    return merge_intervals((max(0, s - pad), min(length, e + pad)) for s, e in intervals)


def find_homopolymers(seq: str) -> list[tuple[int, int, str]]:
    out = []
    for match in re.finditer(r"(A{4,}|C{4,}|G{4,}|T{4,})", seq):
        out.append((match.start(), match.end(), match.group(0)[0]))
    return out


def find_imperfect_homopolymers(seq: str) -> list[tuple[int, int]]:
    """Homopolymers interrupted by a single non-matching base."""
    out = []
    for base in "ACGT":
        other = f"[^{base}]"
        pattern = rf"{base}{{2,}}{other}{base}{{2,}}"
        for match in re.finditer(pattern, seq):
            # Require total homopolymer-like span > 4 after counting both arms.
            span = match.group(0)
            if span.count(base) >= 4:
                out.append((match.start(), match.end()))
    return merge_intervals(out)


def find_unit_trs(seq: str, unit_len: int, min_units: int = 3) -> list[tuple[int, int]]:
    out = []
    i = 0
    n = len(seq)
    while i + unit_len * min_units <= n:
        unit = seq[i : i + unit_len]
        if len(set(unit)) == 1 and unit_len > 1:
            i += 1
            continue  # pure homopolymers handled separately
        if any(base not in "ACGT" for base in unit):
            i += 1
            continue
        j = i + unit_len
        while j + unit_len <= n and seq[j : j + unit_len] == unit:
            j += unit_len
        units = (j - i) // unit_len
        if units >= min_units:
            out.append((i, j))
            i = j
        else:
            i += 1
    return merge_intervals(out)


def write_bed(path: Path, data: dict[str, list[tuple[int, int]]]) -> None:
    with open(path, "w") as output:
        for chrom in sorted(data):
            for start, end in data[chrom]:
                output.write(f"{chrom}\t{start}\t{end}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--extend", type=int, default=5)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(args.fasta)
    hom_4_6: dict[str, list[tuple[int, int]]] = defaultdict(list)
    hom_7_11: dict[str, list[tuple[int, int]]] = defaultdict(list)
    hom_gt11: dict[str, list[tuple[int, int]]] = defaultdict(list)
    hom_gt20: dict[str, list[tuple[int, int]]] = defaultdict(list)
    imperfect_gt10: dict[str, list[tuple[int, int]]] = defaultdict(list)
    imperfect_gt20: dict[str, list[tuple[int, int]]] = defaultdict(list)
    di: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tri: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tetra: dict[str, list[tuple[int, int]]] = defaultdict(list)

    for chrom, seq in sequences.items():
        length = len(seq)
        for start, end, _base in find_homopolymers(seq):
            size = end - start
            item = (start, end)
            if 4 <= size <= 6:
                hom_4_6[chrom].append(item)
            elif 7 <= size <= 11:
                hom_7_11[chrom].append(item)
            if size > 11:
                hom_gt11[chrom].append(item)
            if size > 20:
                hom_gt20[chrom].append(item)
        for start, end in find_imperfect_homopolymers(seq):
            size = end - start
            if size > 10:
                imperfect_gt10[chrom].append((start, end))
            if size > 20:
                imperfect_gt20[chrom].append((start, end))
        di[chrom] = find_unit_trs(seq, 2)
        tri[chrom] = find_unit_trs(seq, 3)
        tetra[chrom] = find_unit_trs(seq, 4)

        for mapping in (
            hom_4_6,
            hom_7_11,
            hom_gt11,
            hom_gt20,
            imperfect_gt10,
            imperfect_gt20,
            di,
            tri,
            tetra,
        ):
            mapping[chrom] = extend(mapping[chrom], length, args.extend)

    write_bed(outdir / "homopolymer_4to6.bed", hom_4_6)
    write_bed(outdir / "homopolymer_7to11.bed", hom_7_11)
    write_bed(outdir / "homopolymer_gt11.bed", hom_gt11)
    write_bed(outdir / "homopolymer_gt20.bed", hom_gt20)
    write_bed(outdir / "imperfecthomopolymer_gt10.bed", imperfect_gt10)
    write_bed(outdir / "imperfecthomopolymer_gt20.bed", imperfect_gt20)
    write_bed(outdir / "dinucleotide_tr.bed", di)
    write_bed(outdir / "trinucleotide_tr.bed", tri)
    write_bed(outdir / "tetranucleotide_tr.bed", tetra)

    all_tr = {
        chrom: merge_intervals(di.get(chrom, []) + tri.get(chrom, []) + tetra.get(chrom, []))
        for chrom in sequences
    }
    write_bed(outdir / "AllTandemRepeats.bed", all_tr)

    hom_union = {
        chrom: merge_intervals(hom_gt11.get(chrom, []) + imperfect_gt10.get(chrom, []))
        for chrom in sequences
    }
    write_bed(outdir / "AllHomopolymers_gt6orImperfect_gt10.bed", hom_union)

    tr_and_hom = {
        chrom: merge_intervals(all_tr.get(chrom, []) + hom_union.get(chrom, []))
        for chrom in sequences
    }
    write_bed(outdir / "AllTandemRepeatsandHomopolymers.bed", tr_and_hom)

    # Length bins for tandem repeats.
    bins = {
        "AllTandemRepeats_lt51": lambda n: n < 51,
        "AllTandemRepeats_51to200": lambda n: 51 <= n <= 200,
        "AllTandemRepeats_201to10000": lambda n: 201 <= n <= 10000,
        "AllTandemRepeats_gt100": lambda n: n > 100,
        "AllTandemRepeats_gt10000": lambda n: n > 10000,
    }
    for name, pred in bins.items():
        data = {
            chrom: [(s, e) for s, e in all_tr.get(chrom, []) if pred(e - s)]
            for chrom in sequences
        }
        write_bed(outdir / f"{name}.bed", data)


if __name__ == "__main__":
    main()
