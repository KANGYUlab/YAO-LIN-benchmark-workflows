#!/usr/bin/env python3
"""Shared dependency-free helpers for the YAO-LIN public workflows."""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Iterable, Iterator, TextIO


def open_text(path: str | Path, mode: str = "rt") -> TextIO:
    path = str(path)
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def parse_info(text: str) -> dict[str, str | bool]:
    result: dict[str, str | bool] = {}
    if text in {"", "."}:
        return result
    for token in text.split(";"):
        if "=" in token:
            key, value = token.split("=", 1)
            result[key] = value
        elif token:
            result[token] = True
    return result


def format_info(values: dict[str, str | bool]) -> str:
    fields = []
    for key, value in values.items():
        fields.append(key if value is True else f"{key}={value}")
    return ";".join(fields) if fields else "."


def allele_change(chrom: str, pos: int, ref: str, alt: str) -> tuple[str, int, str, str]:
    """Return a representation-independent explicit sequence change.

    Common suffixes and prefixes are removed. POS is one-based and is advanced
    when a common prefix is trimmed. Empty deleted/inserted strings are valid.
    """
    if alt.startswith("<") or "[" in alt or "]" in alt or alt == "*":
        raise ValueError(f"non-sequence ALT is not supported: {alt}")
    deleted, inserted = ref.upper(), alt.upper()
    while deleted and inserted and deleted[-1] == inserted[-1]:
        deleted, inserted = deleted[:-1], inserted[:-1]
    shift = 0
    while deleted and inserted and deleted[0] == inserted[0]:
        deleted, inserted = deleted[1:], inserted[1:]
        shift += 1
    return chrom, pos + shift, deleted, inserted


def read_bed(path: str | Path) -> dict[str, list[tuple[int, int]]]:
    intervals: dict[str, list[tuple[int, int]]] = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip().split("\t")
            intervals.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    for chrom in intervals:
        intervals[chrom] = merge_intervals(intervals[chrom])
    return intervals


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def contains(intervals: dict[str, list[tuple[int, int]]], chrom: str, pos0: int) -> bool:
    for start, end in intervals.get(chrom, []):
        if start <= pos0 < end:
            return True
        if start > pos0:
            break
    return False


def intersect_intervals(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> list[tuple[int, int]]:
    result = []
    i = j = 0
    while i < len(a) and j < len(b):
        start, end = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if start < end:
            result.append((start, end))
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return result


def subtract_intervals(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> list[tuple[int, int]]:
    result = []
    j = 0
    for start, end in a:
        cursor = start
        while j < len(b) and b[j][1] <= start:
            j += 1
        k = j
        while k < len(b) and b[k][0] < end:
            if b[k][0] > cursor:
                result.append((cursor, min(b[k][0], end)))
            cursor = max(cursor, b[k][1])
            if cursor >= end:
                break
            k += 1
        if cursor < end:
            result.append((cursor, end))
    return result


def iter_vcf(path: str | Path) -> Iterator[tuple[list[str], list[str]]]:
    """Yield (header_lines, record_fields); header_lines is populated once."""
    header: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                header.append(line.rstrip("\n"))
            else:
                yield header, line.rstrip("\n").split("\t")
                header = []


def genotype_index(fields: list[str]) -> tuple[int, list[str]]:
    formats = fields[8].split(":")
    if "GT" not in formats:
        raise ValueError("VCF record has no FORMAT/GT")
    return formats.index("GT"), formats


def replace_gt(sample: str, gt_index: int, genotype: str) -> str:
    values = sample.split(":")
    values += ["."] * (gt_index + 1 - len(values))
    values[gt_index] = genotype
    return ":".join(values)

