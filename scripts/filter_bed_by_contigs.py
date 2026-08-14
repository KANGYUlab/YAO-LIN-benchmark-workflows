#!/usr/bin/env python3
"""Keep BED intervals whose chromosome is in a comma-separated contig list."""

from __future__ import annotations

import argparse

from yao_lin_common import open_text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    allowed = {name for name in args.contigs.split(",") if name}
    with open_text(args.bed) as source, open(args.output, "w") as output:
        for line in source:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            chrom = line.split("\t", 1)[0]
            if chrom in allowed:
                output.write(line if line.endswith("\n") else line + "\n")


if __name__ == "__main__":
    main()
