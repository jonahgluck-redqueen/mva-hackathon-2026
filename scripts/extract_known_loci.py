#!/usr/bin/env python3
"""Stream records that overlap BED intervals from a VCF or VCF.GZ."""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("rt")


def chrom_key(chrom: str) -> str:
    if chrom.startswith("chr"):
        return chrom[3:]
    return chrom


def load_bed(path: Path) -> dict[str, list[tuple[int, int, str]]]:
    intervals: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start0, end1, name, *_rest = line.rstrip("\n").split("\t")
            intervals[chrom_key(chrom)].append((int(start0), int(end1), name))
    return intervals


def overlaps(intervals: dict[str, list[tuple[int, int, str]]], chrom: str, pos: int) -> bool:
    return any(start0 < pos <= end1 for start0, end1, _name in intervals.get(chrom_key(chrom), ()))


def extract(vcf: Path, bed: Path, out: Path) -> int:
    intervals = load_bed(bed)
    kept = 0
    out.parent.mkdir(parents=True, exist_ok=True)

    with open_text(vcf) as src, out.open("w") as dst:
        for line in src:
            if line.startswith("#"):
                dst.write(line)
                continue

            fields = line.split("\t", 3)
            if len(fields) < 3:
                continue
            chrom = fields[0]
            pos = int(fields[1])
            if overlaps(intervals, chrom, pos):
                dst.write(line)
                kept += 1

    return kept


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--bed", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    kept = extract(args.vcf, args.bed, args.out)
    print(f"wrote {kept} matching records to {args.out}")


if __name__ == "__main__":
    main()
