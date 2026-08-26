#!/usr/bin/env python3
"""Write a compact TSV table for VCF records, optionally restricted by BED."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import extract_known_loci


def parse_info(raw: str) -> dict[str, str | bool]:
    out: dict[str, str | bool] = {}
    if raw == ".":
        return out
    for item in raw.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            out[key] = value
        elif item:
            out[item] = True
    return out


def parse_sample(format_field: str, sample_field: str) -> dict[str, str]:
    keys = format_field.split(":")
    values = sample_field.split(":")
    return dict(zip(keys, values))


def overlapping_labels(
    intervals: dict[str, list[tuple[int, int, str]]] | None,
    chrom: str,
    pos: int,
) -> list[str]:
    if intervals is None:
        return []
    return [
        name
        for start0, end1, name in intervals.get(extract_known_loci.chrom_key(chrom), ())
        if start0 < pos <= end1
    ]


def write_table(
    vcf: Path,
    out: Path,
    bed: Path | None = None,
    feature_bed: Path | None = None,
) -> int:
    intervals = extract_known_loci.load_bed(bed) if bed else None
    feature_intervals = extract_known_loci.load_bed(feature_bed) if feature_bed else None
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = 0

    with extract_known_loci.open_text(vcf) as src, out.open("w", newline="") as dst:
        writer = csv.DictWriter(
            dst,
            fieldnames=[
                "locus",
                "features",
                "chrom",
                "pos",
                "id",
                "ref",
                "alt",
                "qual",
                "filter",
                "gt",
                "ad",
                "dp",
                "gq",
                "ac",
                "af",
            ],
            delimiter="\t",
        )
        writer.writeheader()

        for line in src:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue

            chrom = fields[0]
            pos = int(fields[1])
            labels = overlapping_labels(intervals, chrom, pos)
            if intervals is not None and not labels:
                continue
            features = overlapping_labels(feature_intervals, chrom, pos)

            info = parse_info(fields[7])
            sample = parse_sample(fields[8], fields[9])
            writer.writerow(
                {
                    "locus": ",".join(labels),
                    "features": ",".join(features),
                    "chrom": chrom,
                    "pos": pos,
                    "id": "" if fields[2] == "." else fields[2],
                    "ref": fields[3],
                    "alt": fields[4],
                    "qual": fields[5],
                    "filter": fields[6],
                    "gt": sample.get("GT", ""),
                    "ad": sample.get("AD", ""),
                    "dp": sample.get("DP", info.get("DP", "")),
                    "gq": sample.get("GQ", ""),
                    "ac": info.get("AC", ""),
                    "af": info.get("AF", ""),
                }
            )
            rows += 1

    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bed", type=Path)
    parser.add_argument("--feature-bed", type=Path)
    args = parser.parse_args()

    rows = write_table(args.vcf, args.out, args.bed, args.feature_bed)
    print(f"wrote {rows} rows to {args.out}")


if __name__ == "__main__":
    main()
