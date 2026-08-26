#!/usr/bin/env python3
"""Build a Track 1 CSV from the local known-MVA-gene triage table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


TRACK1_COLUMNS = [
    "proband_id",
    "chrom_1",
    "pos_1",
    "ref_1",
    "alt_1",
    "chrom_2",
    "pos_2",
    "ref_2",
    "alt_2",
    "epcr",
    "finding_type",
    "notes",
]


def with_chr(chrom: str) -> str:
    if chrom.startswith("chr"):
        return chrom
    return f"chr{chrom}"


def select_primary_pair(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    candidates = [
        row
        for row in rows
        if row["locus"] == "BUB1B"
        and row["features"].startswith("BUB1B_exon_")
        and row["filter"] == "PASS"
        and row["gt"] == "0/1"
        and row["id"] == ""
    ]
    candidates.sort(key=lambda row: int(row["pos"]))
    if len(candidates) != 2:
        raise ValueError(f"expected 2 novel heterozygous PASS exonic BUB1B calls; saw {len(candidates)}")
    return candidates


def build_submission(loci_tsv: Path, out_csv: Path) -> None:
    with loci_tsv.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    left, right = select_primary_pair(rows)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TRACK1_COLUMNS)
        writer.writeheader()
        writer.writerow(
            {
                "proband_id": "PROBAND01",
                "chrom_1": with_chr(left["chrom"]),
                "pos_1": left["pos"],
                "ref_1": left["ref"],
                "alt_1": left["alt"],
                "chrom_2": with_chr(right["chrom"]),
                "pos_2": right["pos"],
                "ref_2": right["ref"],
                "alt_2": right["alt"],
                "epcr": "0.99",
                "finding_type": "primary",
                "notes": "BUB1B compound-heterozygous candidate from novel PASS canonical-exonic calls",
            }
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--loci-tsv", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    build_submission(args.loci_tsv, args.out)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()

