#!/usr/bin/env python3
"""Print a compact JSON summary for a VCF or VCF.GZ."""

from __future__ import annotations

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("rt")


def genotype_kind(sample_field: str) -> str:
    gt = sample_field.split(":", 1)[0].replace("|", "/")
    if gt in {"0/0", "."}:
        return "hom_ref_or_missing"
    if gt in {"0/1", "1/0", "0/.", "./0"}:
        return "het"
    if gt == "1/1":
        return "hom_alt"
    if "/" in gt:
        alleles = set(gt.split("/"))
        if "." in alleles:
            return "partial_missing"
        if "0" not in alleles:
            return "non_ref"
    return "other"


def summarize(path: Path) -> dict:
    chroms: Counter[str] = Counter()
    filters: Counter[str] = Counter()
    genotype_kinds: Counter[str] = Counter()
    samples: list[str] = []
    records = 0

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                columns = line.rstrip("\n").split("\t")
                samples = columns[9:]
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            records += 1
            chroms[fields[0]] += 1
            filters[fields[6] or "."] += 1
            if len(fields) > 9:
                genotype_kinds[genotype_kind(fields[9])] += 1

    return {
        "path": str(path),
        "records": records,
        "samples": samples,
        "chroms": dict(chroms),
        "filters": dict(filters),
        "first_sample_genotypes": dict(genotype_kinds),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("vcf", type=Path)
    parser.add_argument("--pretty", action="store_true")
    args = parser.parse_args()

    indent = 2 if args.pretty else None
    print(json.dumps(summarize(args.vcf), indent=indent, sort_keys=True))


if __name__ == "__main__":
    main()

