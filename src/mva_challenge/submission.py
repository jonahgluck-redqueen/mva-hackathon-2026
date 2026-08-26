"""Track 1 submission CSV helpers."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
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

VALID_FINDING_TYPES = {"primary", "secondary"}


@dataclass(frozen=True)
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str


@dataclass
class ValidationResult:
    rows: int = 0
    proband_ids: set[str] = field(default_factory=set)
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def _parse_pos(raw: str, row_number: int, column: str, result: ValidationResult) -> int | None:
    value = raw.strip()
    if not value:
        result.errors.append(f"row {row_number}: `{column}` is required")
        return None
    try:
        pos = int(value)
    except ValueError:
        result.errors.append(f"row {row_number}: `{column}` must be an integer")
        return None
    if pos <= 0:
        result.errors.append(f"row {row_number}: `{column}` must be positive")
        return None
    return pos


def _parse_epcr(raw: str, row_number: int, result: ValidationResult) -> float | None:
    try:
        epcr = float(raw)
    except ValueError:
        result.errors.append(f"row {row_number}: `epcr` must be a float in (0, 1]")
        return None
    if not 0 < epcr <= 1:
        result.errors.append(f"row {row_number}: `epcr` must be in (0, 1]")
        return None
    return epcr


def _parse_variant(row: dict[str, str], row_number: int, suffix: str, result: ValidationResult) -> Variant | None:
    chrom = row[f"chrom_{suffix}"].strip()
    ref = row[f"ref_{suffix}"].strip().upper()
    alt = row[f"alt_{suffix}"].strip().upper()
    pos = _parse_pos(row[f"pos_{suffix}"], row_number, f"pos_{suffix}", result)

    if not chrom:
        result.errors.append(f"row {row_number}: `chrom_{suffix}` is required")
    elif not chrom.startswith("chr"):
        result.warnings.append(
            f"row {row_number}: `chrom_{suffix}` is `{chrom}`; official examples use `chr` prefixes"
        )
    if not ref:
        result.errors.append(f"row {row_number}: `ref_{suffix}` is required")
    if not alt:
        result.errors.append(f"row {row_number}: `alt_{suffix}` is required")

    if not chrom or pos is None or not ref or not alt:
        return None
    return Variant(chrom=chrom, pos=pos, ref=ref, alt=alt)


def validate_csv(path: Path) -> ValidationResult:
    result = ValidationResult()
    epcrs: list[float] = []
    variant_pairs: set[frozenset[Variant]] = set()

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        missing = [column for column in TRACK1_COLUMNS if column not in fieldnames]
        if missing:
            result.errors.append(f"missing column(s): {', '.join(missing)}")
            return result

        extras = [column for column in fieldnames if column not in TRACK1_COLUMNS]
        if extras:
            result.warnings.append(f"extra column(s) ignored by the Space: {', '.join(extras)}")

        for row_number, row in enumerate(reader, start=2):
            result.rows += 1
            proband_id = row["proband_id"].strip()
            if not proband_id:
                result.errors.append(f"row {row_number}: `proband_id` is required")
            elif proband_id != "PROBAND01":
                result.errors.append(f"row {row_number}: only `PROBAND01` is accepted")
            result.proband_ids.add(proband_id)

            v1 = _parse_variant(row, row_number, "1", result)
            secondary_values = [row[column].strip() for column in ("chrom_2", "pos_2", "ref_2", "alt_2")]
            if any(secondary_values) and not all(secondary_values):
                result.errors.append(
                    f"row {row_number}: compound-het variants require chrom_2,pos_2,ref_2,alt_2 together"
                )
            v2 = _parse_variant(row, row_number, "2", result) if all(secondary_values) else None

            epcr = _parse_epcr(row["epcr"].strip(), row_number, result)
            if epcr is not None:
                epcrs.append(epcr)

            finding_type = row["finding_type"].strip().lower() or "primary"
            if finding_type not in VALID_FINDING_TYPES:
                result.errors.append(
                    f"row {row_number}: `finding_type` must be one of {sorted(VALID_FINDING_TYPES)}"
                )

            variants = frozenset(v for v in (v1, v2) if v is not None)
            if variants:
                if variants in variant_pairs:
                    result.warnings.append(f"row {row_number}: duplicate variant or variant pair")
                variant_pairs.add(variants)

    if result.rows == 0:
        result.errors.append("no candidate rows found")
    if result.rows > 10:
        result.errors.append(f"PROBAND01 has {result.rows} rows; max is 10")
    if any(curr > prev for prev, curr in zip(epcrs, epcrs[1:])):
        result.warnings.append("rows are not sorted by descending epcr; the Space sorts before scoring")

    return result

