#!/usr/bin/env python3
"""Validate a Track 1 submission CSV against the public Space schema."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mva_challenge.submission import validate_csv


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()

    result = validate_csv(args.csv)
    for warning in result.warnings:
        print(f"warning: {warning}", file=sys.stderr)
    for error in result.errors:
        print(f"error: {error}", file=sys.stderr)

    if result.errors:
        raise SystemExit(1)

    print(f"ok: {result.rows} candidate row(s) for {', '.join(sorted(result.proband_ids))}")


if __name__ == "__main__":
    main()

