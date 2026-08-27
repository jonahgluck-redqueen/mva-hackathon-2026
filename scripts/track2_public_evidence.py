#!/usr/bin/env python3
"""Collect public Track 2 drug-repurposing evidence for the BUBR1/NAD screen.

This script intentionally uses only public identifiers. It does not read the
gated VCF, the phenotype DOCX, or any derived individual-level candidate table.
"""

from __future__ import annotations

import argparse
import json
import sys
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any


CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
REACTOME_BASE = "https://reactome.org/ContentService"


@dataclass(frozen=True)
class Candidate:
    name: str
    chembl_id: str | None
    role: str
    mechanism_test: str
    expected_track2_direction: str
    decision: str


@dataclass(frozen=True)
class Target:
    symbol: str
    chembl_id: str
    expected_track2_direction: str


CANDIDATES: tuple[Candidate, ...] = (
    Candidate(
        name="nicotinic acid / niacin",
        chembl_id="CHEMBL573",
        role="approved NAD+ precursor lead",
        mechanism_test="Preiss-Handler NAD+ biosynthesis feeding NAD-dependent SIRT2",
        expected_track2_direction="raise NAD+, support SIRT2, stabilize residual BUBR1",
        decision="lead",
    ),
    Candidate(
        name="nicotinamide / niacinamide",
        chembl_id="CHEMBL1140",
        role="approved vitamin B3 comparator",
        mechanism_test="NAMPT salvage can raise NAD+, but nicotinamide can inhibit sirtuins",
        expected_track2_direction="ambiguous for the SIRT2→BUBR1 hypothesis",
        decision="comparator",
    ),
    Candidate(
        name="nicotinamide riboside",
        chembl_id="CHEMBL438497",
        role="NAD+ precursor comparator",
        mechanism_test="NRK/NMNAT NAD+ biosynthesis",
        expected_track2_direction="positive NAD comparator, not an approved-drug lead",
        decision="positive control",
    ),
    Candidate(
        name="acipimox",
        chembl_id="CHEMBL345714",
        role="niacin-receptor agonist comparator",
        mechanism_test="GPR109A/HCA2 lipid pharmacology; not direct BUBR1 pharmacology",
        expected_track2_direction="weak indirect comparator",
        decision="deprioritize",
    ),
)


CHECKPOINT_TARGETS: tuple[Target, ...] = (
    Target("BUB1B", "CHEMBL4295998", "rescue, not inhibit"),
    Target("BUB1", "CHEMBL1772932", "preserve checkpoint signaling"),
    Target("BUB3", "CHEMBL5724769", "preserve mitotic checkpoint complex"),
    Target("CDC20", "CHEMBL4523283", "controlled APC/C restraint"),
    Target("SIRT2", "CHEMBL4462", "activate or supply NAD+, not inhibit"),
    Target("KAT2B/PCAF", "CHEMBL5500", "preserve BUBR1 acetylation support"),
    Target("TTK/MPS1", "CHEMBL3983", "do not inhibit"),
    Target("PLK1", "CHEMBL3024", "do not inhibit"),
    Target("AURKB", "CHEMBL2185", "do not inhibit"),
    Target("CDK1", "CHEMBL308", "do not inhibit"),
    Target("CENPE", "CHEMBL5870", "preserve kinetochore function"),
)


REACTOME_EVENTS: dict[str, str] = {
    "R-HSA-196807": "Nicotinate metabolism",
    "R-HSA-141437": "Formation of the MCC complex",
    "R-HSA-141423": "Binding of the MCC complex to the APC/C complex",
    "R-HSA-141430": "Inactivation of APC/C via direct inhibition of the APC/C complex",
}


def get_json(base: str, path: str, params: dict[str, Any] | None = None) -> Any:
    query = urllib.parse.urlencode(params or {}, doseq=True)
    url = f"{base.rstrip('/')}/{path.lstrip('/')}"
    if query:
        url = f"{url}?{query}"
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "mva-hackathon-2026-track2/0.1",
        },
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        return json.loads(response.read().decode("utf-8"))


def fetch_json(
    errors: dict[str, str],
    label: str,
    base: str,
    path: str,
    params: dict[str, Any] | None = None,
) -> Any:
    try:
        return get_json(base, path, params)
    except (TimeoutError, urllib.error.URLError, json.JSONDecodeError) as exc:
        errors[label] = f"{type(exc).__name__}: {exc}"
        return {}


def first_approved_year(molecule: dict[str, Any] | None) -> str:
    if not molecule:
        return "not fetched"
    value = molecule.get("first_approval")
    return str(value) if value else "not recorded"


def is_dosed_ingredient(molecule: dict[str, Any] | None) -> str:
    if not molecule:
        return "not fetched"
    return "yes" if molecule.get("dosed_ingredient") else "no"


def collect(no_network: bool) -> dict[str, Any]:
    errors: dict[str, str] = {}
    evidence: dict[str, Any] = {
        "source_note": "Public ChEMBL and Reactome identifiers only; no gated patient variants.",
        "candidates": [asdict(candidate) for candidate in CANDIDATES],
        "checkpoint_targets": [asdict(target) for target in CHECKPOINT_TARGETS],
        "reactome_events": REACTOME_EVENTS,
        "errors": errors,
    }
    if no_network:
        evidence["chembl_molecules"] = {}
        evidence["chembl_target_mechanisms"] = {}
        evidence["reactome"] = {}
        return evidence

    evidence["chembl_molecules"] = {
        candidate.chembl_id: fetch_json(
            errors,
            f"chembl_molecule_{candidate.chembl_id}",
            CHEMBL_BASE,
            f"molecule/{candidate.chembl_id}.json",
        )
        for candidate in CANDIDATES
        if candidate.chembl_id
    }
    evidence["chembl_target_mechanisms"] = {
        target.symbol: fetch_json(
            errors,
            f"chembl_mechanism_{target.chembl_id}",
            CHEMBL_BASE,
            "mechanism.json",
            {"target_chembl_id": target.chembl_id, "limit": 10},
        ).get("mechanisms", [])
        for target in CHECKPOINT_TARGETS
    }
    evidence["reactome"] = {
        event_id: fetch_json(
            errors,
            f"reactome_{event_id}",
            REACTOME_BASE,
            f"data/query/{event_id}",
        )
        for event_id in REACTOME_EVENTS
    }
    return evidence


def print_markdown(evidence: dict[str, Any]) -> None:
    molecules: dict[str, dict[str, Any]] = evidence.get("chembl_molecules", {})
    mechanisms: dict[str, list[dict[str, Any]]] = evidence.get("chembl_target_mechanisms", {})

    print("| Candidate | ChEMBL | Dosed ingredient | First approval | Decision |")
    print("|---|---|---|---|---|")
    for candidate in CANDIDATES:
        molecule = molecules.get(candidate.chembl_id or "")
        print(
            "| "
            f"{candidate.name} | "
            f"{candidate.chembl_id or ''} | "
            f"{is_dosed_ingredient(molecule)} | "
            f"{first_approved_year(molecule)} | "
            f"{candidate.decision} |"
        )

    if mechanisms:
        print()
        print("| Checkpoint target | ChEMBL mechanisms | Expected Track 2 direction |")
        print("|---|---:|---|")
        for target in CHECKPOINT_TARGETS:
            print(
                "| "
                f"{target.symbol} | "
                f"{len(mechanisms.get(target.symbol, []))} | "
                f"{target.expected_track2_direction} |"
            )


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--no-network",
        action="store_true",
        help="print built-in public candidate metadata without live API calls",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="optional path for the collected public evidence JSON",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    evidence = collect(no_network=args.no_network)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(evidence, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print_markdown(evidence)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
