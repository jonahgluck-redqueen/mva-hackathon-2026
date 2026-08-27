#!/usr/bin/env python3
"""Run a standard-library smoke test for the starter scripts."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, cwd=ROOT, check=True)


def main() -> None:
    run([sys.executable, "-B", "scripts/validate_track1_csv.py", "tests/fixtures/track1_valid.csv"])
    run([sys.executable, "-B", "scripts/summarize_vcf.py", "tests/fixtures/tiny.vcf"])
    run([sys.executable, "-B", "scripts/track2_public_evidence.py", "--no-network"])

    extract = load_module("extract_known_loci", ROOT / "scripts" / "extract_known_loci.py")
    sys.path.insert(0, str(ROOT / "scripts"))
    loci_table = load_module("vcf_loci_table", ROOT / "scripts" / "vcf_loci_table.py")
    builder = load_module("build_track1_candidate", ROOT / "scripts" / "build_track1_candidate.py")
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        out = tmp_dir / "known.vcf"
        kept = extract.extract(
            ROOT / "tests" / "fixtures" / "tiny.vcf",
            ROOT / "references" / "known_mva_genes.grch38.bed",
            out,
        )
        assert kept == 3, kept
        text = out.read_text()
        assert "chr5\t900000" in text
        assert "5\t900001" in text
        assert "chr15\t40170000" in text
        assert "chr11\t1000" not in text

        table = tmp_dir / "known.tsv"
        rows = loci_table.write_table(
            ROOT / "tests" / "fixtures" / "tiny.vcf",
            table,
            ROOT / "references" / "known_mva_genes.grch38.bed",
            ROOT / "references" / "known_mva_canonical_exons.grch38.bed",
        )
        assert rows == 3, rows
        assert "TRIP13" in table.read_text()

        loci = tmp_dir / "loci.tsv"
        loci.write_text(
            "locus\tfeatures\tchrom\tpos\tid\tref\talt\tqual\tfilter\tgt\tad\tdp\tgq\tac\taf\n"
            "BUB1B\tBUB1B_exon_17\t15\t101\t\tT\tG\t1\tPASS\t0/1\t21,25\t46\t99\t1\t0.5\n"
            "BUB1B\tBUB1B_exon_23\t15\t202\t\tT\tG\t1\tPASS\t0/1\t15,13\t28\t99\t1\t0.5\n"
        )
        submission = tmp_dir / "submission.csv"
        builder.build_submission(loci, submission)
        submission_text = submission.read_text()
        assert "chr15,101,T,G,chr15,202,T,G" in submission_text

    print("ok: smoke tests passed")


if __name__ == "__main__":
    main()
