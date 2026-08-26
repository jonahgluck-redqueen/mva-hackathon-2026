#!/usr/bin/env bash
set -euo pipefail

repo_id="SageBio/mva-hackathon-2026-data"
data_dir="${MVA_DATA_DIR:-data/raw}"
profile="${1:-core}"

core_files=(
  "Challenge_Clinical_Phenotype_1.docx"
  "WGS_EX2312012_HGWCNDSX7.vcf.gz"
  "WGS_EX2312012_HGWCNDSX7.vcf.gz.tbi"
)

fastq_files=(
  "WGS_EX2312012_HGWCNDSX7_S16_L001_R1_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L001_R2_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L002_R1_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L002_R2_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L003_R1_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L003_R2_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L004_R1_001.fastq.gz"
  "WGS_EX2312012_HGWCNDSX7_S16_L004_R2_001.fastq.gz"
)

case "$profile" in
  core)
    files=("${core_files[@]}")
    ;;
  fastq)
    files=("${fastq_files[@]}")
    ;;
  full)
    files=("${core_files[@]}" "${fastq_files[@]}")
    ;;
  *)
    printf 'Usage: %s [core|fastq|full]\n' "$0" >&2
    exit 2
    ;;
esac

if ! command -v hf >/dev/null 2>&1; then
  printf 'error: Hugging Face CLI not found; install `hf` first.\n' >&2
  exit 127
fi

if [ -z "${HF_TOKEN:-}" ] && ! hf auth whoami >/dev/null 2>&1; then
  printf 'error: not logged into Hugging Face. Run `hf auth login` or set HF_TOKEN.\n' >&2
  exit 2
fi

mkdir -p "$data_dir"
hf download \
  --repo-type dataset \
  --local-dir "$data_dir" \
  "$repo_id" \
  "${files[@]}"

