# MVA Hackathon 2026 Starter

Local starter for the SageBio "Rare Disease, Real Kid: The MVA Hackathon
2026" Hugging Face challenge.

The challenge has two independent tracks:

- **Track 1:** submit up to 10 ranked GRCh38 variant or compound-het variant-pair
  predictions for `PROBAND01`.
- **Track 2:** submit one drug-repurposing report once you have a plausible
  variant mechanism.

## Data

The gated dataset currently exposes these challenge files:

- `Challenge_Clinical_Phenotype_1.docx`
- `WGS_EX2312012_HGWCNDSX7.vcf.gz`
- `WGS_EX2312012_HGWCNDSX7.vcf.gz.tbi`
- eight paired-lane FASTQs named
  `WGS_EX2312012_HGWCNDSX7_S16_L00{1,2,3,4}_R{1,2}_001.fastq.gz`

Start with the clinical DOCX and the 315 MB VCF:

```bash
cd /Users/j/mva-hackathon-2026
hf auth login
./scripts/download_challenge_files.sh core
```

`core` avoids the roughly 85 GB of FASTQs while we are triaging the supplied
variant calls:

```text
data/raw/
  Challenge_Clinical_Phenotype_1.docx
  WGS_EX2312012_HGWCNDSX7.vcf.gz
  WGS_EX2312012_HGWCNDSX7.vcf.gz.tbi
```

Extract readable text from the clinical DOCX:

```bash
python3 scripts/docx_text.py \
  data/raw/Challenge_Clinical_Phenotype_1.docx \
  > data/interim/clinical_phenotype.txt
```

The FASTQs are available if we need an alignment/variant-calling second pass:

```bash
./scripts/download_challenge_files.sh fastq
```

## First-pass VCF checks

Summarize the VCF without loading it into memory:

```bash
python3 scripts/summarize_vcf.py \
  data/raw/WGS_EX2312012_HGWCNDSX7.vcf.gz \
  --pretty
```

Extract records that fall in the known GRCh38 MVA genes:

```bash
python3 scripts/extract_known_loci.py \
  --vcf data/raw/WGS_EX2312012_HGWCNDSX7.vcf.gz \
  --bed references/known_mva_genes.grch38.bed \
  --out data/interim/known_mva_loci.vcf

python3 scripts/vcf_loci_table.py \
  --vcf data/raw/WGS_EX2312012_HGWCNDSX7.vcf.gz \
  --bed references/known_mva_genes.grch38.bed \
  --feature-bed references/known_mva_canonical_exons.grch38.bed \
  --out data/interim/known_mva_loci.tsv

python3 scripts/build_track1_candidate.py \
  --loci-tsv data/interim/known_mva_loci.tsv \
  --out submissions/track1_bub1b_compound_het.csv
```

The first-pass known-gene manifest covers `BUB1B`, `CEP57`, and `TRIP13`. It is
intended as a quick sanity check, not as a complete rare-disease prioritizer.

## Track 1 CSV

The official columns are:

```text
proband_id,chrom_1,pos_1,ref_1,alt_1,chrom_2,pos_2,ref_2,alt_2,epcr,finding_type,notes
```

Validate a candidate CSV before uploading it to the Space:

```bash
python3 scripts/validate_track1_csv.py submissions/track1.csv
```

## Track 2 public evidence

After nominating a causal gene, collect a small public-only evidence snapshot
for Track 2 drug-repurposing triage:

```bash
python3 scripts/track2_public_evidence.py \
  --out data/interim/track2_public_evidence.json
```

The script queries ChEMBL and Reactome by public gene, drug, and pathway
identifiers only. It is safe to keep in the public repository because it does
not include gated VCF coordinates, phenotype strings, or private candidate
calls.

Important scoring details from the Space source:

- coordinates must be GRCh38 and chromosome values should look like `chr15`;
- at most 10 candidate rows are accepted for this single proband;
- `epcr` must be in `(0, 1]`;
- the Space sorts rows by descending `epcr` before scoring;
- Track 1 allows 6 submissions per Hugging Face user;
- the public leaderboard keeps only the best-scoring submission per display
  name/team.

## Data hygiene

Raw challenge data, derived private tables, and private report drafts are
ignored in git. Keep candidate predictions, individual-level analyses, and
draft reports local unless you explicitly choose to upload a final challenge
submission.

This starter does not push to GitHub, upload submissions to Hugging Face, or
share any artifacts with a team.

Use a personal Hugging Face login, such as `jonahrqb`, for gated read-only
downloads. Do not use Red Queen Bio, team, or organization namespaces for this
work unless that is explicitly requested for a final submission flow.
