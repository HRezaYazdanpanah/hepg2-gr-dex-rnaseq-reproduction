#!/usr/bin/env bash
# Download each GSE236739 FASTQ from ENA, verify md5, subsample to a fixed fraction, delete the full file.
# Peak extra disk: one full file (~2.2 GB). Final: ~10 GB for 24 samples.
# Usage (from ~/bioinfo/rnaseq-course/sprint-gr):
#   conda activate nf-sprint
#   systemd-inhibit --what=sleep bash scripts/01_download_subsample.sh 2>&1 | tee -a notes/download_log.txt
set -euo pipefail

FRACTION=0.25   # ~7.4-13 M reads per sample (raw 30-52 M). Pre-specified in PLAN.md.
SEED=100
RUNS=metadata/runs.tsv
TMP=data/tmp_full
OUT=data/fastq_sub
mkdir -p "$TMP" "$OUT"

tail -n +2 "$RUNS" | while IFS=$'\t' read -r run sample genotype treatment rep url md5; do
  final="$OUT/${sample}.fastq.gz"
  if [[ -s "$final" ]]; then echo "[skip] $sample already done"; continue; fi
  full="$TMP/${run}.fastq.gz"
  echo "[$(date '+%F %T')] $sample ($run) downloading"
  wget -c -q --tries=10 --waitretry=30 -O "$full" "$url"
  got=$(md5sum "$full" | cut -d' ' -f1)
  if [[ "$got" != "$md5" ]]; then echo "[FAIL] md5 mismatch for $run"; rm -f "$full"; exit 1; fi
  echo "[$(date '+%F %T')] $sample md5 OK, subsampling"
  seqtk sample -s"$SEED" "$full" "$FRACTION" | gzip -1 > "$final.part"
  mv "$final.part" "$final"
  rm -f "$full"
  n=$(( $(zcat "$final" | wc -l) / 4 ))
  echo -e "$run\t$sample\t$n" >> "$OUT/read_counts.tsv"
  echo "[$(date '+%F %T')] $sample done: $n reads"
done
echo "ALL DONE"; df -h . | tail -1
