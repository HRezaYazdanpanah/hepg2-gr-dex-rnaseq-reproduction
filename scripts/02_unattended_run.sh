#!/usr/bin/env bash
# Unattended chain (safe to re-run; finished stages are skipped via .done markers):
#  1) check subsampled FASTQs  2) nf-core test profile  3) GENCODE v50 reference + md5
#  4) Salmon transcriptome-only index (same container nf-core 3.28.0 uses)  5) full nf-core Salmon-only run
# Usage, from ~/bioinfo/rnaseq-course/sprint-gr with env nf-sprint active:
#   setsid nohup systemd-inhibit --what=sleep bash scripts/02_unattended_run.sh < /dev/null >> notes/unattended_log.txt 2>&1 &
set -euo pipefail
ROOT=$(pwd)
PIPE_VER=3.28.0
GENCODE=50
BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE}
SALMON_IMG=community.wave.seqera.io/library/salmon:2.11.0--989e01c80144b039
mkdir -p notes/.done ref results
log(){ echo "[$(date '+%F %T')] $*"; }
stage_done(){ [[ -f notes/.done/$1 ]]; }
mark(){ touch notes/.done/$1; log "STAGE $1 OK"; }

log "Nextflow: $(nextflow -version 2>&1 | grep -i version | head -1)"
log "Docker: $(docker --version)"; df -h . | tail -1

# 1) FASTQ check
if ! stage_done 1_fastq; then
  n=$(ls data/fastq_sub/*.fastq.gz | wc -l); u=$(cut -f2 data/fastq_sub/read_counts.tsv | sort -u | wc -l)
  log "fastq files: $n, unique samples in read_counts: $u"
  [[ $n -eq 24 && $u -eq 24 ]] || { log "FAIL: expected 24/24"; exit 1; }
  rmdir data/tmp_full 2>/dev/null || true
  mark 1_fastq
fi

# 2) nf-core test profile
if ! stage_done 2_test; then
  log "nf-core/rnaseq $PIPE_VER test profile"
  nextflow run nf-core/rnaseq -r $PIPE_VER -profile test,docker -c conf/local.config \
    --outdir results/nfcore_test -w work_test -resume
  rm -rf work_test
  mark 2_test
fi

# 3) Reference: GENCODE v50, primary assembly genome + CHR annotation + transcripts
if ! stage_done 3_ref; then
  cd ref
  wget -q -c "$BASE/MD5SUMS"
  for f in GRCh38.primary_assembly.genome.fa.gz gencode.v${GENCODE}.annotation.gtf.gz gencode.v${GENCODE}.transcripts.fa.gz; do
    log "download $f"; wget -q -c --tries=10 --waitretry=30 "$BASE/$f"
    grep " $f\$" MD5SUMS | md5sum -c - || { log "FAIL md5 $f"; rm -f "$f"; exit 1; }
  done
  cd "$ROOT"; mark 3_ref
fi

# 4) Salmon index, transcriptome only (no genome decoys: decoy index would not fit 13 GiB RAM)
if ! stage_done 4_index; then
  log "salmon index (container $SALMON_IMG)"
  rm -rf ref/salmon_index_v${GENCODE}
  docker run --rm -u "$(id -u):$(id -g)" -v "$ROOT/ref:/ref" -w /ref "$SALMON_IMG" \
    salmon index -t gencode.v${GENCODE}.transcripts.fa.gz -i salmon_index_v${GENCODE} --gencode -k 31 -p 8
  du -sh ref/salmon_index_v${GENCODE}
  mark 4_index
fi

# 5) Full run, Salmon only
if ! stage_done 5_full; then
  log "samplesheet"
  { echo "sample,fastq_1,fastq_2,strandedness"
    tail -n +2 metadata/runs.tsv | cut -f2 | while read -r s; do echo "$s,$ROOT/data/fastq_sub/$s.fastq.gz,,auto"; done
  } > metadata/samplesheet.csv
  wc -l metadata/samplesheet.csv
  cat > conf/params_salmon.yaml <<YAML
input: "$ROOT/metadata/samplesheet.csv"
outdir: "$ROOT/results/nfcore_salmon"
fasta: "$ROOT/ref/GRCh38.primary_assembly.genome.fa.gz"
gtf: "$ROOT/ref/gencode.v${GENCODE}.annotation.gtf.gz"
transcript_fasta: "$ROOT/ref/gencode.v${GENCODE}.transcripts.fa.gz"
salmon_index: "$ROOT/ref/salmon_index_v${GENCODE}"
gene_bed: "$ROOT/ref/gencode.v${GENCODE}.genes.bed"
gencode: true
skip_alignment: true
pseudo_aligner: salmon
YAML
  log "nf-core/rnaseq $PIPE_VER full Salmon-only run"
  nextflow run nf-core/rnaseq -r $PIPE_VER -profile docker -c conf/local.config \
    -params-file conf/params_salmon.yaml -w work -resume
  mark 5_full
fi
log "ALL STAGES DONE"; df -h . | tail -1
