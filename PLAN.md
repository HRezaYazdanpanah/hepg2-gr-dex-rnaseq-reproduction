# Analysis plan (plan-v1)

Written before any differential-expression result. Changes after the
`plan-v1` tag go to `DECISIONS_LOG.md` as dated amendments that state whether
results had been seen.

## 1. Aim

Reproduce the RNA-seq part of Iyer-Bierhoff et al. (2024), *iScience*
27(2):108943 (doi:10.1016/j.isci.2024.108943, PMID 38333702), with an
independent workflow: nf-core/rnaseq (Salmon only), tximport and DESeq2.
This is a minimal reproduction exercise, not a review of the original study.
Differences are reported neutrally with possible technical reasons.

**Question.** In HepG2 GR-/- cells re-expressing wild-type (WT),
acetylation-deficient (K154R) or acetylation-mimetic (K154Q) glucocorticoid
receptor, is the response to 1 uM dexamethasone (6 h) similar across the
three genotypes?

**Paper results to compare with** (Results, Fig. 4C-E, Fig. S4F-G, Tables S1-S2):

| ID | Claim |
|---|---|
| C1 | Each genotype shows Dex-dependent DEGs (FDR < 0.05), mostly up-regulated |
| C2 | 100 DEGs shared by all three genotypes, about 58% / 55% / 72% of WT / K154R / K154Q DEGs (exact counts from Table S1) |
| C3 | PCA separates vehicle from Dex, not genotypes |
| C4 | LRT for genotype x treatment finds no robust differences |
| C5 | TSC22D3 (GILZ) and FKBP5 induced in all three genotypes at 6 h |

## 2. Data

| Item | Value |
|---|---|
| GEO / BioProject | GSE236739 / PRJNA992115 |
| Samples | 24 = 3 genotypes x 2 treatments (veh, dex) x 4 replicates |
| Replicates | "two independent experiments with two independent transductions each" (GEO) |
| Sequencing | NovaSeq 6000, single-end 101 bp, NEBNext Ultra II Directional, poly(A) |
| Raw depth | 29.7-51.9 M reads per sample, 39.7 GB fastq.gz (ENA, 2026-12-04) |
| Authors' counts | `GSE236739_raw_counts.csv.gz` (STAR + featureCounts, Ensembl 100) |

## 3. Processing (technical decisions, made blind to DE results)

| Step | Rule |
|---|---|
| Subsampling | every sample to fraction 0.25 (`seqtk sample -s100`), 7.6-12.9 M reads; full files md5-checked against ENA, then deleted (laptop disk) |
| Pipeline | nf-core/rnaseq 3.28.0, `-profile docker`, `--skip_alignment --pseudo_aligner salmon`, default trimming, strandedness `auto` |
| Reference | GENCODE 50: GRCh38 primary assembly, `gencode.v50.annotation.gtf`, `gencode.v50.transcripts.fa` |
| Salmon index | transcriptome only (no genome decoys), built with the pipeline's own container (salmon 2.11.0) |
| Resources | `conf/local.config`: 8 CPUs, 12 GB |

## 4. Primary analysis (DESeq2 on tximport gene-level counts)

- **Filter.** Keep genes with >= 10 counts in >= 4 samples.
- **Design A (per-genotype Dex effect, as in the paper).** `~ replicate + group`,
  group = genotype_treatment (6 levels), replicate = 4-level block.
  Contrasts: dex vs veh within WT, K154R, K154Q.
- **DEG call (as in the paper).** padj < 0.05 and baseMean > 5. No LFC
  threshold. LFC shrinkage (apeglm or ashr) for plots only.
- **Design B (interaction, as in the paper).** LRT, full
  `~ replicate + genotype + treatment + genotype:treatment`, reduced
  `~ replicate + genotype + treatment`, padj < 0.05.
- **Batch term.** `replicate` (4 levels). Each replicate is one experiment x
  transduction and contains all 6 conditions. Chosen from an unsupervised PCA
  before any DE test (`scripts/03_batch_pca.R`; DECISIONS_LOG 2026-12-07).
  The paper's batch (date of RNA isolation) is not in GEO; this is the closest
  available proxy.

## 5. Cross-check

Run the same DESeq2 code on the authors' count matrix, so the comparison
table separates differences due to processing from differences due to
statistics.

## 6. Figures

PCA (VST; replicate effect removed for display only), MA or volcano per genotype,
TSC22D3 and FKBP5 normalised counts, overlap of DEGs across genotypes.
No gene-set testing unless time remains.

## 7. Report

README with the comparison table (C1-C5: paper / authors' counts with our
DESeq2 / our Salmon), limitations and AI-assistance disclosure.

## Decisions closed before plan-v1

A. Depth: all 24 samples at fraction 0.25 (2026-12-04).
B. Batch: replicate, 4 levels (2026-12-07).
