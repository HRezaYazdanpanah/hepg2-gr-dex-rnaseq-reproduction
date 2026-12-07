# Decisions log

Each entry: date, decision, reason, and whether any differential-expression
result had been seen (none exists before tag `plan-v1`).

## 2026-12-04 — Dataset verification (results seen: no)

- GSE236739 is the RNA-seq of Iyer-Bierhoff et al. 2024 (GEO citation, PMID 38333702).
- Design, layout and sizes read from GEO and the ENA file report (see PLAN §2).
- Authors' processing (paper STAR Methods): cutadapt 3.7, STAR 2.7.6a,
  featureCounts 2.0.3, Ensembl 100, DESeq2 1.34 with `~ batch + group`,
  batch = date of RNA isolation, FDR < 0.05 and baseMean > 5, LRT for interaction.

## 2026-12-04 — Depth (results seen: no)

- Options: all 24 at ~10 M reads / WT + K154R at full depth / all 24 at full depth.
- Chosen: all 24, fraction 0.25, seed 100.
- Reason: full depth plus nf-core work files does not fit ~67 GB free disk.
  Keeping all 24 samples keeps every claim (C1-C5) testable. Lower depth
  reduces power, which matters most for C4 (a null LRT is less informative);
  stated as a limitation.

## 2026-12-06 — Reference and index (results seen: no)

- GENCODE 50 (latest, released 2026-06). Differs from the paper's Ensembl 100
  (= GENCODE 34); listed as a limitation.
- nf-core/rnaseq 3.28.0 builds a decoy-aware Salmon index whenever a genome
  FASTA is given; that does not fit 13 GiB RAM. A transcriptome-only index
  was built with the same container and passed via `salmon_index`.

## 2026-12-06 — Pipeline issues on the laptop (results seen: no)

- nf-core test profile failed on a Docker image pull (exit 125, connection
  reset). Retries for exit 125 added to `conf/local.config`. Test profile to
  be re-run.
- `EAUTILS_GTF2BED` was killed for memory (exit 137) three times. A gene
  BED6 made from the GTF with awk is passed via `gene_bed`; it is used only
  by alignment-based QC, which this run skips.
- Full Salmon-only run completed 2026-12-06 23:42 (24/24 samples). Outputs not yet inspected.

## 2026-12-07 — QC (results seen: no)

- MultiQC general statistics: Salmon mapping 91.4-94.5%, library type SR for
  all 24 (matches NEBNext Directional), strand bias ~0.05, duplication 43-51%,
  GC 49-50%. No sample excluded.

## 2026-12-07 — Batch term (results seen: no DE results; unsupervised PCA only)

- `scripts/03_batch_pca.R`: VST (`blind = TRUE`), design `~ 1`, top 500
  genes, PCA; R^2 of each factor per PC. Run on our Salmon counts and on the
  authors' count matrix.
- Authors' counts: replicate explains PC1 (32.6% of variance) R^2 0.81, PC2
  (24.7%) 0.91, PC4 (9.6%) 0.83. The 2-level split (replicates 1-2 vs 3-4)
  explains 0.17 / 0.75 / 0.00. Treatment is PC3 (14.4%), R^2 0.86.
- Our Salmon counts: replicate explains PC1 (13.3%) R^2 0.72; treatment
  appears on PC2 (6.8%) R^2 0.21. Weaker separation than the authors' data,
  possibly due to 25% depth; recorded, not interpreted.
- Options: replicate (4 levels) / experiment (2 levels) / none.
- Chosen: replicate (4 levels).
- Reason: each replicate behaves as its own block in both datasets; each
  block holds all 6 conditions, so blocking costs 3 df (15 residual df).

## 2026-12-07 — DE results and figures (results seen: yes)

- `scripts/04_deseq2.R` run as planned (design A, design B, same code on our
  Salmon counts and on the authors' counts). No change to the plan.
- Authors' counts: 177 / 238 / 140 DEGs (WT / K154R / K154Q), 106 shared,
  LRT 0 genes. Our Salmon counts: 52 / 92 / 56 DEGs, 22 shared, LRT 2 genes.
- `scripts/05_figures.R`: MA and volcano plots use ashr-shrunken log2FC
  (PLAN section 4, plots only); DEG calls stay unshrunken. First volcano of our
  counts showed unshrunken log2FC up to about 45 for a few low-count genes,
  which is why shrinkage is used for display.
- Agreement: 65-79% of our DEGs are DEGs in the authors' counts; we recover
  19-31% of theirs.
- Differences are reported in the README as possible reasons, not tested.
