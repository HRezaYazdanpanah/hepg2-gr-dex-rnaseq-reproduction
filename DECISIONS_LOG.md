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
