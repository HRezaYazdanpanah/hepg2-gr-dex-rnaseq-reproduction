# HepG2 GR dexamethasone RNA-seq: minimal reproduction

A minimal, independent reproduction of the RNA-seq analysis in
Iyer-Bierhoff et al. (2024), *iScience* 27(2):108943
(doi:10.1016/j.isci.2024.108943), using public data from GEO GSE236739.

HepG2 GR-/- cells re-expressing wild-type (WT), acetylation-deficient (K154R)
or acetylation-mimetic (K154Q) glucocorticoid receptor were treated with vehicle
or 1 uM dexamethasone (Dex) for 6 h; 4 replicates, 24 samples.

**Question.** Is the Dex response similar across the three genotypes, as the
paper reports?

**Short answer.** Yes, on both count sources. Re-running DESeq2 on the
authors' count matrix gives DEG numbers and overlap close to the paper and no
genotype x treatment interaction. My own Salmon quantification of 25% of the
reads finds a smaller response in the same direction: FKBP5 is induced in all three
genotypes and most of our DEGs are also DEGs in the authors' counts. Fewer
DEGs are expected at lower depth.

- Plan, written and tagged `plan-v1` before any DE result: [`PLAN.md`](PLAN.md)
- Dated decisions, each marked "results seen: yes/no": [`DECISIONS_LOG.md`](DECISIONS_LOG.md)

## Workflow

| Step | What | Script |
|---|---|---|
| 1 | Download from ENA, md5 check, subsample every sample to 25% (`seqtk -s100`) | `scripts/01_download_subsample.sh` |
| 2 | nf-core/rnaseq 3.28.0, Salmon only (`--skip_alignment --pseudo_aligner salmon`), GENCODE 50, Docker | `scripts/02_unattended_run.sh`, `conf/local.config` |
| 3 | Unsupervised PCA to choose the batch term, before any DE test | `scripts/03_batch_pca.R` |
| 4 | tximport + DESeq2, design A `~ replicate + group` and design B interaction LRT, on our counts and on the authors' counts | `scripts/04_deseq2.R` |
| 5 | Figures | `scripts/05_figures.R` |

Run on a laptop (8 cores, 13 GiB RAM, Ubuntu). Sample sheet: `metadata/runs.tsv`.
DEG = padj < 0.05 and baseMean > 5, as in the paper.

## Comparison with the paper

Two columns are reproduced here: "authors' counts" re-runs my DESeq2 code on
the count matrix the authors deposited in GEO (STAR + featureCounts); "our
Salmon" uses my own quantification of the subsampled reads. The first separates
statistics from processing; the second tests the whole workflow.

| ID | Paper | Authors' counts, my DESeq2 | Our Salmon, 25% reads |
|---|---|---|---|
| C1. Dex DEGs per genotype, mostly up | yes; about 172 / 182 / 139 (WT / K154R / K154Q)* | 177 / 238 / 140; 92%, 89%, 96% up | 52 / 92 / 56; 73%, 86%, 82% up |
| C2. DEGs shared by all three | 100; 58% / 55% / 72% of each set | 106; 60% / 45% / 76% | 22; 42% / 24% / 39% |
| C3. PCA separates Dex, not genotype | yes | yes (PC1, after removing the replicate effect) | partly; Dex trend on PC1, more overlap |
| C4. Genotype x treatment LRT | no robust differences | 0 genes at padj < 0.05 | 2 genes at padj < 0.05 |
| C5. TSC22D3 (GILZ) and FKBP5 induced in all | yes | both up in all three; padj 1e-5 to 1e-35 | FKBP5 up in all (log2FC 1.0-1.1, padj < 1e-15); TSC22D3 log2FC 1.6-3.9 but padj 0.04-0.83 |

\* Derived from the paper's 100 shared DEGs and percentages; not copied from Table S1.

**Agreement between the two count sources** (`results/figures/agreement_salmon_vs_authors.csv`):
65-79% of our DEGs are also DEGs in the authors' counts, and our data recover
19-31% of the authors' DEGs.

Figures (`results/figures/`): PCA, MA and volcano plots per genotype,
TSC22D3 / FKBP5 counts, DEG overlap, and log2FC of our counts against the
authors' counts.

![PCA, authors' counts](results/figures/pca_authors.png)
![Volcano, authors' counts](results/figures/volcano_authors.png)
![Known GR targets, our Salmon counts](results/figures/targets_salmon.png)

## What differs and why (possible reasons, not tested)

- **Fewer DEGs in our Salmon data.** Each sample was cut to 25% of its reads
  (7.6-12.9 M) to fit the laptop disk; fewer reads mean less power. The DEGs we
  do find are mostly the authors' DEGs.
- **TSC22D3 not significant in our data.** The fold change is large and in
  the right direction, but the variance between replicates is high. TSC22D3
  has several transcripts; at low depth Salmon's split between them may add
  noise.
- **K154R: 238 DEGs here vs about 182 in the paper**, on the same counts. My
  batch term is the 4-level replicate; the paper used the date of RNA
  isolation, which is not in GEO. Exact DEG counts are sensitive to this.
- **2 interaction genes in our Salmon data.** Not seen in the authors' counts;
  with 15 residual degrees of freedom and low depth this is consistent with
  noise, and is not interpreted.

## Limitations

- 25% subsample of the reads, not full depth.
- Salmon (transcriptome-only index, no genome decoys) instead of STAR + featureCounts.
- GENCODE 50 instead of Ensembl 100.
- Batch term is a proxy (replicate), chosen from an unsupervised PCA.
- A gene BED made with awk replaced the pipeline's GTF-to-BED step, which ran
  out of memory; it is used only by alignment QC, which this run skips.
- The nf-core test profile failed on a network error during an image pull and
  has not been re-run.
- Only the RNA-seq claims above are checked; no gene-set testing, and no other
  experiments from the paper.

## Reproduce

```bash
bash scripts/01_download_subsample.sh          # about 40 GB download, kept at 25%
bash scripts/02_unattended_run.sh              # reference, Salmon index, nf-core/rnaseq
Rscript scripts/03_batch_pca.R
Rscript scripts/04_deseq2.R
Rscript scripts/05_figures.R
```

The authors' count matrix goes in `data/geo/GSE236739_raw_counts.csv.gz` (from GEO).
R: DESeq2 1.50.2, tximport 1.38.2 (`results/deseq2/sessionInfo.txt`).

## AI assistance

The scripts and documentation were prepared with help from an AI assistant.

## License

MIT, see [`LICENSE`](LICENSE).
