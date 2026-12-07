#!/usr/bin/env Rscript
# Pre-specified DE analysis (PLAN.md sections 4-5, tag plan-v1).
# Design A: ~ replicate + group, dex vs veh within each genotype; DEG = padj < 0.05 & baseMean > 5.
# Design B: LRT  ~ replicate + genotype + treatment + genotype:treatment  vs  ~ replicate + genotype + treatment.
# Runs on (1) our Salmon quantification and (2) the authors' count matrix, same code.
# Run from the project root in env rnaseq-r:   Rscript scripts/04_deseq2.R
suppressPackageStartupMessages({ library(tximport); library(DESeq2) })
od <- "results/deseq2"; dir.create(od, recursive = TRUE, showWarnings = FALSE)
out <- function(f) file.path(od, f)
GENOS <- c("WT", "K154R", "K154Q"); TARGETS <- c("TSC22D3", "FKBP5")
strip_ver <- function(x) sub("\\.[0-9]+(_PAR_Y)?$", "\\1", x)

## sample table (same as 03)
runs <- read.delim("metadata/runs.tsv")
cd <- data.frame(sample = runs$sample,
                 genotype  = factor(runs$genotype, levels = GENOS),
                 treatment = factor(runs$treatment, levels = c("veh", "dex")),
                 replicate = factor(runs$replicate), row.names = runs$sample)
cd$group <- factor(paste(cd$genotype, cd$treatment, sep = "_"),
                   levels = as.vector(outer(GENOS, c("veh", "dex"), paste, sep = "_")))

## annotation from the reference GTF: transcript -> gene, gene -> symbol
gtf <- list.files("ref", pattern = "annotation\\.gtf\\.gz$", full.names = TRUE)[1]
l <- readLines(gzfile(gtf)); l <- l[grepl("\ttranscript\t", l, perl = TRUE)]
ann <- data.frame(tx   = sub('.*transcript_id "([^"]+)".*', "\\1", l),
                  gene = sub('.*gene_id "([^"]+)".*', "\\1", l),
                  symbol = sub('.*gene_name "([^"]+)".*', "\\1", l))
sym <- unique(ann[, c("gene", "symbol")]); sym$gene_nov <- strip_ver(sym$gene)
message("annotation: ", nrow(ann), " transcripts, ", nrow(sym), " genes (", basename(gtf), ")")

## (1) our Salmon counts
files <- file.path("results/nfcore_salmon/salmon", cd$sample, "quant.sf"); names(files) <- cd$sample
txi <- tximport(files, type = "salmon", tx2gene = ann[, c("tx", "gene")], dropInfReps = TRUE)
dds_salmon <- DESeqDataSetFromTximport(txi, colData = cd, design = ~ replicate + group)
rownames(dds_salmon) <- strip_ver(rownames(dds_salmon))

## (2) authors' counts
af <- "data/geo/GSE236739_raw_counts.csv.gz"
first <- readLines(gzfile(af), n = 1)
sep <- if (lengths(regmatches(first, gregexpr("\t", first))) > lengths(regmatches(first, gregexpr(",", first)))) "\t" else ","
a  <- read.table(gzfile(af), header = TRUE, sep = sep, check.names = FALSE, quote = "\"", comment.char = "")
cm <- as.matrix(a[, cd$sample]); storage.mode(cm) <- "integer"
rownames(cm) <- make.unique(strip_ver(as.character(a$Geneid)))
dds_authors <- DESeqDataSetFromMatrix(cm, colData = cd, design = ~ replicate + group)

run_one <- function(dds, label) {
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  message(label, ": ", nrow(dds), " genes after filter")
  dds <- DESeq(dds, quiet = TRUE)
  saveRDS(dds, out(paste0("dds_", label, ".rds")))
  deg <- list(); summ <- NULL; tgt <- NULL
  for (g in GENOS) {
    r <- results(dds, contrast = c("group", paste0(g, "_dex"), paste0(g, "_veh")), alpha = 0.05)
    df <- as.data.frame(r); df$gene <- rownames(df)
    df$symbol <- sym$symbol[match(df$gene, sym$gene_nov)]
    df <- df[order(df$padj), c("gene", "symbol", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
    write.csv(df, out(sprintf("%s_%s_dex_vs_veh.csv", label, g)), row.names = FALSE)
    is_deg <- !is.na(df$padj) & df$padj < 0.05 & df$baseMean > 5
    deg[[g]] <- df$gene[is_deg]
    summ <- rbind(summ, data.frame(data = label, genotype = g, DEGs = sum(is_deg),
                                   up = sum(is_deg & df$log2FoldChange > 0), down = sum(is_deg & df$log2FoldChange < 0)))
    for (t in TARGETS) { k <- which(df$symbol == t)[1]
      tgt <- rbind(tgt, data.frame(data = label, genotype = g, gene = t,
                   log2FC = round(df$log2FoldChange[k], 2), padj = signif(df$padj[k], 3))) }
  }
  common <- Reduce(intersect, deg)
  summ$common_all3 <- length(common)
  summ$pct_common  <- round(100 * length(common) / summ$DEGs, 1)
  summ$unique      <- sapply(GENOS, function(g) length(setdiff(deg[[g]], unlist(deg[setdiff(GENOS, g)]))))
  writeLines(common, out(paste0(label, "_common_DEGs.txt")))
  saveRDS(deg, out(paste0(label, "_DEG_sets.rds")))
  ## Design B: interaction LRT
  ddsB <- dds; design(ddsB) <- ~ replicate + genotype + treatment + genotype:treatment
  ddsB <- DESeq(ddsB, test = "LRT", reduced = ~ replicate + genotype + treatment, quiet = TRUE)
  rB <- as.data.frame(results(ddsB, alpha = 0.05)); rB$gene <- rownames(rB)
  rB$symbol <- sym$symbol[match(rB$gene, sym$gene_nov)]
  rB <- rB[order(rB$pvalue), c("gene", "symbol", "baseMean", "stat", "pvalue", "padj")]
  write.csv(rB, out(paste0(label, "_LRT_interaction.csv")), row.names = FALSE)
  summ$LRT_padj_lt_0.05 <- sum(!is.na(rB$padj) & rB$padj < 0.05)
  list(summary = summ, targets = tgt)
}

res <- lapply(list(salmon = dds_salmon, authors = dds_authors), function(d) NULL)
res$salmon  <- run_one(dds_salmon,  "salmon")
res$authors <- run_one(dds_authors, "authors")
S <- rbind(res$salmon$summary, res$authors$summary); Tg <- rbind(res$salmon$targets, res$authors$targets)
write.csv(S, out("summary_DEGs.csv"), row.names = FALSE); write.csv(Tg, out("summary_targets.csv"), row.names = FALSE)
cat("\n== DEGs (padj < 0.05 & baseMean > 5), overlap, LRT ==\n"); print(S, row.names = FALSE)
cat("\n== Known GR targets, dex vs veh ==\n"); print(Tg, row.names = FALSE)
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
