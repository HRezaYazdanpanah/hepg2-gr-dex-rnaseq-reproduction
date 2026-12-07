#!/usr/bin/env Rscript
# Batch check BEFORE any DE test (PLAN open item B).
# Unsupervised: VST (blind = TRUE), PCA only, design ~ 1. No contrasts, no p-values.
# Run from the project root (~/bioinfo/rnaseq-course/sprint-gr) in env rnaseq-r:
#   Rscript scripts/03_batch_pca.R
suppressPackageStartupMessages({
  library(tximport); library(DESeq2); library(ggplot2); library(ggrepel)
})
dir.create("results/batch_pca", recursive = TRUE, showWarnings = FALSE)
out <- function(f) file.path("results/batch_pca", f)

## sample table
runs <- read.delim("metadata/runs.tsv")
cd <- data.frame(
  sample    = runs$sample,
  genotype  = factor(runs$genotype, levels = c("WT", "K154R", "K154Q")),
  treatment = factor(runs$treatment, levels = c("veh", "dex")),
  replicate = factor(runs$replicate),
  row.names = runs$sample
)
# candidate batch definitions (only one is pre-specified: experiment = rep 1-2 vs 3-4)
cd$exp_12_34 <- factor(ifelse(cd$replicate %in% c("1", "2"), "A", "B"))
cd$alt_13_24 <- factor(ifelse(cd$replicate %in% c("1", "3"), "A", "B"))

## our Salmon quantification -> gene level
qdir  <- "results/nfcore_salmon/salmon"
files <- file.path(qdir, cd$sample, "quant.sf"); names(files) <- cd$sample
stopifnot(all(file.exists(files)))
# tx2gene: use the pipeline's file if present, otherwise build it from the same GTF
t2g_file <- list.files("results/nfcore_salmon", pattern = "tx2gene.*\\.tsv$", recursive = TRUE, full.names = TRUE)
if (length(t2g_file) > 0) {
  message("tx2gene from ", t2g_file[1])
  t2g <- read.delim(t2g_file[1], header = FALSE, colClasses = "character")
  if (t2g[1, 1] %in% c("transcript_id", "tx")) t2g <- t2g[-1, ]
  t2g <- t2g[, 1:2]
} else {
  gtf <- list.files("ref", pattern = "annotation\\.gtf\\.gz$", full.names = TRUE)[1]
  message("tx2gene built from ", gtf)
  l <- readLines(gzfile(gtf))
  l <- l[grepl("\ttranscript\t", l, perl = TRUE)]
  t2g <- data.frame(tx   = sub('.*transcript_id "([^"]+)".*', "\\1", l),
                    gene = sub('.*gene_id "([^"]+)".*', "\\1", l))
}
message("tx2gene rows: ", nrow(t2g))
txi <- tximport(files, type = "salmon", tx2gene = t2g, dropInfReps = TRUE)
message("genes: ", nrow(txi$counts))

pca_check <- function(counts_or_dds, label) {
  dds <- counts_or_dds
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  vsd <- vst(dds, blind = TRUE)
  m   <- assay(vsd)
  top <- head(order(apply(m, 1, var), decreasing = TRUE), 500)
  pc  <- prcomp(t(m[top, ]))
  ve  <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  sc  <- cbind(as.data.frame(colData(dds))[, c("genotype", "treatment", "replicate", "exp_12_34", "alt_13_24")],
               pc$x[, 1:5])
  write.csv(sc, out(paste0("pc_scores_", label, ".csv")))
  # how much of each PC each factor explains (R^2 of a one-way lm)
  r2 <- sapply(c("treatment", "genotype", "replicate", "exp_12_34", "alt_13_24"), function(f)
    sapply(paste0("PC", 1:5), function(p) round(summary(lm(sc[[p]] ~ sc[[f]]))$r.squared, 2)))
  r2 <- cbind(var_explained = ve[1:5], r2)
  write.csv(r2, out(paste0("pc_r2_", label, ".csv")))
  cat("\n==", label, "== variance explained (%) and R^2 of each factor per PC\n"); print(r2)
  for (pp in list(c("PC1", "PC2"), c("PC2", "PC3"), c("PC3", "PC4"))) {
    g <- ggplot(sc, aes(.data[[pp[1]]], .data[[pp[2]]], colour = treatment, shape = genotype)) +
      geom_point(size = 3) + geom_text_repel(aes(label = replicate), size = 3, show.legend = FALSE) +
      labs(x = sprintf("%s (%s%%)", pp[1], ve[as.integer(sub("PC", "", pp[1]))]),
           y = sprintf("%s (%s%%)", pp[2], ve[as.integer(sub("PC", "", pp[2]))]),
           title = paste(label, "- VST, top 500 genes, labels = replicate")) + theme_bw()
    ggsave(out(sprintf("pca_%s_%s_%s.png", label, pp[1], pp[2])), g, width = 6.5, height = 5, dpi = 150)
  }
}

dds_ours <- DESeqDataSetFromTximport(txi, colData = cd, design = ~ 1)
pca_check(dds_ours, "salmon")

## authors' counts (optional; download first, see README of this step)
af <- "data/geo/GSE236739_raw_counts.csv.gz"
if (file.exists(af)) {
  first <- readLines(gzfile(af), n = 1)
  sep <- if (lengths(regmatches(first, gregexpr("\t", first))) > lengths(regmatches(first, gregexpr(",", first)))) "\t" else ","
  a <- read.table(gzfile(af), header = TRUE, sep = sep, check.names = FALSE, quote = "\"", comment.char = "")
  cat("\nauthors' file columns:\n"); print(head(colnames(a), 40))
  hit <- sapply(cd$sample, function(s) { j <- grep(paste0("(^|[^A-Za-z0-9])", s, "($|[^0-9])"), colnames(a)); if (length(j) == 1) j else NA })
  if (anyNA(hit)) {
    cat("\nCould not match these samples to columns; send this output:\n"); print(names(hit)[is.na(hit)])
  } else {
    cm <- as.matrix(a[, hit]); rownames(cm) <- make.unique(as.character(a[[1]])); colnames(cm) <- cd$sample
    storage.mode(cm) <- "integer"
    pca_check(DESeqDataSetFromMatrix(cm, colData = cd, design = ~ 1), "authors")
  }
} else message("authors' counts not found at ", af, " (skipped)")
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
