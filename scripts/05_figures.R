#!/usr/bin/env Rscript
# Figures for the README (PLAN.md section 6). Reads the outputs of 04_deseq2.R; no new tests.
#   1. PCA of VST counts, replicate effect removed for display only
#   2. MA plots, dex vs veh per genotype (ashr-shrunken log2FC, PLAN.md section 4: plots only)
#   3. Volcano plots, dex vs veh per genotype, shrunken log2FC (TSC22D3/GILZ and FKBP5 labelled)
#   DEG colouring always comes from the unshrunken results of 04_deseq2.R.
#   4. Normalised counts of TSC22D3 and FKBP5 per group
#   5. Overlap of DEG sets between genotypes
#   6. log2FC agreement: our Salmon counts vs the authors' counts
# Run from the project root in env rnaseq-r:   Rscript scripts/05_figures.R
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(ggrepel) })
id <- "results/deseq2"; od <- "results/figures"; dir.create(od, recursive = TRUE, showWarnings = FALSE)
GENOS <- c("WT", "K154R", "K154Q"); TARGETS <- c("TSC22D3", "FKBP5"); SETS <- c("salmon", "authors")
LAB <- c(salmon = "our Salmon counts (25% subsample)", authors = "authors' counts (GEO)")
COL <- c(WT = "#4C72B0", K154R = "#DD8452", K154Q = "#55A868")
theme_set(theme_bw(base_size = 11))
save <- function(p, f, w = 9, h = 4.5) ggsave(file.path(od, f), p, width = w, height = h, dpi = 150)
read_res <- function(s) do.call(rbind, lapply(GENOS, function(g) {
  d <- read.csv(file.path(id, sprintf("%s_%s_dex_vs_veh.csv", s, g)))
  d$genotype <- factor(g, levels = GENOS); d$data <- s
  d$DEG <- !is.na(d$padj) & d$padj < 0.05 & d$baseMean > 5; d }))
R <- setNames(lapply(SETS, read_res), SETS)

for (s in SETS) {
  dds <- readRDS(file.path(id, paste0("dds_", s, ".rds")))
  cd <- as.data.frame(colData(dds))
  shr <- do.call(rbind, lapply(GENOS, function(g) {
    r <- lfcShrink(dds, contrast = c("group", paste0(g, "_dex"), paste0(g, "_veh")), type = "ashr", quiet = TRUE)
    data.frame(gene = rownames(r), genotype = g, lfc_shrunk = r$log2FoldChange) }))
  R[[s]] <- merge(R[[s]], shr, by = c("gene", "genotype"), all.x = TRUE)
  R[[s]]$genotype <- factor(R[[s]]$genotype, levels = GENOS)

  ## 1. PCA. The design is balanced (every replicate holds all 6 groups), so centring each
  ## gene within each replicate equals limma::removeBatchEffect with the group kept. Display only.
  v0 <- assay(vst(dds, blind = TRUE)); v <- v0
  for (r in levels(cd$replicate)) { k <- cd$replicate == r; v[, k] <- v[, k] - rowMeans(v[, k, drop = FALSE]) }
  v <- v + rowMeans(v0)
  top <- head(order(apply(v, 1, var), decreasing = TRUE), 500)
  pc <- prcomp(t(v[top, ])); ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  d <- data.frame(cd, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
  p <- ggplot(d, aes(PC1, PC2, colour = genotype, shape = treatment)) + geom_point(size = 3) +
    scale_colour_manual(values = COL) +
    labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
         title = paste("PCA, top 500 genes:", LAB[s]), subtitle = "VST; replicate effect removed for display only")
  save(p, paste0("pca_", s, ".png"), w = 6.5, h = 5)

  ## 2. MA
  p <- ggplot(R[[s]], aes(log10(baseMean + 1), lfc_shrunk, colour = DEG)) +
    geom_point(size = 0.5, alpha = 0.5) + geom_hline(yintercept = 0) + facet_wrap(~ genotype) +
    scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "firebrick"), name = "DEG") +
    labs(x = "log10(mean normalised count + 1)", y = "shrunken log2 fold change (ashr), dex vs veh", title = paste("MA plots:", LAB[s]))
  save(p, paste0("ma_", s, ".png"))

  ## 3. Volcano
  vd <- R[[s]][!is.na(R[[s]]$padj), ]
  p <- ggplot(vd, aes(lfc_shrunk, -log10(pvalue), colour = DEG)) +
    geom_point(size = 0.5, alpha = 0.5) + facet_wrap(~ genotype) +
    scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "firebrick"), name = "DEG") +
    geom_text_repel(data = subset(vd, symbol %in% TARGETS), aes(label = symbol), colour = "black", size = 3, min.segment.length = 0) +
    labs(x = "shrunken log2 fold change (ashr), dex vs veh", y = "-log10 p-value", title = paste("Volcano plots:", LAB[s]))
  save(p, paste0("volcano_", s, ".png"))

  ## 4. Known GR targets
  sy <- setNames(R[[s]]$symbol, R[[s]]$gene)
  ids <- names(sy)[sy %in% TARGETS & !duplicated(sy)]
  nc <- counts(dds, normalized = TRUE)[ids, , drop = FALSE]
  d <- do.call(rbind, lapply(ids, function(i) data.frame(cd, gene = sy[i], count = nc[i, ])))
  p <- ggplot(d, aes(treatment, count, colour = genotype)) +
    geom_point(position = position_jitter(width = 0.12, seed = 1), size = 2) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.4, colour = "black", linewidth = 0.3) +
    facet_grid(gene ~ genotype, scales = "free_y") + scale_colour_manual(values = COL, guide = "none") +
    scale_y_log10() + labs(x = NULL, y = "normalised count (log scale)", title = paste("Known GR targets:", LAB[s]))
  save(p, paste0("targets_", s, ".png"), w = 7, h = 5)

  ## 5. DEG overlap (exclusive intersections)
  deg <- readRDS(file.path(id, paste0(s, "_DEG_sets.rds")))
  all <- unique(unlist(deg))
  memb <- sapply(GENOS, function(g) all %in% deg[[g]])
  key <- if (length(all)) apply(memb, 1, function(x) paste(GENOS[x], collapse = " + ")) else character(0)
  d <- as.data.frame(table(key), stringsAsFactors = FALSE); names(d) <- c("set", "n")
  d$set <- factor(d$set, levels = d$set[order(d$n)])
  p <- ggplot(d, aes(set, n)) + geom_col(fill = "grey40") + geom_text(aes(label = n), hjust = -0.2, size = 3.5) +
    coord_flip() + expand_limits(y = max(d$n, 1) * 1.15) +
    labs(x = NULL, y = "number of DEGs", title = paste("DEG overlap between genotypes:", LAB[s]),
         subtitle = "each gene counted once, in its exact combination of genotypes")
  save(p, paste0("overlap_", s, ".png"), w = 7, h = 4)
}

## 6. Agreement of fold changes between the two count sources (genes tested in both)
m <- merge(R$salmon, R$authors, by = c("gene", "genotype"), suffixes = c(".sal", ".auth"))
agr <- do.call(rbind, lapply(GENOS, function(g) { x <- m[m$genotype == g, ]
  both <- x$DEG.sal & x$DEG.auth
  a <- x$DEG.auth
  data.frame(genotype = g, genes_in_both = nrow(x),
             r_all_genes = round(cor(x$lfc_shrunk.sal, x$lfc_shrunk.auth, use = "complete.obs"), 3),
             r_authors_DEGs = round(cor(x$log2FoldChange.sal[a], x$log2FoldChange.auth[a], use = "complete.obs"), 3),
             same_sign_authors_DEGs_pct = round(100 * mean(sign(x$log2FoldChange.sal[a]) == sign(x$log2FoldChange.auth[a])), 1),
             DEG_salmon = sum(x$DEG.sal), DEG_authors = sum(x$DEG.auth), DEG_shared = sum(both),
             pct_our_DEGs_also_authors = round(100 * sum(both) / max(1, sum(x$DEG.sal)), 1),
             pct_authors_DEGs_recovered = round(100 * sum(both) / max(1, sum(a)), 1)) }))
write.csv(agr, file.path(od, "agreement_salmon_vs_authors.csv"), row.names = FALSE)
m$class <- ifelse(m$DEG.sal & m$DEG.auth, "DEG in both", ifelse(m$DEG.sal | m$DEG.auth, "DEG in one", "not DEG"))
m$class <- factor(m$class, levels = c("not DEG", "DEG in one", "DEG in both"))
p <- ggplot(m[order(m$class), ], aes(lfc_shrunk.auth, lfc_shrunk.sal, colour = class)) +
  geom_abline(linetype = 2) + geom_point(size = 0.6, alpha = 0.6) + facet_wrap(~ genotype) +
  scale_colour_manual(values = c("grey70", "orange", "firebrick"), name = NULL) +
  labs(x = "shrunken log2FC, authors' counts", y = "shrunken log2FC, our Salmon counts", title = "Dex response: our counts vs the authors' counts")
save(p, "agreement_log2FC.png")
cat("\n== Agreement, our Salmon vs authors' counts ==\n"); print(agr, row.names = FALSE)
message("figures written to ", od)
