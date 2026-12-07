suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
st <- read_csv("sample_table_tximport.csv", show_col_types = FALSE)
files <- setNames(st$file, st$sample_accession)
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
name_map <- t2g %>% distinct(gene_id, gene_name) %>% group_by(gene_id) %>%
  summarise(gene_name = paste(unique(gene_name), collapse = ";"), .groups = "drop")
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
out_samples <- list(); outlier_rows <- list(); pca_rows <- list()
for (tp in c("5", "10")) {
  s <- st %>% filter(time_h == tp, !(sample_accession %in% strsplit(Sys.getenv("EXCL"), ",")[[1]]))
  s$group <- factor(s$group, levels = c("Vehicle", "APAP"))
  s <- as.data.frame(s); rownames(s) <- s$sample_accession
  sub <- list(abundance = txi$abundance[, rownames(s), drop = FALSE],
              counts = txi$counts[, rownames(s), drop = FALSE],
              length = txi$length[, rownames(s), drop = FALSE],
              countsFromAbundance = txi$countsFromAbundance)
  dds <- DESeqDataSetFromTximport(sub, colData = as.data.frame(s), design = ~ group)
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  dds <- DESeq(dds)
  resobj <- results(dds, contrast = c("group", "APAP", "Vehicle"))
  res <- as.data.frame(resobj); res$gene_id <- rownames(res)
  res <- left_join(res, name_map, by = "gene_id")
  res <- res[order(res$padj, na.last = TRUE), ]
  write.csv(res, paste0("DESeq2_kidneyexcl_named_APAP_vs_Vehicle_", tp, "h.csv"), row.names = FALSE)
  # Cook's outliers: genes where DESeq2 flagged any sample (cooks > cutoff), and which sample drives it
  ck <- assays(dds)[["cooks"]]
  p <- ncol(model.matrix(design(dds), colData(dds)))
  cutoff <- qf(0.99, p, ncol(dds) - p)
  flag <- which(rowSums(ck > cutoff, na.rm = TRUE) > 0)
  if (length(flag)) {
    cs <- ck[flag, , drop = FALSE]
    drv <- colnames(cs)[apply(cs, 1, which.max)]
    outlier_rows[[tp]] <- data.frame(timepoint_h = tp, gene_id = rownames(cs),
      gene_name = name_map$gene_name[match(rownames(cs), name_map$gene_id)],
      max_cooks = apply(cs, 1, max, na.rm = TRUE), driving_sample = drv,
      sample_group = s[drv, "group"], log2FC = res$log2FoldChange[match(rownames(cs), res$gene_id)],
      padj = res$padj[match(rownames(cs), res$gene_id)], cooks_cutoff = cutoff)
  }
  # per-sample count of cooks-flagged genes and sample-level PCA
  out_samples[[tp]] <- data.frame(timepoint_h = tp, sample = colnames(ck),
    group = s[colnames(ck), "group"], n_cooks_flagged = colSums(ck > cutoff, na.rm = TRUE))
  v <- vst(dds, blind = FALSE)
  pc <- prcomp(t(assay(v)), center = TRUE, scale. = FALSE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  pca_rows[[tp]] <- data.frame(timepoint_h = tp, sample = rownames(pc$x), group = s[rownames(pc$x), "group"],
    PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC1_pct = ve[1], PC2_pct = ve[2])
}
write.csv(bind_rows(outlier_rows), "kidneyexcl_cooks.csv", row.names = FALSE)
write.csv(bind_rows(out_samples), "kidneyexcl_cooks_ps.csv", row.names = FALSE)
write.csv(bind_rows(pca_rows), "kidneyexcl_pca.csv", row.names = FALSE)
cat("done\n")
