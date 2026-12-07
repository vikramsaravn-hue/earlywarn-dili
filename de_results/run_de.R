suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
st <- read_csv("sample_table_tximport.csv", show_col_types = FALSE)
files <- setNames(st$file, st$sample_accession)
tx2gene <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE) %>%
  transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
# no-drop check: summed transcript est_counts must equal summed gene counts per sample
raw_tot <- sapply(files, function(f) sum(read_tsv(f, show_col_types = FALSE)$est_counts))
gene_tot <- colSums(txi$counts)
chk <- data.frame(sample = names(raw_tot), raw = raw_tot, gene = gene_tot[names(raw_tot)])
chk$diff <- chk$raw - chk$gene
write.csv(chk, "count_conservation_check.csv", row.names = FALSE)
cat("max |raw - gene| total counts:", max(abs(chk$diff)), "\n")
summary_rows <- list()
for (tp in c("5", "10")) {
  s <- st %>% filter(time_h == tp)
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
  res <- as.data.frame(resobj)
  res$gene_id <- rownames(res)
  res <- res[order(res$padj, na.last = TRUE), ]
  write.csv(res, paste0("DESeq2_APAP_vs_Vehicle_", tp, "h.csv"), row.names = FALSE)
  sig <- which(res$padj < 0.05)
  summary_rows[[tp]] <- data.frame(timepoint_h = tp, genes_tested = nrow(res),
    padj_lt_0.05 = length(sig), up = sum(res$log2FoldChange[sig] > 0),
    down = sum(res$log2FoldChange[sig] < 0))
  pdf(paste0("QC_", tp, "h.pdf"))
  plotPCA(vst(dds, blind = FALSE), intgroup = "group")
  plotDispEsts(dds)
  plotMA(resobj, ylim = c(-4, 4), main = paste0(tp, "h APAP vs Vehicle"))
  dev.off()
}
write.csv(bind_rows(summary_rows), "DE_summary.csv", row.names = FALSE)
print(bind_rows(summary_rows))
