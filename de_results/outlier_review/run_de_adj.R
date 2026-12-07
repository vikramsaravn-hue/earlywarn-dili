suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
st <- read_csv("sample_table_tximport.csv", show_col_types = FALSE)
ks <- read_csv("kidney_liver_score.csv", show_col_types = FALSE) %>% select(sample, kidney_log2_mean)
st <- left_join(st, ks, by = c("sample_accession" = "sample"))
files <- setNames(st$file, st$sample_accession)
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
name_map <- t2g %>% distinct(gene_id, gene_name) %>% group_by(gene_id) %>%
  summarise(gene_name = paste(unique(gene_name), collapse = ";"), .groups = "drop")
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
for (tp in c("5", "10")) {
  s <- st %>% filter(time_h == tp)
  s$group <- factor(s$group, levels = c("Vehicle", "APAP"))
  s <- as.data.frame(s); rownames(s) <- s$sample_accession
  cat("tp", tp, "corr(kidney, APAP):", round(cor(s$kidney_log2_mean, as.numeric(s$group == "APAP")), 3), "\n")
  sub <- list(abundance = txi$abundance[, rownames(s), drop = FALSE],
              counts = txi$counts[, rownames(s), drop = FALSE],
              length = txi$length[, rownames(s), drop = FALSE],
              countsFromAbundance = txi$countsFromAbundance)
  dds <- DESeqDataSetFromTximport(sub, colData = as.data.frame(s), design = ~ kidney_log2_mean + group)
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  dds <- DESeq(dds)
  resobj <- results(dds, contrast = c("group", "APAP", "Vehicle"))
  res <- as.data.frame(resobj); res$gene_id <- rownames(res)
  res <- left_join(res, name_map, by = "gene_id")
  res <- res[order(res$padj, na.last = TRUE), ]
  write.csv(res, paste0("DESeq2_adjKidney_named_", tp, "h.csv"), row.names = FALSE)
}
cat("done\n")
