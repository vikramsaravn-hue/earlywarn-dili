# GSE148828 kidney arm: APAP vs vehicle, per timepoint (n = 8 vs 8). Primary model: ~ group.
suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/kidney")
st <- read_csv("kidney_samples.csv", show_col_types = FALSE) %>% mutate(file = file.path("kallisto_abundance_files", basename(url)))
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
name_map <- t2g %>% distinct(gene_id, gene_name) %>% group_by(gene_id) %>%
  summarise(gene_name = paste(unique(gene_name), collapse = ";"), .groups = "drop")
files <- setNames(st$file, st$sample_accession)
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
for (tp in c("5", "10")) {
  s <- st %>% filter(time_h == tp) %>% as.data.frame()
  s$group <- factor(s$group, levels = c("Vehicle", "APAP")); rownames(s) <- s$sample_accession
  sub <- list(abundance = txi$abundance[, rownames(s), drop = FALSE],
              counts = txi$counts[, rownames(s), drop = FALSE],
              length = txi$length[, rownames(s), drop = FALSE],
              countsFromAbundance = txi$countsFromAbundance)
  dds <- DESeqDataSetFromTximport(sub, colData = s, design = ~ group)
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("group", "APAP", "Vehicle")))
  res$gene_id <- rownames(res)
  res <- left_join(res, name_map, by = "gene_id") %>% arrange(padj)
  write.csv(res, paste0("DESeq2_kidney_APAP_vs_Vehicle_", tp, "h.csv"), row.names = FALSE)
  cat(tp, "h: genes", nrow(res), "| padj<0.05:", sum(res$padj < 0.05, na.rm = TRUE), "| up:", sum(res$padj < 0.05 & res$log2FoldChange > 0, na.rm = TRUE), "| down:", sum(res$padj < 0.05 & res$log2FoldChange < 0, na.rm = TRUE), "\n")
}
