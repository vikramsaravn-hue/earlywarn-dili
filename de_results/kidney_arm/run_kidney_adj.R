suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(readr); library(dplyr) })
st <- read_csv("kidney_samples.csv", show_col_types = FALSE) %>% mutate(file = file.path("kallisto_abundance_files", basename(url)))
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
name_map <- t2g %>% distinct(gene_id, gene_name) %>% group_by(gene_id) %>% summarise(gene_name = paste(unique(gene_name), collapse=";"), .groups="drop")
txi <- tximport(setNames(st$file, st$sample_accession), type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
ls <- read_csv("kidney_liver_score.csv", show_col_types = FALSE)
st <- left_join(st, ls %>% select(sample_accession, liver_score), by = "sample_accession")
run <- function(tp, excl, tag) {
  s <- st %>% filter(time_h == tp, !(sample_accession %in% excl)) %>% as.data.frame(); rownames(s) <- s$sample_accession
  s$group <- factor(s$group, levels = c("Vehicle","APAP"))
  sub <- list(abundance = txi$abundance[, rownames(s)], counts = txi$counts[, rownames(s)], length = txi$length[, rownames(s)], countsFromAbundance = txi$countsFromAbundance)
  dds <- DESeqDataSetFromTximport(sub, colData = s, design = ~ liver_score + group)
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("group","APAP","Vehicle"))); res$gene_id <- rownames(res)
  res <- left_join(res, name_map, by = "gene_id") %>% arrange(padj)
  write.csv(res, paste0("DESeq2_kidney_", tag, "_", tp, "h.csv"), row.names = FALSE)
  cat(tag, tp, "h n=", nrow(s), "| padj<0.05:", sum(res$padj < 0.05, na.rm = TRUE), "| up:", sum(res$padj < 0.05 & res$log2FoldChange > 0, na.rm = TRUE), "| down:", sum(res$padj < 0.05 & res$log2FoldChange < 0, na.rm = TRUE), "\n")
}
for (tp in c("5","10")) {
  run(tp, character(0), "adjLiver")
  run(tp, "GSM4483605", "adjLiver_exclOutlier")
}
