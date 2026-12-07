suppressPackageStartupMessages({ library(clusterProfiler); library(org.Rn.eg.db); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
for (tp in c("5", "10")) {
  r <- read_csv(paste0("DESeq2_adjKidney_named_", tp, "h.csv"), show_col_types = FALSE)
  tested <- unique(r$gene_id[!is.na(r$padj)])
  for (dir in c("up", "down")) {
    sel <- r %>% filter(!is.na(padj), padj < 0.05, if (dir == "up") log2FoldChange > 0 else log2FoldChange < 0)
    ids <- unique(sel$gene_id)
    ego <- enrichGO(gene = ids, universe = tested, OrgDb = org.Rn.eg.db, keyType = "ENSEMBL",
                    ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
    df <- as.data.frame(ego)
    cat(tp, dir, "genes:", length(ids), "enriched BP terms:", nrow(df), "\n")
    write.csv(df, paste0("GO_BP_adj_", tp, "h_", dir, ".csv"), row.names = FALSE)
    if (nrow(df)) print(head(df[, c("Description", "GeneRatio", "p.adjust")], 8))
  }
}
