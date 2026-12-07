suppressPackageStartupMessages({ library(clusterProfiler); library(org.Rn.eg.db); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
for (tp in c("5", "10")) {
  r <- read_csv(paste0("DESeq2_adjKidney_named_", tp, "h.csv"), show_col_types = FALSE)
  tested <- unique(r$gene_id[!is.na(r$padj)])
  ent <- bitr(tested, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Rn.eg.db)
  for (dir in c("up", "down")) {
    sel <- r %>% filter(!is.na(padj), padj < 0.05, if (dir == "up") log2FoldChange > 0 else log2FoldChange < 0)
    ids <- unique(ent$ENTREZID[ent$ENSEMBL %in% sel$gene_id])
    uni <- unique(ent$ENTREZID)
    k <- tryCatch(enrichKEGG(gene = ids, universe = uni, organism = "rno", pvalueCutoff = 0.05, qvalueCutoff = 0.2),
                  error = function(e) { cat("ERR", tp, dir, conditionMessage(e), "\n"); NULL })
    df <- if (is.null(k)) data.frame() else as.data.frame(k)
    cat(tp, dir, "entrez genes:", length(ids), "KEGG pathways:", nrow(df), "\n")
    write.csv(df, paste0("KEGG_adj_", tp, "h_", dir, ".csv"), row.names = FALSE)
    if (nrow(df)) print(head(df[, c("Description", "GeneRatio", "p.adjust")], 8))
  }
}
