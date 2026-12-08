suppressPackageStartupMessages({ library(clusterProfiler); library(org.Rn.eg.db); library(readr); library(dplyr) })
for (tp in c("5", "10")) {
  r <- read_csv(paste0("DESeq2_kidney_adjLiver_", tp, "h.csv"), show_col_types = FALSE)
  tested <- unique(r$gene_id[!is.na(r$padj)])
  ent <- bitr(tested, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Rn.eg.db)
  for (dir in c("up", "down")) {
    sel <- r %>% filter(!is.na(padj), padj < 0.05, if (dir == "up") log2FoldChange > 0 else log2FoldChange < 0)
    ids <- unique(sel$gene_id)
    go <- enrichGO(gene = ids, universe = tested, OrgDb = org.Rn.eg.db, keyType = "ENSEMBL",
                   ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
    gdf <- as.data.frame(go)
    cat(tp, dir, "genes:", length(ids), "| GO BP terms:", nrow(gdf), "\n")
    write.csv(gdf, paste0("GO_BP_kidney_adjLiver_", tp, "h_", dir, ".csv"), row.names = FALSE)
    if (nrow(gdf)) print(head(gdf[, c("Description", "GeneRatio", "p.adjust")], 6))
    eids <- unique(ent$ENTREZID[ent$ENSEMBL %in% ids])
    uni <- unique(ent$ENTREZID)
    k <- tryCatch(enrichKEGG(gene = eids, universe = uni, organism = "rno", pvalueCutoff = 0.05, qvalueCutoff = 0.2),
                  error = function(e) { cat("KEGG ERR", tp, dir, conditionMessage(e), "\n"); NULL })
    kdf <- if (is.null(k)) data.frame() else as.data.frame(k)
    cat(tp, dir, "KEGG pathways:", nrow(kdf), "\n")
    write.csv(kdf, paste0("KEGG_kidney_adjLiver_", tp, "h_", dir, ".csv"), row.names = FALSE)
    if (nrow(kdf)) print(head(kdf[, c("Description", "GeneRatio", "p.adjust")], 6))
  }
}
