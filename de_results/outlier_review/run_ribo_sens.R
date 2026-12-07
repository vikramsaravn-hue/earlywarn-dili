suppressPackageStartupMessages({ library(clusterProfiler); library(org.Rn.eg.db); library(readr); library(dplyr); library(GO.db) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
ribo_terms <- c("GO:0042254", "GO:0022613", "GO:0006364", "GO:0016072")
desc <- unique(c(ribo_terms, unlist(lapply(ribo_terms, function(t) GOBPOFFSPRING[[t]]))))
go2ens <- suppressMessages(AnnotationDbi::select(org.Rn.eg.db, keys = desc, keytype = "GOALL", columns = "ENSEMBL"))
rp <- suppressMessages(AnnotationDbi::select(org.Rn.eg.db, keys = keys(org.Rn.eg.db, "SYMBOL"), keytype = "SYMBOL", columns = "ENSEMBL"))
rp <- rp$ENSEMBL[grepl("^Rp[ls][0-9]", rp$SYMBOL)]
ribo_all <- unique(c(go2ens$ENSEMBL[!is.na(go2ens$ENSEMBL)], rp))
cat("ribo gene set size (ENSEMBL):", length(ribo_all), "\n")
run <- function(file, tag) {
  r <- read_csv(file, show_col_types = FALSE)
  tested <- unique(r$gene_id[!is.na(r$padj)])
  for (dir in c("up", "down")) {
    sel <- r %>% filter(!is.na(padj), padj < 0.05, if (dir == "up") log2FoldChange > 0 else log2FoldChange < 0)
    ids_all <- unique(sel$gene_id)
    ids_noribo <- setdiff(ids_all, ribo_all); uni_noribo <- setdiff(tested, ribo_all)
    ego <- enrichGO(gene = ids_noribo, universe = uni_noribo, OrgDb = org.Rn.eg.db, keyType = "ENSEMBL",
                    ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
    df <- as.data.frame(ego)
    cat(tag, dir, "| genes all:", length(ids_all), "| genes w/o ribo:", length(ids_noribo), "| BP terms (q<0.05):", nrow(df), "\n")
    if (nrow(df)) print(head(df[, c("Description", "GeneRatio", "p.adjust")], 5))
    write.csv(df, paste0("GO_BP_ribo_removed_", tag, "_", dir, ".csv"), row.names = FALSE)
  }
}
run("DESeq2_adjKidney_named_10h.csv", "adj10h")
run("DESeq2_kidneyexcl_named_APAP_vs_Vehicle_10h.csv", "kidneyexcl10h")
