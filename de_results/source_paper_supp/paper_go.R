suppressPackageStartupMessages({ library(clusterProfiler); library(org.Rn.eg.db); library(readr); library(dplyr) })
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
for (nm in c("liver10h", "liver5h")) {
  d <- read_csv(paste0("paper_S5_", nm, ".csv"), show_col_types = FALSE)
  uni <- unique(d$`External gene name`[!is.na(d$`External gene name`)])
  for (dir in c("up", "down")) {
    sel <- d %>% filter(!is.na(FDR), FDR < 0.1, if (dir == "up") `log fold change` > 0 else `log fold change` < 0)
    g <- unique(sel$`External gene name`)
    ego <- enrichGO(gene = g, universe = uni, OrgDb = org.Rn.eg.db, keyType = "SYMBOL", ont = "BP",
                    pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = FALSE)
    df <- as.data.frame(ego)
    cat(nm, dir, "genes:", length(g), "| BP terms q<0.05:", nrow(df), "\n")
    hits <- df[grepl("ribosom|rRNA|biogenesis|translation|steroid|sterol|cholesterol", df$Description), c("Description","GeneRatio","p.adjust")]
    if (nrow(hits)) print(head(hits, 8))
    write.csv(df, paste0("paper_GO_", nm, "_", dir, ".csv"), row.names = FALSE)
  }
}
# direct gene check for ribosome-biogenesis-like and sterol genes in paper's liver 10h
d <- read_csv("paper_S5_liver10h.csv", show_col_types = FALSE)
chk <- d %>% filter(`External gene name` %in% c("Hmgcr","Hmgcs1","Sqle","Fdft1","Idi1","Insig1","Ldlr","Sc5d","Dhcr7","Cyp51","Lss","Mvd","Fdps","Sc4mol","Ebp","Nsdhl","Hsd17b7","Dhcr24","Rpl3","Rps6","Nop56","Fbl","Npm1","Dkc1","Ddx21","Gnl3"))
print(chk[, c("External gene name","log fold change","FDR")] %>% mutate(FDR=signif(FDR,3)) %>% as.data.frame())
