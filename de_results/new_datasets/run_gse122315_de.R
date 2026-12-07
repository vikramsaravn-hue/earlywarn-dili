# GSE122315: in vivo rat liver, APAP 1000 mg/kg (n=3) vs corn oil 2 ml/kg vehicle (n=3), 5-day dosing.
# Directional check only; not time-matched to 5 h / 10 h.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
counts_file <- "GSE122315_Raw_counts.txt.gz"
out_file <- "DESeq2_GSE122315_APAP_vs_Vehicle.csv"

raw <- read.delim(gzfile(counts_file), check.names = FALSE, stringsAsFactors = FALSE)
raw <- raw[, c("geneid", grep("^ITP16-041_(2001|2003|2005|3001|3003|3005)_RNASeq$", colnames(raw), value = TRUE))]
stopifnot(ncol(raw) == 7)
m <- as.matrix(raw[, -1]); storage.mode(m) <- "integer"
rownames(m) <- raw$geneid

coldata <- data.frame(
  row.names = colnames(m),
  group = factor(ifelse(grepl("_3", colnames(m)), "APAP", "Vehicle"), levels = c("Vehicle", "APAP"))
)
keep <- rowSums(m >= 10) >= 3
dds <- DESeqDataSetFromMatrix(countData = m[keep, ], colData = coldata, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("group", "APAP", "Vehicle"))
out <- data.frame(gene_id = rownames(res), as.data.frame(res), row.names = NULL)
write.csv(out, out_file, row.names = FALSE)
cat("genes tested:", nrow(out), "| padj<0.05:", sum(out$padj < 0.05, na.rm = TRUE), "| up:", sum(out$padj < 0.05 & out$log2FoldChange > 0, na.rm = TRUE), "| down:", sum(out$padj < 0.05 & out$log2FoldChange < 0, na.rm = TRUE), "\n")
