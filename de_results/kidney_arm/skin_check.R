suppressPackageStartupMessages({ library(tximport); library(readr); library(dplyr) })
st <- read_csv("kidney_samples.csv", show_col_types = FALSE) %>% mutate(file = file.path("kallisto_abundance_files", basename(url)))
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
txi <- tximport(setNames(st$file, st$sample_accession), type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
nm <- t2g %>% distinct(gene_id, gene_name)
genes <- c("Krt1","Krt10","Krt14","Krt5","Lor","Flg","Ivl","Krt25","Krt71")
ids <- nm$gene_id[match(genes, nm$gene_name)]
ok <- !is.na(ids)
tpm <- txi$abundance[ids[ok], , drop = FALSE]
colnames(tpm) <- st$sample_accession[match(colnames(tpm), st$sample_accession)]
df <- as.data.frame(log2(tpm + 1)); df$gene <- genes[ok]
long <- tidyr::pivot_longer(df, -gene, names_to = "sample", values_to = "log2tpm")
long <- left_join(long, st %>% select(sample_accession, group, time_h), by = c("sample" = "sample_accession"))
print(long %>% group_by(gene, time_h, group) %>% summarise(mean_log2tpm = round(mean(log2tpm), 2), .groups = "drop") %>% tidyr::pivot_wider(names_from = c(time_h, group), values_from = mean_log2tpm))
cat("genes not found:", paste(genes[!ok], collapse = ","), "\n")
