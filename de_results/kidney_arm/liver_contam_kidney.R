suppressPackageStartupMessages({ library(tximport); library(readr); library(dplyr) })
st <- read_csv("kidney_samples.csv", show_col_types = FALSE) %>% mutate(file = file.path("kallisto_abundance_files", basename(url)))
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
txi <- tximport(setNames(st$file, st$sample_accession), type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
tpm <- txi$abundance
nm <- t2g %>% distinct(gene_id, gene_name)
liver <- c("Alb","Apoa1","Ttr","Ahsg","Fgb","Serpina1","Apoh","Tf")
kid <- c("Kap","Umod","Slc34a1","Lrp2","Slc12a1","Cdh16")
ids <- function(g) nm$gene_id[match(g, nm$gene_name)]
lv <- colMeans(log2(tpm[ids(liver)[!is.na(ids(liver))], ] + 1))
kv <- colMeans(log2(tpm[ids(kid)[!is.na(ids(kid))], ] + 1))
st$liver_score <- lv[st$sample_accession]; st$kidney_score <- kv[st$sample_accession]
print(st %>% group_by(time_h, group) %>% summarise(liver_mean = round(mean(liver_score),2), liver_sd = round(sd(liver_score),2), kidney_mean = round(mean(kidney_score),2), .groups = "drop"))
