suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(readr); library(dplyr) })
st <- read_csv("kidney_samples.csv", show_col_types = FALSE) %>% mutate(file = file.path("kallisto_abundance_files", basename(url)))
t2g <- read_csv("tx2gene_Rnor5_Ensembl79.csv", show_col_types = FALSE)
tx2gene <- t2g %>% transmute(TXNAME = transcript_id, GENEID = gene_id) %>% distinct()
txi <- tximport(setNames(st$file, st$sample_accession), type = "kallisto", tx2gene = tx2gene, countsFromAbundance = "no")
nm <- t2g %>% distinct(gene_id, gene_name)
ids <- function(g) nm$gene_id[match(g, nm$gene_name)]
lg <- function(g) { i <- ids(g); i <- i[!is.na(i)]; colMeans(log2(txi$abundance[i, , drop = FALSE] + 1)) }
liver_score <- lg(c("Alb","Apoa1","Ttr","Ahsg","Fgb","Serpina1","Apoh","Tf"))
st$liver_score <- liver_score[st$sample_accession]
write_csv(st %>% select(sample_accession, group, time_h, liver_score), "kidney_liver_score.csv")
s <- st %>% filter(time_h == "5") %>% as.data.frame(); rownames(s) <- s$sample_accession
s$group <- factor(s$group, levels = c("Vehicle","APAP"))
sub <- list(abundance = txi$abundance[, rownames(s)], counts = txi$counts[, rownames(s)], length = txi$length[, rownames(s)], countsFromAbundance = txi$countsFromAbundance)
dds <- DESeqDataSetFromTximport(sub, colData = s, design = ~ group)
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
dds <- DESeq(dds, quiet = TRUE)
cd <- assays(dds)[["cooks"]]
per <- data.frame(sample = colnames(cd), max_cooks_frac = apply(cd, 2, function(x) mean(x > qf(0.99, 2, 6))), n_gt_thresh = apply(cd, 2, function(x) sum(x > qf(0.99, 2, 6))))
print(per)
print(s[, c("group","liver_score")])
