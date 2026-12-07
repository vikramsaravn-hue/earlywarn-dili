suppressPackageStartupMessages({ library(WGCNA) })
allowWGCNAThreads(2); set.seed(1)
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
x <- readRDS("wgcna_inputs_10h.rds"); dat <- x$dat; s <- x$sample
cat("goodSamplesGenes:", goodSamplesGenes(dat, verbose = 0)$allOK, "\n")
net <- blockwiseModules(dat, power = 16, networkType = "signed", TOMType = "signed", minModuleSize = 30,
                        mergeCutHeight = 0.25, numericLabels = TRUE, saveTOMs = FALSE, verbose = 0, maxBlockSize = 6000)
tab <- table(net$colors); cat("modules (incl grey=0):", length(tab) - 1, "| grey:", sum(net$colors == 0), "\n")
ME <- orderMEs(net$MEs)
grp <- as.numeric(s$group == "APAP")
res <- data.frame(module = colnames(ME), n = as.numeric(table(net$colors)[match(sub("ME","",colnames(ME)), names(table(net$colors)))]),
  r_group = apply(ME, 2, function(e) cor(e, grp)),
  p_group = apply(ME, 2, function(e) cor.test(e, grp)$p.value),
  r_kidney = apply(ME, 2, function(e) cor(e, s$kidney_log2_mean)))
res$p_adj <- p.adjust(res$p_group, "BH")
print(res[order(res$p_adj), ], digits = 3)
write.csv(res, "wgcna_module_group_10h.csv", row.names = FALSE)
