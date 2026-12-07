suppressPackageStartupMessages({ library(WGCNA) })
adjustedRandIndex <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  c2 <- function(x) x * (x - 1) / 2
  sij <- sum(c2(tab)); sa <- sum(c2(rowSums(tab))); sb <- sum(c2(colSums(tab)))
  e <- sa * sb / c2(n); mx <- (sa + sb) / 2
  if (mx == e) return(NA_real_)
  (sij - e) / (mx - e)
}
allowWGCNAThreads(2); set.seed(42)
setwd("/private/tmp/claude-501/s/314053933401/scratchpad/de")
x <- readRDS("wgcna_inputs_10h.rds"); dat <- x$dat; s <- x$sample
mods <- function(d) blockwiseModules(d, power = 16, networkType = "signed", TOMType = "signed", minModuleSize = 30,
          mergeCutHeight = 0.25, numericLabels = TRUE, saveTOMs = FALSE, verbose = 0, maxBlockSize = 6000)$colors
base <- mods(dat); names(base) <- colnames(dat)
B <- 50; aris <- numeric(B)
for (b in 1:B) {
  idx <- sample(nrow(dat), replace = TRUE)
  d <- dat[idx, ]
  if (length(unique(s$group[idx])) < 2) { aris[b] <- NA; next }
  cb <- mods(d); names(cb) <- colnames(dat)
  common <- names(base)[base != 0]
  aris[b] <- adjustedRandIndex(base[common], cb[common])
}
cat("bootstrap B =", B, "| valid:", sum(!is.na(aris)), "\n")
cat(sprintf("ARI median %.3f, IQR %.3f to %.3f\n", median(aris,na.rm=TRUE), quantile(aris,.25,na.rm=TRUE), quantile(aris,.75,na.rm=TRUE)))
write.csv(data.frame(boot=1:B, ARI=aris), "wgcna_10h_bootstrap_ARI.csv", row.names = FALSE)
