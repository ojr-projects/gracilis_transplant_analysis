# RNA side only: per-gene expression level and flux (variability) over the 12 libraries -> outputs_raw/rna_flux.tsv.gz
# flux_total   variance of VST values over 12 libraries (biological + residual counting variance)
# flux_between mean square between the 4 groups; flux_within mean square within groups (8 df)
# Also a simulated control: same means and size factors, dispersion exactly on the mean trend, i.e. no
# gene has more or less variability than its expression level implies.  No MeDIP data are read here.
suppressPackageStartupMessages(library(DESeq2)); set.seed(1)
a <- commandArgs(trailingOnly = FALSE); here <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)])))
topic <- dirname(here); repo <- dirname(dirname(topic))
s <- read.delim(file.path(repo, "00_setup/sample_sheet.tsv")); s <- s[s$assay == "RNA", ]
x <- read.delim(file.path(repo, "04_RNAseq_counts_isoforms/results/rna_counts.tsv"), row.names = 1, check.names = FALSE)
x <- as.matrix(x[, s$library]); x <- x[rowSums(x) >= 10, ]
cd <- data.frame(group = factor(s$group, c("VV", "VM", "MV", "MM")), row.names = s$library)
stats_of <- function(x) {
  d <- DESeqDataSetFromMatrix(x, cd, ~group); d <- estimateSizeFactors(d)
  v <- assay(varianceStabilizingTransformation(d, blind = TRUE))
  gm <- sapply(levels(cd$group), function(g) rowMeans(v[, cd$group == g]))
  m <- rowMeans(v)
  msb <- 3 * rowSums((gm - m)^2) / 3; msw <- rowSums((v - gm[, as.character(cd$group)])^2) / 8
  list(d = d, v = v, out = data.frame(base = rowMeans(counts(d, normalized = TRUE)), vst_mean = m, flux_total = rowSums((v - m)^2) / 11,
       flux_between = msb, flux_within = msw,
       within_V = rowSums((v - gm[, as.character(cd$group)])[, cd$group %in% c("VV", "VM")]^2) / 4,
       within_M = rowSums((v - gm[, as.character(cd$group)])[, cd$group %in% c("MV", "MM")]^2) / 4))
}
r <- stats_of(x); o <- r$out
f <- DESeq(r$d, test = "LRT", reduced = ~1, quiet = TRUE); res <- results(f, alpha = .05)
o$lrt <- res$stat; o$lrt_p <- res$pvalue; o$lrt_padj <- res$padj
o$disp_within <- dispersions(f); o$disp_within_fit <- mcols(f)$dispFit
f1 <- r$d; design(f1) <- ~1; f1 <- estimateDispersions(f1, quiet = TRUE)
o$disp_total <- dispersions(f1); o$disp_total_fit <- mcols(f1)$dispFit
mu <- outer(o$base, sizeFactors(r$d))
sim <- matrix(rnbinom(length(mu), mu = mu, size = 1 / mcols(f1)$dispFit), nrow(mu), dimnames = dimnames(x)); storage.mode(sim) <- "integer"
z <- stats_of(sim)$out; o$sim_base <- z$base; o$sim_vst_mean <- z$vst_mean; o$sim_total <- z$flux_total; o$sim_between <- z$flux_between; o$sim_within <- z$flux_within
colnames(r$v) <- paste0("vst_", colnames(r$v))
o <- cbind(gene_id = rownames(x), o, r$v)
g <- gzfile(file.path(topic, "outputs_raw", "rna_flux.tsv.gz"), "w"); write.table(o, g, sep = "\t", quote = FALSE, row.names = FALSE); close(g)
cat("genes", nrow(o), " base>=20:", sum(o$base >= 20), " LRT padj<0.05:", sum(o$lrt_padj < .05, na.rm = TRUE), "\n")
k <- o$base >= 20; e <- cut(o$base[k], quantile(o$base[k], 0:10/10), include.lowest = TRUE)
print(data.frame(total = tapply(o$flux_total[k], e, median), between = tapply(o$flux_between[k], e, median), within = tapply(o$flux_within[k], e, median), sim_total = tapply(o$sim_total[k], e, median)))
rs <- function(a, b) round(cor(a, b, method = "spearman"), 3)
cat("rho with level: total", rs(o$flux_total[k], o$base[k]), "\nreliability within-group variance (V-origin v M-origin halves):", rs(o$within_V[k], o$within_M[k]),
    " simulated-constant-dispersion total v real total:", rs(o$sim_total[k], o$flux_total[k]), "\n between v within", rs(o$flux_between[k], o$flux_within[k]), "\n")
