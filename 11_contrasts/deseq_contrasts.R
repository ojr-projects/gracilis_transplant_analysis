#!/usr/bin/env Rscript
# DESeq2 contrasts 1-5 (Table 1 orientation: log2FC = group A over group B) for one count matrix.
#
#   Rscript deseq_contrasts.R --counts rna_counts.tsv --assay rna --sheet sample_sheet.tsv --outdir results
#
# Options: --min-total 10   pre-filter: keep rows with total count >= this
#          --threads 8      BiocParallel workers
#          --stem-columns   counts columns are original_file_stem (e.g. 1F) not library IDs (baseline tests)
#
# Contrasts 1-3: ~ origin + destination + change on all 12 libraries (origin, destination: M reference;
#   change: Static reference). In a 2x2 this is full rank (change is the origin x destination interaction
#   in another parameterisation), so each coefficient is the average of the two matched log ratios:
#   origin = ((VV-MV)+(VM-MM))/2, destination = ((VV-VM)+(MV-MM))/2, change = ((VM+MV)-(VV+MM))/2.
# Contrasts 4-5: ~ group on all 12 libraries (primary, shared dispersion), plus 6-library subset fits
#   ~ group within origin written to <outdir>/subset_fit/ (the earlier work's approach).
# Shrinkage: lfcShrink type "normal" for every contrast (works for coef and contrast alike, fast, and
#   is what the earlier work used).
# summary fit labels (no spaces): origin+destination+change | group_12lib | group_6lib_subset
# Writes: <assay>_<contrast>.tsv (id, baseMean, log2FC, lfcSE, stat, pvalue, padj, log2FC_shrunk),
#   subset_fit/<assay>_{VMvVV,MVvMM}.tsv, <assay>_normalised_counts.tsv, <assay>_design.tsv,
#   <assay>_pca.pdf, <assay>_pca.tsv, summary_<assay>.tsv.

suppressPackageStartupMessages({ library(DESeq2); library(data.table) })

args <- commandArgs(trailingOnly = TRUE)
opt <- list(`min-total` = "10", threads = "8", `stem-columns` = FALSE)
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i])
  if (k == "stem-columns") { opt[[k]] <- TRUE; i <- i + 1 } else { opt[[k]] <- args[i + 1]; i <- i + 2 }
}
for (k in c("counts", "assay", "sheet", "outdir")) if (is.null(opt[[k]])) stop("missing --", k)
assay <- opt$assay
stopifnot(assay %in% c("rna", "mirna"))
min_total <- as.numeric(opt$`min-total`)
threads <- as.integer(opt$threads)
outdir <- opt$outdir
dir.create(file.path(outdir, "subset_fit"), recursive = TRUE, showWarnings = FALSE)
if (threads > 1) { suppressPackageStartupMessages(library(BiocParallel)); register(MulticoreParam(threads)) }
par_ <- threads > 1
# write to a temporary name and rename, so an interrupted run leaves no partial table
wtsv <- function(x, f, ...) {
  write.table(x, paste0(f, ".tmp"), sep = "\t", quote = FALSE, row.names = FALSE, ...)
  stopifnot(file.rename(paste0(f, ".tmp"), f))
}

## ------------------------------------------------------------ design from the sample sheet only
sh <- fread(opt$sheet, sep = "\t", colClasses = "character")
sh <- sh[assay == c(rna = "RNA", mirna = "miRNA")[[opt$assay]]]
stopifnot(nrow(sh) == 12, all(sh$group %in% c("VV", "VM", "MV", "MM")),
          all(sh$group == paste0(sh$origin, sh$destination)))
cd <- data.frame(
  origin      = factor(sh$origin, levels = c("M", "V")),
  destination = factor(sh$destination, levels = c("M", "V")),
  change      = factor(ifelse(sh$origin == sh$destination, "Static", "Change"), levels = c("Static", "Change")),
  group       = factor(sh$group, levels = c("VV", "VM", "MV", "MM")),
  row.names   = sh$library)
stopifnot(all(table(cd$group) == 3))

## ------------------------------------------------------------ counts: must be integer counts
ct <- fread(opt$counts, sep = "\t", header = TRUE, check.names = FALSE)
ids <- as.character(ct[[1]])
m <- as.matrix(ct[, -1, with = FALSE])
rownames(m) <- ids
if (isTRUE(opt$`stem-columns`)) {
  map <- setNames(sh$library, sh$original_file_stem)
  stopifnot(all(colnames(m) %in% names(map)))
  colnames(m) <- map[colnames(m)]
}
miss <- setdiff(rownames(cd), colnames(m))
if (length(miss)) stop("count matrix lacks libraries: ", paste(miss, collapse = ", "))
m <- m[, rownames(cd), drop = FALSE]                       # reorder to sheet order by ID
stopifnot(identical(colnames(m), rownames(cd)))
if (!is.numeric(m) || anyNA(m) || any(m < 0) || any(m != round(m)))
  stop("input is not a matrix of non-negative integer counts")
storage.mode(m) <- "integer"
if (anyDuplicated(rownames(m))) stop("duplicated ids in count matrix")
n_in <- nrow(m)
m <- m[rowSums(m) >= min_total, , drop = FALSE]
cat(sprintf("[%s] %d rows in, %d with total >= %g\n", assay, n_in, nrow(m), min_total))
wtsv(data.frame(library = rownames(cd), cd, total_count = colSums(m)), file.path(outdir, sprintf("%s_design.tsv", assay)))

## ------------------------------------------------------------ fits
X <- model.matrix(~ origin + destination + change, cd)
stopifnot(qr(X)$rank == ncol(X), ncol(X) == 4)             # full rank, 4 cells / 4 parameters
d_main <- DESeq(DESeqDataSetFromMatrix(m, cd, ~ origin + destination + change), quiet = TRUE, parallel = par_)
stopifnot(identical(resultsNames(d_main), c("Intercept", "origin_V_vs_M", "destination_V_vs_M", "change_Change_vs_Static")))
d_grp <- DESeq(DESeqDataSetFromMatrix(m, cd, ~ group), quiet = TRUE, parallel = par_)

nc <- counts(d_main, normalized = TRUE)
wtsv(data.frame(id = rownames(nc), round(nc, 3), check.names = FALSE), file.path(outdir, sprintf("%s_normalised_counts.tsv", assay)))

# group membership for the direction check (A over B)
CON <- list(
  SvC   = list(A = c("VM", "MV"), B = c("VV", "MM"), fit = "main", coef = "change_Change_vs_Static"),
  OvO   = list(A = c("VV", "VM"), B = c("MV", "MM"), fit = "main", coef = "origin_V_vs_M"),
  DvD   = list(A = c("VV", "MV"), B = c("VM", "MM"), fit = "main", coef = "destination_V_vs_M"),
  VMvVV = list(A = "VM", B = "VV", fit = "group", contrast = c("group", "VM", "VV")),
  MVvMM = list(A = "MV", B = "MM", fit = "group", contrast = c("group", "MV", "MM")))

tidy <- function(r, s) data.frame(id = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange,
  lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj, log2FC_shrunk = s$log2FoldChange)

get_res <- function(dds, cc) {
  if (!is.null(cc$coef)) {
    r <- results(dds, name = cc$coef, alpha = 0.05, parallel = par_)
    s <- lfcShrink(dds, coef = cc$coef, type = "normal", quiet = TRUE, parallel = par_)
  } else {
    r <- results(dds, contrast = cc$contrast, alpha = 0.05, parallel = par_)
    s <- lfcShrink(dds, contrast = cc$contrast, type = "normal", quiet = TRUE, parallel = par_)
  }
  stopifnot(identical(rownames(r), rownames(s)))
  tidy(r, s)
}

# Orientation guard: the A-over-B ratio of group means of normalised counts must agree with log2FC.
# Averaged on the log scale, as the model does: e.g. change = ((VM-VV)+(MV-MM))/2 in log2 units.
check_direction <- function(res, cc, nc, label) {
  g <- as.character(cd[colnames(nc), "group"])
  gm <- sapply(c("VV", "VM", "MV", "MM"), function(k) rowMeans(nc[, g == k, drop = FALSE]))
  lg <- log2(gm + 1)
  ref <- rowMeans(lg[, cc$A, drop = FALSE]) - rowMeans(lg[, cc$B, drop = FALSE])
  ref <- ref[res$id]
  ok <- !is.na(res$log2FC) & res$baseMean >= 10
  rho <- suppressWarnings(cor(res$log2FC[ok], ref[ok], method = "spearman"))
  strong <- ok & !is.na(res$padj) & res$padj < 0.05 & abs(res$log2FC) > 1 & abs(ref) > 0.5
  agree <- if (sum(strong) >= 5) mean(sign(res$log2FC[strong]) == sign(ref[strong])) else NA
  cat(sprintf("  direction check %-18s spearman(log2FC, group-mean ratio) = %.3f; sign agreement in %d strong hits = %s\n",
              label, rho, sum(strong), ifelse(is.na(agree), "NA", sprintf("%.3f", agree))))
  if (is.na(rho) || rho < 0.5 || (!is.na(agree) && agree < 0.9))
    stop("orientation check failed for ", label, ": log2FC does not follow A over B")
}

summ <- function(r, contrast, fit) data.frame(assay = assay, contrast = contrast, fit = fit,
  element = NA, labelling = NA, rows_after_prefilter = nrow(m), tested = sum(!is.na(r$pvalue)),
  p05 = sum(r$pvalue < 0.05, na.rm = TRUE), hit_rule = "padj<0.05", hits = sum(r$padj < 0.05, na.rm = TRUE),
  hits_up = sum(r$padj < 0.05 & r$log2FC > 0, na.rm = TRUE),
  hits_down = sum(r$padj < 0.05 & r$log2FC < 0, na.rm = TRUE), pair_spearman = NA)

S <- list()
for (k in names(CON)) {
  cc <- CON[[k]]
  r <- get_res(if (cc$fit == "main") d_main else d_grp, cc)
  check_direction(r, cc, nc, paste(assay, k))
  wtsv(r, file.path(outdir, sprintf("%s_%s.tsv", assay, k)))
  S[[k]] <- summ(r, k, if (cc$fit == "main") "origin+destination+change" else "group_12lib")
}

## ------------------------------------------------------------ 6-library subset fits (comparison)
for (k in c("VMvVV", "MVvMM")) {
  cc <- CON[[k]]
  keep <- cd$group %in% c(cc$A, cc$B)
  cd2 <- droplevels(cd[keep, ]); cd2$group <- relevel(cd2$group, ref = cc$B)
  m2 <- m[, keep]; m2 <- m2[rowSums(m2) >= min_total, , drop = FALSE]
  d2 <- DESeq(DESeqDataSetFromMatrix(m2, cd2, ~ group), quiet = TRUE, parallel = par_)
  cf <- sprintf("group_%s_vs_%s", cc$A, cc$B)
  stopifnot(cf %in% resultsNames(d2))
  r <- get_res(d2, list(coef = cf))
  check_direction(r, cc, counts(d2, normalized = TRUE), paste(assay, k, "subset"))
  wtsv(r, file.path(outdir, "subset_fit", sprintf("%s_%s.tsv", assay, k)))
  s <- summ(r, k, "group_6lib_subset"); s$rows_after_prefilter <- nrow(m2); S[[paste0(k, "_subset")]] <- s
}
S <- do.call(rbind, S)
wtsv(S, file.path(outdir, sprintf("summary_%s.tsv", assay)), na = "NA")
print(S[, c("contrast", "fit", "tested", "p05", "hits", "hits_up", "hits_down")], row.names = FALSE)

## ------------------------------------------------------------ VST PCA
vs <- if (nrow(m) >= 1000) vst(d_main, blind = TRUE) else varianceStabilizingTransformation(d_main, blind = TRUE)
pc <- plotPCA(vs, intgroup = "group", ntop = 500, returnData = TRUE)
pv <- round(100 * attr(pc, "percentVar"), 1)
wtsv(data.frame(library = rownames(pc), pc[, c("PC1", "PC2", "group")]), file.path(outdir, sprintf("%s_pca.tsv", assay)))
pdf(file.path(outdir, sprintf("%s_pca.pdf", assay)), width = 5.5, height = 5)
cols <- c(VV = "#1b9e77", VM = "#d95f02", MV = "#7570b3", MM = "#e7298a")
plot(pc$PC1, pc$PC2, pch = 19, col = cols[as.character(pc$group)], xlab = sprintf("PC1 (%s%%)", pv[1]),
     ylab = sprintf("PC2 (%s%%)", pv[2]), main = sprintf("%s: VST PCA, top 500 variable", assay))
text(pc$PC1, pc$PC2, sub("^[^_]+_", "", rownames(pc)), pos = 3, cex = 0.6)
legend("topright", names(cols), col = cols, pch = 19, cex = 0.8)
invisible(dev.off())
writeLines(capture.output(sessionInfo()), file.path(outdir, sprintf("sessionInfo_%s.txt", assay)))
cat("done\n")
