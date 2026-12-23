# Shared functions of stage 13. No side effects on source() beyond loading packages.
# The design is fixed in docs/WORK_PLAN.md, stage 13, "Pre-registered design (2026-12-23)"; the constants restate it.
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(satuRn); library(stageR)
  library(DEXSeq); library(tximport); library(data.table); library(parallel)
})

ALPHA <- 0.05                        # every call is strict: adjusted p < ALPHA
ALPHA_STAGER <- ALPHA * (1 - .Machine$double.neg.eps)   # stageR screens with <= alpha; the next number below ALPHA makes that < ALPHA
MIN_DIF <- 0.1                       # only for the count reported beside the DTU genes, not part of the call
GROUPS <- c("VV", "VM", "MV", "MM")  # origin then destination
# Contrasts of the four group means (log-odds scale), Table 1 orientation: positive = larger share in A.
CONTRASTS <- cbind(SvC   = c(-1,  1,  1, -1) / 2,
                   OvO   = c( 1,  1, -1, -1) / 2,
                   DvD   = c( 1, -1,  1, -1) / 2,
                   VMvVV = c(-1,  1,  0,  0),
                   MVvMM = c( 0,  0,  1, -1))
rownames(CONTRASTS) <- GROUPS

die <- function(...) stop(sprintf(...), call. = FALSE)

# ---------------------------------------------------------------- input
read_sheet <- function(path) {
  s <- fread(path, sep = "\t", colClasses = "character")[assay == "RNA"]
  if (!all(s$group == paste0(s$origin, s$destination))) die("sample sheet: group is not origin + destination")
  if (!identical(as.integer(table(factor(s$group, GROUPS))), rep(3L, 4)) || nrow(s) != 12) die("sample sheet: expected 3 RNA libraries per group")
  setNames(s$group, s$library)
}

# counts: dtuScaledTPM; rows = transcripts, columns = names(files)
read_salmon <- function(files, tx2gene) {
  tx <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "dtuScaledTPM", tx2gene = tx2gene)
  gene <- tx2gene$gene_id[match(rownames(tx$counts), tx2gene$transcript_id)]
  if (anyNA(gene)) die("salmon transcripts missing from tx2gene")
  list(counts = tx$counts[, names(files)], tpm = tx$abundance[, names(files)],
       length = rowMeans(tx$length), gene = gene)
}

# ---------------------------------------------------------------- filter and shares
gene_total <- function(m, gene) rowsum(m, gene)[gene, , drop = FALSE]
share <- function(m, gene) m / gene_total(m, gene)      # NaN where the gene is silent

filter_transcripts <- function(m, gene, n_min = 3, min_count = 10, min_share = 0.1, min_gene = 10) {
  tot <- gene_total(m, gene)
  s <- m / pmax(tot, 1e-9)
  keep <- rowSums(m >= min_count) >= n_min & rowSums(s >= min_share) >= n_min & rowSums(tot >= min_gene) == ncol(m)
  keep & ave(as.numeric(keep), gene, FUN = sum) >= 2
}

# Mean share in A and in B. A library in which the gene's kept transcripts have no count has no share and is left out of
# its group's mean (satuRn gives it no weight either); a group without any share gives NA. Group means weighted equally (the contrast's own weights, scaled to sum 1 per side)
side_means <- function(s, group, L) {
  gm <- vapply(GROUPS, function(g) rowMeans(s[, group == g, drop = FALSE], na.rm = TRUE), numeric(nrow(s)))
  gm <- matrix(gm, nrow(s), dimnames = list(rownames(s), GROUPS))
  gm[is.nan(gm)] <- NA
  side <- function(w) drop(gm[, w > 0, drop = FALSE] %*% (w[w > 0] / sum(w)))
  list(A = side(pmax(L, 0)), B = side(pmax(-L, 0)))
}

# ---------------------------------------------------------------- multiple testing
simes <- function(p) { p <- sort(p); if (!length(p)) NA_real_ else min(1, p * length(p) / seq_along(p)) }   # sort drops NA

# Gene screen (Simes, BH) then stageR's "dtu" adjustment within passing genes.
# padj_transcript is NA for transcripts of genes that do not pass.
two_stage <- function(p, tx, gene) {
  gp <- vapply(split(p, gene), simes, 0)
  gq <- p.adjust(gp, "BH")
  out <- list(gene_p = gp, gene_padj = gq, tx_padj = setNames(rep(NA_real_, length(p)), tx))
  if (any(gq < ALPHA, na.rm = TRUE)) {
    ok <- !is.na(p) & gene %in% names(gp)[!is.na(gp)]
    st <- stageRTx(pScreen = gp[!is.na(gp)], pConfirmation = matrix(p[ok], ncol = 1, dimnames = list(tx[ok], "transcript")),
                   pScreenAdjusted = FALSE, tx2gene = data.frame(tx[ok], gene[ok]))
    st <- stageWiseAdjustment(st, method = "dtu", alpha = ALPHA_STAGER)
    a <- suppressMessages(getAdjustedPValues(st, order = FALSE, onlySignificantGenes = TRUE))
    if (!setequal(unique(a$geneID), names(gq)[which(gq < ALPHA)])) die("stageR's gene screen differs from Simes + BH")
    out$tx_padj[a$txID] <- a$transcript
  }
  out
}

# Row of each gene's top transcript, named by gene: smallest p, then larger |d|, then transcript_id. The two transcripts of a
# two-isoform gene have the same p and |d| up to rounding error of the fit (relative 1e-13), so values within `tol` count as tied.
top_transcript <- function(p, d, gene, tx, tol = 1e-9) {
  vapply(split(seq_along(p), gene), function(i) {
    if (!all(is.na(p[i]))) i <- i[which(p[i] <= min(p[i], na.rm = TRUE) * (1 + tol))]
    if (!all(is.na(d[i]))) i <- i[which(abs(d[i]) >= max(abs(d[i]), na.rm = TRUE) * (1 - tol))]
    i[order(tx[i], method = "radix")[1]]
  }, 1L)
}

# ---------------------------------------------------------------- satuRn
# One fit, ~ 0 + group; returns per contrast a data.frame aligned with the rows of m.
run_saturn <- function(m, gene, group, contrasts = colnames(CONTRASTS), workers = 1) {
  cd <- data.frame(group = factor(group, GROUPS), row.names = colnames(m))
  se <- SummarizedExperiment(list(counts = m), colData = cd,
                             rowData = data.frame(isoform_id = rownames(m), gene_id = gene))
  se <- fitDTU(se, formula = ~ 0 + group, parallel = workers > 1,
               BPPARAM = if (workers > 1) BiocParallel::MulticoreParam(workers) else BiocParallel::SerialParam(), verbose = FALSE)
  L <- CONTRASTS[, contrasts, drop = FALSE]
  rownames(L) <- paste0("group", GROUPS)
  pdf(NULL); on.exit(dev.off())                 # testDTU draws its diagnostics whatever it is told
  se <- suppressWarnings(testDTU(se, contrasts = L, diagplot1 = FALSE, diagplot2 = FALSE))
  sapply(contrasts, function(k) as.data.frame(rowData(se)[[paste0("fitDTUResult_", k)]]), simplify = FALSE)
}

# ---------------------------------------------------------------- DEXSeq (comparison)
# The same four-cell model, written once with the factorial terms and once with the two within-origin terms, so
# that every contrast is one dropped term. Dispersions are estimated once.
run_dexseq <- function(m, gene, group, contrasts = colnames(CONTRASTS), workers = 1) {
  f <- function(x) factor(as.integer(x))
  cd <- data.frame(origin = f(group %in% c("VV", "VM")), destination = f(group %in% c("VV", "MV")),
                   change = f(group %in% c("VM", "MV")), vm = f(group == "VM"), mv = f(group == "MV"), row.names = colnames(m))
  model <- function(terms) as.formula(paste("~ sample + exon +", paste0(terms, ":exon", collapse = " + ")))
  term <- c(SvC = "change", OvO = "origin", DvD = "destination", VMvVV = "vm", MVvMM = "mv")
  full <- list(factorial = c("origin", "destination", "change"), within = c("origin", "vm", "mv"))
  bp <- if (workers > 1) BiocParallel::MulticoreParam(workers) else BiocParallel::SerialParam()
  x <- round(m); storage.mode(x) <- "integer"
  suppressMessages({
    d <- DEXSeqDataSet(x, sampleData = cd, design = model(full$factorial), featureID = rownames(m), groupID = gene)
    d <- estimateSizeFactors(d)
    d <- estimateDispersions(d, formula = model(full$factorial), BPPARAM = bp, quiet = TRUE)
    sapply(contrasts, function(k) {
      ft <- if (k %in% c("VMvVV", "MVvMM")) full$within else full$factorial
      r <- DEXSeqResults(testForDEU(d, fullModel = model(ft), reducedModel = model(setdiff(ft, term[[k]])), BPPARAM = bp),
                         independentFiltering = FALSE)
      list(p = r$pvalue[match(rownames(m), r$featureID)], gene_q = perGeneQValue(r))
    }, simplify = FALSE)
  })
}

# ---------------------------------------------------------------- mock labels
# scheme -> the blocks relabelled (each a pair of groups) and the contrasts read from it
SCHEMES <- list(destination = list(blocks = list(c("VV", "VM"), c("MV", "MM")), contrasts = c("SvC", "DvD")),
                origin      = list(blocks = list(c("VV", "MV"), c("VM", "MM")), contrasts = "OvO"),
                VMvVV       = list(blocks = list(c("VM", "VV")), contrasts = "VMvVV"),
                MVvMM       = list(blocks = list(c("MV", "MM")), contrasts = "MVvMM"))

# The 9 ways, up to exchanging the two names, of splitting a block 3 + 3 so that both halves are mixed.
# The first library is always in the first half. Returns the half (TRUE = first) per library of the block.
block_splits <- function(group, block) {
  i <- which(group %in% block)
  s <- combn(6, 3)
  s <- s[, s[1, ] == 1]
  truth <- group[i] == group[i[1]]
  s <- apply(s, 2, function(k) seq_len(6) %in% k)
  s <- s[, colSums(s == truth) %in% 1:5]           # drops the true split
  list(index = i, half = s)
}

# All distinct mock labellings of a scheme. With two blocks the relative naming of the halves matters (it decides
# which mock groups are "changed"), so each pair of splits gives two; naming both blocks the other way round only
# flips the sign of every contrast.
mock_labels <- function(group, scheme) {
  b <- SCHEMES[[scheme]]$blocks
  one <- function(g, block, split, flip) {
    first <- split$half; if (flip) first <- !first
    g[split$index] <- ifelse(first, block[1], block[2]); g
  }
  sp <- lapply(b, block_splits, group = group)
  cols <- function(s) lapply(seq_len(ncol(s$half)), function(j) list(index = s$index, half = s$half[, j]))
  if (length(b) == 1) return(lapply(cols(sp[[1]]), function(s) one(group, b[[1]], s, FALSE)))
  out <- list()
  for (s1 in cols(sp[[1]])) for (s2 in cols(sp[[2]])) for (flip in c(FALSE, TRUE))
    out[[length(out) + 1]] <- one(one(group, b[[1]], s1, FALSE), b[[2]], s2, flip)
  out
}

# ---------------------------------------------------------------- output
write_tsv <- function(d, path) {
  d <- as.data.frame(d)
  num <- vapply(d, is.double, NA)
  d[num] <- lapply(d[num], signif, 6)
  fwrite(d, path, sep = "\t", na = "NA", quote = FALSE, compress = "none")
}
