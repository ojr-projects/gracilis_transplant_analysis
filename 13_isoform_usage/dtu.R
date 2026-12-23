#!/usr/bin/env Rscript
# Differential transcript usage: filter, satuRn + stageR (primary), DEXSeq (comparison), mock-label calibration.
#   dtu.R --quant DIR --tx2gene FILE --sheet FILE --outdir DIR [--threads 6] [--mocks 50] [--dex-mocks 8] [--seed 20261223]
a <- commandArgs(TRUE)
opt <- list(threads = "6", mocks = "50", `dex-mocks` = "8", seed = "20261223")
opt[sub("^--", "", a[c(TRUE, FALSE)])] <- a[c(FALSE, TRUE)]
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "lib13.R"))
threads <- as.integer(opt$threads)
out <- function(f) file.path(opt$outdir, f)
say <- function(...) message(format(Sys.time(), "[%F %T] "), sprintf(...))

group <- read_sheet(opt$sheet)
libs <- names(group)
t2g <- fread(opt$tx2gene, sep = "\t", data.table = FALSE)
q <- read_salmon(setNames(file.path(opt$quant, paste0(libs, ".quant.sf")), libs), t2g)
keep <- filter_transcripts(q$counts, q$gene)
m <- q$counts[keep, ]; gene <- q$gene[keep]; tx <- rownames(m)
s <- share(m, gene)
n_tx <- table(q$gene)
fs <- data.frame(step = c("annotation", "quantified by salmon", "of genes with >= 2 quantified transcripts", "after the filter (tested)"),
                 transcripts = c(nrow(t2g), nrow(q$counts), sum(n_tx[n_tx >= 2]), length(tx)),
                 genes = c(length(unique(t2g$gene_id)), length(n_tx), sum(n_tx >= 2), length(unique(gene))))
silent <- rowSums(gene_total(m, gene) == 0) > 0     # kept transcripts without any count in some library
fs <- rbind(fs, data.frame(step = "of these, without any count in at least one library", transcripts = sum(silent), genes = length(unique(gene[silent]))))
write_tsv(fs, out("filter_summary.tsv"))
say("%d transcripts of %d genes pass the filter", length(tx), length(unique(gene)))

# gene-level covariates of the enrichment regression
tot <- rowsum(q$counts, q$gene)
genes <- sort(unique(gene))
cov <- data.frame(gene_id = genes, n_quantified = as.integer(n_tx[genes]), n_tested = as.integer(table(gene)[genes]),
                  mean_count = rowMeans(tot[genes, ]), median_length = as.numeric(tapply(q$length[keep], gene, median)[genes]))

say("satuRn, true labels")
sat <- run_saturn(m, gene, group, workers = threads)
say("DEXSeq, true labels")
dex <- run_dexseq(m, gene, group, workers = threads)

gene_calls <- function(p) sum(two_stage(p, tx, gene)$gene_padj < ALPHA, na.rm = TRUE)
txr <- list(); gr <- list(); orient <- list(); cal <- list(); hist <- list()
for (k in colnames(CONTRASTS)) {
  r <- sat[[k]]
  st <- two_stage(r$pval, tx, gene); se <- two_stage(r$empirical_pval, tx, gene)
  sm <- side_means(s, group, CONTRASTS[, k]); d <- sm$A - sm$B
  # orientation: model log-odds against the observed difference in mean share
  ok <- !is.na(r$pval) & !is.na(d)
  sel <- ok & r$pval < 0.01
  rho <- cor(r$estimates[ok], d[ok], method = "spearman"); agree <- mean(sign(r$estimates[sel]) == sign(d[sel]))
  if (!(rho > 0.5 && agree >= 0.9)) die("%s: orientation check failed (Spearman %.3f, sign agreement %.3f)", k, rho, agree)
  orient[[k]] <- data.frame(contrast = k, transcripts = sum(ok), spearman = rho, transcripts_p01 = sum(sel), sign_agreement_p01 = agree)
  txr[[k]] <- data.frame(contrast = k, transcript_id = tx, gene_id = gene, usage_A = sm$A, usage_B = sm$B, delta_usage = d,
    log_odds_diff = r$estimates, se = r$se, df = r$df, statistic = r$t, pvalue = r$pval, padj_transcript = st$tx_padj,
    dtu_transcript = as.integer(!is.na(st$tx_padj) & st$tx_padj < ALPHA),
    pvalue_empirical_null = r$empirical_pval, padj_transcript_empirical_null = se$tx_padj, pvalue_dexseq = dex[[k]]$p)
  i <- order(gene, r$pval, -abs(d)); top <- i[!duplicated(gene[i])]; top <- top[match(genes, gene[top])]
  mx <- tapply(abs(d), gene, max)[genes]      # NA if a whole group has no share
  sig <- tapply(txr[[k]]$dtu_transcript, gene, sum)[genes]
  gr[[k]] <- data.frame(contrast = k, cov[c("gene_id", "n_tested")], pvalue = st$gene_p[genes], padj = st$gene_padj[genes],
    dtu = as.integer(!is.na(st$gene_padj[genes]) & st$gene_padj[genes] < ALPHA), n_dtu_transcripts = as.integer(sig),
    max_abs_delta_usage = as.numeric(mx), top_transcript = tx[top], top_delta_usage = d[top],
    pvalue_empirical_null = se$gene_p[genes], padj_empirical_null = se$gene_padj[genes], qvalue_dexseq = as.numeric(dex[[k]]$gene_q[genes]))
  cal[[k]] <- data.frame(contrast = k, scheme = "true", mock = 0, frac_p05 = mean(r$pval < 0.05, na.rm = TRUE),
    frac_p05_empirical_null = mean(r$empirical_pval < 0.05, na.rm = TRUE), dtu_genes = sum(gr[[k]]$dtu),
    dtu_genes_empirical_null = sum(gr[[k]]$padj_empirical_null < ALPHA, na.rm = TRUE), dexseq_genes = sum(gr[[k]]$qvalue_dexseq < ALPHA, na.rm = TRUE))
  hist[[paste(k, "true")]] <- data.frame(contrast = k, labels = "true", bin_upper = (1:20) / 20, fraction = tabulate(pmin(20, floor(r$pval * 20) + 1), 20) / sum(!is.na(r$pval)))
}
names(cov)[4:5] <- c("mean_gene_count", "median_transcript_length")
write_tsv(cov, out("gene_covariates.tsv"))
write_tsv(rbindlist(txr), out("dtu_transcripts.tsv"))
write_tsv(rbindlist(gr), out("_genes.tsv"))
write_tsv(rbindlist(orient), out("orientation_check.tsv"))
say("DTU genes, true labels: %s", paste(names(cal), vapply(cal, function(x) x$dtu_genes, 0L), collapse = ", "))

# ---- mock labels
set.seed(as.integer(opt$seed))
jobs <- list()
for (sc in names(SCHEMES)) {
  L <- mock_labels(group, sc)
  if (length(L) > as.integer(opt$mocks)) L <- L[sample(length(L), as.integer(opt$mocks))]
  jobs <- c(jobs, lapply(seq_along(L), function(i) list(scheme = sc, mock = i, group = L[[i]])))
}
write_tsv(rbindlist(lapply(jobs, function(j) data.frame(scheme = j$scheme, mock = j$mock, t(j$group)))), out("mock_labels.tsv"))
say("%d mock labellings", length(jobs))
one <- function(j) {
  ks <- SCHEMES[[j$scheme]]$contrasts
  r <- run_saturn(m, gene, j$group, ks)
  dx <- if (j$mock <= as.integer(opt$`dex-mocks`)) run_dexseq(m, gene, j$group, ks)
  rbindlist(lapply(ks, function(k) data.frame(contrast = k, scheme = j$scheme, mock = j$mock,
    frac_p05 = mean(r[[k]]$pval < 0.05, na.rm = TRUE), frac_p05_empirical_null = mean(r[[k]]$empirical_pval < 0.05, na.rm = TRUE),
    dtu_genes = gene_calls(r[[k]]$pval), dtu_genes_empirical_null = gene_calls(r[[k]]$empirical_pval),
    dexseq_genes = if (is.null(dx)) NA_integer_ else sum(dx[[k]]$gene_q < ALPHA, na.rm = TRUE),
    t(setNames(tabulate(pmin(20, floor(r[[k]]$pval * 20) + 1), 20) / sum(!is.na(r[[k]]$pval)), paste0("bin", 1:20))))))
}
res <- mclapply(jobs, one, mc.cores = threads, mc.preschedule = FALSE)
bad <- !vapply(res, is.data.frame, NA)
if (any(bad)) die("%d mock run(s) failed, first: %s", sum(bad),
  if (is.null(res[[which(bad)[1]]])) "worker killed, probably out of memory (lower THREADS)" else as.character(res[[which(bad)[1]]]))
res <- as.data.frame(rbindlist(res))
bins <- paste0("bin", 1:20)
cols <- setdiff(names(res), bins)
write_tsv(rbind(as.data.frame(rbindlist(cal))[cols], res[cols]), out("calibration_runs.tsv"))
for (k in colnames(CONTRASTS)) hist[[paste(k, "mock")]] <- data.frame(contrast = k, labels = "mock_mean", bin_upper = (1:20) / 20,
  fraction = colMeans(res[res$contrast == k, bins]))
write_tsv(rbindlist(hist), out("pvalue_histograms.tsv"))

summ <- lapply(colnames(CONTRASTS), function(k) {
  x <- res[res$contrast == k, ]; t0 <- cal[[k]]; n <- nrow(x)
  pe <- (1 + sum(x$dtu_genes >= t0$dtu_genes)) / (1 + n)
  dxm <- x$dexseq_genes[!is.na(x$dexseq_genes)]
  data.frame(contrast = k, mocks = n, frac_p05_true = t0$frac_p05, frac_p05_mock_median = median(x$frac_p05), frac_p05_mock_max = max(x$frac_p05),
    calibrated = as.integer(median(x$frac_p05) <= 0.05), dtu_genes = t0$dtu_genes, mock_median = median(x$dtu_genes), mock_max = max(x$dtu_genes),
    p_empirical = pe, supported = as.integer(t0$dtu_genes > 0 && pe <= max(0.05, 1 / (1 + n)) + 1e-12),
    false_call_share = if (t0$dtu_genes > 0) min(1, median(x$dtu_genes) / t0$dtu_genes) else NA_real_,
    dtu_genes_empirical_null = t0$dtu_genes_empirical_null, empirical_null_mock_median = median(x$dtu_genes_empirical_null),
    dexseq_genes = t0$dexseq_genes, dexseq_mocks = length(dxm), dexseq_mock_median = if (length(dxm)) median(dxm) else NA_real_,
    dexseq_mock_max = if (length(dxm)) max(dxm) else NA_integer_)
})
write_tsv(rbindlist(summ), out("calibration_summary.tsv"))

png(out("pvalue_histograms.png"), 1500, 340, res = 110)
par(mfrow = c(1, 5), mar = c(4, 4, 2, 0.5))
h <- rbindlist(hist)
for (k in colnames(CONTRASTS)) {
  y <- h[contrast == k & labels == "true"]$fraction * 20
  barplot(y, space = 0, col = "grey75", border = "white", ylim = c(0, max(h$fraction) * 20), main = k, xlab = "raw p", ylab = if (k == "SvC") "density" else "")
  lines((1:20) - 0.5, h[contrast == k & labels == "mock_mean"]$fraction * 20, col = "firebrick", lwd = 2)
  axis(1, c(0, 10, 20), c(0, 0.5, 1)); abline(h = 1, lty = 3)
}
invisible(dev.off())

v <- c("satuRn", "stageR", "DEXSeq", "tximport", "data.table")
writeLines(c(paste("R", getRversion(), sep = "\t"), paste(v, vapply(v, function(p) as.character(packageVersion(p)), ""), sep = "\t")), out("_versions.txt"))
say("done")
