# Unit tests of lib13.R on made-up data. Run by test_stage13.py, or: Rscript test_lib13.R (env dtu_r)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "../lib13.R"))
ok <- function(name, cond) { if (!isTRUE(cond)) stop("FAILED: ", name, call. = FALSE); cat("ok", name, "\n") }
group <- setNames(rep(GROUPS, each = 3), paste0("L", 1:12))

# contrasts: equal to the coefficients of ~ origin + destination + change with 0/1 indicators
o <- c(1, 1, 0, 0); d <- c(1, 0, 1, 0); ch <- c(0, 1, 1, 0)
mu <- cbind(o, d, ch) %*% c(3, 5, 7) + 11
ok("contrasts_are_the_stage11_coefficients", isTRUE(all.equal(as.numeric(crossprod(CONTRASTS, mu)), c(7, 3, 5, 2, 12))))

# filter: g1 passes; g2 has one transcript below 10%; g3 is silent in one library; g4 has too few counts in 10 libraries
cts <- rbind(g1.a = rep(60, 12), g1.b = rep(40, 12), g2.a = rep(95, 12), g2.b = rep(5, 12),
             g3.a = c(0, rep(50, 11)), g3.b = c(0, rep(50, 11)), g4.a = c(rep(9, 10), 90, 90), g4.b = rep(20, 12))
g <- sub("\\..*", "", rownames(cts))
ok("filter", identical(rownames(cts)[filter_transcripts(cts, g)], c("g1.a", "g1.b")))
cts["g4.a", 1:3] <- 12
ok("filter_three_libraries_suffice", all(filter_transcripts(cts, g)[7:8]))

# usage means are oriented A minus B
s <- matrix(rep(c(.8, .6, .4, .2), each = 3), 1, dimnames = list("x", names(group)))
dif <- vapply(colnames(CONTRASTS), function(k) { m <- side_means(s, group, CONTRASTS[, k]); m$A - m$B }, 0)
ok("side_means", isTRUE(all.equal(unname(dif), c(0, .4, .2, -.2, .2))))

s[1, 1] <- NaN; s[1, 4:6] <- NaN
v <- vapply(c("DvD", "MVvMM", "VMvVV"), function(k) { m <- side_means(s, group, CONTRASTS[, k]); m$A - m$B }, 0)
ok("side_means_missing", is.na(v[["DvD"]]) && is.na(v[["VMvVV"]]) && all.equal(v[["MVvMM"]], .2) && all.equal(side_means(s, group, CONTRASTS[, "VMvVV"])$B, .8, check.attributes = FALSE))

ok("simes", all.equal(simes(c(.01, .5, .9)), .03) && all.equal(simes(c(.04, .04)), .04) && all.equal(simes(c(NA, .2)), .2) && is.na(simes(c(NA, NA))))

# two-stage: the gene screen is Simes + BH; two-isoform genes need no transcript penalty
p <- c(1e-6, 1e-6, .5, .6, .7, NA, NA); tx <- paste0("t", 1:7); gn <- c("a", "a", "b", "b", "b", "c", "c")
r <- two_stage(p, tx, gn)
ok("two_stage_gene", isTRUE(all.equal(unname(r$gene_padj), c(2e-6, .7, NA))))
ok("two_stage_transcript", all(r$tx_padj[1:2] < .05) && all(is.na(r$tx_padj[3:7])))
ok("two_stage_no_hit", all(is.na(two_stage(c(.5, .6), c("x", "y"), c("a", "a"))$tx_padj)))

# mock labels
for (sc in names(SCHEMES)) {
  L <- mock_labels(group, sc); n <- if (length(SCHEMES[[sc]]$blocks) == 2) 162 else 9
  k <- vapply(L, paste, "", collapse = "")
  mixed <- vapply(L, function(x) all(vapply(SCHEMES[[sc]]$blocks, function(b) all(vapply(b, function(y) length(unique(group[x == y])) == 2, NA)), NA)), NA)
  same <- vapply(L, function(x) { i <- !group %in% unlist(SCHEMES[[sc]]$blocks); identical(x[i], group[i]) }, NA)
  ok(paste("mocks", sc), length(L) == n && !anyDuplicated(k) && all(mixed) && all(same) && all(vapply(L, function(x) all(table(x) == 3), NA)))
}
L <- mock_labels(group, "destination")
ok("mocks_keep_origin", all(vapply(L, function(x) all(substr(x, 1, 1) == substr(group, 1, 1)), NA)))

# planted DTU: in genes 1-30 isoform 2 is used more at destination V; genes 31-60 only change expression
set.seed(1); n <- 300; gene <- rep(sprintf("g%03d", 1:n), each = 3); tx <- paste0(gene, ".t", 1:3)
pr <- matrix(c(.5, .3, .2), 3 * n, 12); V <- group %in% c("VV", "MV")
pr[1:90, V] <- c(.2, .6, .2)
tot <- matrix(rnbinom(n * 12, mu = 800, size = 5) + 50, n, 12); tot[31:60, V] <- tot[31:60, V] * 4
m <- matrix(rpois(3 * n * 12, tot[rep(1:n, each = 3), ] * pr * rgamma(3 * n * 12, 50, 50)), 3 * n, 12, dimnames = list(tx, names(group)))
sat <- run_saturn(m, gene, group)
hit <- lapply(sat, function(r) which(two_stage(r$pval, tx, gene)$gene_padj < .05))
ok("planted_found", all(1:30 %in% hit$DvD) && all(1:30 %in% hit$VMvVV) && all(1:30 %in% hit$MVvMM))
ok("nothing_else", length(setdiff(hit$DvD, 1:30)) <= 6 && length(hit$SvC) <= 2 && length(hit$OvO) <= 2)
ok("expression_change_is_not_dtu", sum(31:60 %in% hit$DvD) <= 3)
i2 <- seq(2, 90, 3)
ok("sign_DvD_positive", all(sat$DvD$estimates[i2] > 0)); ok("sign_VMvVV_negative", all(sat$VMvVV$estimates[i2] < 0))
ok("sign_MVvMM_positive", all(sat$MVvMM$estimates[i2] > 0))
ok("DvD_is_the_mean_of_the_matched_pairs", isTRUE(all.equal(sat$DvD$estimates, (sat$MVvMM$estimates - sat$VMvVV$estimates) / 2)))
dx <- run_dexseq(m[1:300, ], gene[1:300], group)
hd <- lapply(dx, function(x) names(which(x$gene_q < .05)))
ok("dexseq", all(sprintf("g%03d", 1:30) %in% hd$DvD) && all(sprintf("g%03d", 1:30) %in% hd$VMvVV) && all(sprintf("g%03d", 1:30) %in% hd$MVvMM) &&
   length(hd$SvC) <= 3 && length(hd$OvO) <= 3)
# an interaction planted in VM only must reach VMvVV and not MVvMM
pr[] <- c(.5, .3, .2); pr[1:90, group == "VM"] <- c(.2, .6, .2)
m2 <- matrix(rpois(3 * n * 12, 800 * pr), 3 * n, 12, dimnames = dimnames(m))[1:300, ]
dx <- run_dexseq(m2, gene[1:300], group, c("VMvVV", "MVvMM"))
ok("dexseq_within_origin", sum(dx$VMvVV$gene_q < .05) >= 30 && sum(dx$MVvMM$gene_q < .05) <= 2)
