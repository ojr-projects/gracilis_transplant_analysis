#!/usr/bin/env Rscript
# R part of the RNA enrichment, for every contrast x source written by `rna_enrichment.py prepare`:
#   - pre-ranked GSEA with gene permutation: fgsea::fgseaMultilevel on the DESeq2 Wald statistic
#     (weight 1, two-sided "std" score, 10,000 simple permutations, then multilevel for small p-values)
#   - inter-gene correlation per set: limma::interGeneCorrelation on DESeq2 variance-stabilised counts
#     (blind = FALSE) with the contrast's stage 11 design
#
#   Rscript enrich_rna.R --counts rna_counts.tsv --sheet sample_sheet.tsv --work DIR --seed N --cores N
suppressPackageStartupMessages({ library(DESeq2); library(limma); library(fgsea); library(data.table); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
opt <- setNames(as.list(a[c(FALSE, TRUE)]), sub("^--", "", a[c(TRUE, FALSE)]))
setDTthreads(1)

# stage 11's design factors and pre-filter
sh <- fread(opt$sheet, sep = "\t", colClasses = "character")[assay == "RNA"]
cd <- data.frame(origin = factor(sh$origin, levels = c("M", "V")), destination = factor(sh$destination, levels = c("M", "V")),
                 change = factor(ifelse(sh$origin == sh$destination, "Static", "Change"), levels = c("Static", "Change")),
                 group = factor(sh$group, levels = c("VV", "VM", "MV", "MM")), row.names = sh$library)
m <- as.matrix(fread(opt$counts, sep = "\t"), rownames = 1)[, rownames(cd)]
storage.mode(m) <- "integer"
# stage 11's pre-filter: MIN_TOTAL in 11_contrasts/run.sh (default 10, used for the committed tables), passed to
# deseq_contrasts.R as --min-total. If it is changed there, change it here.
m <- m[rowSums(m) >= 10, ]
designs <- list(main = ~ origin + destination + change, group = ~ group)
Y <- lapply(designs, function(f) assay(varianceStabilizingTransformation(DESeqDataSetFromMatrix(m, cd, f), blind = FALSE)))
X <- lapply(designs, model.matrix, data = cd)
stopifnot(vapply(X, function(x) qr(x)$rank == ncol(x), TRUE))
df_residual <- vapply(X, function(x) nrow(x) - ncol(x), 0L)       # read by rna_enrichment.py finish

jobs <- CJ(contrast = c("SvC", "OvO", "DvD", "VMvVV", "MVvMM"), source = c("GO", "KEGG", "COG", "Pfam"), sorted = FALSE)
run <- function(i) {
  key <- file.path(opt$work, paste(jobs$contrast[i], jobs$source[i], sep = "."))
  st <- fread(paste0(key, ".stat.tsv")); st <- setNames(st$stat, st$id)
  mem <- fread(paste0(key, ".members.tsv")); sets <- split(mem$id, mem$set_id)
  set.seed(as.integer(opt$seed) + i)
  g <- fgseaMultilevel(sets, st, minSize = 1, maxSize = Inf, eps = 1e-50, gseaParam = 1, nPermSimple = 10000,
                       BPPARAM = BiocParallel::SerialParam())
  d <- if (jobs$contrast[i] %in% c("VMvVV", "MVvMM")) "group" else "main"
  y <- Y[[d]][names(st), ]
  cr <- vapply(sets[g$pathway], function(s) interGeneCorrelation(y[s, ], X[[d]])$correlation, 0)
  stopifnot(!anyNA(cr), nrow(g) == length(sets))
  fwrite(data.table(set_id = g$pathway, size = g$size, ES = g$ES, NES = g$NES, pval = g$pval, correlation = cr,
                    df_residual = df_residual[[d]]),
         paste0(key, ".r.tsv"), sep = "\t", na = "NA", quote = FALSE)
  sprintf("%s %s: %d sets, %d without a GSEA p-value", jobs$contrast[i], jobs$source[i], length(sets), sum(is.na(g$pval)))
}
r <- mclapply(seq_len(nrow(jobs)), run, mc.cores = as.integer(opt$cores), mc.preschedule = FALSE)
bad <- vapply(r, function(x) is.null(x) || inherits(x, "try-error"), TRUE)      # NULL: the worker was killed
if (any(bad)) {
  i <- which(bad)[1]
  stop("job failed (", jobs$contrast[i], " ", jobs$source[i], "): ", if (is.null(r[[i]])) "worker killed" else r[[i]])
}
writeLines(unlist(r))
writeLines(c(R.version.string, sprintf("%s %s", c("DESeq2", "limma", "fgsea", "data.table"),
  vapply(c("DESeq2", "limma", "fgsea", "data.table"), function(p) as.character(packageVersion(p)), ""))),
  file.path(opt$work, "r_versions.txt"))
