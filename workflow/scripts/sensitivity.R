# =============================================================================
# Sensitivity check: do the gene calls survive correction for hidden variation?
# (called by rule `sensitivity`)
#
# Plants differ for reasons the design does not record (light at their spot on the
# shelf, time of harvest, leaf age). That shared, unrecorded variation can hide real
# changes or create false ones. Here it is estimated from the data and added to the
# model, and the results are compared with the main analysis.
#
# Method (residual factors, as in RUVr; Risso et al. 2014, doi:10.1038/nbt.2931):
#   1. variance-stabilised expression, fitted with the main design (~ block + date + group);
#   2. the residuals (what the design cannot explain) are split into their main axes (SVD);
#   3. the first k axes become extra covariates: ~ block + date + W1..Wk + group, k = 1..max_factors.
# The residual axes are uncorrelated with every design column, group included, so they
# cannot absorb a treatment effect; they only remove noise shared across genes.
# =============================================================================

log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")

suppressPackageStartupMessages(library(DESeq2))
set.seed(1)

p <- snakemake@params
out_dir <- snakemake@output[["dir"]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(df, name) {
  write.table(df, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

dds0 <- readRDS(file.path(snakemake@input[["deseq"]], "dds.rds"))
key <- unlist(p[["key_genes"]])
k_max <- p[["max_factors"]]

# ---- 1-2. Residual factors -------------------------------------------------------
vsd <- assay(vst(dds0, blind = FALSE))
X <- model.matrix(design(dds0), colData(dds0))
resid <- vsd - t(X %*% solve(crossprod(X), crossprod(X, t(vsd))))   # genes x samples
sv <- svd(scale(t(resid), center = TRUE, scale = FALSE))
share <- sv$d^2 / sum(sv$d^2)
W <- sv$u[, seq_len(k_max), drop = FALSE]
# The sign of each factor is arbitrary and can differ between maths libraries. Fix it: the gene with the
# largest loading on a factor always loads positively, so reported correlations never flip sign.
for (j in seq_len(k_max)) {
  v <- sv$v[, j]
  W[, j] <- W[, j] * sign(v[which.max(abs(v))])
}
colnames(W) <- paste0("W", seq_len(k_max))
write_tsv(data.frame(sample = colnames(dds0), W, check.names = FALSE), "factors.tsv")
cat("share of residual variance per factor:", round(share[seq_len(k_max)], 3), "\n")

# ---- 3. Refit with 0..k_max factors ------------------------------------------------
fit <- function(k) {
  d <- dds0
  if (k > 0) {
    for (j in seq_len(k)) colData(d)[[colnames(W)[j]]] <- W[, j]
    design(d) <- as.formula(paste("~ block + date +", paste(colnames(W)[seq_len(k)], collapse = " + "), "+ group"))
  }
  DESeq(d, quiet = TRUE)
}

calls <- list(); keyrows <- list(); summ <- list()
for (k in 0:k_max) {
  d <- fit(k)
  for (ct in p[["contrasts"]]) {
    con <- c("group", ct[["test"]], ct[["reference"]])
    strict <- results(d, contrast = con, lfcThreshold = p[["lfc_threshold"]], altHypothesis = "greaterAbs",
                      alpha = p[["alpha"]])
    plain <- results(d, contrast = con, alpha = p[["alpha"]])
    df <- data.frame(model = k, contrast = ct[["name"]], gene_id = rownames(plain),
                     log2FC = plain$log2FoldChange, padj = strict$padj, padj_any_change = plain$padj)
    calls[[paste(k, ct[["name"]])]] <- df
    keyrows[[paste(k, ct[["name"]])]] <- df[df$gene_id %in% key, ]
  }
}
calls <- do.call(rbind, calls)
sig <- function(x) !is.na(x) & x < p[["alpha"]]

# Compare every model with the main one (k = 0) per contrast.
for (ct in p[["contrasts"]]) {
  base <- calls[calls$model == 0 & calls$contrast == ct[["name"]], ]
  for (k in 0:k_max) {
    cur <- calls[calls$model == k & calls$contrast == ct[["name"]], ]
    stopifnot(identical(cur$gene_id, base$gene_id))
    b <- sig(base$padj_any_change); cc <- sig(cur$padj_any_change)
    summ[[paste(k, ct[["name"]])]] <- data.frame(
      contrast = ct[["name"]], hidden_factors = k,
      residual_variance_removed = round(sum(share[seq_len(k)]), 3),
      sig_2fold = sum(sig(cur$padj)), sig_any_change = sum(cc),
      kept_from_main = sum(b & cc), lost_from_main = sum(b & !cc), new = sum(cc & !b),
      lfc_spearman_vs_main = round(cor(base$log2FC, cur$log2FC, method = "spearman", use = "complete.obs"), 3))
  }
}
write_tsv(do.call(rbind, summ), "summary.tsv")
write_tsv(do.call(rbind, keyrows), "key_genes.tsv")
write_tsv(calls[sig(calls$padj_any_change), ], "significant_genes.tsv")
# Software versions. Lines that describe the computer rather than the software (operating system, library
# paths, locale, time zone) are left out, so the file is the same on every machine with the same packages.
si <- capture.output(sessionInfo())
drop <- grepl("^(Running under|Matrix products|BLAS|LAPACK|time zone|tzcode)", si)
loc <- which(si == "locale:")
if (length(loc) == 1) drop[loc:(loc + which(si[-seq_len(loc)] == "")[1])] <- TRUE   # locale block + blank line
si <- si[!drop]
si <- si[!(si == "" & c(FALSE, head(si, -1) == ""))]                                  # no double blank lines
writeLines(si, file.path(out_dir, "sessionInfo.txt"))
