# =============================================================================
# Differential expression with tximport + DESeq2 (called by rule `deseq2`).
#
# Model: ~ block + date + group
#   block = growth cohort (isolate prefix), date = sampling day, group = Col_NV / FRI_NV / FRI_V.
# Gene calls test |log2 fold change| > lfc_threshold directly
# (lfcThreshold + altHypothesis = "greaterAbs"), so the FDR applies to the
# fold-change cut-off. apeglm-shrunken fold changes are added for ranking and plots.
# =============================================================================

log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(apeglm)
})
set.seed(1)

p <- snakemake@params
out_dir <- snakemake@output[["dir"]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

write_tsv <- function(df, name) {
  write.table(df, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---- Inputs -----------------------------------------------------------------
samples <- read.delim(snakemake@input[["samples"]], comment.char = "#", stringsAsFactors = FALSE)
# Samples listed under exclude_samples in config are left out of the statistics
# (they stay in the read QC). Empty by default.
drop <- unlist(p[["exclude_samples"]])
if (length(drop)) {
  stopifnot(all(drop %in% samples$sample))
  cat("excluded samples:", drop, "\n")
  samples <- samples[!samples$sample %in% drop, ]
}
files <- file.path(p[["quant_dir"]], samples$sample, "quant.sf")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

tx2gene <- read.delim(snakemake@input[["tx2gene"]])[, c("transcript_id", "gene_id")]
genes <- read.delim(snakemake@input[["genes"]], stringsAsFactors = FALSE)

# Gene-level counts plus average transcript lengths (used by DESeq2 as offsets).
# dropInfReps: salmon was run without bootstraps, so there are no inferential replicates to import.
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "no", dropInfReps = TRUE)

coldata <- data.frame(
  row.names = samples$sample,
  group = factor(samples$group, levels = p[["group_levels"]]),
  block = factor(samples$block),
  date  = factor(gsub("-", "_", samples$date))   # R-safe level names; real dates written below
)
dds <- DESeqDataSetFromTximport(txi, coldata, design = ~ block + date + group)

# Leave out genes on excluded chromosomes (by default the mitochondrion and chloroplast): their counts
# depend on how much organelle RNA each library captured, and the nuclear genome carries copies of
# organelle DNA, so their "changes" are not reliable gene-activity changes.
skip_chr <- unlist(p[["exclude_chromosomes"]])
organelle <- rownames(dds) %in% genes$gene_id[genes$chromosome %in% skip_chr]
cat("genes on excluded chromosomes (", paste(skip_chr, collapse = ", "), "):", sum(organelle), "\n")

# Drop genes too weakly expressed to test: at least min_count reads in min_samples samples.
keep <- !organelle & rowSums(counts(dds) >= p[["min_count"]]) >= p[["min_samples"]]
cat("genes kept for testing:", sum(keep), "of", length(keep), "\n")
dds <- dds[keep, ]
dds <- DESeq(dds)
saveRDS(dds, file.path(out_dir, "dds.rds"))   # reused by the sensitivity check (rule `sensitivity`)

# ---- Matrices for plots --------------------------------------------------------
vsd <- vst(dds, blind = TRUE)   # blind: QC plots should not know the groups
write_tsv(data.frame(gene_id = rownames(vsd), assay(vsd), check.names = FALSE), "vst.tsv")
norm <- counts(dds, normalized = TRUE)
write_tsv(data.frame(gene_id = rownames(norm), norm, check.names = FALSE), "normalized_counts.tsv")
# With tximport input DESeq2 uses per-gene normalisation factors (library size x transcript length)
# instead of one size factor per sample; their geometric mean per sample is reported as a summary.
sf <- sizeFactors(dds)
if (is.null(sf)) sf <- exp(colMeans(log(normalizationFactors(dds))))
write_tsv(data.frame(sample = rownames(coldata), group = coldata$group, block = coldata$block,
                     date = samples$date, size_factor = sf), "coldata.tsv")
mc <- mcols(dds)
write_tsv(data.frame(gene_id = rownames(dds), baseMean = mc$baseMean, gene_est = mc$dispGeneEst,
                     fitted = mc$dispFit, final = mc$dispersion), "dispersion.tsv")

# Genes within `fri_window` bp of FRI may differ because of the introgressed
# chromosome segment rather than FRI itself; they are flagged, not removed.
fri <- genes[genes$gene_id == p[["fri_gene"]], ]
genes$near_FRI <- genes$chromosome == fri$chromosome &
  abs((genes$start + genes$end) / 2 - (fri$start + fri$end) / 2) <= p[["fri_window"]]
genes$near_FRI[is.na(genes$near_FRI)] <- FALSE   # genes without a position are not "near"

# ---- Contrasts ------------------------------------------------------------------
summary_rows <- list()
for (ct in p[["contrasts"]]) {
  # apeglm needs a model coefficient, so make the contrast's reference the
  # baseline level and refit the Wald test (dispersions are unchanged).
  d <- dds
  d$group <- relevel(d$group, ref = ct[["reference"]])
  d <- nbinomWaldTest(d, quiet = TRUE)
  coef <- paste0("group_", ct[["test"]], "_vs_", ct[["reference"]])

  res  <- results(d, name = coef, lfcThreshold = p[["lfc_threshold"]], altHypothesis = "greaterAbs",
                  alpha = p[["alpha"]])
  any  <- results(d, name = coef, alpha = p[["alpha"]])          # plain test: any change
  shr  <- lfcShrink(d, coef = coef, type = "apeglm", quiet = TRUE)

  df <- data.frame(gene_id = rownames(res), baseMean = res$baseMean,
                   log2FC = res$log2FoldChange, lfcSE = res$lfcSE, log2FC_shrunk = shr$log2FoldChange,
                   pvalue = res$pvalue, padj = res$padj, padj_any_change = any$padj)
  df$significant <- !is.na(df$padj) & df$padj < p[["alpha"]]
  df$direction <- ifelse(!df$significant, "ns", ifelse(df$log2FC > 0, "up", "down"))
  df <- merge(genes, df, by = "gene_id")
  df <- df[order(df$padj, -abs(df$log2FC_shrunk)), ]
  write_tsv(df, paste0(ct[["name"]], ".tsv"))

  summary_rows[[ct[["name"]]]] <- data.frame(
    contrast = ct[["name"]], test = ct[["test"]], reference = ct[["reference"]],
    genes_tested = sum(!is.na(df$padj)), up = sum(df$direction == "up"), down = sum(df$direction == "down"),
    up_near_FRI = sum(df$direction == "up" & df$near_FRI), down_near_FRI = sum(df$direction == "down" & df$near_FRI))
}
write_tsv(do.call(rbind, summary_rows), "summary.tsv")

# Software versions. Lines that describe the computer rather than the software (operating system, library
# paths, locale, time zone) are left out, so the file is the same on every machine with the same packages.
si <- capture.output(sessionInfo())
drop <- grepl("^(Running under|Matrix products|BLAS|LAPACK|time zone|tzcode)", si)
loc <- which(si == "locale:")
if (length(loc) == 1) drop[loc:(loc + which(si[-seq_len(loc)] == "")[1])] <- TRUE   # locale block + blank line
si <- si[!drop]
si <- si[!(si == "" & c(FALSE, head(si, -1) == ""))]                                  # no double blank lines
writeLines(si, file.path(out_dir, "sessionInfo.txt"))
