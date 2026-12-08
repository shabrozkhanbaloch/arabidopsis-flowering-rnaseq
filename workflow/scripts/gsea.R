# =============================================================================
# Ranked pathway analysis (GSEA) for each comparison (called by rule `gsea`).
#
# The gene-level tests look at genes one at a time, so a process in which many genes
# each change a little can be missed. Here every tested gene is ranked by its DESeq2
# Wald statistic (direction x confidence), and each GO biological process is tested
# for genes bunched at the top (up) or bottom (down) of the list.
#
#   gene sets: GO biological process from org.At.tair.db, with each term's child terms
#              included (GOALL), 15-500 tested genes per set
#   test:      fgsea, multilevel method (Korotkevich et al. 2021, doi:10.1101/060012),
#              one core and a fixed seed so the P values are identical on every run
#   overlap:   collapsePathways marks the "main" terms among the significant ones,
#              hiding terms that only repeat a bigger overlapping one
# =============================================================================

log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")

suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(org.At.tair.db)
  library(GO.db)
})

p <- snakemake@params
out_dir <- snakemake@output[["dir"]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(df, name) {
  write.table(df, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

dds <- readRDS(file.path(snakemake@input[["deseq"]], "dds.rds"))

# ---- Gene sets: GO biological process, child terms included ----------------------
ann <- suppressMessages(AnnotationDbi::select(org.At.tair.db, keys = rownames(dds), keytype = "TAIR",
                                              columns = c("GOALL", "ONTOLOGYALL")))
ann <- unique(ann[!is.na(ann$GOALL) & ann$ONTOLOGYALL == "BP", c("TAIR", "GOALL")])
sets <- split(ann$TAIR, ann$GOALL)
terms <- suppressMessages(AnnotationDbi::select(GO.db, keys = names(sets), columns = "TERM", keytype = "GOID"))
term_of <- setNames(terms$TERM, terms$GOID)
cat("GO biological-process terms with at least one tested gene:", length(sets), "\n")

summ <- list()
for (ct in p[["contrasts"]]) {
  res <- results(dds, contrast = c("group", ct[["test"]], ct[["reference"]]))
  stats <- res$stat
  names(stats) <- rownames(res)
  stats <- sort(stats[!is.na(stats)], decreasing = TRUE)

  set.seed(1)
  capture.output(fg <- fgseaMultilevel(sets, stats, minSize = p[["min_size"]], maxSize = p[["max_size"]],
                                       eps = 0, nproc = 1))   # capture.output: no progress bar in the log
  fg <- fg[order(fg$pval), ]
  sig <- fg[!is.na(fg$padj) & fg$padj < p[["alpha"]], ]

  # Main terms: drop significant terms that are explained by a larger, overlapping one.
  main <- character(0)
  if (nrow(sig) > 0) {
    set.seed(1)
    capture.output(cp <- collapsePathways(sig, sets, stats, pval.threshold = p[["alpha"]]))   # capture.output: keep its progress bar out of the log
    main <- cp$mainPathways
  }
  out <- data.frame(go_id = fg$pathway, term = unname(term_of[fg$pathway]), size = fg$size,
                    NES = round(fg$NES, 3), pval = signif(fg$pval, 4), padj = signif(fg$padj, 4),
                    main = fg$pathway %in% main,
                    leading_edge = vapply(fg$leadingEdge, function(g) paste(head(g, 25), collapse = ";"), ""))
  write_tsv(out, paste0(ct[["name"]], ".tsv"))
  summ[[ct[["name"]]]] <- data.frame(contrast = ct[["name"]], sets_tested = nrow(fg),
                                     significant = nrow(sig), main_terms = length(main),
                                     up = sum(sig$NES > 0), down = sum(sig$NES < 0))
  cat(ct[["name"]], ":", nrow(sig), "significant terms,", length(main), "main\n")
}
write_tsv(do.call(rbind, summ), "summary.tsv")
# Software versions. Lines that describe the computer rather than the software (operating system, library
# paths, locale, time zone) are left out, so the file is the same on every machine with the same packages.
si <- capture.output(sessionInfo())
drop <- grepl("^(Running under|Matrix products|BLAS|LAPACK|time zone|tzcode)", si)
loc <- which(si == "locale:")
if (length(loc) == 1) drop[loc:(loc + which(si[-seq_len(loc)] == "")[1])] <- TRUE   # locale block + blank line
si <- si[!drop]
si <- si[!(si == "" & c(FALSE, head(si, -1) == ""))]                                  # no double blank lines
writeLines(si, file.path(out_dir, "sessionInfo.txt"))
