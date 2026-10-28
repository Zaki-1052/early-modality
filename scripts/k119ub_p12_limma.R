# scripts/k119ub_p12_limma.R
# Per-gene H2AK119ub change (Mutant vs Control) from the P12 per-sample gene
# signal table (scripts/preprocess_k119ub_p12_gene_signal.R).
#
# For each window (gb, pr, body):
#   1. Divide each sample's values by its size factor. One factor per sample,
#      from the gb window: the median, over genes > 0 in all samples, of
#      value / the gene's geometric mean across samples.
#   2. tested = value >= --offset in at least --min-samples samples.
#   3. limma on log2(value + --offset) for tested genes:
#      lmFit with design ~ batch + condition, eBayes(trend = TRUE),
#      coefficient conditionMutant.
#   4. k119ub_class: Gained (adj.P.Val < --fdr, logFC > 0),
#      Lost (adj.P.Val < --fdr, logFC < 0), Not significant, or Not tested.
#
# Writes <output-dir>/k119ub_p12_limma_<window>.tsv, one row per gene that has
# the window: gene, tested, ctrl_mean_norm, mut_mean_norm, logFC, AveExpr, t,
# P.Value, adj.P.Val, k119ub_class.
#
# Usage (from the repo root):
#   Rscript scripts/k119ub_p12_limma.R \
#     --signal data/k119ub_p12_gene_signal_per_sample.tsv \
#     --samples data/k119ub_p12_samples.tsv \
#     --offset 0.69 --min-samples 4 --fdr 0.05 \
#     --output-dir data

suppressPackageStartupMessages({
  library(optparse)
  library(limma)
})

option_list <- list(
  make_option("--signal", type = "character",
              help = "Per-sample gene signal TSV (required)"),
  make_option("--samples", type = "character",
              help = "Sample sheet TSV with sample_id, condition, batch (required)"),
  make_option("--offset", type = "double",
              help = "Offset added before log2, in normalized score per bp (required)"),
  make_option("--min-samples", type = "integer", dest = "min_samples",
              help = "A gene is tested if value >= offset in at least this many samples (required)"),
  make_option("--fdr", type = "double",
              help = "adj.P.Val cutoff for Gained / Lost (required)"),
  make_option("--output-dir", type = "character", dest = "output_dir",
              help = "Directory for k119ub_p12_limma_<window>.tsv (required)")
)
opt <- parse_args(OptionParser(option_list = option_list))
for (arg in c("signal", "samples", "offset", "min_samples", "fdr", "output_dir")) {
  if (is.null(opt[[arg]])) stop("--", gsub("_", "-", arg), " is required")
}

WINDOWS <- c("gb", "pr", "body")
CONDITION_LEVELS <- c("Control", "Mutant")
STAT_COLUMNS <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")

#' Genes x samples matrix for one window. Rows with no window (all NA) are
#' dropped; a row with some but not all values NA stops the run.
window_matrix <- function(signal, window, sample_ids) {
  cols <- paste0(window, "_", sample_ids)
  missing <- setdiff(cols, colnames(signal))
  if (length(missing) > 0) {
    stop("Signal table lacks columns: ", paste(missing, collapse = ", "))
  }
  m <- as.matrix(signal[, cols])
  dimnames(m) <- list(signal$gene, sample_ids)
  n_na <- rowSums(is.na(m))
  if (any(n_na > 0 & n_na < ncol(m))) {
    stop(sprintf("%s: %d genes have NA in some samples only", window,
                 sum(n_na > 0 & n_na < ncol(m))))
  }
  m[n_na == 0, , drop = FALSE]
}

#' One size factor per sample: the median, over rows > 0 in every sample, of
#' value / the row's geometric mean across samples
median_ratio_factors <- function(m) {
  log_m <- log(m[rowSums(m > 0) == ncol(m), , drop = FALSE])
  exp(apply(log_m - rowMeans(log_m), 2, median))
}

#' limma results for one window of normalized values, one row per gene
fit_window <- function(norm, condition, design, offset, min_samples, fdr) {
  tested <- rowSums(norm >= offset) >= min_samples
  fit <- eBayes(lmFit(log2(norm[tested, , drop = FALSE] + offset), design), trend = TRUE)
  tt <- topTable(fit, coef = "conditionMutant", number = Inf, sort.by = "none")
  stopifnot(identical(rownames(tt), rownames(norm)[tested]))

  out <- data.frame(
    gene = rownames(norm),
    tested = tested,
    ctrl_mean_norm = rowMeans(norm[, condition == "Control", drop = FALSE]),
    mut_mean_norm = rowMeans(norm[, condition == "Mutant", drop = FALSE]),
    logFC = NA_real_, AveExpr = NA_real_, t = NA_real_,
    P.Value = NA_real_, adj.P.Val = NA_real_,
    k119ub_class = "Not tested",
    stringsAsFactors = FALSE
  )
  out[tested, STAT_COLUMNS] <- tt[, STAT_COLUMNS]
  sig <- tested & out$adj.P.Val < fdr
  out$k119ub_class[tested] <- "Not significant"
  out$k119ub_class[sig & out$logFC > 0] <- "Gained"
  out$k119ub_class[sig & out$logFC < 0] <- "Lost"
  list(table = out, df_residual = fit$df.residual[1])
}

# =============================================================================
# K119UB P12 LIMMA
# =============================================================================

cat("================================================================================\n")
cat("K119UB P12 PER-GENE LIMMA\n")
cat("================================================================================\n\n")
cat(sprintf("Signal: %s\nSamples: %s\nOffset: %g | min samples >= offset: %d | FDR: %g\n\n",
            opt$signal, opt$samples, opt$offset, opt$min_samples, opt$fdr))

signal <- read.table(opt$signal, header = TRUE, sep = "\t", quote = "",
                     stringsAsFactors = FALSE)
if (anyDuplicated(signal$gene)) stop("Signal table has duplicate genes")
samples <- read.table(opt$samples, header = TRUE, sep = "\t", comment.char = "#",
                      quote = "", colClasses = "character")
bad_conditions <- setdiff(unique(samples$condition), CONDITION_LEVELS)
if (length(bad_conditions) > 0) {
  stop("Unknown condition values: ", paste(bad_conditions, collapse = ", "))
}

condition <- factor(samples$condition, levels = CONDITION_LEVELS)
batch <- factor(samples$batch)
design <- model.matrix(~ batch + condition)
rownames(design) <- samples$sample_id
stopifnot("conditionMutant" %in% colnames(design))
cat("Design matrix:\n")
print(design)

gb_matrix <- window_matrix(signal, "gb", samples$sample_id)
size_factors <- median_ratio_factors(gb_matrix)
cat(sprintf("\nSize factors (gb, %d genes > 0 in all samples):\n",
            sum(rowSums(gb_matrix > 0) == ncol(gb_matrix))))
print(round(size_factors, 4))

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

for (window in WINDOWS) {
  norm <- sweep(window_matrix(signal, window, samples$sample_id), 2, size_factors, "/")
  res <- fit_window(norm, condition, design, opt$offset, opt$min_samples, opt$fdr)
  tab <- res$table
  tested_fc <- tab$logFC[tab$tested]

  cat(sprintf("\n--- %s ---\n", window))
  cat(sprintf("  Genes with window: %d | tested: %d | not tested: %d | residual df: %d\n",
              nrow(tab), sum(tab$tested), sum(!tab$tested), res$df_residual))
  cat(sprintf("  Gained: %d | Lost: %d | Not significant: %d (adj.P.Val < %g)\n",
              sum(tab$k119ub_class == "Gained"), sum(tab$k119ub_class == "Lost"),
              sum(tab$k119ub_class == "Not significant"), opt$fdr))
  cat(sprintf("  logFC of tested genes: median %+.4f, q25 %+.4f, q75 %+.4f\n",
              median(tested_fc), quantile(tested_fc, 0.25), quantile(tested_fc, 0.75)))

  out_file <- file.path(opt$output_dir, sprintf("k119ub_p12_limma_%s.tsv", window))
  write.table(tab, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  Saved: %s\n", out_file))
}

cat("\nK119ub P12 limma complete.\n\n")
