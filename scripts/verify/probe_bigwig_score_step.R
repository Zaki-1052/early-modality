# scripts/verify/probe_bigwig_score_step.R
# Checks whether every positive score in a bigwig equals round(k * step, --decimals)
# for a whole number k and one step per file. For each bigwig, imports one whole
# chromosome and tests the distinct positive scores in increasing order. The
# smallest score is taken as k = 1. Each score x, with k = round(x / current step),
# narrows the step range to [(x - h) / k, (x + h) / k], h = half of the last
# decimal place. If the range becomes empty, no single step fits.
# Prints and writes per bigwig:
#   - interval count, positive-score count, distinct positive scores
#   - max_dev_from_decimals = largest |score - round(score, --decimals)|
#     (checks that the scores are stored with --decimals decimals)
#   - fits_one_step, step_low, step_high (the range after the last score tested)
#   - n_distinct_checked, and misfit_score / misfit_k (the first score that
#     leaves no step; NA when all fit)
#   - max_k = the largest score / step midpoint
#   - the 10 smallest distinct positive scores and their ratios to the step midpoint
# One row per bigwig goes to <out-base>/run_<n>/bigwig_score_step_summary.tsv,
# where run_<n> is the next free run number under --out-base. The path is printed.
# Stops if the imported intervals of a file overlap each other.
#
# Usage (from the repo root):
#   Rscript scripts/verify/probe_bigwig_score_step.R \
#     --chrom chr19 \
#     --bigwig /path/a.bw --bigwig /path/b.bw \
#     --out-base scripts/verify/output/probe_bigwig_score_step

suppressPackageStartupMessages({
  library(optparse)
  library(rtracklayer)
  library(GenomicRanges)
})

option_list <- list(
  make_option("--chrom", type = "character",
              help = "Chromosome to import whole, e.g. chr19 (required)"),
  make_option("--bigwig", type = "character", action = "append",
              help = "Bigwig path (repeat for several files; required)"),
  make_option("--out-base", type = "character", dest = "out_base",
              help = "Base directory named for the probe (required); each run writes to the next free run_<n> under it"),
  make_option("--decimals", type = "integer", default = 2L,
              help = "Decimal places the scores are stored with [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$chrom))    stop("--chrom is required")
if (is.null(opt$bigwig))   stop("--bigwig is required (at least one)")
if (is.null(opt$out_base)) stop("--out-base is required")

#' Next free run directory under base: run_1, run_2, ...
next_run_dir <- function(base) {
  existing <- list.files(base, pattern = "^run_[0-9]+$")
  n <- if (length(existing) == 0) 1L else max(as.integer(sub("^run_", "", existing))) + 1L
  file.path(base, paste0("run_", n))
}

#' GRanges covering the whole chromosome, with the length from the bigwig's own seqinfo
whole_chrom_range <- function(bw_path, chrom) {
  seqlens <- seqlengths(seqinfo(BigWigFile(bw_path)))
  if (!chrom %in% names(seqlens)) stop(sprintf("%s is not in %s", chrom, bw_path))
  GRanges(chrom, IRanges(1L, seqlens[[chrom]]))
}

missing <- opt$bigwig[!file.exists(opt$bigwig)]
if (length(missing) > 0) stop("Bigwig not found: ", paste(missing, collapse = ", "))

dir.create(opt$out_base, recursive = TRUE, showWarnings = FALSE)
out_dir <- next_run_dir(opt$out_base)
dir.create(out_dir)
cat(sprintf("Chromosome: %s\n", opt$chrom))
cat(sprintf("Decimals: %d\n", opt$decimals))
cat(sprintf("Output: %s\n\n", out_dir))

#' Step range [step_low, step_high] such that every value equals round(k * step)
#' at half-width h, for whole k, with values[1] as k = 1. Values are taken in
#' increasing order. Stops at the first value that leaves no step.
fit_rounded_step <- function(values, h) {
  lo <- values[1] - h
  hi <- values[1] + h
  for (i in seq_along(values)[-1]) {
    x <- values[i]
    k <- round(x / ((lo + hi) / 2))
    new_lo <- max(lo, (x - h) / k)
    new_hi <- min(hi, (x + h) / k)
    if (new_lo > new_hi) {
      return(list(fits = FALSE, step_low = lo, step_high = hi, n_checked = i - 1L,
                  misfit_score = x, misfit_k = k))
    }
    lo <- new_lo
    hi <- new_hi
  }
  list(fits = TRUE, step_low = lo, step_high = hi, n_checked = length(values),
       misfit_score = NA_real_, misfit_k = NA_real_)
}

summarise_score_step <- function(bw_path) {
  bw <- import.bw(bw_path, which = whole_chrom_range(bw_path, opt$chrom))
  if (!isDisjoint(bw)) stop(sprintf("Imported intervals overlap in %s", bw_path))
  s <- bw$score
  pos <- s[s > 0]
  if (length(pos) == 0) stop(sprintf("No positive scores on %s in %s", opt$chrom, bw_path))

  max_dev <- max(abs(pos - round(pos, opt$decimals)))
  values <- sort(unique(round(pos, opt$decimals)))
  fit <- fit_rounded_step(values, h = 0.5 * 10^-opt$decimals)
  step_mid <- (fit$step_low + fit$step_high) / 2
  smallest <- head(values, 10)

  cat("================================================================\n")
  cat(sprintf("%s\n", bw_path))
  cat("================================================================\n")
  cat(sprintf("  Intervals on %s: %d\n", opt$chrom, length(bw)))
  cat(sprintf("  Positive-score intervals: %d (%d distinct scores)\n", length(pos), length(values)))
  cat(sprintf("  max_dev_from_decimals: %.2e\n", max_dev))
  cat(sprintf("  fits_one_step: %s\n", fit$fits))
  cat(sprintf("  step range: [%.7f, %.7f]\n", fit$step_low, fit$step_high))
  cat(sprintf("  distinct scores checked: %d of %d\n", fit$n_checked, length(values)))
  if (!fit$fits) {
    cat(sprintf("  first misfit: score %.2f at k = %d\n", fit$misfit_score, as.integer(fit$misfit_k)))
  }
  cat(sprintf("  max_k: %.1f\n", max(values) / step_mid))
  cat("  Smallest distinct positive scores (score, score / step midpoint):\n")
  print(data.frame(score = sprintf("%.2f", smallest), ratio = sprintf("%.4f", smallest / step_mid)),
        row.names = FALSE)
  cat("\n")

  data.frame(
    bigwig = bw_path,
    chrom = opt$chrom,
    n_intervals = length(bw),
    n_positive = length(pos),
    n_distinct_positive = length(values),
    max_dev_from_decimals = max_dev,
    fits_one_step = fit$fits,
    step_low = fit$step_low,
    step_high = fit$step_high,
    n_distinct_checked = fit$n_checked,
    misfit_score = fit$misfit_score,
    misfit_k = fit$misfit_k,
    max_k = max(values) / step_mid,
    smallest_scores = paste(sprintf("%.2f", smallest), collapse = ","),
    smallest_ratios = paste(sprintf("%.4f", smallest / step_mid), collapse = ","),
    decimals = opt$decimals,
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, lapply(opt$bigwig, summarise_score_step))

out_file <- file.path(out_dir, "bigwig_score_step_summary.tsv")
write.table(summary_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s\n", out_file))
