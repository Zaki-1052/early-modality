# scripts/verify/probe_bigwig_intervals.R
# Prints the raw intervals and scores of one or more bigwigs in one region, and
# the value that pub_browser.R's `sparse: true` binning computes for the region.
#
# pub_browser.R sparse binning (import_bigwig_binned): per bin,
#   sum(score x bp covered) / (bp covered by any interval)
# so intervals that span non-CpG bases (or zero-score intervals) lower the value.
#
# For each bigwig this prints:
#   - interval count, interval width counts, score summary, max score
#   - zero-score intervals and the bp they cover
#   - sparse_value = sum(score * width) / sum(width)  (pub_browser.R sparse value)
#   - mean_score_per_interval = mean(score)           (unweighted)
#   - mean_score_nonzero = mean(score[score > 0])
#   - the first --n-show intervals
# and writes one summary row per bigwig to <out-dir>/bigwig_interval_summary.tsv.
#
# Usage (from the repo root):
#   Rscript scripts/verify/probe_bigwig_intervals.R \
#     --region chr7:96500000-96505000 \
#     --bigwig /path/a.bw --bigwig /path/b.bw \
#     --out-dir scripts/verify/output/probe_bigwig_intervals_<timestamp>

suppressPackageStartupMessages({
  library(optparse)
  library(rtracklayer)
  library(GenomicRanges)
})

option_list <- list(
  make_option("--region", type = "character",
              help = "Region as chr:start-end (required)"),
  make_option("--bigwig", type = "character", action = "append",
              help = "Bigwig path (repeat for several files; required)"),
  make_option("--out-dir", type = "character", dest = "out_dir",
              help = "Directory for bigwig_interval_summary.tsv (required; created)"),
  make_option("--n-show", type = "integer", default = 15L, dest = "n_show",
              help = "Number of intervals to print per bigwig [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$region))  stop("--region is required")
if (is.null(opt$bigwig))  stop("--bigwig is required (at least one)")
if (is.null(opt$out_dir)) stop("--out-dir is required")

parse_region <- function(region) {
  m <- regmatches(region, regexec("^([^:]+):([0-9]+)-([0-9]+)$", gsub(",", "", region)))[[1]]
  if (length(m) != 4) stop("--region must be chr:start-end, got: ", region)
  GRanges(seqnames = m[2], ranges = IRanges(as.integer(m[3]), as.integer(m[4])))
}

region_gr <- parse_region(opt$region)
missing <- opt$bigwig[!file.exists(opt$bigwig)]
if (length(missing) > 0) stop("Bigwig not found: ", paste(missing, collapse = ", "))

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("Region: %s (%d bp)\n", opt$region, width(region_gr)))
cat(sprintf("Output: %s\n\n", opt$out_dir))

summarise_bigwig <- function(bw_path) {
  bw <- rtracklayer::import.bw(bw_path, which = region_gr)
  w <- width(bw)
  s <- bw$score

  cat("================================================================\n")
  cat(sprintf("%s\n", bw_path))
  cat("================================================================\n")
  cat(sprintf("  Intervals in region: %d\n", length(bw)))
  if (length(bw) == 0) {
    return(data.frame(bigwig = bw_path, n_intervals = 0))
  }
  cat(sprintf("  bp covered by intervals: %d of %d (%.1f%%)\n",
              sum(w), width(region_gr), 100 * sum(w) / width(region_gr)))
  width_counts <- table(cut(w, breaks = c(0, 1, 2, 10, 100, 1000, Inf),
                            labels = c("1", "2", "3-10", "11-100", "101-1000", ">1000")))
  cat("  Interval width counts:\n")
  print(width_counts)
  cat("  Score summary:\n")
  print(summary(s))
  n_zero <- sum(s == 0)
  cat(sprintf("  Zero-score intervals: %d (%.1f%%), covering %d bp\n",
              n_zero, 100 * n_zero / length(s), sum(w[s == 0])))

  sparse_value <- sum(s * w) / sum(w)
  mean_score <- mean(s)
  mean_nonzero <- if (any(s > 0)) mean(s[s > 0]) else NA_real_
  cat(sprintf("  sparse_value (pub_browser.R sparse, whole region): %.6f\n", sparse_value))
  cat(sprintf("  mean_score_per_interval: %.6f\n", mean_score))
  cat(sprintf("  mean_score_nonzero: %.6f\n", mean_nonzero))

  cat(sprintf("  First %d intervals:\n", min(opt$n_show, length(bw))))
  print(head(data.frame(chr = as.character(seqnames(bw)), start = start(bw),
                        end = end(bw), width = w, score = s), opt$n_show))
  cat("\n")

  data.frame(
    bigwig = bw_path,
    n_intervals = length(bw),
    bp_covered = sum(w),
    n_width_1 = sum(w == 1),
    n_width_2 = sum(w == 2),
    n_width_gt_2 = sum(w > 2),
    max_width = max(w),
    min_score = min(s),
    max_score = max(s),
    n_zero_score = n_zero,
    bp_zero_score = sum(w[s == 0]),
    sparse_value = sparse_value,
    mean_score_per_interval = mean_score,
    mean_score_nonzero = mean_nonzero,
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, lapply(opt$bigwig, summarise_bigwig))
summary_df$region <- opt$region

out_file <- file.path(opt$out_dir, "bigwig_interval_summary.tsv")
write.table(summary_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s\n", out_file))
