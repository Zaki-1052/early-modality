# scripts/preprocess_ec_hc_bins.R
#
# Genome-wide binning of per-sample H3K27ac/H3K27me3 and merged CG methylation
# bigwigs into fixed-width windows. Each bin gets the mean signal per bigwig.
#
# Writes two files:
#   --output   one row per bin: chr, start, end, then mean signal per bigwig
#   --summary  one row per bigwig: extraction stats (valid count, median, etc.)
#
# Usage (from the repo root):
#   Rscript scripts/preprocess_ec_hc_bins.R \
#     --samples data/p12_h3k27_samples.tsv \
#     --output data/PI13_ec_hc_binned_signal.tsv \
#     --bin_size 10000

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--samples", type = "character",
              help = "Sample sheet TSV: sample_id, condition, batch, replicate, mark, bigwig"),
  make_option("--output", type = "character",
              help = "Output TSV: one row per bin, columns for each bigwig"),
  make_option("--bin_size", type = "integer", default = 10000L,
              help = "Window size in bp [default: %default]"),
  make_option("--summary", type = "character", default = NULL,
              help = "Per-bigwig summary TSV [default: <output stem>_summary.tsv]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$samples)) stop("--samples is required")
if (is.null(opt$output))  stop("--output is required")
if (is.null(opt$summary)) {
  opt$summary <- sub("\\.tsv$", "_summary.tsv", opt$output)
}

cat("=== preprocess_ec_hc_bins ===\n")
cat(sprintf("  samples:  %s\n", opt$samples))
cat(sprintf("  output:   %s\n", opt$output))
cat(sprintf("  summary:  %s\n", opt$summary))
cat(sprintf("  bin size: %d bp\n", opt$bin_size))

source("viz_sections/_shared_config.R")

SAMPLE_COLUMNS <- c("sample_id", "condition", "batch", "replicate", "mark", "bigwig")
CONDITION_LEVELS <- c("Control", "Mutant")
MARK_LEVELS <- c("H3K27ac", "H3K27me3")

# =============================================================================
# SAMPLE SHEET VALIDATION
# =============================================================================

read_sample_sheet <- function(path) {
  if (!file.exists(path)) stop("Sample sheet not found: ", path)
  samples <- read.table(path, header = TRUE, sep = "\t", comment.char = "#",
                        quote = "", colClasses = "character")

  missing_cols <- setdiff(SAMPLE_COLUMNS, colnames(samples))
  if (length(missing_cols) > 0)
    stop("Missing columns: ", paste(missing_cols, collapse = ", "))

  combo <- paste(samples$sample_id, samples$mark, sep = "_")
  dups <- unique(combo[duplicated(combo)])
  if (length(dups) > 0)
    stop("Duplicate sample_id + mark: ", paste(dups, collapse = ", "))

  bad_cond <- setdiff(unique(samples$condition), CONDITION_LEVELS)
  if (length(bad_cond) > 0)
    stop("condition must be Control or Mutant; found: ",
         paste(bad_cond, collapse = ", "))

  bad_mark <- setdiff(unique(samples$mark), MARK_LEVELS)
  if (length(bad_mark) > 0)
    stop("mark must be H3K27ac or H3K27me3; found: ",
         paste(bad_mark, collapse = ", "))

  missing_bw <- samples$bigwig[!file.exists(samples$bigwig)]
  if (length(missing_bw) > 0)
    stop("Bigwig not found:\n  ", paste(missing_bw, collapse = "\n  "))

  ids_per_mark <- tapply(samples$sample_id, samples$mark, unique, simplify = FALSE)
  ids_both <- Reduce(intersect, ids_per_mark)
  all_ids <- unique(samples$sample_id)
  ids_missing <- setdiff(all_ids, ids_both)
  if (length(ids_missing) > 0)
    stop("sample_id missing a mark: ", paste(ids_missing, collapse = ", "))

  samples
}

cat("\nReading sample sheet...\n")
samples <- read_sample_sheet(opt$samples)
n_samples <- length(unique(samples$sample_id))
cat(sprintf("  %d rows: %d replicate pairs x %d marks\n",
            nrow(samples), n_samples, length(MARK_LEVELS)))
cat(sprintf("  Conditions: %s\n",
            paste(table(samples$condition[!duplicated(samples$sample_id)]),
                  names(table(samples$condition[!duplicated(samples$sample_id)])),
                  sep = " ", collapse = ", ")))

# =============================================================================
# GENOME TILING
# =============================================================================

cat(sprintf("\nTiling genome into %d bp windows...\n", opt$bin_size))

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
chr_lengths <- seqlengths(txdb)
canonical <- paste0("chr", c(1:19, "X", "Y"))
chr_lengths <- chr_lengths[intersect(canonical, names(chr_lengths))]

bins_gr <- tileGenome(chr_lengths, tilewidth = opt$bin_size,
                      cut.last.tile.in.chrom = TRUE)
cat(sprintf("  %d bins across %d chromosomes (%s .. %s)\n",
            length(bins_gr), length(chr_lengths),
            names(chr_lengths)[1], names(chr_lengths)[length(chr_lengths)]))

# =============================================================================
# SIGNAL EXTRACTION FUNCTIONS
# =============================================================================

extract_chip_signal <- function(bw_path, query_gr, label = "") {
  if (!file.exists(bw_path)) {
    cat(sprintf("  SKIP %s — not found: %s\n", label, bw_path))
    return(rep(NA_real_, length(query_gr)))
  }
  cat(sprintf("  %s (%d bins)...", label, length(query_gr)))
  bw <- rtracklayer::import.bw(bw_path, which = query_gr)
  cov <- coverage(bw, weight = "score")

  ranges_by_chr <- split(ranges(query_gr), seqnames(query_gr))
  shared_chrs <- intersect(names(cov), names(ranges_by_chr))
  v <- Views(cov[shared_chrs], ranges_by_chr[shared_chrs])
  means <- viewMeans(v)

  result <- rep(NA_real_, length(query_gr))
  chr_names <- as.character(seqnames(query_gr))
  for (chr in names(means)) {
    idx <- which(chr_names == chr)
    result[idx] <- as.numeric(means[[chr]])
  }

  n_valid <- sum(!is.na(result) & is.finite(result))
  cat(sprintf(" median=%.4f, valid=%d/%d\n",
              median(result, na.rm = TRUE), n_valid, length(result)))
  result
}

extract_meth_signal <- function(bw_path, query_gr, label = "") {
  if (!file.exists(bw_path)) {
    cat(sprintf("  SKIP %s — not found: %s\n", label, bw_path))
    return(rep(NA_real_, length(query_gr)))
  }
  cat(sprintf("  %s (%d bins)...", label, length(query_gr)))
  bw <- rtracklayer::import.bw(bw_path, which = query_gr)
  if (length(bw) == 0) {
    cat(" no signal\n")
    return(rep(NA_real_, length(query_gr)))
  }

  weighted_cov <- coverage(bw, weight = "score")
  count_cov    <- coverage(bw)

  result <- rep(NA_real_, length(query_gr))
  chr_names <- as.character(seqnames(query_gr))

  for (chr in unique(chr_names)) {
    idx <- which(chr_names == chr)
    if (!chr %in% names(weighted_cov)) next
    rgn <- ranges(query_gr[idx])
    v_weighted <- Views(weighted_cov[[chr]], rgn)
    v_count    <- Views(count_cov[[chr]], rgn)
    sum_scores <- as.numeric(viewSums(v_weighted))
    num_cpgs   <- as.numeric(viewSums(v_count))
    result[idx] <- ifelse(num_cpgs > 0, sum_scores / num_cpgs, NA_real_)
  }

  n_valid <- sum(!is.na(result) & is.finite(result))
  cat(sprintf(" median=%.4f, valid=%d/%d\n",
              median(result, na.rm = TRUE), n_valid, length(result)))
  result
}

make_summary_row <- function(source_name, type, sample_id, mark, condition,
                             batch, signal) {
  valid <- signal[!is.na(signal) & is.finite(signal)]
  data.frame(
    source    = source_name,
    type      = type,
    sample_id = sample_id,
    mark      = mark,
    condition = condition,
    batch     = batch,
    n_bins    = length(signal),
    n_valid   = length(valid),
    pct_valid = round(100 * length(valid) / length(signal), 2),
    min       = if (length(valid) > 0) min(valid) else NA_real_,
    q25       = if (length(valid) > 0) quantile(valid, 0.25, names = FALSE) else NA_real_,
    median    = if (length(valid) > 0) median(valid) else NA_real_,
    q75       = if (length(valid) > 0) quantile(valid, 0.75, names = FALSE) else NA_real_,
    max       = if (length(valid) > 0) max(valid) else NA_real_,
    mean      = if (length(valid) > 0) mean(valid) else NA_real_,
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# EXTRACT PER-SAMPLE HISTONE SIGNAL
# =============================================================================

cat("\n--- Per-sample histone signal ---\n")

histone_cols <- paste(samples$mark, samples$sample_id, sep = "_")
histone_mat <- matrix(NA_real_, nrow = length(bins_gr), ncol = nrow(samples),
                      dimnames = list(NULL, histone_cols))

summary_rows <- vector("list", nrow(samples) + 4L)
total_jobs <- nrow(samples) + 4L

for (i in seq_len(nrow(samples))) {
  col_name <- histone_cols[i]
  cat(sprintf("\n[%d/%d] %s\n", i, total_jobs, col_name))
  signal <- extract_chip_signal(samples$bigwig[i], bins_gr, label = col_name)
  histone_mat[, col_name] <- signal
  summary_rows[[i]] <- make_summary_row(
    col_name, "histone", samples$sample_id[i], samples$mark[i],
    samples$condition[i], samples$batch[i], signal
  )
}

# =============================================================================
# EXTRACT MERGED CG METHYLATION SIGNAL
# =============================================================================

cat("\n--- Merged CG methylation signal ---\n")

meth_bws <- list(
  CG_mc_ctrl  = P12_METHYLATION_BIGWIGS$cg_mc_ctrl,
  CG_mc_mut   = P12_METHYLATION_BIGWIGS$cg_mc_mut,
  CG_hmc_ctrl = P12_METHYLATION_BIGWIGS$cg_hmc_ctrl,
  CG_hmc_mut  = P12_METHYLATION_BIGWIGS$cg_hmc_mut
)

meth_mat <- matrix(NA_real_, nrow = length(bins_gr), ncol = length(meth_bws),
                   dimnames = list(NULL, names(meth_bws)))

for (j in seq_along(meth_bws)) {
  nm <- names(meth_bws)[j]
  job_idx <- nrow(samples) + j
  cat(sprintf("\n[%d/%d] %s\n", job_idx, total_jobs, nm))
  signal <- extract_meth_signal(meth_bws[[j]], bins_gr, label = nm)
  meth_mat[, nm] <- signal
  cond <- if (grepl("_ctrl$", nm)) "Control" else "Mutant"
  mark_short <- sub("^CG_", "", sub("_(ctrl|mut)$", "", nm))
  summary_rows[[job_idx]] <- make_summary_row(
    nm, "methylation", nm, mark_short, cond, "merged", signal
  )
}

# =============================================================================
# BUILD AND WRITE OUTPUT
# =============================================================================

cat("\nBuilding output table...\n")

bin_coords <- data.frame(
  chr   = as.character(seqnames(bins_gr)),
  start = start(bins_gr),
  end   = end(bins_gr),
  stringsAsFactors = FALSE
)

out <- cbind(bin_coords, as.data.frame(histone_mat), as.data.frame(meth_mat))
cat(sprintf("  %d bins x %d columns\n", nrow(out), ncol(out)))

cat(sprintf("  Writing %s ...\n", opt$output))
write.table(out, file = opt$output, sep = "\t", row.names = FALSE, quote = FALSE)

summary_df <- do.call(rbind, summary_rows)
cat(sprintf("  Writing %s ...\n", opt$summary))
write.table(summary_df, file = opt$summary, sep = "\t", row.names = FALSE,
            quote = FALSE)

cat(sprintf("\n=== Done. %d bins x %d signal columns written. ===\n",
            nrow(out), ncol(out) - 3L))
