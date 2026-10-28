# scripts/preprocess_k119ub_p12_gene_signal.R
# Per-sample H2AK119ub signal for each mc_dmr gene, from the P12 bigwigs.
#
# For each sample in --samples and each gene row of mc_dmr (one row per gene,
# from viz_sections/_shared_config.R), computes the mean score per bp over three
# windows from build_gene_body_windows():
#   gb_   = gene interval (start-end)
#   pr_   = promoter, the gene's own TSS +/- TSS_THRESHOLD
#   body_ = gene interval beyond TSS + TSS_THRESHOLD (NA when has_body is FALSE)
# Base pairs with no bigwig interval count as 0 in the mean; the log prints, per
# sample and window, how many regions have any such base pairs.
# No normalization and no averaging across samples.
#
# Each bigwig is read one whole chromosome at a time. The run stops if:
#   - the sample sheet fails a check (columns, unique sample_id, files exist,
#     condition in Control/Mutant, every batch has both conditions)
#   - a gene chromosome is missing from a bigwig
#   - a window lies outside 1..chromosome length
#   - the imported intervals of a chromosome overlap each other
#
# Writes:
#   --output   one row per gene: coordinates, windows, then gb_/pr_/body_<sample_id>
#   --summary  one row per sample x window: n_regions, n_with_uncovered_bp,
#              min/q25/median/q75/max/mean of the window means
#
# Usage (from the repo root):
#   Rscript scripts/preprocess_k119ub_p12_gene_signal.R \
#     --samples data/k119ub_p12_samples.tsv \
#     --output data/k119ub_p12_gene_signal_per_sample.tsv \
#     --summary data/k119ub_p12_gene_signal_sample_summary.tsv

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--samples", type = "character",
              help = "Sample sheet TSV with sample_id, condition, batch, replicate, bigwig (required)"),
  make_option("--output", type = "character",
              help = "Per-gene output TSV (required)"),
  make_option("--summary", type = "character",
              help = "Per-sample x window summary TSV (required)")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$samples)) stop("--samples is required")
if (is.null(opt$output))  stop("--output is required")
if (is.null(opt$summary)) stop("--summary is required")

source("viz_sections/_shared_config.R")

SAMPLE_COLUMNS <- c("sample_id", "condition", "batch", "replicate", "bigwig")
CONDITION_LEVELS <- c("Control", "Mutant")
WINDOWS <- c("gb", "pr", "body")

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Read the sample sheet and stop on any failed check
read_sample_sheet <- function(path) {
  if (!file.exists(path)) stop("Sample sheet not found: ", path)
  samples <- read.table(path, header = TRUE, sep = "\t", comment.char = "#",
                        quote = "", colClasses = "character")

  missing_cols <- setdiff(SAMPLE_COLUMNS, colnames(samples))
  if (length(missing_cols) > 0) {
    stop("Sample sheet is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  dup_ids <- unique(samples$sample_id[duplicated(samples$sample_id)])
  if (length(dup_ids) > 0) {
    stop("Duplicate sample_id: ", paste(dup_ids, collapse = ", "))
  }
  bad_conditions <- setdiff(unique(samples$condition), CONDITION_LEVELS)
  if (length(bad_conditions) > 0) {
    stop("condition must be one of ", paste(CONDITION_LEVELS, collapse = ", "),
         "; found: ", paste(bad_conditions, collapse = ", "))
  }
  missing_bw <- samples$bigwig[!file.exists(samples$bigwig)]
  if (length(missing_bw) > 0) {
    stop("Bigwig not found: ", paste(missing_bw, collapse = ", "))
  }
  per_batch <- table(samples$batch, factor(samples$condition, levels = CONDITION_LEVELS))
  incomplete <- rownames(per_batch)[rowSums(per_batch == 0) > 0]
  if (length(incomplete) > 0) {
    stop("Batches without both conditions: ", paste(incomplete, collapse = ", "))
  }
  samples
}

#' Gene coordinates and window coordinates for each mc_dmr gene row.
#' body_start / body_end are NA when has_body is FALSE.
build_gene_table <- function(dmr_df) {
  win <- build_gene_body_windows(dmr_df)
  stopifnot(nrow(win) == nrow(dmr_df), identical(win$gene, dmr_df$gene))
  data.frame(
    gene = win$gene,
    chr = win$chr,
    start = as.integer(win$start),
    end = as.integer(win$end),
    strand = win$strand,
    tss = as.integer(win$tss),
    promoter_start = as.integer(win$promoter_start),
    promoter_end = as.integer(win$promoter_end),
    body_start = ifelse(win$has_body, as.integer(win$body_start), NA_integer_),
    body_end = ifelse(win$has_body, as.integer(win$body_end), NA_integer_),
    has_body = win$has_body,
    stringsAsFactors = FALSE
  )
}

#' Coordinates of one window type. row = row in the gene table.
#' gb and pr: every gene; body: genes with has_body only.
window_coords <- function(genes, window) {
  rows <- if (window == "body") which(genes$has_body) else seq_len(nrow(genes))
  starts <- switch(window,
                   gb = genes$start, pr = genes$promoter_start, body = genes$body_start,
                   stop("Unknown window: ", window))
  ends <- switch(window,
                 gb = genes$end, pr = genes$promoter_end, body = genes$body_end)
  data.frame(row = rows, gene = genes$gene[rows], chr = genes$chr[rows],
             start = starts[rows], end = ends[rows], stringsAsFactors = FALSE)
}

#' Chromosome lengths of a bigwig. Stops if a window chromosome is missing from
#' the bigwig, or a window lies outside 1..chromosome length.
check_bigwig_seqinfo <- function(bw_path, windows) {
  seqlens <- seqlengths(seqinfo(BigWigFile(bw_path)))
  chroms <- unique(unlist(lapply(windows, `[[`, "chr")))
  missing_chroms <- setdiff(chroms, names(seqlens))
  if (length(missing_chroms) > 0) {
    stop(sprintf("%s lacks chromosomes: %s", bw_path, paste(missing_chroms, collapse = ", ")))
  }
  if (anyNA(seqlens[chroms])) {
    stop(sprintf("%s has no length for: %s", bw_path,
                 paste(chroms[is.na(seqlens[chroms])], collapse = ", ")))
  }
  for (window in names(windows)) {
    w <- windows[[window]]
    outside <- which(w$start < 1 | w$end > seqlens[w$chr])
    if (length(outside) > 0) {
      first <- head(outside, 5)
      stop(sprintf("%s: %d %s windows outside 1..chromosome length (first: %s)",
                   bw_path, length(outside), window,
                   paste(sprintf("%s %s:%d-%d", w$gene[first], w$chr[first],
                                 w$start[first], w$end[first]), collapse = "; ")))
    }
  }
  seqlens
}

#' Per-bp mean score and uncovered bp for every window, one chromosome at a time.
#' The whole chromosome is imported, so no bigwig interval is imported twice.
#' Base pairs with no interval have coverage 0 and count as 0 in the mean.
compute_window_means <- function(bw_path, windows, seqlens) {
  means <- lapply(windows, function(w) rep(NA_real_, nrow(w)))
  uncovered <- lapply(windows, function(w) rep(NA_integer_, nrow(w)))
  chroms <- unique(unlist(lapply(windows, `[[`, "chr")))

  for (chrom in chroms) {
    chrom_len <- seqlens[[chrom]]
    bw <- import.bw(bw_path, which = GRanges(chrom, IRanges(1L, chrom_len)))
    bw <- bw[seqnames(bw) == chrom]
    if (!isDisjoint(bw)) {
      stop(sprintf("%s: imported intervals overlap on %s", bw_path, chrom))
    }
    score_cov <- coverage(ranges(bw), weight = bw$score, width = chrom_len)
    interval_cov <- coverage(ranges(bw), width = chrom_len)

    for (window in names(windows)) {
      w <- windows[[window]]
      idx <- which(w$chr == chrom)
      if (length(idx) == 0) next
      ir <- IRanges(w$start[idx], w$end[idx])
      means[[window]][idx] <- viewMeans(Views(score_cov, ir))
      uncovered[[window]][idx] <- as.integer(width(ir) - viewSums(Views(interval_cov, ir)))
    }
  }

  for (window in names(windows)) {
    if (anyNA(means[[window]])) {
      stop(sprintf("%s: %d %s windows have no mean", bw_path,
                   sum(is.na(means[[window]])), window))
    }
  }
  list(means = means, uncovered = uncovered)
}

#' One summary row per window for one sample (a one-row sample sheet data.frame)
summarise_sample <- function(sample, result) {
  do.call(rbind, lapply(names(result$means), function(window) {
    m <- result$means[[window]]
    q <- quantile(m, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
    data.frame(
      sample_id = sample$sample_id,
      condition = sample$condition,
      batch = sample$batch,
      window = window,
      n_regions = length(m),
      n_with_uncovered_bp = sum(result$uncovered[[window]] > 0),
      min = q[1], q25 = q[2], median = q[3], q75 = q[4], max = q[5],
      mean = mean(m),
      stringsAsFactors = FALSE
    )
  }))
}

#' Per-gene output: gene table, then one column per window x sample
#' (gb_ for all samples, then pr_, then body_). body_ is NA when has_body is FALSE.
build_output_table <- function(genes, windows, samples, results) {
  out <- genes
  for (window in WINDOWS) {
    for (i in seq_len(nrow(samples))) {
      col <- rep(NA_real_, nrow(genes))
      col[windows[[window]]$row] <- results[[i]]$means[[window]]
      out[[paste0(window, "_", samples$sample_id[i])]] <- col
    }
  }
  out
}

# =============================================================================
# K119UB P12 PER-SAMPLE GENE SIGNAL
# =============================================================================

cat("================================================================================\n")
cat("K119UB P12 PER-SAMPLE GENE SIGNAL\n")
cat("================================================================================\n\n")

samples <- read_sample_sheet(opt$samples)
cat(sprintf("Sample sheet: %s (%d samples)\n", opt$samples, nrow(samples)))
print(samples, row.names = FALSE)
cat("\n")

genes <- build_gene_table(mc_dmr)
windows <- setNames(lapply(WINDOWS, function(w) window_coords(genes, w)), WINDOWS)
cat(sprintf("mc_dmr genes: %d\n", nrow(genes)))
for (window in WINDOWS) {
  cat(sprintf("  %-4s windows: %d\n", window, nrow(windows[[window]])))
}
cat(sprintf("Chromosomes: %s\n\n", paste(unique(genes$chr), collapse = ", ")))

# Check every bigwig before reading any signal
cat("Checking bigwig chromosomes and window bounds...\n")
seqlens_by_sample <- lapply(samples$bigwig, check_bigwig_seqinfo, windows = windows)
cat("  All bigwigs pass.\n")

results <- vector("list", nrow(samples))
for (i in seq_len(nrow(samples))) {
  cat(sprintf("\n[%d/%d] %s (%s, batch %s)\n  %s\n", i, nrow(samples),
              samples$sample_id[i], samples$condition[i], samples$batch[i], samples$bigwig[i]))
  t0 <- Sys.time()
  results[[i]] <- compute_window_means(samples$bigwig[i], windows, seqlens_by_sample[[i]])
  cat(sprintf("  Done in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  for (window in WINDOWS) {
    cat(sprintf("  %-4s regions with uncovered bp: %d of %d\n", window,
                sum(results[[i]]$uncovered[[window]] > 0), nrow(windows[[window]])))
  }
}

summary_df <- do.call(rbind, lapply(seq_len(nrow(samples)), function(i) {
  summarise_sample(samples[i, ], results[[i]])
}))
summary_df <- summary_df[order(match(summary_df$window, WINDOWS)), ]

cat("\nPer-sample summary of window means (score per bp):\n")
options(width = 200)
print(summary_df, row.names = FALSE)

output_df <- build_output_table(genes, windows, samples, results)

write.table(output_df, opt$output, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nSaved: %s (%d genes, %d columns)\n", opt$output, nrow(output_df), ncol(output_df)))
write.table(summary_df, opt$summary, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s (%d rows)\n", opt$summary, nrow(summary_df)))

cat("\nK119ub P12 per-sample gene signal complete.\n\n")
