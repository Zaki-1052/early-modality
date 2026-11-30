# viz_sections/section_PI13_ec_hc_heatmap.R
#
# PI request #13: euchromatin/heterochromatin ratio heatmap with methylation.
# Reads the genome-wide binned signal from preprocess_ec_hc_bins.R, computes
# EC/HC ratio per replicate, and renders sorted heatmaps per condition.
#
# Prerequisite:
#   Rscript scripts/preprocess_ec_hc_bins.R \
#     --samples data/p12_h3k27_samples.tsv \
#     --output data/PI13_ec_hc_binned_signal.tsv
#
# Run:
#   Rscript viz_sections/section_PI13_ec_hc_heatmap.R

source("viz_sections/_shared_config.R")

cat("\n")
cat("================================================================\n")
cat("  Section PI13: EC/HC Ratio Heatmap with Methylation Marks\n")
cat("================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

SEC_DIR <- file.path(OUTPUT_DIR, "PI13_ec_hc_heatmap")
dir.create(SEC_DIR, recursive = TRUE, showWarnings = FALSE)

BINNED_SIGNAL_FILE <- file.path(BASE_DIR, "data/PI13_ec_hc_binned_signal.tsv")
SAMPLE_SHEET_FILE  <- file.path(BASE_DIR, "data/p12_h3k27_samples.tsv")

MIN_SIGNAL_SUM <- 0.5
MAX_HEATMAP_ROWS <- 5000
ZCLIP <- 3

# =============================================================================
# LOAD DATA
# =============================================================================

if (!file.exists(BINNED_SIGNAL_FILE))
  stop("Binned signal not found: ", BINNED_SIGNAL_FILE,
       "\nRun scripts/preprocess_ec_hc_bins.R first.")

cat("Loading binned signal...\n")
bins <- read.table(BINNED_SIGNAL_FILE, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE)
cat(sprintf("  %d bins x %d columns\n", nrow(bins), ncol(bins)))

cat("Loading sample sheet...\n")
samples <- read.table(SAMPLE_SHEET_FILE, header = TRUE, sep = "\t",
                      comment.char = "#", quote = "", colClasses = "character")

# =============================================================================
# IDENTIFY COLUMN GROUPS
# =============================================================================

replicate_ids <- unique(samples$sample_id)
conditions    <- c("Control", "Mutant")

cond_map <- setNames(samples$condition[!duplicated(samples$sample_id)],
                     samples$sample_id[!duplicated(samples$sample_id)])

# =============================================================================
# COMPUTE EC/HC RATIO PER REPLICATE
# =============================================================================

cat("\nComputing EC/HC ratio per replicate...\n")

ec_hc <- matrix(NA_real_, nrow = nrow(bins), ncol = length(replicate_ids),
                dimnames = list(NULL, replicate_ids))

for (rid in replicate_ids) {
  ac_col  <- paste0("H3K27ac_", rid)
  me3_col <- paste0("H3K27me3_", rid)

  if (!ac_col %in% names(bins))  stop("Column not found: ", ac_col)
  if (!me3_col %in% names(bins)) stop("Column not found: ", me3_col)

  ac  <- bins[[ac_col]]
  me3 <- bins[[me3_col]]
  denom <- ac + me3

  ratio <- ifelse(denom > 0, (ac - me3) / denom, NA_real_)
  ec_hc[, rid] <- ratio

  valid <- sum(!is.na(ratio))
  cat(sprintf("  %s (%s): median=%.3f, valid=%d/%d\n",
              rid, cond_map[rid],
              median(ratio, na.rm = TRUE), valid, nrow(bins)))
}

# =============================================================================
# HELPER: BUILD HEATMAP FOR ONE CONDITION
# =============================================================================

build_condition_heatmap <- function(condition_label, ec_hc_mat, bins_df,
                                    cond_map, sec_dir) {

  reps <- names(which(cond_map == condition_label))
  cond_short <- if (condition_label == "Control") "ctrl" else "mut"

  cat(sprintf("\n--- %s: %d replicates ---\n", condition_label, length(reps)))

  ec_hc_cond <- ec_hc_mat[, reps, drop = FALSE]
  colnames(ec_hc_cond) <- paste0("R.", seq_along(reps))

  mc_col  <- paste0("CG_mc_",  cond_short)
  hmc_col <- paste0("CG_hmc_", cond_short)

  if (!mc_col %in% names(bins_df)) {
    cat(sprintf("  WARNING: %s not found, skipping condition\n", mc_col))
    return(NULL)
  }

  mc_vals  <- bins_df[[mc_col]]
  hmc_vals <- bins_df[[hmc_col]]

  # --- filter ---
  ac_sum <- me3_sum <- rep(0, nrow(bins_df))
  for (rid in reps) {
    ac_sum  <- ac_sum  + bins_df[[paste0("H3K27ac_", rid)]]
    me3_sum <- me3_sum + bins_df[[paste0("H3K27me3_", rid)]]
  }
  mean_sum <- (ac_sum + me3_sum) / length(reps)

  keep <- !is.na(rowMeans(ec_hc_cond)) &
          is.finite(rowMeans(ec_hc_cond)) &
          !is.na(mc_vals) & !is.na(hmc_vals) &
          mean_sum >= MIN_SIGNAL_SUM

  cat(sprintf("  Bins after signal filter: %d / %d (%.1f%%)\n",
              sum(keep), length(keep), 100 * sum(keep) / length(keep)))

  ec_hc_filt <- ec_hc_cond[keep, , drop = FALSE]
  mc_filt    <- mc_vals[keep]
  hmc_filt   <- hmc_vals[keep]

  # --- sort by mean EC/HC ---
  mean_echc <- rowMeans(ec_hc_filt)
  sort_idx  <- order(mean_echc)

  ec_hc_sorted <- ec_hc_filt[sort_idx, , drop = FALSE]
  mc_sorted    <- mc_filt[sort_idx]
  hmc_sorted   <- hmc_filt[sort_idx]
  mean_echc_sorted <- mean_echc[sort_idx]

  # --- Spearman rho (all filtered bins) ---
  rho_mc  <- cor.test(mean_echc, mc_filt,  method = "spearman")
  rho_hmc <- cor.test(mean_echc, hmc_filt, method = "spearman")

  cat(sprintf("  Spearman rho (5mCG  vs EC/HC): %.4f (p = %.2e)\n",
              rho_mc$estimate, rho_mc$p.value))
  cat(sprintf("  Spearman rho (5hmCG vs EC/HC): %.4f (p = %.2e)\n",
              rho_hmc$estimate, rho_hmc$p.value))

  # --- subsample for heatmap ---
  n <- nrow(ec_hc_sorted)
  if (n > MAX_HEATMAP_ROWS) {
    step <- ceiling(n / MAX_HEATMAP_ROWS)
    sub_idx <- seq(1, n, by = step)
    cat(sprintf("  Subsampling: %d -> %d rows (every %d)\n",
                n, length(sub_idx), step))
  } else {
    sub_idx <- seq_len(n)
  }

  hm_mat <- cbind(
    ec_hc_sorted[sub_idx, , drop = FALSE],
    "5mCG"  = mc_sorted[sub_idx],
    "5hmCG" = hmc_sorted[sub_idx]
  )

  # --- Z-score per column, clip ---
  hm_z <- apply(hm_mat, 2, function(x) {
    mu <- mean(x, na.rm = TRUE)
    s  <- sd(x, na.rm = TRUE)
    if (s == 0) return(rep(0, length(x)))
    z <- (x - mu) / s
    pmax(pmin(z, ZCLIP), -ZCLIP)
  })

  # --- column annotation ---
  n_rep <- ncol(ec_hc_sorted)
  col_groups <- data.frame(
    mark = c(rep("EC/HC ratio", n_rep), "5mCG", "5hmCG"),
    row.names = colnames(hm_z)
  )

  rho_labels <- c(rep("", n_rep),
                  sprintf("ρ=%.3f", rho_mc$estimate),
                  sprintf("ρ=%.3f", rho_hmc$estimate))
  names(rho_labels) <- colnames(hm_z)

  annotation_colors <- list(
    mark = c("EC/HC ratio" = "#7570B3",
             "5mCG"        = COLORS$methylation[["5mC"]],
             "5hmCG"       = COLORS$methylation[["5hmC"]])
  )

  col_labels <- colnames(hm_z)
  col_labels[(n_rep + 1):(n_rep + 2)] <- paste0(
    col_labels[(n_rep + 1):(n_rep + 2)],
    "\n", rho_labels[(n_rep + 1):(n_rep + 2)]
  )

  hm_colors <- colorRampPalette(c("#4575B4", "white", "#D73027"))(100)
  breaks    <- seq(-ZCLIP, ZCLIP, length.out = 101)

  hm_call <- bquote(pheatmap(
    .(hm_z),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = FALSE,
    labels_col = .(col_labels),
    color = .(hm_colors),
    breaks = .(breaks),
    annotation_col = .(col_groups),
    annotation_colors = .(annotation_colors),
    main = .(sprintf("%s: EC/HC ratio vs methylation (%d bins, %d shown)",
                     condition_label, n, length(sub_idx))),
    fontsize = 10,
    fontsize_col = 9,
    border_color = NA
  ))

  save_multiformat_pheatmap(
    hm_call,
    file.path(sec_dir,
              sprintf("PI13a_%s_ec_hc_heatmap", tolower(condition_label))),
    width = 6, height = 10
  )

  # --- return stats for the correlation table ---
  list(
    condition   = condition_label,
    n_bins      = n,
    rho_mc      = rho_mc$estimate,
    p_mc        = rho_mc$p.value,
    rho_hmc     = rho_hmc$estimate,
    p_hmc       = rho_hmc$p.value,
    ec_hc_cond  = ec_hc_filt,
    mean_echc   = mean_echc,
    mc          = mc_filt,
    hmc         = hmc_filt
  )
}

# =============================================================================
# BUILD HEATMAPS: CTRL AND MUT
# =============================================================================

results <- list()

for (cond in conditions) {
  res <- build_condition_heatmap(cond, ec_hc, bins, cond_map, SEC_DIR)
  if (!is.null(res)) results[[cond]] <- res
}

# =============================================================================
# SPEARMAN CORRELATION TABLE
# =============================================================================

cat("\nWriting Spearman correlation table...\n")

corr_rows <- lapply(results, function(r) {
  data.frame(
    condition = r$condition,
    n_bins    = r$n_bins,
    mark      = c("5mCG", "5hmCG"),
    rho       = c(r$rho_mc, r$rho_hmc),
    p_value   = c(r$p_mc, r$p_hmc),
    stringsAsFactors = FALSE
  )
})
corr_df <- do.call(rbind, corr_rows)

corr_path <- file.path(TABLES_DIR, "PI13_spearman_correlations.tsv")
write.table(corr_df, file = corr_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  -> %s\n", corr_path))

# =============================================================================
# PROFILE PLOT: METHYLATION VS EC/HC ENRICHMENT
# =============================================================================

cat("\nBuilding profile plots...\n")

N_QUANTILE_BINS <- 100

build_profile_data <- function(res, n_qbins) {
  echc <- res$mean_echc
  mc   <- res$mc
  hmc  <- res$hmc

  qbin <- cut(echc, breaks = quantile(echc, probs = seq(0, 1, length.out = n_qbins + 1),
                                       na.rm = TRUE),
              include.lowest = TRUE, labels = FALSE)

  profile <- data.frame(
    qbin      = seq_len(n_qbins),
    echc_mean = tapply(echc, qbin, mean, na.rm = TRUE),
    mc_mean   = tapply(mc, qbin, mean, na.rm = TRUE),
    mc_se     = tapply(mc, qbin, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))),
    hmc_mean  = tapply(hmc, qbin, mean, na.rm = TRUE),
    hmc_se    = tapply(hmc, qbin, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))),
    condition = res$condition,
    stringsAsFactors = FALSE
  )
  profile
}

profile_list <- lapply(results, build_profile_data, n_qbins = N_QUANTILE_BINS)
profile_df <- do.call(rbind, profile_list)

profile_long <- rbind(
  data.frame(
    echc_mean = profile_df$echc_mean,
    meth_mean = profile_df$mc_mean,
    meth_se   = profile_df$mc_se,
    mark      = "5mCG",
    condition = profile_df$condition,
    stringsAsFactors = FALSE
  ),
  data.frame(
    echc_mean = profile_df$echc_mean,
    meth_mean = profile_df$hmc_mean,
    meth_se   = profile_df$hmc_se,
    mark      = "5hmCG",
    condition = profile_df$condition,
    stringsAsFactors = FALSE
  )
)

rho_subtitle <- paste(
  sapply(split(corr_df, corr_df$condition), function(d) {
    paste0(d$condition[1], ": ",
           paste(sprintf("%s ρ=%.3f", d$mark, d$rho), collapse = ", "))
  }),
  collapse = "   |   "
)

p_profile <- ggplot(profile_long,
                    aes(x = echc_mean, y = meth_mean, color = mark, fill = mark)) +
  geom_ribbon(aes(ymin = meth_mean - meth_se, ymax = meth_mean + meth_se),
              alpha = 0.2, linewidth = 0) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ condition) +
  scale_color_manual(values = c("5mCG"  = COLORS$methylation[["5mC"]],
                                "5hmCG" = COLORS$methylation[["5hmC"]])) +
  scale_fill_manual(values = c("5mCG"  = COLORS$methylation[["5mC"]],
                               "5hmCG" = COLORS$methylation[["5hmC"]])) +
  labs(
    x = "EC/HC enrichment  (H3K27ac − H3K27me3) / (H3K27ac + H3K27me3)",
    y = "Mean CG methylation fraction",
    color = NULL, fill = NULL,
    title = "CG methylation across the euchromatin–heterochromatin spectrum",
    subtitle = rho_subtitle
  ) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p_profile,
                        file.path(SEC_DIR, "PI13b_ec_hc_methylation_profile"),
                        width = 10, height = 5)

# =============================================================================
# REPLICATE CONCORDANCE
# =============================================================================

cat("\nBuilding replicate concordance matrices...\n")

for (cond in names(results)) {
  res <- results[[cond]]
  ec_mat <- res$ec_hc_cond

  rep_labels <- paste0("R.", seq_len(ncol(ec_mat)))
  colnames(ec_mat) <- rep_labels

  rho_mat <- cor(ec_mat, method = "spearman", use = "pairwise.complete.obs")

  concordance_colors <- colorRampPalette(brewer.pal(9, "Blues"))(100)
  concordance_breaks <- seq(
    floor(min(rho_mat, na.rm = TRUE) * 100) / 100,
    1, length.out = 101
  )

  conc_call <- bquote(pheatmap(
    .(rho_mat),
    display_numbers = TRUE,
    number_format = "%.3f",
    color = .(concordance_colors),
    breaks = .(concordance_breaks),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    main = .(sprintf("%s: EC/HC replicate concordance (Spearman)", cond)),
    fontsize = 11,
    fontsize_number = 10,
    border_color = "grey90"
  ))

  save_multiformat_pheatmap(
    conc_call,
    file.path(SEC_DIR,
              sprintf("PI13c_%s_replicate_concordance", tolower(cond))),
    width = 5, height = 5
  )
}

# =============================================================================
# SUMMARY TABLE: BIN-LEVEL EC/HC AND METHYLATION
# =============================================================================

cat("\nWriting bin-level summary...\n")

summary_rows <- lapply(results, function(r) {
  data.frame(
    condition    = r$condition,
    n_bins       = r$n_bins,
    echc_median  = median(r$mean_echc, na.rm = TRUE),
    echc_q25     = quantile(r$mean_echc, 0.25, na.rm = TRUE, names = FALSE),
    echc_q75     = quantile(r$mean_echc, 0.75, na.rm = TRUE, names = FALSE),
    mc_median    = median(r$mc, na.rm = TRUE),
    hmc_median   = median(r$hmc, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
})
summary_df <- do.call(rbind, summary_rows)

summary_path <- file.path(TABLES_DIR, "PI13_ec_hc_summary.tsv")
write.table(summary_df, file = summary_path, sep = "\t", row.names = FALSE,
            quote = FALSE)
cat(sprintf("  -> %s\n", summary_path))

cat("\n================================================================\n")
cat("  Section PI13 complete.\n")
cat(sprintf("  Plots:  %s\n", SEC_DIR))
cat(sprintf("  Tables: %s/PI13_*.tsv\n", TABLES_DIR))
cat("================================================================\n")
