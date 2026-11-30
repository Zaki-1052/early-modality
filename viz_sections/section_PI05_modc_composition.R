# viz_sections/section_PI05_modc_composition.R
# PI analysis request #5: Genome-wide 1 kb bin modC composition (Mellen-style)
#
# At each total CG modification level (X-axis, 0-100%), what fraction of that
# modification is 5mCG vs 5hmCG (Y-axis). The Mellen prediction: high-modC
# bins are dominated by 5mCG, while 5hmCG contributes a larger share at
# low-modC bins.
#
# CG context only — no P12 non-CG data exists.
#
# Input:
#   hpc/outputs/tiled_bins/CG_1kb_bins.tsv.gz  (1 kb genome windows, raw counts)
#
# Panels:
#   PI05a  Stacked area composition (ctrl | mut)
#   PI05b  Marginal histogram of 1 kb windows by modC level
#
# Tables:
#   PI05_modc_composition_fractions.tsv
#
# Run from the repo root:
#   Rscript viz_sections/section_PI05_modc_composition.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages(library(data.table))

# =============================================================================
# CONFIGURATION
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("PI ITEM 5: GENOME-WIDE 1 KB BIN modC COMPOSITION (MELLEN-STYLE)\n")
cat("========================================================================\n\n")

SEC_DIR <- file.path(OUTPUT_DIR, "PI05_modc_composition")
dir.create(SEC_DIR, recursive = TRUE, showWarnings = FALSE)

BIN_FILE <- file.path(BASE_DIR, "hpc/outputs/tiled_bins/CG_1kb_bins.tsv.gz")
stopifnot(file.exists(BIN_FILE))

MIN_TOTAL_C     <- 20L    # pooled reads per 1 kb window
MIN_WINDOWS_BIN <- 100L   # windows per modC-level bin
N_MODC_BINS     <- 100L   # 1% increments

COMP_COLORS <- c("5mCG"      = COLORS$methylation[["5mC"]],
                 "Uncertain"  = "grey60",
                 "5hmCG"      = COLORS$methylation[["5hmC"]])

COMP_LEVELS <- c("5mCG", "Uncertain", "5hmCG")

ctrl_ids <- SAMPLES$sample_id[SAMPLES$condition == "Control"]
mut_ids  <- SAMPLES$sample_id[SAMPLES$condition == "Mutant"]

# =============================================================================
# STEP 1: READ 1 KB BIN DATA
# =============================================================================

cat("--- Step 1: Reading 1 kb bin data ---\n")

bins <- fread(BIN_FILE, header = TRUE)

cat(sprintf("  Rows: %s\n", format(nrow(bins), big.mark = ",")))
cat(sprintf("  Columns: %d\n", ncol(bins)))

# =============================================================================
# STEP 2: POOL SAMPLES BY CONDITION
# =============================================================================

cat("--- Step 2: Pooling samples by condition ---\n")

pool_metric <- function(dt, sample_ids, suffix) {
  cols <- paste0(sample_ids, suffix)
  missing <- setdiff(cols, names(dt))
  if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))
  rowSums(dt[, ..cols])
}

pooled <- data.table(
  chr   = bins$chr,
  start = bins$start,
  end   = bins$end
)

for (cond in list(list(ids = ctrl_ids, label = "ctrl"),
                  list(ids = mut_ids,  label = "mut"))) {
  prefix <- cond$label
  pooled[, paste0(prefix, "_modc")    := pool_metric(bins, cond$ids, "_modc")]
  pooled[, paste0(prefix, "_mc")      := pool_metric(bins, cond$ids, "_mc")]
  pooled[, paste0(prefix, "_hmc")     := pool_metric(bins, cond$ids, "_hmc")]
  pooled[, paste0(prefix, "_total_c") := pool_metric(bins, cond$ids, "_total_c")]
}

rm(bins)
gc()

cat(sprintf("  Pooled windows: %s\n", format(nrow(pooled), big.mark = ",")))

# =============================================================================
# STEP 3: RESHAPE TO LONG FORMAT AND FILTER
# =============================================================================

cat("--- Step 3: Reshaping and applying coverage filter ---\n")

long <- rbindlist(list(
  pooled[, .(chr, start, end,
             condition = "Control",
             modc    = ctrl_modc,
             mc      = ctrl_mc,
             hmc     = ctrl_hmc,
             total_c = ctrl_total_c)],
  pooled[, .(chr, start, end,
             condition = "Mutant",
             modc    = mut_modc,
             mc      = mut_mc,
             hmc     = mut_hmc,
             total_c = mut_total_c)]
))

rm(pooled)
gc()

n_before <- nrow(long)
long <- long[total_c >= MIN_TOTAL_C]
n_after <- nrow(long)

cat(sprintf("  Before filter: %s condition-windows\n",
            format(n_before, big.mark = ",")))
cat(sprintf("  After filter (total_c >= %d): %s condition-windows\n",
            MIN_TOTAL_C, format(n_after, big.mark = ",")))
cat(sprintf("  Dropped: %s (%.1f%%)\n",
            format(n_before - n_after, big.mark = ","),
            100 * (n_before - n_after) / n_before))

# =============================================================================
# STEP 4: COMPUTE PER-WINDOW modC/C RATIO AND ASSIGN modC-LEVEL BIN
# =============================================================================

cat("--- Step 4: Computing modC/C ratio and assigning bins ---\n")

long[, modc_ratio := modc / total_c]
long[, modc_bin := pmin(floor(modc_ratio * N_MODC_BINS), N_MODC_BINS - 1L)]

cat(sprintf("  modC/C ratio range: %.4f – %.4f\n",
            min(long$modc_ratio), max(long$modc_ratio)))

# =============================================================================
# STEP 5: AGGREGATE WITHIN EACH modC-LEVEL BIN
# =============================================================================

cat("--- Step 5: Aggregating within modC-level bins ---\n")

bin_summary <- long[, .(
  n_windows  = .N,
  total_modc = sum(modc),
  total_mc   = sum(mc),
  total_hmc  = sum(hmc)
), by = .(condition, modc_bin)]

bin_summary[, `:=`(
  bin_center_pct = modc_bin + 0.5,
  mc_frac        = fifelse(total_modc > 0, total_mc  / total_modc, NA_real_),
  hmc_frac       = fifelse(total_modc > 0, total_hmc / total_modc, NA_real_)
)]
bin_summary[, uncertain_frac := fifelse(
  !is.na(mc_frac), 1 - mc_frac - hmc_frac, NA_real_
)]

cat(sprintf("  Total bins (before sparse filter): %d\n", nrow(bin_summary)))

# =============================================================================
# STEP 6: FILTER SPARSE BINS
# =============================================================================

cat(sprintf("--- Step 6: Filtering bins with < %d windows ---\n", MIN_WINDOWS_BIN))

n_before_bin <- nrow(bin_summary)
bin_summary <- bin_summary[n_windows >= MIN_WINDOWS_BIN]

cat(sprintf("  Bins before: %d\n", n_before_bin))
cat(sprintf("  Bins after:  %d\n", nrow(bin_summary)))

for (cnd in c("Control", "Mutant")) {
  sub <- bin_summary[condition == cnd]
  cat(sprintf("  %s: %d bins, modC range %.0f%%–%.0f%%\n",
              cnd, nrow(sub),
              min(sub$bin_center_pct) - 0.5,
              max(sub$bin_center_pct) + 0.5))
}

# =============================================================================
# STEP 7: PREPARE PLOTTING DATA
# =============================================================================

cat("--- Step 7: Preparing plot data ---\n")

plot_data <- melt(
  bin_summary,
  id.vars       = c("condition", "modc_bin", "bin_center_pct", "n_windows"),
  measure.vars  = c("mc_frac", "hmc_frac", "uncertain_frac"),
  variable.name = "component",
  value.name    = "fraction"
)

plot_data[, component := factor(
  fcase(
    component == "mc_frac",        "5mCG",
    component == "uncertain_frac", "Uncertain",
    component == "hmc_frac",       "5hmCG"
  ),
  levels = COMP_LEVELS
)]

plot_data[, condition := factor(condition, levels = c("Control", "Mutant"))]

# =============================================================================
# STEP 8: PANEL PI05a — STACKED AREA COMPOSITION
# =============================================================================

cat("--- Step 8: Plotting composition stacked area ---\n")

p_comp_ctrl <- ggplot(
  plot_data[condition == "Control"],
  aes(x = bin_center_pct, y = fraction, fill = component)
) +
  geom_area(position = "stack", alpha = 0.85) +
  scale_fill_manual(values = COMP_COLORS, name = "Component") +
  scale_x_continuous(
    limits = c(0, 100), expand = c(0, 0),
    breaks = seq(0, 100, 20)
  ) +
  scale_y_continuous(
    limits = c(0, 1), expand = c(0, 0),
    labels = scales::percent_format(accuracy = 1)
  ) +
  labs(
    title = "Control",
    x = NULL,
    y = "Fraction of CG modification"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

p_comp_mut <- ggplot(
  plot_data[condition == "Mutant"],
  aes(x = bin_center_pct, y = fraction, fill = component)
) +
  geom_area(position = "stack", alpha = 0.85) +
  scale_fill_manual(values = COMP_COLORS, name = "Component") +
  scale_x_continuous(
    limits = c(0, 100), expand = c(0, 0),
    breaks = seq(0, 100, 20)
  ) +
  scale_y_continuous(
    limits = c(0, 1), expand = c(0, 0),
    labels = scales::percent_format(accuracy = 1)
  ) +
  labs(
    title = "Mutant",
    x = NULL,
    y = NULL
  ) +
  theme_biomodal() +
  theme(legend.position = "right")

p_PI05a <- p_comp_ctrl | p_comp_mut

save_multiformat_ggplot(
  p_PI05a,
  file.path(SEC_DIR, "PI05a_modc_composition"),
  width = 12, height = 5
)

# =============================================================================
# STEP 9: PANEL PI05b — MARGINAL HISTOGRAM
# =============================================================================

cat("--- Step 9: Plotting marginal histogram ---\n")

hist_data <- bin_summary[, .(condition, bin_center_pct, n_windows)]
hist_data[, condition := factor(condition, levels = c("Control", "Mutant"))]
hist_data[, n_windows_k := n_windows / 1000]

p_hist_ctrl <- ggplot(
  hist_data[condition == "Control"],
  aes(x = bin_center_pct, y = n_windows_k)
) +
  geom_col(fill = COLORS$condition[["Control"]], width = 1, alpha = 0.7) +
  scale_x_continuous(
    limits = c(0, 100), expand = c(0, 0),
    breaks = seq(0, 100, 20)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Total CG modC/C (%)", y = expression("1 kb windows ("*10^3*")")) +
  theme_biomodal() +
  theme(plot.title = element_blank())

p_hist_mut <- ggplot(
  hist_data[condition == "Mutant"],
  aes(x = bin_center_pct, y = n_windows_k)
) +
  geom_col(fill = COLORS$condition[["Mutant"]], width = 1, alpha = 0.7) +
  scale_x_continuous(
    limits = c(0, 100), expand = c(0, 0),
    breaks = seq(0, 100, 20)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Total CG modC/C (%)", y = NULL) +
  theme_biomodal() +
  theme(plot.title = element_blank())

p_PI05b <- p_hist_ctrl | p_hist_mut

save_multiformat_ggplot(
  p_PI05b,
  file.path(SEC_DIR, "PI05b_modc_histogram"),
  width = 12, height = 3
)

# =============================================================================
# STEP 10: COMBINED FIGURE
# =============================================================================

cat("--- Step 10: Combined figure ---\n")

p_combined <- (p_PI05a / p_PI05b) +
  plot_layout(heights = c(3, 1)) +
  plot_annotation(
    title    = "CG Modification Composition by Methylation Level (P12)",
    subtitle = sprintf(
      "CG context only | pooled per condition | total_c \u2265 %d | \u2265 %d windows/bin | 1 kb genome windows",
      MIN_TOTAL_C, MIN_WINDOWS_BIN
    ),
    theme = theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40")
    )
  )

save_multiformat_ggplot(
  p_combined,
  file.path(SEC_DIR, "PI05_modc_composition_combined"),
  width = 12, height = 8
)

# =============================================================================
# STEP 11: WRITE SUMMARY TABLE
# =============================================================================

cat("--- Step 11: Writing summary table ---\n")

out_tbl <- bin_summary[order(condition, modc_bin),
  .(condition, bin_center_pct, n_windows,
    total_modc, total_mc, total_hmc,
    mc_frac, hmc_frac, uncertain_frac)
]

fwrite(out_tbl,
       file.path(TABLES_DIR, "PI05_modc_composition_fractions.tsv"),
       sep = "\t")

cat(sprintf("  Table written: %d rows\n", nrow(out_tbl)))

# =============================================================================
# STEP 12: DIAGNOSTIC SUMMARY
# =============================================================================

cat("\n--- Diagnostic summary ---\n")

for (cnd in c("Control", "Mutant")) {
  sub <- bin_summary[condition == cnd]
  cat(sprintf("\n  %s:\n", cnd))
  cat(sprintf("    Bins retained: %d / %d\n", nrow(sub), N_MODC_BINS))
  cat(sprintf("    Total windows: %s\n", format(sum(sub$n_windows), big.mark = ",")))

  wt_mc  <- sum(sub$total_mc)  / sum(sub$total_modc)
  wt_hmc <- sum(sub$total_hmc) / sum(sub$total_modc)
  cat(sprintf("    Genome-wide 5mCG fraction:  %.4f\n", wt_mc))
  cat(sprintf("    Genome-wide 5hmCG fraction: %.4f\n", wt_hmc))
  cat(sprintf("    Genome-wide uncertain:      %.4f\n", 1 - wt_mc - wt_hmc))

  low  <- sub[bin_center_pct <= 20]
  high <- sub[bin_center_pct >= 80]
  if (nrow(low) > 0) {
    cat(sprintf("    Low-modC bins (0-20%%):  5mCG=%.3f  5hmCG=%.3f  n=%s windows\n",
                sum(low$total_mc) / sum(low$total_modc),
                sum(low$total_hmc) / sum(low$total_modc),
                format(sum(low$n_windows), big.mark = ",")))
  }
  if (nrow(high) > 0) {
    cat(sprintf("    High-modC bins (80-100%%): 5mCG=%.3f  5hmCG=%.3f  n=%s windows\n",
                sum(high$total_mc) / sum(high$total_modc),
                sum(high$total_hmc) / sum(high$total_modc),
                format(sum(high$n_windows), big.mark = ",")))
  }
}

# =============================================================================
# DONE
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("PI ITEM 5 COMPLETE\n")
cat(sprintf("  Figures: %s\n", SEC_DIR))
cat(sprintf("  Tables:  %s\n", TABLES_DIR))
cat("========================================================================\n")
