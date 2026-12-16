# early-modality/viz_sections/section_102_k119ub_peak_methylation.R
# Section 102: Differential CG Methylation at H2AK119ub DiffBind Peak Regions
#
# Peak-level (not gene-level) differential methylation analysis at ~41K adult
# H2AK119ub peaks classified by DiffBind as gained (up), lost (down),
# or invariant between Control and Mutant.
#
# Data: modality CG DMR results and regional-frac extracts from the
# K119ub custom-region run on HPC (outputs_CG_k119ub_adult).
#
# Run from early-modality/ directory:
#   Rscript viz_sections/section_102_k119ub_peak_methylation.R

source("viz_sections/_shared_config.R")

# =============================================================================
# SECTION 102: H2AK119ub PEAK-LEVEL METHYLATION
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("SECTION 102: DIFFERENTIAL CG METHYLATION AT H2AK119ub PEAK REGIONS\n")
cat("================================================================================\n\n")

SECTION_DIR <- file.path(OUTPUT_DIR, "102_k119ub_peak_methylation")
dir.create(SECTION_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# DATA PATHS
# =============================================================================
# These paths will be set after the HPC run completes and results are rsync'd.
# The DMR and Extract directories contain timestamped filenames; we use
# list.files() with pattern matching to find them.

K119UB_RESULTS_DIR <- file.path(BASE_DIR, "Results/k119ub_adult_peaks.annotation")
stopifnot("K119ub results directory not found — rsync from HPC first" =
            dir.exists(K119UB_RESULTS_DIR))

find_result_file <- function(base_dir, pattern) {
  dirs <- list.dirs(base_dir, recursive = FALSE)
  for (d in dirs) {
    hits <- list.files(d, pattern = pattern, full.names = TRUE)
    if (length(hits) == 1) return(hits)
  }
  stop(sprintf("Could not find file matching '%s' under %s", pattern, base_dir))
}

MC_DMR_PATH <- find_result_file(K119UB_RESULTS_DIR,
                                "^DMR_mc_control__mutant_.*\\.bed$")
HMC_DMR_PATH <- find_result_file(K119UB_RESULTS_DIR,
                                 "^DMR_hmc_control__mutant_.*\\.bed$")
MC_EXTRACT_PATH <- find_result_file(K119UB_RESULTS_DIR,
                                    "^Extract_mc_regional-frac_.*\\.tsv\\.gz$")
HMC_EXTRACT_PATH <- find_result_file(K119UB_RESULTS_DIR,
                                     "^Extract_hmc_regional-frac_.*\\.tsv\\.gz$")

cat(sprintf("  mC DMR:     %s\n", basename(MC_DMR_PATH)))
cat(sprintf("  hmC DMR:    %s\n", basename(HMC_DMR_PATH)))
cat(sprintf("  mC extract: %s\n", basename(MC_EXTRACT_PATH)))
cat(sprintf("  hmC extract:%s\n", basename(HMC_EXTRACT_PATH)))

# =============================================================================
# SAMPLE METADATA (adult/late modality metadata.tsv IDs)
# =============================================================================
# The adult K119ub run uses the late-timepoint metadata sample IDs.
# Extract column suffixes: _num_mc_region_frac / _num_hmc_region_frac

K119UB_SAMPLES <- data.frame(
  sample_id = c("evoC-Bap1-ctrl-M", "evoC-Bap1-ctrl-F",
                "evoC-Bap1-mut-M",  "evoC-Bap1-mut-F",
                "evoC-Bap1-ctrl-M-B2", "evoC-Bap1-ctrl-F-B2",
                "evoC-Bap1-mut-M-B2",  "evoC-Bap1-mut-F-B2"),
  condition = c("Control", "Control", "Mutant", "Mutant",
                "Control", "Control", "Mutant", "Mutant"),
  sex = c("Male", "Female", "Male", "Female",
          "Male", "Female", "Male", "Female"),
  short_name = c("ctrl-M", "ctrl-F", "mut-M", "mut-F",
                 "ctrl-M-B2", "ctrl-F-B2", "mut-M-B2", "mut-F-B2"),
  stringsAsFactors = FALSE
)

# =============================================================================
# K119ub CATEGORY LABELS AND COLORS
# =============================================================================

K119UB_CATEGORIES <- c("K119ub_Up", "K119ub_Down", "K119ub_Invariant")
K119UB_LABELS <- c(K119ub_Up = "K119ub Gained", K119ub_Down = "K119ub Lost",
                   K119ub_Invariant = "Invariant")
K119UB_COLORS <- c("K119ub Gained" = "#756BB1", "K119ub Lost" = "#74C476",
                   "Invariant" = "grey60")

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

run_fisher_2x2 <- function(a, b, c, d, row_names = c("Sig", "Not_sig"),
                           col_names = c("Target", "Background")) {
  mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                dimnames = list(row_names, col_names))
  res <- fisher.test(mat)
  list(mat = mat, OR = as.numeric(res$estimate),
       ci_lo = res$conf.int[1], ci_hi = res$conf.int[2],
       pvalue = res$p.value)
}

# =============================================================================
# STEP 1: LOAD DMR DATA
# =============================================================================

cat("\n--- Loading K119ub peak-level DMR data ---\n")

mc_peak_dmr  <- load_dmr_bed(MC_DMR_PATH)
hmc_peak_dmr <- load_dmr_bed(HMC_DMR_PATH)

# The 'annotation' column holds K119ub_Up / K119ub_Down / K119ub_Invariant.
# The 'gene' column holds chr:start-end coordinate strings (not gene names).
# Map annotation to display labels.
mc_peak_dmr$k119ub_category  <- K119UB_LABELS[mc_peak_dmr$annotation]
hmc_peak_dmr$k119ub_category <- K119UB_LABELS[hmc_peak_dmr$annotation]

cat(sprintf("  mC DMR:  %d peaks (%d significant at q < %.2f)\n",
            nrow(mc_peak_dmr), sum(mc_peak_dmr$significant), Q_THRESHOLD))
cat(sprintf("  hmC DMR: %d peaks (%d significant at q < %.2f)\n",
            nrow(hmc_peak_dmr), sum(hmc_peak_dmr$significant), Q_THRESHOLD))

for (cat_name in names(K119UB_LABELS)) {
  n_mc  <- sum(mc_peak_dmr$annotation == cat_name)
  n_hmc <- sum(hmc_peak_dmr$annotation == cat_name)
  cat(sprintf("    %s: %d mC peaks, %d hmC peaks\n", cat_name, n_mc, n_hmc))
}

# =============================================================================
# 102a: DMR SUMMARY BY K119ub CATEGORY
# =============================================================================

cat("\n--- 102a: DMR summary statistics by K119ub category ---\n")

build_summary <- function(dmr_df, mod_label) {
  dmr_df %>%
    dplyr::group_by(k119ub_category) %>%
    dplyr::summarise(
      total      = dplyr::n(),
      n_sig      = sum(significant),
      n_hyper    = sum(significant & direction == "Hypermethylated"),
      n_hypo     = sum(significant & direction == "Hypomethylated"),
      pct_sig    = round(100 * n_sig / total, 1),
      .groups    = "drop"
    ) %>%
    dplyr::mutate(modification = mod_label)
}

mc_summary  <- build_summary(mc_peak_dmr,  "5mC")
hmc_summary <- build_summary(hmc_peak_dmr, "5hmC")
summary_df  <- rbind(mc_summary, hmc_summary)

cat("  Summary table:\n")
print(summary_df, row.names = FALSE)

write.table(summary_df, file.path(TABLES_DIR, "102_k119ub_peak_dmr_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Bar chart: number of significant DMRs per category
summary_long <- summary_df %>%
  tidyr::pivot_longer(cols = c(n_hyper, n_hypo),
                      names_to = "dir", values_to = "count") %>%
  dplyr::mutate(
    dir_label = ifelse(dir == "n_hyper", "Hypermethylated", "Hypomethylated"),
    k119ub_category = factor(k119ub_category,
                             levels = c("K119ub Gained", "K119ub Lost", "Invariant"))
  )

p_102a <- ggplot(summary_long, aes(x = k119ub_category, y = count, fill = dir_label)) +
  geom_col(position = "dodge", width = 0.7) +
  facet_wrap(~modification) +
  scale_fill_manual(values = COLORS$direction, name = "Direction") +
  labs(x = "K119ub Category", y = "Significant DMRs (q < 0.05)",
       title = "Differential methylation at H2AK119ub peak regions") +
  theme_biomodal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_multiformat_ggplot(p_102a, file.path(SECTION_DIR, "102a_dmr_summary_by_k119ub"),
                        width = 8, height = 5)

# =============================================================================
# 102b: VOLCANO PLOTS
# =============================================================================

cat("\n--- 102b: Volcano plots by K119ub category ---\n")

plot_volcano <- function(dmr_df, mod_label) {
  dmr_df$k119ub_category <- factor(dmr_df$k119ub_category,
    levels = c("K119ub Gained", "K119ub Lost", "Invariant"))

  ggplot(dmr_df, aes(x = mod_difference, y = neg_log10_q, color = k119ub_category)) +
    geom_point(data = dmr_df[dmr_df$k119ub_category == "Invariant", ],
               alpha = 0.15, size = 0.5) +
    geom_point(data = dmr_df[dmr_df$k119ub_category != "Invariant", ],
               alpha = 0.5, size = 0.8) +
    geom_hline(yintercept = -log10(Q_THRESHOLD), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = K119UB_COLORS, name = "K119ub Status") +
    labs(x = paste0(mod_label, " Difference (Mutant - Control)"),
         y = expression(-log[10](q)),
         title = paste0(mod_label, " at H2AK119ub peaks")) +
    theme_biomodal(base_size = 11) +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
}

p_102b_mc  <- plot_volcano(mc_peak_dmr,  "5mC")
p_102b_hmc <- plot_volcano(hmc_peak_dmr, "5hmC")

save_multiformat_ggplot(p_102b_mc, file.path(SECTION_DIR, "102b_volcano_mc_k119ub"),
                        width = 7, height = 6)
save_multiformat_ggplot(p_102b_hmc, file.path(SECTION_DIR, "102b_volcano_hmc_k119ub"),
                        width = 7, height = 6)

# =============================================================================
# 102c: METHYLATION LEVELS BY CATEGORY (from regional-frac extracts)
# =============================================================================

cat("\n--- 102c: Per-sample methylation levels by K119ub category ---\n")

load_extract_long <- function(extract_path, suffix, value_name, samples_df) {
  ext <- read.table(gzfile(extract_path), header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, na.strings = c("", "NA"),
                    check.names = FALSE)
  sample_cols <- paste0(samples_df$sample_id, suffix)
  missing <- setdiff(sample_cols, colnames(ext))
  if (length(missing) > 0) {
    stop("Extract missing columns: ", paste(missing, collapse = ", "))
  }
  ext %>%
    dplyr::select(Chromosome, Start, End, Annotation, Name,
                  dplyr::all_of(sample_cols)) %>%
    tidyr::pivot_longer(cols = dplyr::all_of(sample_cols),
                        names_to = "sample_col", values_to = value_name) %>%
    dplyr::mutate(
      sample_id = sub(suffix, "", sample_col, fixed = TRUE),
      k119ub_category = K119UB_LABELS[Annotation]
    ) %>%
    dplyr::select(-sample_col)
}

mc_long  <- load_extract_long(MC_EXTRACT_PATH, "_num_mc_region_frac",
                              "mc_frac", K119UB_SAMPLES)
hmc_long <- load_extract_long(HMC_EXTRACT_PATH, "_num_hmc_region_frac",
                              "hmc_frac", K119UB_SAMPLES)

cat(sprintf("  mC extract:  %d rows (peaks x samples)\n", nrow(mc_long)))
cat(sprintf("  hmC extract: %d rows (peaks x samples)\n", nrow(hmc_long)))

# Aggregate: mean methylation per sample per K119ub category
mc_agg <- mc_long %>%
  dplyr::filter(!is.na(mc_frac)) %>%
  dplyr::group_by(k119ub_category, sample_id) %>%
  dplyr::summarise(mean_frac = mean(mc_frac, na.rm = TRUE), .groups = "drop") %>%
  dplyr::left_join(K119UB_SAMPLES[, c("sample_id", "condition", "short_name")],
                   by = "sample_id") %>%
  dplyr::mutate(modification = "5mC")

hmc_agg <- hmc_long %>%
  dplyr::filter(!is.na(hmc_frac)) %>%
  dplyr::group_by(k119ub_category, sample_id) %>%
  dplyr::summarise(mean_frac = mean(hmc_frac, na.rm = TRUE), .groups = "drop") %>%
  dplyr::left_join(K119UB_SAMPLES[, c("sample_id", "condition", "short_name")],
                   by = "sample_id") %>%
  dplyr::mutate(modification = "5hmC")

meth_agg <- rbind(mc_agg, hmc_agg)
meth_agg$k119ub_category <- factor(meth_agg$k119ub_category,
  levels = c("K119ub Gained", "K119ub Lost", "Invariant"))

# Wilcoxon tests per category and modification
cat("\n  Condition comparisons (Wilcoxon):\n")
wilcox_results <- list()
for (mod in c("5mC", "5hmC")) {
  for (cat_label in levels(meth_agg$k119ub_category)) {
    sub <- meth_agg[meth_agg$modification == mod & meth_agg$k119ub_category == cat_label, ]
    ctrl_vals <- sub$mean_frac[sub$condition == "Control"]
    mut_vals  <- sub$mean_frac[sub$condition == "Mutant"]
    if (length(ctrl_vals) >= 2 && length(mut_vals) >= 2) {
      wt <- wilcox.test(ctrl_vals, mut_vals)
      cat(sprintf("    %s @ %s: ctrl=%.4f, mut=%.4f, %s\n",
                  mod, cat_label, mean(ctrl_vals), mean(mut_vals), fmt_p(wt$p.value)))
      wilcox_results[[paste(mod, cat_label)]] <- list(
        modification = mod, category = cat_label,
        ctrl_mean = mean(ctrl_vals), mut_mean = mean(mut_vals),
        pvalue = wt$p.value)
    }
  }
}

p_102c <- ggplot(meth_agg, aes(x = condition, y = mean_frac, fill = condition)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
  facet_grid(modification ~ k119ub_category, scales = "free_y") +
  scale_fill_manual(values = COLORS$condition) +
  labs(x = NULL, y = "Mean methylation fraction",
       title = "CG methylation at H2AK119ub peak regions by category") +
  theme_biomodal(base_size = 11) +
  theme(legend.position = "none")

save_multiformat_ggplot(p_102c, file.path(SECTION_DIR, "102c_methylation_levels_by_category"),
                        width = 10, height = 7)

# =============================================================================
# 102d: EFFECT SIZE DISTRIBUTION
# =============================================================================

cat("\n--- 102d: Effect size distribution for significant peaks ---\n")

sig_combined <- rbind(
  mc_peak_dmr %>%
    dplyr::filter(significant) %>%
    dplyr::select(annotation, k119ub_category, mod_difference) %>%
    dplyr::mutate(modification = "5mC"),
  hmc_peak_dmr %>%
    dplyr::filter(significant) %>%
    dplyr::select(annotation, k119ub_category, mod_difference) %>%
    dplyr::mutate(modification = "5hmC")
)

if (nrow(sig_combined) > 0) {
  sig_combined$k119ub_category <- factor(sig_combined$k119ub_category,
    levels = c("K119ub Gained", "K119ub Lost", "Invariant"))

  p_102d <- ggplot(sig_combined, aes(x = k119ub_category, y = mod_difference,
                                     fill = k119ub_category)) +
    geom_violin(alpha = 0.7, scale = "width") +
    geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.5) +
    facet_wrap(~modification, scales = "free_y") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    scale_fill_manual(values = K119UB_COLORS) +
    labs(x = "K119ub Category", y = "Methylation difference (Mut - Ctrl)",
         title = "Effect size at significant H2AK119ub peaks") +
    theme_biomodal(base_size = 11) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1))

  save_multiformat_ggplot(p_102d, file.path(SECTION_DIR, "102d_effect_size_distribution"),
                          width = 8, height = 5)
} else {
  cat("  No significant peaks found — skipping effect size plot.\n")
}

# =============================================================================
# 102e: ENRICHMENT ANALYSIS (Fisher's exact tests)
# =============================================================================

cat("\n--- 102e: DMR enrichment in K119ub categories ---\n")

run_category_enrichment <- function(dmr_df, target_annotation, mod_label, dir_label) {
  target <- dmr_df[dmr_df$annotation == target_annotation, ]
  background <- dmr_df[dmr_df$annotation == "K119ub_Invariant", ]

  if (dir_label == "Hypermethylated") {
    a <- sum(target$significant & target$direction == "Hypermethylated")
    c <- sum(background$significant & background$direction == "Hypermethylated")
  } else {
    a <- sum(target$significant & target$direction == "Hypomethylated")
    c <- sum(background$significant & background$direction == "Hypomethylated")
  }
  b <- nrow(target) - a
  d <- nrow(background) - c

  res <- run_fisher_2x2(a, b, c, d)
  data.frame(
    modification = mod_label,
    direction = dir_label,
    target_category = K119UB_LABELS[target_annotation],
    target_sig = a, target_total = nrow(target),
    bg_sig = c, bg_total = nrow(background),
    OR = res$OR, ci_lo = res$ci_lo, ci_hi = res$ci_hi,
    pvalue = res$pvalue,
    stringsAsFactors = FALSE
  )
}

enrichment_rows <- list()
for (target_ann in c("K119ub_Up", "K119ub_Down")) {
  for (mod_data in list(list(mc_peak_dmr, "5mC"), list(hmc_peak_dmr, "5hmC"))) {
    for (dir in c("Hypermethylated", "Hypomethylated")) {
      enrichment_rows[[length(enrichment_rows) + 1]] <-
        run_category_enrichment(mod_data[[1]], target_ann, mod_data[[2]], dir)
    }
  }
}

enrichment_df <- do.call(rbind, enrichment_rows)
enrichment_df$padj <- p.adjust(enrichment_df$pvalue, method = "BH")

cat("  Enrichment results:\n")
for (i in seq_len(nrow(enrichment_df))) {
  r <- enrichment_df[i, ]
  cat(sprintf("    %s %s @ %s: OR=%.2f [%.2f-%.2f], %s (adj %s)\n",
              r$modification, r$direction, r$target_category,
              r$OR, r$ci_lo, r$ci_hi, fmt_p(r$pvalue), fmt_p(r$padj)))
}

write.table(enrichment_df, file.path(TABLES_DIR, "102_k119ub_enrichment_fisher.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Forest plot
enrichment_df$label <- paste0(enrichment_df$modification, " ",
                              enrichment_df$direction, "\n@ ",
                              enrichment_df$target_category)
enrichment_df$sig_flag <- ifelse(enrichment_df$padj < 0.05, "Significant", "Not Significant")

p_102e <- ggplot(enrichment_df, aes(x = OR, y = label, color = sig_flag)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Significant" = "#E41A1C", "Not Significant" = "grey50"),
                     name = "BH-adjusted") +
  scale_x_log10() +
  labs(x = "Odds Ratio (vs Invariant peaks)", y = NULL,
       title = "DMR enrichment at K119ub gained/lost peaks") +
  theme_biomodal(base_size = 11)

save_multiformat_ggplot(p_102e, file.path(SECTION_DIR, "102e_enrichment_forest_plot"),
                        width = 8, height = 6)

# =============================================================================
# 102f: DIRECTION CONCORDANCE (mC vs hmC)
# =============================================================================

cat("\n--- 102f: mC vs hmC direction concordance ---\n")

# Join mC and hmC by peak coordinates
mc_for_join <- mc_peak_dmr %>%
  dplyr::select(chr, start, end, annotation, k119ub_category,
                mc_diff = mod_difference, mc_q = dmr_qvalue, mc_sig = significant)
hmc_for_join <- hmc_peak_dmr %>%
  dplyr::select(chr, start, end,
                hmc_diff = mod_difference, hmc_q = dmr_qvalue, hmc_sig = significant)

concordance <- dplyr::inner_join(mc_for_join, hmc_for_join, by = c("chr", "start", "end"))
cat(sprintf("  Peaks with both mC and hmC results: %d\n", nrow(concordance)))

concordance$both_sig <- concordance$mc_sig & concordance$hmc_sig
concordance$k119ub_category <- factor(concordance$k119ub_category,
  levels = c("K119ub Gained", "K119ub Lost", "Invariant"))

# Scatter plot
p_102f <- ggplot(concordance, aes(x = mc_diff, y = hmc_diff, color = k119ub_category)) +
  geom_point(data = concordance[concordance$k119ub_category == "Invariant", ],
             alpha = 0.08, size = 0.3) +
  geom_point(data = concordance[concordance$k119ub_category != "Invariant", ],
             alpha = 0.4, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = K119UB_COLORS, name = "K119ub Status") +
  labs(x = "5mC Difference (Mut - Ctrl)",
       y = "5hmC Difference (Mut - Ctrl)",
       title = "mC vs hmC change at H2AK119ub peaks") +
  theme_biomodal(base_size = 11) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))

save_multiformat_ggplot(p_102f, file.path(SECTION_DIR, "102f_mc_vs_hmc_concordance"),
                        width = 7, height = 6)

# Quadrant analysis for gained/lost peaks
quadrant_analysis <- concordance %>%
  dplyr::filter(k119ub_category != "Invariant", both_sig) %>%
  dplyr::mutate(
    quadrant = dplyr::case_when(
      mc_diff > 0 & hmc_diff > 0 ~ "mC_up_hmC_up",
      mc_diff > 0 & hmc_diff < 0 ~ "mC_up_hmC_down",
      mc_diff < 0 & hmc_diff > 0 ~ "mC_down_hmC_up",
      mc_diff < 0 & hmc_diff < 0 ~ "mC_down_hmC_down",
      TRUE ~ "zero"
    )
  ) %>%
  dplyr::count(k119ub_category, quadrant) %>%
  tidyr::pivot_wider(names_from = quadrant, values_from = n, values_fill = 0)

cat("  Quadrant analysis (both mC and hmC significant, gained/lost peaks only):\n")
print(as.data.frame(quadrant_analysis), row.names = FALSE)

write.table(as.data.frame(quadrant_analysis),
            file.path(TABLES_DIR, "102_k119ub_quadrant_analysis.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# =============================================================================
# DONE
# =============================================================================

cat("\n================================================================================\n")
cat("Section 102 complete.\n")
cat(sprintf("Plots: %s\n", SECTION_DIR))
cat(sprintf("Tables: %s/102_k119ub_*.tsv\n", TABLES_DIR))
cat("================================================================================\n")
