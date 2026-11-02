# timecourse/scripts/section_22_demethylation_ratio.R
# Section 22: 5hmC/(5mC+5hmC) Demethylation Ratio — Timecourse (P12 vs P60)
#
# Computes, per gene body, the ratio 5hmC / (5mC + 5hmC) at P12 and P60,
# and delta_ratio = ratio_p60 - ratio_p12.
#
# Data sources:
#   1. Group-level means from DMR BED files (mc_dmr, hmc_dmr)
#      mean_mod_group1 = P12, mean_mod_group2 = P60
#   2. Per-sample regional fractions from feature extraction TSVs (EXTRACT_PATHS),
#      sample columns matched to SAMPLES$sample_id by name
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_22_demethylation_ratio.R mut

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

# =============================================================================
# SECTION 22 CONFIGURATION
# =============================================================================

MC_EXTRACT_FILE  <- EXTRACT_PATHS$mc_regional_frac
HMC_EXTRACT_FILE <- EXTRACT_PATHS$hmc_regional_frac

MIN_TOTAL_METHYLATION <- 0.01

DELTA_COLORS <- c("Decreased" = "#B2182B", "Increased" = "#2166AC")

if (COORD_MC_SIGN == COORD_HMC_SIGN) {
  stop("COORD_MC_SIGN == COORD_HMC_SIGN: the dominant pattern does not set a delta_ratio direction")
}
DELTA_RATIO_DOMINANT_SIGN <- COORD_HMC_SIGN
DELTA_RATIO_DOMINANT_WORD <- if (DELTA_RATIO_DOMINANT_SIGN > 0) "increased" else "decreased"
cat(sprintf("Delta-ratio dominant direction (from %s): %s\n",
            COORD_ARROW_LABEL, DELTA_RATIO_DOMINANT_WORD))

DMR_STATUS_COLORS <- c(
  "Both mC+hmC DMR" = "#984EA3",
  "mC DMR only"     = "#E41A1C",
  "hmC DMR only"    = "#377EB8",
  "Not DMR"         = "grey70"
)
DMR_STATUS_ORDER <- c("Both mC+hmC DMR", "mC DMR only", "hmC DMR only", "Not DMR")

fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

paired_cliffs_delta <- function(x, y) {
  diffs <- x - y
  diffs <- diffs[is.finite(diffs)]
  n <- length(diffs)
  d <- (sum(diffs > 0) - sum(diffs < 0)) / n
  magnitude <- if (abs(d) < 0.147) "negligible"
               else if (abs(d) < 0.330) "small"
               else if (abs(d) < 0.474) "medium"
               else "large"
  list(delta = d, magnitude = magnitude)
}

# =============================================================================
# VALIDATE INPUTS
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat(sprintf("SECTION 22: 5hmC/(5mC+5hmC) DEMETHYLATION RATIO (%s timecourse)\n", GENOTYPE))
cat("========================================================================\n\n")

cat("Validating inputs...\n")
stopifnot("mc_dmr not loaded" = exists("mc_dmr") && !is.null(mc_dmr))
stopifnot("hmc_dmr not loaded" = exists("hmc_dmr") && !is.null(hmc_dmr))
stopifnot("mC extract file not found" = file.exists(MC_EXTRACT_FILE))
stopifnot("hmC extract file not found" = file.exists(HMC_EXTRACT_FILE))
cat("  All inputs validated.\n\n")

# =============================================================================
# STEP 1: LOAD PER-SAMPLE FEATURE EXTRACTION DATA
# =============================================================================

cat("--- Loading per-sample feature extraction data ---\n")

mc_extract <- read.table(gzfile(MC_EXTRACT_FILE), header = TRUE, sep = "\t",
                         stringsAsFactors = FALSE, na.strings = c("", "NA"),
                         check.names = FALSE)
cat(sprintf("  mC extract: %d genes x %d columns\n", nrow(mc_extract), ncol(mc_extract)))

hmc_extract <- read.table(gzfile(HMC_EXTRACT_FILE), header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE, na.strings = c("", "NA"),
                          check.names = FALSE)
cat(sprintf("  hmC extract: %d genes x %d columns\n", nrow(hmc_extract), ncol(hmc_extract)))

extract_to_long <- function(extract, suffix, value_name) {
  sample_cols <- paste0(SAMPLES$sample_id, suffix)
  missing <- setdiff(sample_cols, colnames(extract))
  if (length(missing) > 0) {
    stop("Extract is missing per-sample columns: ", paste(missing, collapse = ", "))
  }
  extract %>%
    dplyr::select(gene = Name, dplyr::all_of(sample_cols)) %>%
    dplyr::distinct(gene, .keep_all = TRUE) %>%
    tidyr::pivot_longer(-gene, names_to = "sample_id", values_to = value_name) %>%
    dplyr::mutate(sample_id = sub(suffix, "", sample_id, fixed = TRUE))
}

mc_long  <- extract_to_long(mc_extract,  "_num_mc_region_frac",  "mc")
hmc_long <- extract_to_long(hmc_extract, "_num_hmc_region_frac", "hmc")

per_sample_raw <- dplyr::inner_join(mc_long, hmc_long, by = c("gene", "sample_id")) %>%
  dplyr::left_join(SAMPLES %>% dplyr::select(sample_id, timepoint, sex, short_name),
                   by = "sample_id")
stopifnot(!anyNA(per_sample_raw$timepoint))
cat(sprintf("  Joined: %d genes x %d samples with both mC and hmC data\n",
            length(unique(per_sample_raw$gene)), length(unique(per_sample_raw$sample_id))))

complete_genes <- per_sample_raw %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(complete = all(!is.na(mc) & !is.na(hmc)), .groups = "drop")
per_sample <- per_sample_raw %>%
  dplyr::filter(gene %in% complete_genes$gene[complete_genes$complete])
cat(sprintf("  Excluded %d genes with NA values (%d retained)\n",
            sum(!complete_genes$complete), sum(complete_genes$complete)))

# =============================================================================
# STEP 2: COMPUTE GROUP-LEVEL RATIOS (from DMR BED)
# =============================================================================

cat("\n--- Computing group-level demethylation ratios ---\n")

mc_for_join <- mc_dmr %>%
  dplyr::select(gene, chr, start, end,
                mc_p12 = mean_mod_group1, mc_p60 = mean_mod_group2,
                mc_diff = mod_difference, mc_q = dmr_qvalue,
                mc_sig = significant) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

hmc_for_join <- hmc_dmr %>%
  dplyr::select(gene,
                hmc_p12 = mean_mod_group1, hmc_p60 = mean_mod_group2,
                hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                hmc_sig = significant) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

all_genes <- dplyr::inner_join(mc_for_join, hmc_for_join, by = "gene")
cat(sprintf("  Inner-joined mc_dmr (%d) + hmc_dmr (%d) = %d genes\n",
            nrow(mc_dmr), nrow(hmc_dmr), nrow(all_genes)))

all_genes <- all_genes %>%
  dplyr::mutate(
    total_p12 = mc_p12 + hmc_p12,
    total_p60 = mc_p60 + hmc_p60,
    ratio_p12 = hmc_p12 / total_p12,
    ratio_p60 = hmc_p60 / total_p60,
    delta_ratio = ratio_p60 - ratio_p12
  )

n_before_filter <- nrow(all_genes)
ratio_data <- all_genes %>%
  dplyr::filter(!(total_p12 < MIN_TOTAL_METHYLATION & total_p60 < MIN_TOTAL_METHYLATION)) %>%
  dplyr::filter(is.finite(ratio_p12) & is.finite(ratio_p60) & is.finite(delta_ratio))
n_filtered <- n_before_filter - nrow(ratio_data)
cat(sprintf("  Filtered %d genes (near-zero denominators or non-finite ratios)\n", n_filtered))
cat(sprintf("  Valid ratio data: %d genes\n", nrow(ratio_data)))

ratio_data <- ratio_data %>%
  dplyr::mutate(
    dmr_status = factor(dplyr::case_when(
      mc_sig & hmc_sig  ~ "Both mC+hmC DMR",
      mc_sig & !hmc_sig ~ "mC DMR only",
      !mc_sig & hmc_sig ~ "hmC DMR only",
      TRUE              ~ "Not DMR"
    ), levels = DMR_STATUS_ORDER)
  )

cat("  DMR status breakdown:\n")
for (s in DMR_STATUS_ORDER) {
  cat(sprintf("    %s: %d genes\n", s, sum(ratio_data$dmr_status == s)))
}

# =============================================================================
# STEP 3: COMPUTE PER-SAMPLE RATIOS
# =============================================================================

cat("\n--- Computing per-sample demethylation ratios ---\n")

per_sample_long <- per_sample %>%
  dplyr::mutate(total = mc + hmc, ratio = hmc / total)

valid_genes <- per_sample_long %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(valid = all(total >= MIN_TOTAL_METHYLATION & is.finite(ratio)),
                   .groups = "drop")
per_sample_long <- per_sample_long %>%
  dplyr::filter(gene %in% valid_genes$gene[valid_genes$valid]) %>%
  dplyr::mutate(short_name = factor(short_name, levels = SAMPLES$short_name))

cat(sprintf("  Valid per-sample ratios: %d genes\n", sum(valid_genes$valid)))

sample_medians <- per_sample_long %>%
  dplyr::group_by(short_name, timepoint) %>%
  dplyr::summarise(median_ratio = median(ratio), .groups = "drop")

cat("  Per-sample median ratios:\n")
for (i in seq_len(nrow(sample_medians))) {
  cat(sprintf("    %s (%s): %.4f\n", as.character(sample_medians$short_name[i]),
              sample_medians$timepoint[i], sample_medians$median_ratio[i]))
}

per_sample_ratios <- per_sample_long %>%
  dplyr::select(gene, short_name, ratio) %>%
  tidyr::pivot_wider(names_from = short_name, values_from = ratio, names_prefix = "ratio_") %>%
  dplyr::left_join(
    per_sample_long %>%
      dplyr::group_by(gene) %>%
      dplyr::summarise(ratio_p12_avg = mean(ratio[timepoint == "P12"]),
                       ratio_p60_avg = mean(ratio[timepoint == "P60"]),
                       .groups = "drop"),
    by = "gene")

# =============================================================================
# STEP 4: CHROMATIN STATE ANNOTATION
# =============================================================================

cat("\n--- Annotating chromatin states ---\n")

chip_peaks <- list(
  ctcf     = load_chip_peaks(CHIP_PEAK_FILES$ctcf, "CTCF"),
  h3k27ac  = load_chip_peaks(CHIP_PEAK_FILES$h3k27ac, "H3K27ac"),
  h3k27me3 = load_chip_peaks(CHIP_PEAK_FILES$h3k27me3, "H3K27me3"),
  h3k4me1  = load_chip_peaks(CHIP_PEAK_FILES$h3k4me1, "H3K4me1"),
  h3k4me3  = load_chip_peaks(CHIP_PEAK_FILES$h3k4me3, "H3K4me3"),
  bivalent = load_chip_peaks(CHIP_PEAK_FILES$bivalent, "Bivalent")
)

ratio_windows <- annotate_gene_body_chromatin(
  ratio_data %>% dplyr::select(gene, chr, start, end), chip_peaks)
stopifnot(identical(ratio_windows$gene, ratio_data$gene))
ratio_data$chromatin_state <- ratio_windows$chromatin_state
cat(sprintf("  Genes with a body window beyond TSS + %d bp: %d (%.1f%%)\n",
            TSS_THRESHOLD, sum(ratio_windows$has_body_window),
            100 * mean(ratio_windows$has_body_window)))

cat("  Chromatin state breakdown:\n")
state_counts <- table(ratio_data$chromatin_state)
for (s in CHROMATIN_STATE_ORDER) {
  if (s %in% names(state_counts)) {
    cat(sprintf("    %s: %d genes\n", s, state_counts[s]))
  }
}

# =============================================================================
# STEP 5: CORE STATISTICS
# =============================================================================

cat("\n--- Core statistical tests ---\n")

wilcox_paired <- wilcox.test(ratio_data$ratio_p12, ratio_data$ratio_p60,
                             paired = TRUE, alternative = "two.sided")
cat(sprintf("  Wilcoxon signed-rank (paired): %s\n", fmt_p(wilcox_paired$p.value)))

wilcox_delta <- wilcox.test(ratio_data$delta_ratio, mu = 0, alternative = "two.sided")
cat(sprintf("  Wilcoxon (delta vs 0): %s\n", fmt_p(wilcox_delta$p.value)))

cd <- paired_cliffs_delta(ratio_data$ratio_p12, ratio_data$ratio_p60)
cat(sprintf("  Cliff's delta: %.4f (%s)\n", cd$delta, cd$magnitude))

pct_decreased <- mean(ratio_data$delta_ratio < 0, na.rm = TRUE) * 100
pct_increased <- mean(ratio_data$delta_ratio > 0, na.rm = TRUE) * 100
cat(sprintf("  Genes with decreased ratio (P60 < P12): %.1f%%\n", pct_decreased))
cat(sprintf("  Genes with increased ratio (P60 > P12): %.1f%%\n", pct_increased))
pct_dominant <- if (DELTA_RATIO_DOMINANT_SIGN > 0) pct_increased else pct_decreased

rho_mc  <- cor.test(ratio_data$delta_ratio, ratio_data$mc_diff, method = "spearman")
rho_hmc <- cor.test(ratio_data$delta_ratio, ratio_data$hmc_diff, method = "spearman")
cat(sprintf("  Spearman rho (delta-ratio vs mc_diff): %.3f (%s)\n",
            rho_mc$estimate, fmt_p(rho_mc$p.value)))
cat(sprintf("  Spearman rho (delta-ratio vs hmc_diff): %.3f (%s)\n",
            rho_hmc$estimate, fmt_p(rho_hmc$p.value)))

# =============================================================================
# FIGURE 22a: P12 RATIO DENSITY DISTRIBUTION
# =============================================================================

cat("\n--- Figure 22a: P12 demethylation ratio density ---\n")

ratio_median_p12 <- median(ratio_data$ratio_p12, na.rm = TRUE)
ratio_mean_p12   <- mean(ratio_data$ratio_p12, na.rm = TRUE)
ratio_iqr_p12    <- IQR(ratio_data$ratio_p12, na.rm = TRUE)
ratio_q25_p12    <- quantile(ratio_data$ratio_p12, 0.25, na.rm = TRUE)
ratio_q75_p12    <- quantile(ratio_data$ratio_p12, 0.75, na.rm = TRUE)

p_22a <- ggplot(ratio_data, aes(x = ratio_p12)) +
  geom_density(fill = COLORS$timepoint["P12"], alpha = 0.5,
               color = "black", linewidth = 0.5) +
  geom_vline(xintercept = ratio_median_p12, linetype = "dashed",
             color = "black", linewidth = 0.8) +
  geom_vline(xintercept = ratio_mean_p12, linetype = "dotted",
             color = "grey40", linewidth = 0.6) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5, size = 3.5,
           label = sprintf("N = %s genes\nMedian = %.4f\nMean = %.4f\nIQR = %.4f [%.4f–%.4f]",
                           format(nrow(ratio_data), big.mark = ","),
                           ratio_median_p12, ratio_mean_p12, ratio_iqr_p12,
                           ratio_q25_p12, ratio_q75_p12)) +
  labs(
    title = sprintf("P12 5hmC/(5mC+5hmC) Ratio Distribution (%s)", GENOTYPE_LABEL),
    subtitle = "P12 5hmC fraction of modified C, all genes (gene body CG context)",
    x = "5hmC / (5mC + 5hmC) ratio",
    y = "Density"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_22a, file.path(OUTPUT_DIR, "22a_p12_ratio_density"), 10, 7)

# =============================================================================
# FIGURE 22b: P12 VS P60 PAIRED VIOLIN+BOX
# =============================================================================

cat("--- Figure 22b: P12 vs P60 ratio comparison ---\n")

ratio_long <- ratio_data %>%
  dplyr::select(gene, ratio_p12, ratio_p60) %>%
  tidyr::pivot_longer(cols = c(ratio_p12, ratio_p60),
                      names_to = "timepoint", values_to = "ratio") %>%
  dplyr::mutate(
    timepoint = factor(
      ifelse(timepoint == "ratio_p12", "P12", "P60"),
      levels = c("P12", "P60")
    )
  )

p_22b <- ggplot(ratio_long, aes(x = timepoint, y = ratio, fill = timepoint)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  scale_fill_manual(values = COLORS$timepoint) +
  annotate("text", x = 1.5, y = max(ratio_long$ratio, na.rm = TRUE) * 0.98,
           label = sprintf("Wilcoxon signed-rank\n%s\nCliff's delta = %.3f (%s)",
                           fmt_p(wilcox_paired$p.value), cd$delta, cd$magnitude),
           size = 3.5, hjust = 0.5) +
  labs(
    title = sprintf("5hmC/(5mC+5hmC) Ratio: P12 vs P60 (%s)", GENOTYPE_LABEL),
    subtitle = "5hmC/(5mC+5hmC) ratio per gene (paired comparison)",
    x = "Timepoint",
    y = "5hmC / (5mC + 5hmC) ratio"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_22b, file.path(OUTPUT_DIR, "22b_p12_vs_p60_ratio"), 8, 8)

# =============================================================================
# FIGURE 22c: DELTA-RATIO HISTOGRAM
# =============================================================================

cat("--- Figure 22c: Delta-ratio distribution ---\n")

ratio_data <- ratio_data %>%
  dplyr::mutate(delta_sign = ifelse(delta_ratio < 0, "Decreased", "Increased"))

p_22c <- ggplot(ratio_data, aes(x = delta_ratio, fill = delta_sign)) +
  geom_histogram(bins = 100, color = "black", linewidth = 0.2, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  geom_vline(xintercept = median(ratio_data$delta_ratio, na.rm = TRUE),
             linetype = "dotted", color = "grey30", linewidth = 0.6) +
  scale_fill_manual(values = DELTA_COLORS, name = "Direction") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.5,
           label = sprintf("%.1f%% decreased | %.1f%% increased\n%s\nMedian = %.4f",
                           pct_decreased, pct_increased, fmt_p(wilcox_delta$p.value),
                           median(ratio_data$delta_ratio, na.rm = TRUE))) +
  labs(
    title = sprintf("Distribution of Delta Demethylation Ratio (P60 − P12, %s)", GENOTYPE_LABEL),
    subtitle = sprintf("Positive = higher 5hmC/(5mC+5hmC) at P60 | Dominant pattern %s",
                       COORD_ARROW_LABEL),
    x = expression(Delta ~ "ratio (P60 − P12)"),
    y = "Number of genes"
  ) +
  theme_biomodal()

save_multiformat_ggplot(p_22c, file.path(OUTPUT_DIR, "22c_delta_ratio_histogram"), 10, 7)

# =============================================================================
# FIGURE 22d: 2-PANEL SCATTER (delta-ratio vs mc_diff, hmc_diff)
# =============================================================================

cat("--- Figure 22d: Delta-ratio vs methylation changes ---\n")

ratio_data <- ratio_data %>%
  dplyr::mutate(is_key_gene = gene %in% KEY_GENES_TIMECOURSE)

p_22d_left <- ggplot(ratio_data, aes(x = mc_diff, y = delta_ratio)) +
  geom_point(alpha = 0.1, size = 0.5, color = "grey50") +
  geom_smooth(method = "lm", color = COLORS$methylation["5mC"],
              linewidth = 1, se = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
  geom_point(data = dplyr::filter(ratio_data, is_key_gene),
             color = COLORS$methylation["5mC"], size = 2) +
  geom_text_repel(data = dplyr::filter(ratio_data, is_key_gene),
                  aes(label = gene), size = 3, max.overlaps = 20,
                  color = COLORS$methylation["5mC"], fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.5,
           label = sprintf("rho = %.3f\n%s",
                           rho_mc$estimate, fmt_p(rho_mc$p.value))) +
  labs(title = "vs 5mC Difference",
       x = "5mC difference (P60 − P12)",
       y = expression(Delta ~ "ratio (P60 − P12)")) +
  theme_biomodal()

p_22d_right <- ggplot(ratio_data, aes(x = hmc_diff, y = delta_ratio)) +
  geom_point(alpha = 0.1, size = 0.5, color = "grey50") +
  geom_smooth(method = "lm", color = COLORS$methylation["5hmC"],
              linewidth = 1, se = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
  geom_point(data = dplyr::filter(ratio_data, is_key_gene),
             color = COLORS$methylation["5hmC"], size = 2) +
  geom_text_repel(data = dplyr::filter(ratio_data, is_key_gene),
                  aes(label = gene), size = 3, max.overlaps = 20,
                  color = COLORS$methylation["5hmC"], fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.5,
           label = sprintf("rho = %.3f\n%s",
                           rho_hmc$estimate, fmt_p(rho_hmc$p.value))) +
  labs(title = "vs 5hmC Difference",
       x = "5hmC difference (P60 − P12)",
       y = expression(Delta ~ "ratio (P60 − P12)")) +
  theme_biomodal()

p_22d <- (p_22d_left | p_22d_right) +
  plot_annotation(
    title = sprintf("Delta Demethylation Ratio vs Individual Methylation Changes (%s)", GENOTYPE_LABEL),
    subtitle = "Spearman correlation with key timecourse genes highlighted",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 12)
    )
  )

save_multiformat_ggplot(p_22d, file.path(OUTPUT_DIR, "22d_delta_ratio_vs_diff"), 14, 7)

# =============================================================================
# FIGURE 22e: DELTA-RATIO BY DMR STATUS
# =============================================================================

cat("--- Figure 22e: Delta-ratio by DMR status ---\n")

kw_dmr <- kruskal.test(delta_ratio ~ dmr_status, data = ratio_data)
cat(sprintf("  Kruskal-Wallis: %s\n", fmt_p(kw_dmr$p.value)))

pw_dmr <- pairwise.wilcox.test(ratio_data$delta_ratio, ratio_data$dmr_status,
                               p.adjust.method = "BH")

dmr_medians <- ratio_data %>%
  dplyr::group_by(dmr_status) %>%
  dplyr::summarise(n = dplyr::n(), median_delta = median(delta_ratio, na.rm = TRUE),
                   .groups = "drop")

p_22e <- ggplot(ratio_data, aes(x = dmr_status, y = delta_ratio, fill = dmr_status)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.6) +
  scale_fill_manual(values = DMR_STATUS_COLORS) +
  geom_text(data = dmr_medians,
            aes(x = dmr_status, y = -Inf,
                label = sprintf("n=%s\nmed=%.4f", format(n, big.mark = ","), median_delta)),
            vjust = -0.3, size = 3) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.3, size = 3.5,
           label = sprintf("Kruskal-Wallis %s", fmt_p(kw_dmr$p.value))) +
  labs(
    title = sprintf("Delta Demethylation Ratio by DMR Status (%s)", GENOTYPE_LABEL),
    subtitle = "Genes classified by P12-vs-P60 differential methylation significance (q < 0.05)",
    x = "DMR Status",
    y = expression(Delta ~ "ratio (P60 − P12)")
  ) +
  theme_biomodal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 20, hjust = 1))

save_multiformat_ggplot(p_22e, file.path(OUTPUT_DIR, "22e_delta_ratio_by_dmr_status"), 10, 8)

# =============================================================================
# FIGURE 22f: DELTA-RATIO BY CHROMATIN STATE
# =============================================================================

cat("--- Figure 22f: Delta-ratio by chromatin state ---\n")

state_tests <- ratio_data %>%
  dplyr::group_by(chromatin_state) %>%
  dplyr::summarise(
    n = dplyr::n(),
    median_delta = median(delta_ratio, na.rm = TRUE),
    iqr_delta = IQR(delta_ratio, na.rm = TRUE),
    p_value = wilcox.test(delta_ratio, mu = 0)$p.value,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    sig_label = dplyr::case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

cat("  Per-state Wilcoxon vs 0 (BH-corrected):\n")
for (i in 1:nrow(state_tests)) {
  cat(sprintf("    %s: median=%.4f, n=%d, padj=%s\n",
              state_tests$chromatin_state[i], state_tests$median_delta[i],
              state_tests$n[i], fmt_p(state_tests$p_adj[i])))
}

y_max_f <- max(ratio_data$delta_ratio, na.rm = TRUE)

p_22f <- ggplot(ratio_data, aes(x = chromatin_state, y = delta_ratio,
                                fill = chromatin_state)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.6) +
  scale_fill_manual(values = CHROMATIN_STATE_COLORS) +
  geom_text(data = state_tests,
            aes(x = chromatin_state, y = y_max_f * 1.05, label = sig_label),
            size = 5, vjust = 0) +
  geom_text(data = state_tests,
            aes(x = chromatin_state, y = -Inf,
                label = sprintf("n=%s", format(n, big.mark = ","))),
            vjust = -0.3, size = 2.8) +
  labs(
    title = sprintf("Delta Demethylation Ratio by Chromatin State (%s)", GENOTYPE_LABEL),
    subtitle = "Per-state Wilcoxon vs 0 (BH-corrected): *** p<0.001, ** p<0.01, * p<0.05",
    x = "Chromatin State (early-timepoint peaks)",
    y = expression(Delta ~ "ratio (P60 − P12)")
  ) +
  theme_biomodal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 35, hjust = 1))

save_multiformat_ggplot(p_22f, file.path(OUTPUT_DIR, "22f_delta_ratio_by_chromatin_state"), 12, 9)

# =============================================================================
# FIGURE 22g: TOP 30 GENES LOLLIPOP
# =============================================================================

cat(sprintf("--- Figure 22g: Top 30 genes by most %s delta-ratio ---\n", DELTA_RATIO_DOMINANT_WORD))

top30 <- ratio_data %>%
  dplyr::arrange(dplyr::desc(DELTA_RATIO_DOMINANT_SIGN * delta_ratio)) %>%
  dplyr::slice_head(n = 30) %>%
  dplyr::mutate(
    is_key = gene %in% KEY_GENES_TIMECOURSE,
    gene_label = factor(gene, levels = rev(gene))
  )

level_order <- levels(top30$gene_label)
is_key_ordered <- top30$is_key[match(level_order, top30$gene)]
y_face  <- ifelse(is_key_ordered, "bold", "plain")
y_color <- ifelse(is_key_ordered, "red", "black")

p_22g <- ggplot(top30, aes(x = delta_ratio, y = gene_label, color = chromatin_state)) +
  geom_segment(aes(x = 0, xend = delta_ratio, y = gene_label, yend = gene_label),
               linewidth = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
  labs(
    title = sprintf("Top 30 Genes with Most %s Demethylation Ratio (%s)",
                    tools::toTitleCase(DELTA_RATIO_DOMINANT_WORD), GENOTYPE_LABEL),
    subtitle = sprintf("Largest %s in 5hmC/(5mC+5hmC), P60 vs P12 | red = KEY_GENES_TIMECOURSE",
                       if (DELTA_RATIO_DOMINANT_SIGN > 0) "increase" else "decrease"),
    x = expression(Delta ~ "ratio (P60 − P12)"),
    y = NULL
  ) +
  theme_biomodal() +
  theme(axis.text.y = element_text(face = y_face, color = y_color, size = 9))

save_multiformat_ggplot(p_22g, file.path(OUTPUT_DIR, sprintf("22g_top30_%s_ratio", DELTA_RATIO_DOMINANT_WORD)),
                        10, 10)

# =============================================================================
# FIGURE 22h: PER-SAMPLE RATIO DISTRIBUTIONS
# =============================================================================

cat("--- Figure 22h: Per-sample ratio distributions ---\n")

p_22h <- ggplot(per_sample_long, aes(x = short_name, y = ratio, fill = timepoint)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", alpha = 0.8) +
  scale_fill_manual(values = COLORS$timepoint) +
  geom_text(data = sample_medians,
            aes(x = short_name, y = -Inf, label = sprintf("med=%.4f", median_ratio)),
            vjust = -0.3, size = 3, inherit.aes = FALSE) +
  labs(
    title = sprintf("Per-Sample Demethylation Ratio Distributions (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("5hmC/(5mC+5hmC) per gene for each sample (%d genes)",
                       length(unique(per_sample_long$gene))),
    x = "Sample",
    y = "5hmC / (5mC + 5hmC) ratio"
  ) +
  theme_biomodal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1))

save_multiformat_ggplot(p_22h, file.path(OUTPUT_DIR, "22h_per_sample_ratio"), 10, 8)

# =============================================================================
# EXPORT TABLES
# =============================================================================

cat("\n--- Exporting tables ---\n")

export_all <- ratio_data %>%
  dplyr::select(gene, chr, start, end,
                mc_p12, mc_p60, mc_diff, mc_q, mc_sig,
                hmc_p12, hmc_p60, hmc_diff, hmc_q, hmc_sig,
                total_p12, total_p60, ratio_p12, ratio_p60, delta_ratio,
                dmr_status, chromatin_state) %>%
  dplyr::arrange(dplyr::desc(DELTA_RATIO_DOMINANT_SIGN * delta_ratio))

write.table(export_all,
            file.path(TABLES_DIR, "demethylation_ratio_all_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved demethylation_ratio_all_genes.tsv (%d rows)\n", nrow(export_all)))

export_per_sample <- per_sample_ratios %>%
  dplyr::mutate(delta_ratio_avg = ratio_p60_avg - ratio_p12_avg) %>%
  dplyr::arrange(dplyr::desc(DELTA_RATIO_DOMINANT_SIGN * delta_ratio_avg))

write.table(export_per_sample,
            file.path(TABLES_DIR, "demethylation_ratio_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved demethylation_ratio_per_sample.tsv (%d rows)\n", nrow(export_per_sample)))

export_top <- ratio_data %>%
  dplyr::arrange(dplyr::desc(DELTA_RATIO_DOMINANT_SIGN * delta_ratio)) %>%
  dplyr::slice_head(n = 50) %>%
  dplyr::select(gene, chr, start, end,
                mc_p12, mc_p60, mc_diff, mc_q, mc_sig,
                hmc_p12, hmc_p60, hmc_diff, hmc_q, hmc_sig,
                ratio_p12, ratio_p60, delta_ratio,
                dmr_status, chromatin_state)

write.table(export_top,
            file.path(TABLES_DIR, "demethylation_ratio_top_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved demethylation_ratio_top_genes.tsv (%d rows)\n", nrow(export_top)))

write.table(state_tests,
            file.path(TABLES_DIR, "demethylation_ratio_by_chromatin_state.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved demethylation_ratio_by_chromatin_state.tsv (%d rows)\n", nrow(state_tests)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 22 SUMMARY: DEMETHYLATION RATIO\n")
cat("========================================================================\n\n")

cat(sprintf("Total genes in mc_dmr: %d\n", nrow(mc_dmr)))
cat(sprintf("Total genes in hmc_dmr: %d\n", nrow(hmc_dmr)))
cat(sprintf("Valid ratio data: %d genes\n", nrow(ratio_data)))

cat(sprintf("\nGroup-level ratio statistics:\n"))
cat(sprintf("  P12 median ratio: %.4f\n", median(ratio_data$ratio_p12, na.rm = TRUE)))
cat(sprintf("  P60 median ratio: %.4f\n", median(ratio_data$ratio_p60, na.rm = TRUE)))
cat(sprintf("  Delta median:     %.4f\n", median(ratio_data$delta_ratio, na.rm = TRUE)))
cat(sprintf("  Paired Wilcoxon:  %s\n", fmt_p(wilcox_paired$p.value)))
cat(sprintf("  Cliff's delta:    %.4f (%s)\n", cd$delta, cd$magnitude))
cat(sprintf("  %% decreased:      %.1f%%\n", pct_decreased))
cat(sprintf("  %% increased:      %.1f%%\n", pct_increased))
cat(sprintf("  %% in dominant direction (%s): %.1f%%\n", DELTA_RATIO_DOMINANT_WORD, pct_dominant))

cat(sprintf("\nCorrelations:\n"))
cat(sprintf("  delta-ratio vs mc_diff:  rho=%.3f (%s)\n",
            rho_mc$estimate, fmt_p(rho_mc$p.value)))
cat(sprintf("  delta-ratio vs hmc_diff: rho=%.3f (%s)\n",
            rho_hmc$estimate, fmt_p(rho_hmc$p.value)))

cat(sprintf("\nTop 5 genes (most %s ratio):\n", DELTA_RATIO_DOMINANT_WORD))
top5 <- ratio_data %>%
  dplyr::arrange(dplyr::desc(DELTA_RATIO_DOMINANT_SIGN * delta_ratio)) %>%
  dplyr::slice_head(n = 5)
for (i in 1:5) {
  cat(sprintf("  %d. %s: delta=%.4f (P12=%.4f, P60=%.4f) [%s]\n",
              i, top5$gene[i], top5$delta_ratio[i],
              top5$ratio_p12[i], top5$ratio_p60[i],
              as.character(top5$chromatin_state[i])))
}

cat(sprintf("\nPer-chromatin-state median delta-ratios:\n"))
for (i in 1:nrow(state_tests)) {
  cat(sprintf("  %s: %.4f (n=%d, %s)\n",
              state_tests$chromatin_state[i], state_tests$median_delta[i],
              state_tests$n[i], state_tests$sig_label[i]))
}

cat(sprintf("\nPer-sample analysis (%d genes):\n", nrow(per_sample_ratios)))
for (i in seq_len(nrow(sample_medians))) {
  cat(sprintf("  %s (%s): median ratio = %.4f\n",
              as.character(sample_medians$short_name[i]),
              sample_medians$timepoint[i], sample_medians$median_ratio[i]))
}

cat(sprintf("\nDelta-ratio column exported in demethylation_ratio_all_genes.tsv\n"))
cat("(read by section 08).\n")

cat("\n--- Output files ---\n")
cat(sprintf("  Figures: %s/22{a-h}_*/\n", OUTPUT_DIR))
cat(sprintf("  Tables:  %s/demethylation_ratio_*.tsv (4 files)\n", TABLES_DIR))

cat("\n=== Section 22 complete ===\n")
