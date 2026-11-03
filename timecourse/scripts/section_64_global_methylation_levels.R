# timecourse/scripts/section_64_global_methylation_levels.R
# Section 64: Global Gene-Body CpG Methylation — P12 vs P60 Timecourse
#
# Computes per-sample mean gene-body mC, hmC and modC fractions from the
# Extract regional-frac TSVs, then tests P12 vs P60 per modality.
#
#   Panel 64a: Per-sample dot+bar by modality (5mC, 5hmC, modC)
#   Panel 64b: Each P60 sample minus the mean of same-sex P12 samples
#   Panel 64c: Composition stacked bar (5mC, 5hmC, unmethylated)
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_64_global_methylation_levels.R <genotype>

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

# =============================================================================
# SECTION 64: GLOBAL GENE-BODY CpG METHYLATION LEVELS
# =============================================================================

cat("================================================================================\n")
cat(sprintf("SECTION 64: GLOBAL GENE-BODY CpG METHYLATION (%s timecourse)\n", toupper(GENOTYPE)))
cat("================================================================================\n\n")

# ---- Data preparation --------------------------------------------------------

cat("Loading per-sample regional fractions from Extract files...\n")

MC_EXTRACT_FILE  <- EXTRACT_PATHS$mc_regional_frac
HMC_EXTRACT_FILE <- EXTRACT_PATHS$hmc_regional_frac

mc_extract <- read.table(gzfile(MC_EXTRACT_FILE), header = TRUE, sep = "\t",
                         stringsAsFactors = FALSE, na.strings = c("", "NA"),
                         check.names = FALSE)
hmc_extract <- read.table(gzfile(HMC_EXTRACT_FILE), header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE, na.strings = c("", "NA"),
                          check.names = FALSE)
cat(sprintf("  mC extract: %d genes x %d columns\n", nrow(mc_extract), ncol(mc_extract)))
cat(sprintf("  hmC extract: %d genes x %d columns\n", nrow(hmc_extract), ncol(hmc_extract)))

mc_suffix  <- "_num_mc_region_frac"
hmc_suffix <- "_num_hmc_region_frac"

mc_sample_cols  <- paste0(SAMPLES$sample_id, mc_suffix)
hmc_sample_cols <- paste0(SAMPLES$sample_id, hmc_suffix)
stopifnot(all(mc_sample_cols %in% colnames(mc_extract)),
          all(hmc_sample_cols %in% colnames(hmc_extract)))

# Per-sample mean gene-body methylation fraction (average across all genes)
per_sample_mc <- colMeans(mc_extract[, mc_sample_cols, drop = FALSE], na.rm = TRUE)
per_sample_hmc <- colMeans(hmc_extract[, hmc_sample_cols, drop = FALSE], na.rm = TRUE)

meth_data <- data.frame(
  sample_id = SAMPLES$sample_id,
  mc   = as.numeric(per_sample_mc[paste0(SAMPLES$sample_id, mc_suffix)]),
  hmc  = as.numeric(per_sample_hmc[paste0(SAMPLES$sample_id, hmc_suffix)]),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(modc = mc + hmc, unmethylated = 1 - modc) %>%
  dplyr::inner_join(
    SAMPLES %>% dplyr::select(sample_id, timepoint, sex, short_name),
    by = "sample_id"
  )
stopifnot(nrow(meth_data) == nrow(SAMPLES))

cat(sprintf("  %d samples: %d P12, %d P60\n",
            nrow(meth_data),
            sum(meth_data$timepoint == "P12"),
            sum(meth_data$timepoint == "P60")))

meth_long <- meth_data %>%
  tidyr::pivot_longer(
    cols = c(mc, hmc, modc),
    names_to = "modality_key",
    values_to = "value"
  ) %>%
  dplyr::mutate(
    modality = factor(
      dplyr::recode(modality_key, mc = "5mC", hmc = "5hmC", modc = "modC"),
      levels = c("5mC", "5hmC", "modC")
    )
  )

condition_summary <- meth_long %>%
  dplyr::group_by(modality, timepoint) %>%
  dplyr::summarise(
    mean_val = mean(value), sd_val = sd(value),
    se_val = sd(value) / sqrt(dplyr::n()), n = dplyr::n(),
    .groups = "drop"
  )

cat("\nPer-timepoint means (gene-body CpG fractions):\n")
for (mod in levels(meth_long$modality)) {
  p12_mean <- condition_summary$mean_val[condition_summary$modality == mod & condition_summary$timepoint == "P12"]
  p60_mean <- condition_summary$mean_val[condition_summary$modality == mod & condition_summary$timepoint == "P60"]
  cat(sprintf("  %s: P12 = %.4f  P60 = %.4f  Delta = %+.4f\n",
              mod, p12_mean, p60_mean, p60_mean - p12_mean))
}

# ---- Statistics --------------------------------------------------------------

cat("\nRunning statistical tests (P12 vs P60, and sex-adjusted lm)...\n")

fmt_p <- function(p) {
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

modality_cols <- c(mc = "mc", hmc = "hmc", modc = "modc")
modality_labels <- c(mc = "5mC", hmc = "5hmC", modc = "modC")

model_data <- meth_data %>%
  dplyr::mutate(timepoint = factor(timepoint, levels = c("P12", "P60")),
                sex = factor(sex, levels = c("Female", "Male")))
stopifnot(!anyNA(model_data$timepoint), !anyNA(model_data$sex))

stats_results <- list()
for (key in names(modality_cols)) {
  col <- modality_cols[[key]]
  p12_vals <- model_data[[col]][model_data$timepoint == "P12"]
  p60_vals <- model_data[[col]][model_data$timepoint == "P60"]

  tt <- t.test(p60_vals, p12_vals)
  wt <- wilcox.test(p60_vals, p12_vals)
  fit <- lm(model_data[[col]] ~ timepoint + sex, data = model_data)
  lm_coef <- summary(fit)$coefficients["timepointP60", ]

  pooled_sd <- sqrt((sd(p12_vals)^2 + sd(p60_vals)^2) / 2)
  d <- if (pooled_sd > 0) (mean(p60_vals) - mean(p12_vals)) / pooled_sd else NA_real_

  stats_results[[key]] <- data.frame(
    modality = modality_labels[[key]],
    n_p12 = length(p12_vals), n_p60 = length(p60_vals),
    p12_mean = mean(p12_vals), p12_sd = sd(p12_vals),
    p60_mean = mean(p60_vals), p60_sd = sd(p60_vals),
    delta_mean = mean(p60_vals) - mean(p12_vals),
    welch_t = as.numeric(tt$statistic), welch_df = as.numeric(tt$parameter),
    welch_p = tt$p.value,
    ranksum_W = as.numeric(wt$statistic), ranksum_p = wt$p.value,
    lm_timepoint_estimate = lm_coef[["Estimate"]],
    lm_timepoint_se = lm_coef[["Std. Error"]],
    lm_timepoint_p = lm_coef[["Pr(>|t|)"]],
    cohens_d = d,
    stringsAsFactors = FALSE
  )

  cat(sprintf("  %s: delta = %+.4f, Welch %s, rank-sum %s, lm (+ sex) est = %+.4f %s, d = %.2f\n",
              modality_labels[[key]], mean(p60_vals) - mean(p12_vals),
              fmt_p(tt$p.value), fmt_p(wt$p.value),
              lm_coef[["Estimate"]], fmt_p(lm_coef[["Pr(>|t|)"]]),
              ifelse(is.na(d), 0, d)))
}
stats_results <- dplyr::bind_rows(stats_results)

# ---- Panel 64a: Per-sample dot+bar, faceted by modality ---------------------

cat("\nCreating Figure 64a: per-sample dot+bar plot...\n")

zoom_layout <- function(mod) {
  vals <- meth_long$value[meth_long$modality == mod]
  summ <- condition_summary[condition_summary$modality == mod, ]
  lo <- min(vals, summ$mean_val - summ$se_val)
  hi <- max(vals, summ$mean_val + summ$se_val)
  pad <- 0.15 * (hi - lo)
  list(ylim = c(lo - pad, hi + 3 * pad), bracket_y = hi + pad, label_y = hi + 2 * pad)
}
zoom_ranges <- lapply(setNames(nm = c("5mC", "5hmC", "modC")), zoom_layout)

p_64a_list <- list()
for (mod in c("5mC", "5hmC", "modC")) {
  mod_data <- meth_long %>% dplyr::filter(modality == mod)
  mod_summary <- condition_summary %>% dplyr::filter(modality == mod)
  mod_stats <- stats_results %>% dplyr::filter(modality == mod)

  p_label <- sprintf("Welch %s\nlm (+ sex) %s",
                     fmt_p(mod_stats$welch_p), fmt_p(mod_stats$lm_timepoint_p))

  p_facet <- ggplot(mod_data, aes(x = timepoint, y = value)) +
    geom_bar(data = mod_summary,
             aes(x = timepoint, y = mean_val, fill = timepoint),
             stat = "identity", width = 0.6, alpha = 0.7) +
    geom_errorbar(data = mod_summary,
                  aes(x = timepoint, y = mean_val,
                      ymin = mean_val - se_val, ymax = mean_val + se_val),
                  width = 0.2, linewidth = 0.6) +
    geom_jitter(aes(shape = sex), width = 0.12, size = 3, alpha = 0.9) +
    annotate("text", x = 1.5, y = zoom_ranges[[mod]]$label_y,
             label = p_label, size = 3.2, fontface = "italic") +
    annotate("segment", x = 1, xend = 2,
             y = zoom_ranges[[mod]]$bracket_y,
             yend = zoom_ranges[[mod]]$bracket_y,
             linewidth = 0.4) +
    scale_fill_manual(values = COLORS$timepoint, guide = "none") +
    scale_shape_manual(values = c("Female" = 16, "Male" = 17), guide = "none") +
    coord_cartesian(ylim = zoom_ranges[[mod]]$ylim) +
    labs(title = mod, x = "", y = "Gene-body CpG fraction") +
    theme_biomodal() +
    theme(plot.title = element_text(size = 14, face = "bold"))

  p_64a_list[[mod]] <- p_facet
}

p_64a_combined <- (p_64a_list[["5mC"]] | p_64a_list[["5hmC"]] | p_64a_list[["modC"]]) +
  plot_annotation(
    title = sprintf("Gene-Body CpG Methylation: P12 vs P60 (%s)", GENOTYPE_LABEL),
    subtitle = "Gene-body CpG regional fractions | Bars = timepoint mean ± SE | Dots = samples (● = female, ▲ = male) | Welch t-test and lm(value ~ timepoint + sex)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 9.5)
    )
  )

save_multiformat_ggplot(p_64a_combined,
                        file.path(OUTPUT_DIR, "64a_global_methylation_dotbar"),
                        width = 14, height = 6)

# ---- Panel 64b: Each P60 sample minus mean of same-sex P12 samples ----------

cat("Creating Figure 64b: each P60 minus same-sex P12 mean...\n")

p12_sex_means <- meth_long %>%
  dplyr::filter(timepoint == "P12") %>%
  dplyr::group_by(modality, sex) %>%
  dplyr::summarise(p12_sex_mean = mean(value), n_p12_sex = dplyr::n(), .groups = "drop")

delta_long <- meth_long %>%
  dplyr::filter(timepoint == "P60") %>%
  dplyr::inner_join(p12_sex_means, by = c("modality", "sex")) %>%
  dplyr::mutate(
    delta = value - p12_sex_mean,
    direction = ifelse(delta > 0, "Increased", "Decreased"),
    short_name = factor(short_name,
      levels = SAMPLES$short_name[SAMPLES$timepoint == "P60"])
  )
stopifnot(nrow(delta_long) == sum(meth_long$timepoint == "P60"))

cat("  P60 minus same-sex P12 mean:\n")
for (i in seq_len(nrow(delta_long))) {
  cat(sprintf("    %s %s: %+.4f (P12 mean of %d %s = %.4f)\n",
              as.character(delta_long$short_name[i]),
              as.character(delta_long$modality[i]),
              delta_long$delta[i], delta_long$n_p12_sex[i],
              tolower(delta_long$sex[i]), delta_long$p12_sex_mean[i]))
}

n_increased <- delta_long %>%
  dplyr::group_by(modality) %>%
  dplyr::summarise(n_up = sum(delta > 0), n = dplyr::n(), .groups = "drop")
increased_text <- paste(sprintf("%s %d/%d", as.character(n_increased$modality),
                                n_increased$n_up, n_increased$n),
                        collapse = ", ")

p_64b <- ggplot(delta_long, aes(x = short_name, y = delta, color = direction)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(xend = short_name, y = 0, yend = delta), linewidth = 1.5) +
  geom_point(size = 4) +
  geom_text(aes(label = sprintf("%+.3f", delta)),
            vjust = ifelse(delta_long$delta > 0, -1, 1.5), size = 3) +
  scale_color_manual(values = c("Increased" = "#B2182B", "Decreased" = "#2166AC"),
                     name = "Direction\n(P60 − P12)") +
  facet_wrap(~ modality, scales = "free_y") +
  labs(
    title = "Per-P60-Sample Methylation Change vs Same-Sex P12 Mean",
    subtitle = sprintf("Each P60 minus mean of same-sex P12 samples | Increased: %s",
                       increased_text),
    x = "P60 sample", y = "Delta (fraction)"
  ) +
  theme_biomodal() +
  theme(strip.text = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

save_multiformat_ggplot(p_64b,
                        file.path(OUTPUT_DIR, "64b_p60_vs_sex_p12_mean"),
                        width = 12, height = 6)

# ---- Panel 64c: Composition stacked bar -------------------------------------

cat("Creating Figure 64c: composition stacked bar...\n")

comp_data <- meth_data %>%
  dplyr::group_by(timepoint) %>%
  dplyr::summarise(
    `5mC` = mean(mc),
    `5hmC` = mean(hmc),
    Unmethylated = mean(unmethylated),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = c("5mC", "5hmC", "Unmethylated"),
    names_to = "component",
    values_to = "frac"
  ) %>%
  dplyr::mutate(
    component = factor(component, levels = c("Unmethylated", "5hmC", "5mC"))
  )

comp_colors <- c("5mC"  = COLORS$methylation[["5mC"]],
                 "5hmC" = COLORS$methylation[["5hmC"]],
                 "Unmethylated" = "grey70")

p_64c <- ggplot(comp_data, aes(x = timepoint, y = frac, fill = component)) +
  geom_bar(stat = "identity", width = 0.6, color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", frac)),
            position = position_stack(vjust = 0.5), size = 3.5,
            color = ifelse(comp_data$component == "5mC", "white", "black")) +
  scale_fill_manual(values = comp_colors, name = "Component") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    title = "CpG Methylation Composition",
    subtitle = sprintf("Gene-body CpG regional fractions, timepoint mean (%s)", GENOTYPE_LABEL),
    x = "", y = "Fraction"
  ) +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_64c,
                        file.path(OUTPUT_DIR, "64c_composition_stacked"),
                        width = 7, height = 7)

# ---- Combined figure ---------------------------------------------------------

cat("Creating combined Figure 64...\n")

p_64_combined <- p_64a_combined /
  (p_64b | p_64c) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = sprintf("Global Gene-Body CpG Methylation: P12 vs P60 (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("P60 − P12 mean: 5mC %+.4f, 5hmC %+.4f, modC %+.4f",
                       stats_results$delta_mean[stats_results$modality == "5mC"],
                       stats_results$delta_mean[stats_results$modality == "5hmC"],
                       stats_results$delta_mean[stats_results$modality == "modC"]),
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 11)
    )
  )

save_multiformat_ggplot(p_64_combined,
                        file.path(OUTPUT_DIR, "64_global_methylation_levels"),
                        width = 16, height = 12)

# ---- Save tables -------------------------------------------------------------

cat("\nSaving summary tables...\n")

sample_summary <- meth_data %>%
  dplyr::select(sample_id, timepoint, sex, mc, hmc, modc, unmethylated) %>%
  dplyr::rename(`5mC_frac` = mc, `5hmC_frac` = hmc, `modC_frac` = modc,
                unmethylated_frac = unmethylated)

write.table(sample_summary,
            file.path(TABLES_DIR, "64_global_methylation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: 64_global_methylation_summary.tsv\n")

write.table(stats_results,
            file.path(TABLES_DIR, "64_statistics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: 64_statistics.tsv\n")

write.table(delta_long %>%
              dplyr::select(sample_id, short_name, sex, modality, value,
                            p12_sex_mean, n_p12_sex, delta),
            file.path(TABLES_DIR, "64_p60_vs_sex_p12_mean.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: 64_p60_vs_sex_p12_mean.tsv\n")

cat("\n=== Section 64 complete ===\n")
