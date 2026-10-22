# viz_sections/section_64_global_methylation_levels.R
# Section 64: Global CpG Methylation Levels — BAP1-KO Mutant vs Wildtype Control
# Standalone script - sources shared config for all dependencies and data
#
# Plots genome-wide autosomal CpG methylation from the DUET upstream summary
# (DATA_PATHS$upstream_csv, modality_summary_cg_autosomes_{mc,hmc,modc,c}):
#   Panel 64a: Per-sample dot+bar by modality (5mC, 5hmC, modC), Welch t-test
#              and lm(value ~ condition + sex) p-values
#   Panel 64b: Each mutant minus the mean of the same-sex controls
#   Panel 64c: Composition stacked bar of the condition means of 5mC, 5hmC and
#              unmethylated C (modality_summary_cg_autosomes_c)
#
# Control and mutant samples are not paired: the data record no pairing.
#
# Run from the repo root:
#   Rscript viz_sections/section_64_global_methylation_levels.R

source("viz_sections/_shared_config.R")

# =============================================================================
# SECTION 64: GLOBAL CpG METHYLATION LEVELS
# =============================================================================

cat("================================================================================\n")
cat("SECTION 64: GLOBAL CpG METHYLATION LEVELS\n")
cat("================================================================================\n\n")

# ---- Data preparation --------------------------------------------------------

cat("Preparing global methylation data...\n")

# Condition, sex and short_name come from SAMPLES, matched by sample_id
meth_data <- upstream %>%
  dplyr::select(
    sample_id,
    mc  = modality_summary_cg_autosomes_mc,
    hmc = modality_summary_cg_autosomes_hmc,
    modc = modality_summary_cg_autosomes_modc,
    unmethylated = modality_summary_cg_autosomes_c
  ) %>%
  dplyr::inner_join(
    SAMPLES %>% dplyr::select(sample_id, condition, sex, batch, short_name),
    by = "sample_id"
  )
stopifnot("Upstream CSV samples do not match SAMPLES" =
            nrow(meth_data) == nrow(SAMPLES) && setequal(meth_data$sample_id, SAMPLES$sample_id))

cat(sprintf("  %d samples: %d Control, %d Mutant\n",
            nrow(meth_data),
            sum(meth_data$condition == "Control"),
            sum(meth_data$condition == "Mutant")))

# Pivot to long format for faceted plotting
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

# Per-condition summary stats
condition_summary <- meth_long %>%
  group_by(modality, condition) %>%
  summarise(
    mean_val = mean(value),
    sd_val = sd(value),
    se_val = sd(value) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

cat("\nPer-condition means:\n")
for (mod in levels(meth_long$modality)) {
  ctrl_mean <- condition_summary$mean_val[condition_summary$modality == mod & condition_summary$condition == "Control"]
  mut_mean <- condition_summary$mean_val[condition_summary$modality == mod & condition_summary$condition == "Mutant"]
  cat(sprintf("  %s: Control = %.3f%%  Mutant = %.3f%%  Delta = %+.3f%%\n",
              mod, ctrl_mean, mut_mean, mut_mean - ctrl_mean))
}

# ---- Statistics --------------------------------------------------------------

cat("\nRunning statistical tests (unpaired Control vs Mutant, and sex-adjusted lm)...\n")

# No control-mutant pairing: the data record none. Each modality gets
#   - Welch two-sample t-test (Mutant vs Control)
#   - Wilcoxon rank-sum test (Mutant vs Control)
#   - lm(value ~ condition + sex): the conditionMutant coefficient
#   - Cohen's d with the pooled SD of the two conditions
fmt_p <- function(p) {
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

modality_cols <- c(mc = "mc", hmc = "hmc", modc = "modc")
modality_labels <- c(mc = "5mC", hmc = "5hmC", modc = "modC")

model_data <- meth_data %>%
  dplyr::mutate(condition = factor(condition, levels = c("Control", "Mutant")),
                sex = factor(sex, levels = c("Female", "Male")))
stopifnot(!anyNA(model_data$condition), !anyNA(model_data$sex))

stats_results <- list()
for (key in names(modality_cols)) {
  col <- modality_cols[[key]]
  ctrl_vals <- model_data[[col]][model_data$condition == "Control"]
  mut_vals  <- model_data[[col]][model_data$condition == "Mutant"]

  tt <- t.test(mut_vals, ctrl_vals)
  wt <- wilcox.test(mut_vals, ctrl_vals)
  fit <- lm(model_data[[col]] ~ condition + sex, data = model_data)
  lm_coef <- summary(fit)$coefficients["conditionMutant", ]

  pooled_sd <- sqrt((sd(ctrl_vals)^2 + sd(mut_vals)^2) / 2)
  d <- (mean(mut_vals) - mean(ctrl_vals)) / pooled_sd

  stats_results[[key]] <- data.frame(
    modality = modality_labels[[key]],
    n_ctrl = length(ctrl_vals), n_mut = length(mut_vals),
    ctrl_mean = mean(ctrl_vals), ctrl_sd = sd(ctrl_vals),
    mut_mean = mean(mut_vals), mut_sd = sd(mut_vals),
    delta_mean = mean(mut_vals) - mean(ctrl_vals),
    welch_t = as.numeric(tt$statistic), welch_df = as.numeric(tt$parameter),
    welch_p = tt$p.value,
    ranksum_W = as.numeric(wt$statistic), ranksum_p = wt$p.value,
    lm_condition_estimate = lm_coef[["Estimate"]],
    lm_condition_se = lm_coef[["Std. Error"]],
    lm_condition_p = lm_coef[["Pr(>|t|)"]],
    cohens_d = d,
    stringsAsFactors = FALSE
  )

  cat(sprintf("  %s: delta = %+.3f, Welch %s, rank-sum %s, lm (+ sex) estimate = %+.3f %s, Cohen's d = %.2f\n",
              modality_labels[[key]], mean(mut_vals) - mean(ctrl_vals),
              fmt_p(tt$p.value), fmt_p(wt$p.value),
              lm_coef[["Estimate"]], fmt_p(lm_coef[["Pr(>|t|)"]]), d))
}
stats_results <- dplyr::bind_rows(stats_results)

# ---- Panel 64a: Per-sample dot+bar, faceted by modality ---------------------

cat("\nCreating Figure 64a: per-sample dot+bar plot...\n")

# Y-axis zoom range per modality, from the data: lowest to highest of the
# per-sample values and condition mean +/- SE, padded by 15% of that span below
# and 45% above (room for the p-value bracket and label).
zoom_layout <- function(mod) {
  vals <- meth_long$value[meth_long$modality == mod]
  summ <- condition_summary[condition_summary$modality == mod, ]
  lo <- min(vals, summ$mean_val - summ$se_val)
  hi <- max(vals, summ$mean_val + summ$se_val)
  pad <- 0.15 * (hi - lo)
  list(ylim = c(lo - pad, hi + 3 * pad), bracket_y = hi + pad, label_y = hi + 2 * pad)
}
zoom_ranges <- lapply(setNames(nm = c("5mC", "5hmC", "modC")), zoom_layout)
for (mod in names(zoom_ranges)) {
  cat(sprintf("  %s y-axis zoom: %.3f to %.3f\n", mod,
              zoom_ranges[[mod]]$ylim[1], zoom_ranges[[mod]]$ylim[2]))
}

# One plot per modality, each with its own zoomed y-axis, joined with patchwork
p_64a_list <- list()
for (mod in c("5mC", "5hmC", "modC")) {
  mod_data <- meth_long %>% dplyr::filter(modality == mod)
  mod_summary <- condition_summary %>% dplyr::filter(modality == mod)
  mod_stats <- stats_results %>% dplyr::filter(modality == mod)

  p_label <- sprintf("Welch %s | lm (+ sex) %s",
                     fmt_p(mod_stats$welch_p), fmt_p(mod_stats$lm_condition_p))

  p_facet <- ggplot(mod_data, aes(x = condition, y = value)) +
    geom_bar(data = mod_summary,
             aes(x = condition, y = mean_val, fill = condition),
             stat = "identity", width = 0.6, alpha = 0.7) +
    geom_errorbar(data = mod_summary,
                  aes(x = condition, y = mean_val,
                      ymin = mean_val - se_val, ymax = mean_val + se_val),
                  width = 0.2, linewidth = 0.6) +
    geom_jitter(aes(shape = sex), width = 0.12, size = 3, alpha = 0.9) +
    annotate("text", x = 1.5, y = zoom_ranges[[mod]]$label_y,
             label = p_label, size = 3.5, fontface = "italic") +
    annotate("segment", x = 1, xend = 2,
             y = zoom_ranges[[mod]]$bracket_y,
             yend = zoom_ranges[[mod]]$bracket_y,
             linewidth = 0.4) +
    scale_fill_manual(values = COLORS$condition, guide = "none") +
    scale_shape_manual(values = c("Female" = 16, "Male" = 17), guide = "none") +
    coord_cartesian(ylim = zoom_ranges[[mod]]$ylim) +
    labs(title = mod, x = "", y = "Methylation (%)") +
    theme_biomodal() +
    theme(plot.title = element_text(size = 14, face = "bold"))

  p_64a_list[[mod]] <- p_facet
}

p_64a_combined <- (p_64a_list[["5mC"]] | p_64a_list[["5hmC"]] | p_64a_list[["modC"]]) +
  plot_annotation(
    title = "Genome-Wide CpG Methylation: BAP1-KO vs Wildtype",
    subtitle = "DUET evoC autosomal CpG | Bars = condition mean ± SE | Dots = individual samples (circle = female, triangle = male) | Welch t-test and lm(value ~ condition + sex)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10)
    )
  )

save_multiformat_ggplot(p_64a_combined,
                        file.path(OUTPUT_DIR, "64a_global_methylation_dotbar"),
                        width = 14, height = 6)

# ---- Panel 64b: Each mutant vs the mean of same-sex controls ----------------

cat("Creating Figure 64b: each mutant minus the same-sex control mean...\n")

ctrl_sex_means <- meth_long %>%
  dplyr::filter(condition == "Control") %>%
  dplyr::group_by(modality, sex) %>%
  dplyr::summarise(ctrl_sex_mean = mean(value), n_ctrl_sex = dplyr::n(), .groups = "drop")

delta_long <- meth_long %>%
  dplyr::filter(condition == "Mutant") %>%
  dplyr::inner_join(ctrl_sex_means, by = c("modality", "sex")) %>%
  dplyr::mutate(
    delta = value - ctrl_sex_mean,
    direction = ifelse(delta > 0, "Increased", "Decreased"),
    short_name = factor(short_name, levels = SAMPLES$short_name[SAMPLES$condition == "Mutant"])
  )
stopifnot("Every mutant needs same-sex controls" =
            nrow(delta_long) == sum(meth_long$condition == "Mutant"))

cat("  Mutant minus same-sex control mean:\n")
for (i in seq_len(nrow(delta_long))) {
  cat(sprintf("    %s %s: %+.3f (control mean of %d %s samples = %.3f)\n",
              as.character(delta_long$short_name[i]), as.character(delta_long$modality[i]),
              delta_long$delta[i], delta_long$n_ctrl_sex[i],
              tolower(delta_long$sex[i]), delta_long$ctrl_sex_mean[i]))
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
  geom_text(aes(label = sprintf("%+.2f", delta)),
            vjust = ifelse(delta_long$delta > 0, -1, 1.5), size = 3) +
  scale_color_manual(values = c("Increased" = "#B2182B", "Decreased" = "#2166AC"),
                     name = "Direction\n(Mut - Ctrl)") +
  facet_wrap(~ modality, scales = "free_y") +
  labs(
    title = "Per-Mutant Methylation Change vs Same-Sex Control Mean",
    subtitle = sprintf("Each mutant minus the mean of the controls of its sex | Increased: %s",
                       increased_text),
    x = "Mutant sample", y = "Delta (percentage points)"
  ) +
  theme_biomodal() +
  theme(strip.text = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

save_multiformat_ggplot(p_64b,
                        file.path(OUTPUT_DIR, "64b_mutant_vs_sex_control_mean"),
                        width = 12, height = 6)

write.table(delta_long %>%
              dplyr::select(sample_id, short_name, sex, modality, value,
                            ctrl_sex_mean, n_ctrl_sex, delta),
            file.path(TABLES_DIR, "64_mutant_vs_sex_control_mean.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: 64_mutant_vs_sex_control_mean.tsv\n")

# ---- Panel 64c: Composition stacked bar -------------------------------------

cat("Creating Figure 64c: composition stacked bar...\n")

comp_data <- meth_data %>%
  group_by(condition) %>%
  summarise(
    `5mC` = mean(mc),
    `5hmC` = mean(hmc),
    Unmethylated = mean(unmethylated),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = c("5mC", "5hmC", "Unmethylated"),
    names_to = "component",
    values_to = "pct"
  ) %>%
  dplyr::mutate(
    component = factor(component, levels = c("Unmethylated", "5hmC", "5mC"))
  )

comp_colors <- c("5mC" = COLORS$methylation[["5mC"]],
                 "5hmC" = COLORS$methylation[["5hmC"]],
                 "Unmethylated" = "grey70")

p_64c <- ggplot(comp_data, aes(x = condition, y = pct, fill = component)) +
  geom_bar(stat = "identity", width = 0.6, color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", pct)),
            position = position_stack(vjust = 0.5), size = 3.5,
            color = ifelse(comp_data$component == "5mC", "white", "black")) +
  scale_fill_manual(values = comp_colors, name = "Component") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    title = "CpG Methylation Composition",
    subtitle = "DUET evoC autosomal CpG | condition mean of per-sample values",
    x = "", y = "Fraction of CpG Sites (%)"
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
    title = "Global CpG Methylation Levels: BAP1-KO vs Wildtype",
    subtitle = sprintf("Mutant - Control mean: 5mC %+.3f, 5hmC %+.3f, modC %+.3f percentage points",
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

# Per-sample summary
sample_summary <- meth_data %>%
  dplyr::select(sample_id, condition, sex, batch, mc, hmc, modc, unmethylated) %>%
  dplyr::rename(`5mC_pct` = mc, `5hmC_pct` = hmc, `modC_pct` = modc,
                unmethylated_pct = unmethylated)

write.table(sample_summary,
            file.path(TABLES_DIR, "64_global_methylation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: 64_global_methylation_summary.tsv\n")

write.table(stats_results,
            file.path(TABLES_DIR, "64_statistics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: 64_statistics.tsv\n")

cat("\n")
cat("================================================================================\n")
cat("SECTION 64 COMPLETE\n")
cat("================================================================================\n")
