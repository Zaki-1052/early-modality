# timecourse/scripts/section_07_effect_size.R
# Section 7: Effect size distributions in P12 vs P60 timecourse
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_07_effect_size.R <genotype>

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

# =============================================================================
# SECTION 7: EFFECT SIZE DISTRIBUTIONS
# =============================================================================

cat("================================================================================\n")
cat(sprintf("SECTION 7: EFFECT SIZE DISTRIBUTIONS (%s, P12 vs P60)\n", GENOTYPE_LABEL))
cat("================================================================================\n\n")

cat("Creating effect size distribution plots...\n")

effect_subtitle <- function(df, sign_dominant) {
  sig_diff <- df$mod_difference[df$significant]
  dom_diff <- sig_diff[sign(sig_diff) == sign_dominant]
  sprintf("Net mean: %+.2f%% (all %d sig.) | %s-only: %+.2f%% (n=%d, %.0f%%)",
          mean(sig_diff) * 100, length(sig_diff),
          if (sign_dominant > 0) "Increase" else "Decrease",
          mean(dom_diff) * 100, length(dom_diff),
          100 * length(dom_diff) / length(sig_diff))
}

p_hist_mc <- ggplot(mc_dmr, aes(x = mod_difference * 100, fill = significant)) +
  geom_histogram(bins = 50, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey70"),
                    labels = c("TRUE" = "Significant", "FALSE" = "Not Significant"),
                    name = "") +
  labs(
    title = "5mC Effect Size Distribution",
    subtitle = effect_subtitle(mc_dmr, COORD_MC_SIGN),
    x = "5mC Change (P60 − P12, %)", y = "Count"
  ) +
  theme_biomodal()

p_hist_hmc <- ggplot(hmc_dmr, aes(x = mod_difference * 100, fill = significant)) +
  geom_histogram(bins = 50, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("TRUE" = "#377EB8", "FALSE" = "grey70"),
                    labels = c("TRUE" = "Significant", "FALSE" = "Not Significant"),
                    name = "") +
  labs(
    title = "5hmC Effect Size Distribution",
    subtitle = effect_subtitle(hmc_dmr, COORD_HMC_SIGN),
    x = "5hmC Change (P60 − P12, %)", y = "Count"
  ) +
  theme_biomodal()

violin_data <- data.frame(
  Type = c(rep("5mC", sum(mc_dmr$significant)), rep("5hmC", sum(hmc_dmr$significant))),
  Change = c(mc_dmr$mod_difference[mc_dmr$significant] * 100,
             hmc_dmr$mod_difference[hmc_dmr$significant] * 100)
)

p_violin <- ggplot(violin_data, aes(x = Type, y = Change, fill = Type)) +
  geom_violin(alpha = 0.7, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_fill_manual(values = COLORS$methylation) +
  labs(
    title = sprintf("Effect Size Comparison: 5mC vs 5hmC (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("P12 vs P60 | 5mC %s | 5hmC %s | positive = higher at P60",
                       MC_DIR_WORD, HMC_DIR_WORD),
    x = "", y = "Change (P60 − P12, %)"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

p_effect_combined <- (p_hist_mc | p_hist_hmc) / p_violin +
  plot_annotation(
    title = sprintf("Effect Size Distributions: P12 vs P60 (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("Dominant directions: 5mC%s / 5hmC%s | positive = higher at P60",
                       MC_DIR_ARROW, HMC_DIR_ARROW),
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )

save_multiformat_ggplot(p_effect_combined, file.path(OUTPUT_DIR, "07_effect_size_distributions"),
                        width = 14, height = 12)

cat("Section 7 complete.\n\n")
