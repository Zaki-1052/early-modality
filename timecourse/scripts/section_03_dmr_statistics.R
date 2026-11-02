# timecourse/scripts/section_03_dmr_statistics.R
# Section 3: DMR Statistics by Genomic Region (P12 vs P60 timecourse)
GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

cat("================================================================================\n")
cat("SECTION 3: DMR STATISTICS BY GENOMIC REGION\n")
cat("================================================================================\n\n")

# Region comparison
region_stats <- data.frame(
  Region = character(), Total = integer(),
  Significant = integer(), Percentage = numeric(),
  stringsAsFactors = FALSE
)

for (region in names(region_dmrs)) {
  region_stats <- rbind(region_stats, data.frame(
    Region = region,
    Total = nrow(region_dmrs[[region]]),
    Significant = sum(region_dmrs[[region]]$significant),
    Percentage = 100 * sum(region_dmrs[[region]]$significant) / nrow(region_dmrs[[region]])
  ))
}
top_region <- as.character(region_stats$Region[which.max(region_stats$Significant)])

region_stats <- region_stats %>%
  mutate(Region = factor(Region, levels = Region[order(Significant, decreasing = TRUE)]))

cat("Creating region comparison bar chart...\n")

p_region <- ggplot(region_stats, aes(x = Region, y = Significant, fill = Region)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", Significant, Percentage)),
            vjust = -0.3, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Significant mC DMRs by Genomic Region (CG Context)",
    subtitle = sprintf("P12 vs P60 (%s) | q < %.2f | Most DMRs: %s",
                       GENOTYPE_LABEL, Q_THRESHOLD, top_region),
    x = "", y = "Number of Significant DMRs"
  ) +
  theme_biomodal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))

save_multiformat_ggplot(p_region, file.path(OUTPUT_DIR, "03a_dmr_by_region"),
                        width = 10, height = 7)

# mC vs hmC comparison for gene bodies
cat("Creating mC vs hmC comparison...\n")

mc_hmc_compare <- data.frame(
  Type = c("5mC", "5hmC"),
  Total = c(nrow(mc_dmr), nrow(hmc_dmr)),
  Significant = c(sum(mc_dmr$significant), sum(hmc_dmr$significant)),
  Percentage = c(100 * sum(mc_dmr$significant) / nrow(mc_dmr),
                 100 * sum(hmc_dmr$significant) / nrow(hmc_dmr))
)

p_mc_hmc <- ggplot(mc_hmc_compare, aes(x = Type, y = Significant, fill = Type)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", Significant, Percentage)),
            vjust = -0.3, size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = COLORS$methylation) +
  labs(
    title = "Gene Body DMRs: 5mC vs 5hmC",
    subtitle = MC_VS_HMC_COMPARISON,
    x = "", y = "Number of Significant DMRs"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

# 3-panel composite (no context baseline or context DMR panels)
p_combined <- (p_region | p_mc_hmc) +
  plot_annotation(
    title = sprintf("P12 vs P60 Timecourse DMR Statistics (%s)", GENOTYPE_LABEL),
    subtitle = "Positive mod_difference = higher at P60",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5, color = "grey40"))
  )

save_multiformat_ggplot(p_combined, file.path(OUTPUT_DIR, "03_dmr_region_statistics"),
                        width = 14, height = 7)

# Direction comparison
cat("Creating Figure 3b: Direction comparison...\n")

mc_sig_stats <- mc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::summarise(
    Hypermethylated = sum(direction == "Hypermethylated"),
    Hypomethylated = sum(direction == "Hypomethylated"),
    Total = n()
  ) %>%
  dplyr::mutate(Hyper_pct = 100 * Hypermethylated / Total,
                Hypo_pct = 100 * Hypomethylated / Total)

hmc_sig_stats <- hmc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::summarise(
    Increased = sum(direction == "Hypermethylated"),
    Decreased = sum(direction == "Hypomethylated"),
    Total = n()
  ) %>%
  dplyr::mutate(Inc_pct = 100 * Increased / Total,
                Dec_pct = 100 * Decreased / Total)

direction_data <- data.frame(
  Modification = c("5mC", "5mC", "5hmC", "5hmC"),
  Direction = c("Higher at P60", "Higher at P12", "Higher at P60", "Higher at P12"),
  Count = c(mc_sig_stats$Hypermethylated, mc_sig_stats$Hypomethylated,
            hmc_sig_stats$Increased, hmc_sig_stats$Decreased),
  Percentage = c(mc_sig_stats$Hyper_pct, mc_sig_stats$Hypo_pct,
                 hmc_sig_stats$Inc_pct, hmc_sig_stats$Dec_pct)
)

direction_data$Modification <- factor(direction_data$Modification, levels = c("5mC", "5hmC"))
direction_data$Direction <- factor(direction_data$Direction,
                                   levels = c("Higher at P60", "Higher at P12"))

p_direction <- ggplot(direction_data, aes(x = Modification, y = Percentage, fill = Direction)) +
  geom_bar(stat = "identity", position = "dodge", color = "black", linewidth = 0.5, width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", Percentage, Count)),
            position = position_dodge(width = 0.7), vjust = -0.3, size = 4, fontface = "bold") +
  scale_fill_manual(values = c("Higher at P60" = "#D7191C", "Higher at P12" = "#2C7BB6"),
                    name = "Direction") +
  scale_y_continuous(limits = c(0, 105), expand = c(0, 0)) +
  labs(
    title = sprintf("Direction of Methylation Changes: P12 vs P60 (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("5mC: %d significant genes | 5hmC: %d significant genes",
                       mc_sig_stats$Total, hmc_sig_stats$Total),
    x = "Methylation Type",
    y = "Percentage of Significant DMRs (%)"
  ) +
  theme_biomodal(base_size = 14) +
  theme(legend.position = "right",
        axis.text.x = element_text(size = 14, face = "bold"),
        plot.title = element_text(size = 16)) +
  annotate("text", x = 1.5, y = 98,
           label = sprintf("mC %s while hmC %s (P60 vs P12)", MC_DIR_WORD, HMC_DIR_WORD),
           size = 4, fontface = "italic", color = "grey30")

save_multiformat_ggplot(p_direction, file.path(OUTPUT_DIR, "03b_direction_comparison"),
                        width = 10, height = 8)

cat("Section 3 complete.\n\n")
