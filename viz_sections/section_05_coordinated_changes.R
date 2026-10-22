# biomodal/downstream/scripts/viz_sections/section_05_coordinated_changes.R
# Section 5: Coordinated Changes Analysis (Key Insight)
# Standalone script - sources shared config for all dependencies and data

# Run from downstream/ directory
source("viz_sections/_shared_config.R")

# =============================================================================
# SECTION 5: COORDINATED CHANGES ANALYSIS
# =============================================================================

cat("================================================================================\n")
cat("SECTION 5: COORDINATED CHANGES ANALYSIS (KEY INSIGHT)\n")
cat("================================================================================\n\n")

# Merge mC and hmC data by gene
cat("Identifying genes with coordinated mC/hmC changes...\n")

mc_sig <- mc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, mc_diff = mod_difference, mc_q = dmr_qvalue,
                mc_ctrl = mean_mod_group1, mc_mut = mean_mod_group2)

hmc_sig <- hmc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                hmc_ctrl = mean_mod_group1, hmc_mut = mean_mod_group2)

coordinated <- inner_join(mc_sig, hmc_sig, by = "gene")

# Identify genes with the dominant coordinated pattern (data-driven)
coordinated <- coordinated %>%
  mutate(
    coordinated_pattern = (sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN),
    combined_effect = abs(mc_diff) + abs(hmc_diff)
  ) %>%
  arrange(desc(combined_effect))

n_total_coord <- nrow(coordinated)
q_tl <- sum(coordinated$mc_diff < 0 & coordinated$hmc_diff > 0)
q_tr <- sum(coordinated$mc_diff > 0 & coordinated$hmc_diff > 0)
q_bl <- sum(coordinated$mc_diff < 0 & coordinated$hmc_diff < 0)
q_br <- sum(coordinated$mc_diff > 0 & coordinated$hmc_diff < 0)
x_rng <- range(coordinated$mc_diff * 100)
y_rng <- range(coordinated$hmc_diff * 100)
x_pad <- diff(x_rng) * 0.05
y_pad <- diff(y_rng) * 0.05
coord_clr <- function(mc_s, hmc_s) {
  if (mc_s == COORD_MC_SIGN && hmc_s == COORD_HMC_SIGN) "#8E44AD" else "grey40"
}

cat(sprintf("  %d genes significant in both mC and hmC\n", nrow(coordinated)))
cat(sprintf("  %d genes show coordinated %s pattern (%.1f%%)\n",
            sum(coordinated$coordinated_pattern), COORD_ARROW_LABEL,
            100 * sum(coordinated$coordinated_pattern) / nrow(coordinated)))

# Save coordinated changes table
write.table(coordinated, file.path(TABLES_DIR, "coordinated_changes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved coordinated_changes.tsv\n")

# Scatter plot: mC vs hmC change
cat("Creating mC vs hmC scatter plot...\n")

coordinated$label <- ""
coordinated$label[coordinated$gene %in% KEY_GENES_P12] <- coordinated$gene[coordinated$gene %in% KEY_GENES_P12]

p_scatter <- ggplot(coordinated, aes(x = mc_diff * 100, y = hmc_diff * 100)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(aes(color = coordinated_pattern), alpha = 0.6, size = 2) +
  geom_text_repel(
    aes(label = label),
    size = 4,
    max.overlaps = 15,
    box.padding = 0.5,
    fontface = "bold"
  ) +
  scale_color_manual(
    values = c("TRUE" = "#8E44AD", "FALSE" = "grey60"),
    labels = c("TRUE" = COORD_ARROW_LABEL, "FALSE" = "Other"),
    name = "Pattern"
  ) +
  labs(
    title = "Coordinated 5mC and 5hmC Changes",
    subtitle = sprintf("%d genes significant in both | %.0f%% show %s pattern",
                       nrow(coordinated), 100 * mean(coordinated$coordinated_pattern),
                       COORD_ARROW_LABEL),
    x = "5mC Change (%)",
    y = "5hmC Change (%)"
  ) +
  theme_biomodal() +
  annotate("rect",
           xmin = if (COORD_MC_SIGN == 1) 0 else -Inf,
           xmax = if (COORD_MC_SIGN == 1) Inf else 0,
           ymin = if (COORD_HMC_SIGN == 1) 0 else -Inf,
           ymax = if (COORD_HMC_SIGN == 1) Inf else 0,
           alpha = 0.08, fill = "#8E44AD") +
  annotate("text", x = x_rng[1] + x_pad, y = y_rng[2] - y_pad,
           label = sprintf("mC↓/hmC↑\nn=%d (%.1f%%)", q_tl, 100 * q_tl / n_total_coord),
           hjust = 0, vjust = 1, size = 3.2, fontface = "bold",
           color = coord_clr(-1, 1)) +
  annotate("text", x = x_rng[2] - x_pad, y = y_rng[2] - y_pad,
           label = sprintf("mC↑/hmC↑\nn=%d (%.1f%%)", q_tr, 100 * q_tr / n_total_coord),
           hjust = 1, vjust = 1, size = 3.2, fontface = "bold",
           color = coord_clr(1, 1)) +
  annotate("text", x = x_rng[1] + x_pad, y = y_rng[1] + y_pad,
           label = sprintf("mC↓/hmC↓\nn=%d (%.1f%%)", q_bl, 100 * q_bl / n_total_coord),
           hjust = 0, vjust = 0, size = 3.2, fontface = "bold",
           color = coord_clr(-1, -1)) +
  annotate("text", x = x_rng[2] - x_pad, y = y_rng[1] + y_pad,
           label = sprintf("mC↑/hmC↓\nn=%d (%.1f%%)", q_br, 100 * q_br / n_total_coord),
           hjust = 1, vjust = 0, size = 3.2, fontface = "bold",
           color = coord_clr(1, -1))

save_multiformat_ggplot(p_scatter, file.path(OUTPUT_DIR, "05a_mc_hmc_scatter"),
                        width = 10, height = 9)

# Top coordinated genes bar chart
cat("Creating top coordinated genes bar chart...\n")

top_coordinated <- coordinated %>%
  filter(coordinated_pattern) %>%
  head(20) %>%
  mutate(gene = factor(gene, levels = rev(gene)))

top_coord_long <- top_coordinated %>%
  dplyr::select(gene, mc_diff, hmc_diff) %>%
  tidyr::pivot_longer(cols = c(mc_diff, hmc_diff), names_to = "type", values_to = "change") %>%
  dplyr::mutate(
    type = ifelse(type == "mc_diff", "5mC", "5hmC"),
    change_pct = change * 100
  )

p_top_coord <- ggplot(top_coord_long, aes(x = gene, y = change_pct, fill = type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "black") +
  scale_fill_manual(values = COLORS$methylation, name = "Modification") +
  coord_flip() +
  labs(
    title = sprintf("Top 20 Genes with Coordinated %s Pattern", COORD_ARROW_LABEL),
    subtitle = sprintf("%s | genes significant in both marks, ranked by |mC change| + |hmC change|",
                       COORD_TEXT_LABEL),
    x = "", y = "Change (Mutant - Control, %)"
  ) +
  theme_biomodal()

save_multiformat_ggplot(p_top_coord, file.path(OUTPUT_DIR, "05b_top_coordinated_genes"),
                        width = 10, height = 10)

# Detailed locus plots for key genes
cat("Creating detailed locus plots...\n")

#' Describe a gene's mC/hmC quadrant and significance relative to the dominant pattern
describe_gene_pattern <- function(mc_gene, hmc_gene) {
  quadrant <- sprintf("mC%s/hmC%s",
                      if (mc_gene$mod_difference > 0) "↑" else "↓",
                      if (hmc_gene$mod_difference > 0) "↑" else "↓")
  not_sig <- c(if (!mc_gene$significant) "mC", if (!hmc_gene$significant) "hmC")
  if (length(not_sig) > 0) {
    return(sprintf("%s (%s not significant)", quadrant, paste(not_sig, collapse = ", ")))
  }
  is_dominant <- sign(mc_gene$mod_difference) == COORD_MC_SIGN &&
    sign(hmc_gene$mod_difference) == COORD_HMC_SIGN
  if (is_dominant) {
    sprintf("%s (dominant pattern)", quadrant)
  } else {
    sprintf("%s (dominant pattern is %s)", quadrant, COORD_ARROW_LABEL)
  }
}

create_locus_plot <- function(gene_name, mc_data, hmc_data) {
  mc_gene <- mc_data %>% filter(gene == gene_name)
  hmc_gene <- hmc_data %>% filter(gene == gene_name)

  if (nrow(mc_gene) != 1 || nrow(hmc_gene) != 1) {
    stop(sprintf("Locus plot: expected 1 mC and 1 hmC row for %s, got %d and %d",
                 gene_name, nrow(mc_gene), nrow(hmc_gene)))
  }

  # Create data for plotting
  plot_data <- data.frame(
    Condition = rep(c("Control", "Mutant"), 2),
    Type = c("5mC", "5mC", "5hmC", "5hmC"),
    Methylation = c(mc_gene$mean_mod_group1 * 100, mc_gene$mean_mod_group2 * 100,
                    hmc_gene$mean_mod_group1 * 100, hmc_gene$mean_mod_group2 * 100)
  )

  # Calculate changes
  mc_change <- (mc_gene$mean_mod_group2 - mc_gene$mean_mod_group1) * 100
  hmc_change <- (hmc_gene$mean_mod_group2 - hmc_gene$mean_mod_group1) * 100

  p <- ggplot(plot_data, aes(x = Type, y = Methylation, fill = Condition)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    scale_fill_manual(values = COLORS$condition) +
    labs(
      title = sprintf("%s Gene Body Methylation", gene_name),
      subtitle = sprintf("mC: %+.1f%% | hmC: %+.1f%% | %s", mc_change, hmc_change,
                         describe_gene_pattern(mc_gene, hmc_gene)),
      x = "", y = "Methylation Level (%)"
    ) +
    theme_biomodal() +
    # Add significance annotations
    annotate("text", x = 1, y = max(plot_data$Methylation) * 1.1,
             label = sprintf("q = %.1e", mc_gene$dmr_qvalue), size = 3) +
    annotate("text", x = 2, y = max(plot_data$Methylation) * 1.1,
             label = sprintf("q = %.1e", hmc_gene$dmr_qvalue), size = 3)

  return(p)
}

# 05e: one locus plot per KEY_GENES_P12 gene (top coord_dominant genes by -log10(mC q) + -log10(hmC q))
p12_loci_dir <- file.path(OUTPUT_DIR, "05e_p12_key_gene_loci")
p12_key_plots <- list()
for (gene_name in KEY_GENES_P12) {
  p12_key_plots[[gene_name]] <- create_locus_plot(gene_name, mc_dmr, hmc_dmr)
  save_multiformat_ggplot(p12_key_plots[[gene_name]],
                          file.path(p12_loci_dir, sprintf("05e_%s_detail", gene_name)),
                          width = 8, height = 6)
}

# 05 composite: first 4 KEY_GENES_P12
p_key_genes <- wrap_plots(p12_key_plots[1:4], ncol = 2) +
  plot_annotation(
    title = sprintf("Top 4 %s Genes by mC + hmC -log10(q)", COORD_ARROW_LABEL),
    subtitle = sprintf("%s pattern in BAP1-KO", COORD_TEXT_LABEL),
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )

save_multiformat_ggplot(p_key_genes, file.path(OUTPUT_DIR, "05_coordinated_changes"),
                        width = 14, height = 12)

# 05f: adult-timepoint KEY_GENES at P12; each subtitle prints the gene's real quadrant
adult_key_plots <- lapply(KEY_GENES, create_locus_plot, mc_data = mc_dmr, hmc_data = hmc_dmr)
p_adult_key <- wrap_plots(adult_key_plots, ncol = 2) +
  plot_annotation(
    title = "Adult-Timepoint Key Genes in This Dataset",
    subtitle = sprintf("KEY_GENES (adult list) | Dominant pattern here: %s", COORD_ARROW_LABEL),
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )

save_multiformat_ggplot(p_adult_key, file.path(OUTPUT_DIR, "05f_adult_key_genes_at_p12"),
                        width = 14, height = 6 * ceiling(length(KEY_GENES) / 2))

cat("Section 5 complete.\n\n")
