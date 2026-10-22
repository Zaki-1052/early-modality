# biomodal/downstream/scripts/viz_sections/section_10_chromatin_state.R
# Section 10: Histone Mark Chromatin State Analysis
# Standalone script - sources shared config for all dependencies and data
# NOTE: This section depends on the 'coordinated' data frame from Section 5.
# The coordinated analysis is re-computed here so this script is self-contained.

# Run from downstream/ directory
source("viz_sections/_shared_config.R")

# =============================================================================
# Re-compute coordinated changes (from Section 5) for chromatin analysis
# =============================================================================

mc_sig_coord <- mc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, mc_diff = mod_difference, mc_q = dmr_qvalue,
                mc_ctrl = mean_mod_group1, mc_mut = mean_mod_group2)

hmc_sig_coord <- hmc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                hmc_ctrl = mean_mod_group1, hmc_mut = mean_mod_group2)

coordinated <- inner_join(mc_sig_coord, hmc_sig_coord, by = "gene")

coordinated <- coordinated %>%
  mutate(
    coordinated_pattern = (sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN),
    opposite_pattern = (sign(mc_diff) == -COORD_MC_SIGN & sign(hmc_diff) == -COORD_HMC_SIGN),
    combined_effect = abs(mc_diff) + abs(hmc_diff)
  ) %>%
  arrange(desc(combined_effect))

OPPOSITE_ARROW_LABEL <- sprintf("mC%s/hmC%s",
                                if (MC_INCREASES) "↓" else "↑",
                                if (HMC_INCREASES) "↓" else "↑")

#' Annotate significant gene-body DMRs with whole-gene histone mark overlaps
#' (*_overlap columns, used by 10c/10h) and the two-window chromatin state
#' (annotate_gene_body_chromatin in _shared_config.R: promoter_* and body_* columns)
#' @param dmr_sig data.frame of significant DMRs (from mc_dmr or hmc_dmr)
annotate_chromatin_state <- function(dmr_sig, chip_peaks, label) {
  dmr_gr <- dmr_to_granges(dmr_sig)
  cat(sprintf("\n  %d significant %s DMRs\n", length(dmr_gr), label))

  overlaps <- compute_chip_overlaps(dmr_gr, chip_peaks)
  cat(sprintf("  %s whole-gene overlap summary:\n", label))
  for (col in colnames(overlaps)) {
    cat(sprintf("    %-18s %5d DMRs (%.1f%%)\n", col, sum(overlaps[[col]]), 100 * mean(overlaps[[col]])))
  }

  dmr_sig <- dplyr::bind_cols(dmr_sig, overlaps)
  dmr_sig <- annotate_gene_body_chromatin(dmr_sig, chip_peaks)
  cat(sprintf("  %s genes with a body window beyond TSS + %d bp: %d (%.1f%%)\n", label,
              TSS_THRESHOLD, sum(dmr_sig$has_body_window), 100 * mean(dmr_sig$has_body_window)))

  cat(sprintf("\n  Chromatin state distribution (significant %s DMRs):\n", label))
  for (state in CHROMATIN_STATE_ORDER) {
    count <- sum(dmr_sig$chromatin_state == state)
    cat(sprintf("    %-20s: %5d (%.1f%%)\n", state, count, 100 * count / nrow(dmr_sig)))
  }
  dmr_sig
}

# =============================================================================
# SECTION 10: HISTONE MARK CHROMATIN STATE ANALYSIS
# =============================================================================

cat("================================================================================\n")
cat("SECTION 10: HISTONE MARK CHROMATIN STATE ANALYSIS\n")
cat("================================================================================\n\n")

cat("Loading histone mark peak files...\n")

# Load all ChIP-seq peak files
chip_peaks <- list(
  ctcf = load_chip_peaks(CHIP_PEAK_FILES$ctcf, "CTCF"),
  h3k27ac = load_chip_peaks(CHIP_PEAK_FILES$h3k27ac, "H3K27ac"),
  h3k27me3 = load_chip_peaks(CHIP_PEAK_FILES$h3k27me3, "H3K27me3"),
  h3k4me1 = load_chip_peaks(CHIP_PEAK_FILES$h3k4me1, "H3K4me1"),
  h3k4me3 = load_chip_peaks(CHIP_PEAK_FILES$h3k4me3, "H3K4me3"),
  bivalent = load_chip_peaks(CHIP_PEAK_FILES$bivalent, "Bivalent")
)

  cat("\nAnnotating significant mC and hmC DMRs (7 chromatin states, promoter + body windows)...\n")
  mc_sig <- annotate_chromatin_state(mc_dmr %>% dplyr::filter(significant), chip_peaks, "5mC")
  hmc_sig <- annotate_chromatin_state(hmc_dmr %>% dplyr::filter(significant), chip_peaks, "5hmC")

  # -----------------------------------------------------------------------
  # FIGURE 10a: Overall chromatin state distribution
  # -----------------------------------------------------------------------
  cat("\nCreating Figure 10a: Chromatin state distribution...\n")

  state_summary <- mc_sig %>%
    group_by(chromatin_state, direction) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(direction) %>%
    mutate(percentage = 100 * count / sum(count))

  # Bar chart
  p_10a_bar <- ggplot(state_summary, aes(x = chromatin_state, y = percentage, fill = chromatin_state)) +
    geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.1f%%", percentage)), vjust = -0.3, size = 3) +
    facet_wrap(~direction, ncol = 2) +
    scale_fill_manual(values = CHROMATIN_STATE_COLORS) +
    scale_y_continuous(limits = c(0, max(state_summary$percentage) * 1.15), expand = c(0, 0)) +
    labs(
      title = "Chromatin State Distribution of Significant mC DMRs",
      subtitle = sprintf("Hypermethylated: n=%d | Hypomethylated: n=%d",
                         sum(mc_sig$direction == "Hypermethylated"),
                         sum(mc_sig$direction == "Hypomethylated")),
      x = "Chromatin State", y = "Percentage (%)"
    ) +
    theme_biomodal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")

  # Pie chart - overall
  state_overall <- mc_sig %>%
    group_by(chromatin_state) %>%
    summarise(count = n(), .groups = "drop") %>%
    mutate(percentage = 100 * count / sum(count))

  p_10a_pie <- ggplot(state_overall, aes(x = "", y = percentage, fill = chromatin_state)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.3) +
    coord_polar("y", start = 0) +
    scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
    labs(title = "Overall Distribution") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      legend.position = "right"
    ) +
    geom_text(aes(label = ifelse(percentage > 4, sprintf("%.1f%%", percentage), "")),
              position = position_stack(vjust = 0.5), size = 2.5)

  p_10a <- p_10a_bar + p_10a_pie +
    plot_layout(widths = c(2, 1)) +
    plot_annotation(
      title = "Chromatin State Analysis of Differentially Methylated Genes",
      subtitle = "Promoter states: marks at own TSS ± 2 kb | distal states: marks in rest of gene body | Early P12 peaks",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12, color = "grey40")
      )
    )

  save_multiformat_ggplot(p_10a, file.path(OUTPUT_DIR, "10a_chromatin_state_distribution"),
                          width = 14, height = 7)

  # -----------------------------------------------------------------------
  # FIGURE 10b: Chromatin state by methylation direction comparison
  # -----------------------------------------------------------------------
  cat("Creating Figure 10b: Chromatin state by direction...\n")

  # Stacked bar comparison
  p_10b_stacked <- ggplot(state_summary, aes(x = direction, y = percentage, fill = chromatin_state)) +
    geom_bar(stat = "identity", position = "stack", color = "white", linewidth = 0.2) +
    scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
    scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
    labs(
      title = "Chromatin State by Methylation Direction",
      x = "Direction", y = "Percentage (%)"
    ) +
    theme_biomodal()

  # Grouped bar comparison
  p_10b_grouped <- ggplot(state_summary, aes(x = chromatin_state, y = percentage, fill = direction)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8),
             width = 0.7, color = "black", linewidth = 0.2) +
    scale_fill_manual(values = COLORS$direction, name = "Direction") +
    scale_y_continuous(limits = c(0, max(state_summary$percentage) * 1.1), expand = c(0, 0)) +
    labs(
      title = "Comparison by Chromatin State",
      subtitle = "Chromatin state share within hypermethylated vs hypomethylated mC DMRs",
      x = "Chromatin State", y = "Percentage (%)"
    ) +
    theme_biomodal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "top")

  p_10b <- p_10b_stacked / p_10b_grouped +
    plot_annotation(
      title = "Methylation Direction vs Chromatin State",
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
    )

  save_multiformat_ggplot(p_10b, file.path(OUTPUT_DIR, "10b_chromatin_by_methylation_direction"),
                          width = 12, height = 10)

  # -----------------------------------------------------------------------
  # FIGURE 10f: Standalone stacked bar for presentation
  # -----------------------------------------------------------------------
  cat("Creating Figure 10f: Presentation stacked bar...\n")

  direction_totals <- mc_sig %>%
    group_by(direction) %>%
    summarise(n_total = n(), .groups = "drop")

  p_10f <- ggplot(state_summary, aes(x = direction, y = percentage, fill = chromatin_state)) +
    geom_bar(stat = "identity", position = "stack", color = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(percentage > 3, sprintf("%.1f%%", percentage), "")),
              position = position_stack(vjust = 0.5), size = 3.5, fontface = "bold") +
    geom_text(data = direction_totals,
              aes(x = direction, y = 103, label = sprintf("n = %s", formatC(n_total, format = "d", big.mark = ","))),
              inherit.aes = FALSE, size = 4, fontface = "italic") +
    scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
    scale_y_continuous(limits = c(0, 108), expand = c(0, 0)) +
    labs(
      title = "Chromatin State of Significant mC DMRs by Methylation Direction",
      subtitle = "Promoter states: own TSS ± 2 kb | distal states: rest of gene body",
      x = "Direction", y = "Percentage (%)"
    ) +
    theme_biomodal() +
    theme(legend.position = "bottom",
          legend.text = element_text(size = 10),
          axis.text.x = element_text(size = 12, face = "bold"))

  save_multiformat_ggplot(p_10f, file.path(OUTPUT_DIR, "10f_chromatin_stacked_presentation"),
                          width = 8, height = 7)

  # -----------------------------------------------------------------------
  # FIGURE 10c: Histone mark overlap heatmap
  # -----------------------------------------------------------------------
  cat("Creating Figure 10c: Histone mark overlap heatmap...\n")

  # Calculate overlap percentages by direction
  mark_overlap <- mc_sig %>%
    group_by(direction) %>%
    summarise(
      CTCF = 100 * mean(CTCF_overlap),
      H3K27ac = 100 * mean(H3K27ac_overlap),
      H3K27me3 = 100 * mean(H3K27me3_overlap),
      H3K4me1 = 100 * mean(H3K4me1_overlap),
      H3K4me3 = 100 * mean(H3K4me3_overlap),
      Bivalent = 100 * mean(Bivalent_overlap),
      .groups = "drop"
    ) %>%
    pivot_longer(cols = -direction, names_to = "Mark", values_to = "Percentage")

  # Add overall row
  mark_overall <- mc_sig %>%
    summarise(
      CTCF = 100 * mean(CTCF_overlap),
      H3K27ac = 100 * mean(H3K27ac_overlap),
      H3K27me3 = 100 * mean(H3K27me3_overlap),
      H3K4me1 = 100 * mean(H3K4me1_overlap),
      H3K4me3 = 100 * mean(H3K4me3_overlap),
      Bivalent = 100 * mean(Bivalent_overlap)
    ) %>%
    mutate(direction = "All Significant") %>%
    pivot_longer(cols = -direction, names_to = "Mark", values_to = "Percentage")

  mark_overlap <- bind_rows(mark_overall, mark_overlap)
  mark_overlap$direction <- factor(mark_overlap$direction,
                                   levels = c("All Significant", "Hypermethylated", "Hypomethylated"))

  p_10c <- ggplot(mark_overlap, aes(x = Mark, y = direction, fill = Percentage)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.1f%%", Percentage)), size = 4) +
    scale_fill_gradient2(low = "white", mid = "#fee090", high = "#d73027",
                         midpoint = 50, name = "% Overlap", limits = c(0, 100)) +
    labs(
      title = "Histone Mark Overlap at Significant mC DMRs",
      subtitle = "% of DMRs whose whole gene interval overlaps each histone mark",
      x = "Histone Mark", y = ""
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
      axis.text.x = element_text(face = "bold", size = 11),
      axis.text.y = element_text(size = 11),
      panel.grid = element_blank()
    )

  save_multiformat_ggplot(p_10c, file.path(OUTPUT_DIR, "10c_chip_mark_overlap_heatmap"),
                          width = 10, height = 5)

  # -----------------------------------------------------------------------
  # FIGURE 10d: Chromatin state of coordinated genes
  # -----------------------------------------------------------------------
  cat("Creating Figure 10d: Coordinated genes chromatin state...\n")

  # Bar + pie of the mC-DMR chromatin state for one gene set (genes significant in both marks)
  plot_quadrant_chromatin <- function(gene_set, arrow_label) {
    set_mc <- mc_sig %>% dplyr::filter(gene %in% gene_set)
    stopifnot(nrow(set_mc) == length(gene_set))

    state_counts <- set_mc %>%
      group_by(chromatin_state) %>%
      summarise(count = n(), .groups = "drop") %>%
      mutate(percentage = 100 * count / sum(count))

    p_bar <- ggplot(state_counts, aes(x = chromatin_state, y = percentage, fill = chromatin_state)) +
      geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
      geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", percentage, count)), vjust = -0.1, size = 3) +
      scale_fill_manual(values = CHROMATIN_STATE_COLORS) +
      scale_y_continuous(limits = c(0, max(state_counts$percentage) * 1.2), expand = c(0, 0)) +
      labs(
        title = sprintf("Chromatin State of %s Genes", arrow_label),
        subtitle = sprintf("n = %d genes significant in both 5mC and 5hmC", nrow(set_mc)),
        x = "Chromatin State", y = "Percentage (%)"
      ) +
      theme_biomodal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")

    p_pie <- ggplot(state_counts, aes(x = "", y = percentage, fill = chromatin_state)) +
      geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.3) +
      coord_polar("y", start = 0) +
      scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
      labs(title = "Distribution") +
      theme_void() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "right"
      ) +
      geom_text(aes(label = ifelse(percentage > 5, sprintf("%.0f%%", percentage), "")),
                position = position_stack(vjust = 0.5), size = 3)

    p_bar + p_pie +
      plot_layout(widths = c(2, 1)) +
      plot_annotation(
        title = sprintf("Chromatin State of %s Genes", arrow_label),
        subtitle = "Promoter states: own TSS ± 2 kb | distal states: rest of gene body | Early P12 peaks",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.subtitle = element_text(hjust = 0.5, size = 12, color = "grey40")
        )
      )
  }

  p_10d <- plot_quadrant_chromatin(coordinated$gene[coordinated$coordinated_pattern],
                                   COORD_ARROW_LABEL)
  save_multiformat_ggplot(p_10d, file.path(OUTPUT_DIR, "10d_coordinated_genes_chromatin"),
                          width = 13, height = 6)

  cat("Creating Figure 10d2: Opposite-quadrant genes chromatin state...\n")
  p_10d2 <- plot_quadrant_chromatin(coordinated$gene[coordinated$opposite_pattern],
                                    OPPOSITE_ARROW_LABEL)
  save_multiformat_ggplot(p_10d2, file.path(OUTPUT_DIR, "10d2_opposite_quadrant_genes_chromatin"),
                          width = 13, height = 6)

  # -----------------------------------------------------------------------
  # FIGURE 10e: Top genes with chromatin annotations
  # -----------------------------------------------------------------------
  cat("Creating Figure 10e: Top genes with chromatin annotations...\n")

  # Get top 20 coordinated genes with chromatin state
  top_coord_chrom <- coordinated %>%
    dplyr::filter(coordinated_pattern) %>%
    head(20) %>%
    left_join(mc_sig %>% dplyr::select(gene, chromatin_state), by = "gene")

  if (nrow(top_coord_chrom) > 0) {
    top_coord_chrom <- top_coord_chrom %>%
      mutate(gene = factor(gene, levels = rev(unique(gene))))

    p_10e <- ggplot(top_coord_chrom, aes(x = gene, y = combined_effect * 100, fill = chromatin_state)) +
      geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.3) +
      geom_text(aes(label = as.character(chromatin_state)),
                hjust = -0.1, size = 3, color = "grey30") +
      scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
      coord_flip() +
      labs(
        title = sprintf("Top 20 Coordinated %s Genes with Chromatin State Annotation",
                        COORD_ARROW_LABEL),
        subtitle = "Sorted by combined effect (|mC change| + |hmC change|)",
        x = "", y = "Combined Effect (%)"
      ) +
      theme_biomodal() +
      theme(legend.position = "bottom")

    save_multiformat_ggplot(p_10e, file.path(OUTPUT_DIR, "10e_top_genes_chromatin_annotation"),
                            width = 12, height = 10)
  }

  # -----------------------------------------------------------------------
  # Save chromatin state annotations
  # -----------------------------------------------------------------------
  cat("\nSaving chromatin state annotation tables...\n")

  # Full annotation table
  write.table(mc_sig, file.path(TABLES_DIR, "dmr_chromatin_state_annotation.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("  Saved: dmr_chromatin_state_annotation.tsv\n")

  # Summary table
  chromatin_summary <- mc_sig %>%
    group_by(chromatin_state, direction) %>%
    summarise(
      count = n(),
      mean_mc_change = mean(mod_difference) * 100,
      median_mc_change = median(mod_difference) * 100,
      .groups = "drop"
    ) %>%
    pivot_wider(names_from = direction,
                values_from = c(count, mean_mc_change, median_mc_change))

  write.table(chromatin_summary, file.path(TABLES_DIR, "chromatin_state_summary.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("  Saved: chromatin_state_summary.tsv\n")

# =============================================================================
# FIGURES 10g-10h: 5hmC DMR chromatin state (same classification as 5mC)
# =============================================================================

HMC_DIRECTION_LABELS <- c("Hypermethylated" = "5hmC increase", "Hypomethylated" = "5hmC decrease")
hmc_sig$hmc_direction <- factor(HMC_DIRECTION_LABELS[hmc_sig$direction],
                                levels = HMC_DIRECTION_LABELS)

cat("\nCreating Figure 10g: 5hmC chromatin state distribution...\n")

hmc_state_summary <- hmc_sig %>%
  group_by(chromatin_state, hmc_direction) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(hmc_direction) %>%
  mutate(percentage = 100 * count / sum(count))

p_10g <- ggplot(hmc_state_summary, aes(x = chromatin_state, y = percentage, fill = chromatin_state)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", percentage)), vjust = -0.3, size = 3) +
  facet_wrap(~hmc_direction, ncol = 2) +
  scale_fill_manual(values = CHROMATIN_STATE_COLORS) +
  scale_y_continuous(limits = c(0, max(hmc_state_summary$percentage) * 1.15), expand = c(0, 0)) +
  labs(
    title = "Chromatin State Distribution of Significant 5hmC DMRs",
    subtitle = sprintf("5hmC increase: n=%d | 5hmC decrease: n=%d | Early P12 peaks",
                       sum(hmc_sig$hmc_direction == "5hmC increase"),
                       sum(hmc_sig$hmc_direction == "5hmC decrease")),
    x = "Chromatin State", y = "Percentage (%)"
  ) +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

save_multiformat_ggplot(p_10g, file.path(OUTPUT_DIR, "10g_hmc_chromatin_state_distribution"),
                        width = 12, height = 7)

cat("Creating Figure 10h: 5hmC histone mark overlap heatmap...\n")

overlap_cols <- c("CTCF_overlap", "H3K27ac_overlap", "H3K27me3_overlap",
                  "H3K4me1_overlap", "H3K4me3_overlap", "Bivalent_overlap")

hmc_mark_by_direction <- hmc_sig %>%
  group_by(row_group = as.character(hmc_direction)) %>%
  summarise(across(all_of(overlap_cols), ~ 100 * mean(.x)), .groups = "drop")
hmc_mark_overall <- hmc_sig %>%
  summarise(across(all_of(overlap_cols), ~ 100 * mean(.x))) %>%
  mutate(row_group = "All Significant")

hmc_mark_overlap <- bind_rows(hmc_mark_overall, hmc_mark_by_direction) %>%
  pivot_longer(cols = all_of(overlap_cols), names_to = "Mark", values_to = "Percentage") %>%
  mutate(Mark = sub("_overlap$", "", Mark),
         row_group = factor(row_group, levels = c("All Significant", HMC_DIRECTION_LABELS)))

p_10h <- ggplot(hmc_mark_overlap, aes(x = Mark, y = row_group, fill = Percentage)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), size = 4) +
  scale_fill_gradient2(low = "white", mid = "#fee090", high = "#d73027",
                       midpoint = 50, name = "% Overlap", limits = c(0, 100)) +
  labs(
    title = "Histone Mark Overlap at Significant 5hmC DMRs",
    subtitle = "% of DMRs whose whole gene interval overlaps each histone mark (Early P12 peaks)",
    x = "Histone Mark", y = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    axis.text.x = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 11),
    panel.grid = element_blank()
  )

save_multiformat_ggplot(p_10h, file.path(OUTPUT_DIR, "10h_hmc_chip_mark_overlap_heatmap"),
                        width = 10, height = 5)

write.table(hmc_sig, file.path(TABLES_DIR, "dmr_chromatin_state_annotation_hmc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: dmr_chromatin_state_annotation_hmc.tsv\n")

cat("\nSection 10 complete.\n\n")
