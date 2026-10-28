# viz_sections/section_14p12_h2ak119ub_signal.R
# Section 14 (P12): H2AK119ub signal at DMR genes
# Standalone script - sources shared config for all dependencies and data.
#
# Reads the P12 per-gene limma table for the gene window,
# data/k119ub_p12_limma_gb.tsv (from scripts/k119ub_p12_limma.R):
# k119ub_class (Gained / Lost / Not significant / Not tested), logFC
# (log2, Mutant - Control) and the normalized condition means.
# The P51 peak version of this section is section_14_h2ak119ub_correlation.R.
#
# Genes = significant 5mC gene-body DMRs with a tested K119ub value, unless stated.
#   14p12a  normalized K119ub signal by condition, hyper vs hypo genes;
#           Wilcoxon rank-sum of logFC, hyper vs hypo
#   14p12b  % of hyper / hypo genes with K119ub Gained / Lost; Fisher's exact test
#   14p12c  logFC at coord_dominant genes vs all other tested genes (Wilcoxon);
#           top 20 coord_dominant genes by combined_neg_log10_q
#   14p12d  5mC change vs K119ub logFC; Spearman correlation
#   14p12e  5mC direction x sign of K119ub logFC (no FDR cut), observed / expected;
#           Fisher's exact test
#
# Run from the repo root:
#   Rscript viz_sections/section_14p12_h2ak119ub_signal.R

source("viz_sections/_shared_config.R")

K119UB_P12_LIMMA_GB <- file.path(BASE_DIR, "data/k119ub_p12_limma_gb.tsv")
K119UB_CLASS_COLORS <- c("Gained" = COLORS$k119ub[["K119ub Gained"]],
                         "Lost" = COLORS$k119ub[["K119ub Lost"]],
                         "Not significant" = "grey70",
                         "Not tested" = "grey92")
COORD_CAT <- sprintf("Coordinated\n(%s%s/%s%s)", "mC", MC_DIR_ARROW, "hmC", HMC_DIR_ARROW)

cat("================================================================================\n")
cat("SECTION 14 (P12): H2AK119ub SIGNAL AT DMR GENES\n")
cat("================================================================================\n\n")

# =============================================================================
# LOAD K119UB P12 LIMMA TABLE
# =============================================================================

if (!file.exists(K119UB_P12_LIMMA_GB)) {
  stop("K119ub P12 limma table not found: ", K119UB_P12_LIMMA_GB,
       "\nRun scripts/k119ub_p12_limma.R first (command in its header).")
}
k119ub <- read.table(K119UB_P12_LIMMA_GB, header = TRUE, sep = "\t", quote = "",
                     stringsAsFactors = FALSE)
cat(sprintf("Loaded %s: %d genes\n", K119UB_P12_LIMMA_GB, nrow(k119ub)))
print(table(k119ub$k119ub_class))

# Significant 5mC DMR genes with their K119ub values
mc_sig_k <- mc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, chr, start, end, mod_difference, dmr_qvalue, direction) %>%
  dplyr::left_join(k119ub, by = "gene")
if (any(is.na(mc_sig_k$tested))) {
  stop(sprintf("%d significant mC genes are missing from the K119ub table",
               sum(is.na(mc_sig_k$tested))))
}
mc_sig_tested <- mc_sig_k %>% dplyr::filter(tested)

n_hyper <- sum(mc_sig_tested$direction == "Hypermethylated")
n_hypo  <- sum(mc_sig_tested$direction == "Hypomethylated")
cat(sprintf("\nSignificant mC genes: %d (hyper %d, hypo %d)\n", nrow(mc_sig_k),
            sum(mc_sig_k$direction == "Hypermethylated"),
            sum(mc_sig_k$direction == "Hypomethylated")))
cat(sprintf("  with a tested K119ub value: %d (hyper %d, hypo %d)\n",
            nrow(mc_sig_tested), n_hyper, n_hypo))

# -----------------------------------------------------------------------
# FIGURE 14p12a: K119ub signal by condition at hyper / hypo genes
# -----------------------------------------------------------------------
cat("\nCreating Figure 14p12a: K119ub signal by condition...\n")

wilcox_14a <- wilcox.test(mc_sig_tested$logFC[mc_sig_tested$direction == "Hypermethylated"],
                          mc_sig_tested$logFC[mc_sig_tested$direction == "Hypomethylated"])
cat(sprintf("  Wilcoxon rank-sum of logFC, hyper (n=%d) vs hypo (n=%d): p = %.2e\n",
            n_hyper, n_hypo, wilcox_14a$p.value))

signal_14a <- mc_sig_tested %>%
  dplyr::select(gene, direction, ctrl_mean_norm, mut_mean_norm) %>%
  tidyr::pivot_longer(c(ctrl_mean_norm, mut_mean_norm),
                      names_to = "condition", values_to = "signal") %>%
  dplyr::mutate(
    condition = factor(ifelse(condition == "ctrl_mean_norm", "Control", "Mutant"),
                       levels = c("Control", "Mutant")),
    direction = factor(direction, levels = c("Hypermethylated", "Hypomethylated"))
  )
n_zero_14a <- sum(signal_14a$signal == 0)
cat(sprintf("  Condition means equal to 0 (not drawn on the log axis): %d\n", n_zero_14a))

p_14a <- ggplot(signal_14a %>% dplyr::filter(signal > 0),
                aes(x = direction, y = signal, fill = condition)) +
  geom_violin(position = position_dodge(width = 0.8), alpha = 0.6,
              scale = "width", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.15,
               outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  scale_fill_manual(values = COLORS$condition, name = "Condition") +
  scale_y_log10() +
  labs(
    title = "H2AK119ub Signal at Differentially Methylated Genes",
    subtitle = sprintf("Wilcoxon rank-sum of K119ub logFC, hyper (n=%d) vs hypo (n=%d): p = %.2e | K119ub: P12",
                       n_hyper, n_hypo, wilcox_14a$p.value),
    x = "DMR Direction (5mC)",
    y = "Normalized K119ub signal per bp (log10 axis)"
  ) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p_14a, file.path(OUTPUT_DIR, "14p12a_k119ub_p12_signal_by_condition"),
                        width = 8, height = 7)

summary_14a <- mc_sig_tested %>%
  dplyr::group_by(direction) %>%
  dplyr::summarise(
    n = dplyr::n(),
    median_ctrl_norm = median(ctrl_mean_norm),
    median_mut_norm = median(mut_mean_norm),
    median_logFC = median(logFC),
    .groups = "drop"
  ) %>%
  dplyr::mutate(wilcox_logFC_hyper_vs_hypo_p = wilcox_14a$p.value)
print(as.data.frame(summary_14a))
write.table(summary_14a, file.path(TABLES_DIR, "k119ub_p12_condition_signal_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: k119ub_p12_condition_signal_summary.tsv\n")

# -----------------------------------------------------------------------
# FIGURE 14p12b: K119ub Gained / Lost at hyper / hypo genes
# -----------------------------------------------------------------------
cat("\nCreating Figure 14p12b: K119ub Gained / Lost by DMR direction...\n")

count_direction_class <- function(df, dmr_direction, k119ub_class) {
  sum(df$direction == dmr_direction & df$k119ub_class == k119ub_class)
}
hyper_gained <- count_direction_class(mc_sig_tested, "Hypermethylated", "Gained")
hyper_lost   <- count_direction_class(mc_sig_tested, "Hypermethylated", "Lost")
hypo_gained  <- count_direction_class(mc_sig_tested, "Hypomethylated", "Gained")
hypo_lost    <- count_direction_class(mc_sig_tested, "Hypomethylated", "Lost")

cat(sprintf("  Hypermethylated: %d/%d (%.1f%%) Gained, %d/%d (%.1f%%) Lost\n",
            hyper_gained, n_hyper, 100 * hyper_gained / n_hyper,
            hyper_lost, n_hyper, 100 * hyper_lost / n_hyper))
cat(sprintf("  Hypomethylated:  %d/%d (%.1f%%) Gained, %d/%d (%.1f%%) Lost\n",
            hypo_gained, n_hypo, 100 * hypo_gained / n_hypo,
            hypo_lost, n_hypo, 100 * hypo_lost / n_hypo))

fisher_14b <- fisher.test(matrix(c(hyper_gained, hyper_lost, hypo_gained, hypo_lost),
                                 nrow = 2, byrow = TRUE,
                                 dimnames = list(c("Hypermethylated", "Hypomethylated"),
                                                 c("K119ub Gained", "K119ub Lost"))))
cat(sprintf("  Fisher's exact test: OR = %.2f, p = %.2e\n",
            fisher_14b$estimate, fisher_14b$p.value))

overlap_14b <- data.frame(
  DMR_Direction = factor(rep(c("Hypermethylated", "Hypomethylated"), each = 2),
                         levels = c("Hypermethylated", "Hypomethylated")),
  K119ub_Direction = factor(rep(c("K119ub Gained", "K119ub Lost"), 2),
                            levels = c("K119ub Gained", "K119ub Lost")),
  Count = c(hyper_gained, hyper_lost, hypo_gained, hypo_lost),
  Total = rep(c(n_hyper, n_hypo), each = 2)
) %>%
  dplyr::mutate(Percentage = 100 * Count / Total)

p_14b <- ggplot(overlap_14b, aes(x = DMR_Direction, y = Percentage, fill = K119ub_Direction)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7),
           width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", Percentage, Count)),
            position = position_dodge(width = 0.7), vjust = -0.3, size = 3) +
  scale_fill_manual(values = COLORS$k119ub[c("K119ub Gained", "K119ub Lost")],
                    name = "K119ub Change") +
  scale_y_continuous(limits = c(0, max(overlap_14b$Percentage) * 1.3), expand = c(0, 0)) +
  labs(
    title = "H2AK119ub Gained / Lost at Differentially Methylated Genes",
    subtitle = sprintf("Fisher's exact test: OR = %.2f, p = %.2e | limma adj.P.Val < %.2f | K119ub: P12",
                       fisher_14b$estimate, fisher_14b$p.value, Q_THRESHOLD),
    x = "DMR Direction (5mC)", y = "% of DMR Genes with K119ub Gained / Lost"
  ) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p_14b, file.path(OUTPUT_DIR, "14p12b_k119ub_p12_differential_by_direction"),
                        width = 8, height = 7)

overlap_14b_summary <- overlap_14b %>%
  dplyr::mutate(Fisher_OR = unname(fisher_14b$estimate), Fisher_pvalue = fisher_14b$p.value)
write.table(overlap_14b_summary, file.path(TABLES_DIR, "k119ub_p12_differential_dmr_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: k119ub_p12_differential_dmr_summary.tsv\n")

# -----------------------------------------------------------------------
# FIGURE 14p12c: K119ub at coordinated-pattern genes (COORD_MC_SIGN / COORD_HMC_SIGN)
# -----------------------------------------------------------------------
cat("\nCreating Figure 14p12c: K119ub at coordinated genes...\n")

coord_genes <- DIRECTION_GENE_SETS$coord_dominant
k119ub_tested <- k119ub %>%
  dplyr::filter(tested) %>%
  dplyr::mutate(category = factor(ifelse(gene %in% coord_genes, COORD_CAT, "All Other Genes"),
                                  levels = c(COORD_CAT, "All Other Genes")))
n_coord <- sum(k119ub_tested$category == COORD_CAT)
n_other <- sum(k119ub_tested$category == "All Other Genes")

wilcox_14c <- wilcox.test(k119ub_tested$logFC[k119ub_tested$category == COORD_CAT],
                          k119ub_tested$logFC[k119ub_tested$category == "All Other Genes"])
cat(sprintf("  Wilcoxon rank-sum of logFC, coordinated (n=%d) vs other tested genes (n=%d): p = %.2e\n",
            n_coord, n_other, wilcox_14c$p.value))

p_14c_box <- ggplot(k119ub_tested, aes(x = category, y = logFC, fill = category)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_violin(alpha = 0.5, scale = "width") +
  geom_boxplot(width = 0.2, outlier.shape = NA, fill = "white", alpha = 0.7) +
  scale_fill_manual(values = setNames(c("#756BB1", "grey70"), c(COORD_CAT, "All Other Genes"))) +
  labs(
    title = "K119ub logFC at Coordinated Genes",
    subtitle = sprintf("Wilcoxon p = %.2e | n = %d vs %d | K119ub: P12",
                       wilcox_14c$p.value, n_coord, n_other),
    x = "", y = "K119ub log2 fold change (Mutant - Control)"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

coordinated_k119ub <- join_significant_mc_hmc(mc_dmr, hmc_dmr) %>%
  dplyr::filter(gene %in% coord_genes) %>%
  dplyr::left_join(k119ub %>% dplyr::select(gene, tested, logFC, adj.P.Val, k119ub_class),
                   by = "gene") %>%
  dplyr::arrange(dplyr::desc(combined_neg_log10_q))

top_coord_k119ub <- coordinated_k119ub %>%
  head(20) %>%
  dplyr::mutate(
    k119ub_label = ifelse(tested, sprintf("logFC %+.2f, q = %.2g", logFC, adj.P.Val), "not tested"),
    gene = factor(gene, levels = rev(gene)),
    k119ub_class = factor(k119ub_class, levels = names(K119UB_CLASS_COLORS))
  )

p_14c_bar <- ggplot(top_coord_k119ub, aes(x = gene, y = combined_neg_log10_q)) +
  geom_bar(aes(fill = k119ub_class), stat = "identity", width = 0.7,
           color = "black", linewidth = 0.3) +
  geom_text(aes(label = k119ub_label), hjust = -0.1, size = 2.8, color = "grey30") +
  scale_fill_manual(values = K119UB_CLASS_COLORS, name = "K119ub", drop = FALSE) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(
    title = "Top 20 Coordinated Genes",
    subtitle = sprintf("%s genes ranked by -log10(mC q) + -log10(hmC q)", COORD_ARROW_LABEL),
    x = "", y = "-log10(mC q) + -log10(hmC q)"
  ) +
  theme_biomodal() +
  theme(legend.position = "bottom")

p_14c <- p_14c_box + p_14c_bar +
  plot_layout(widths = c(1, 2)) +
  plot_annotation(
    title = sprintf("H2AK119ub Signal at Coordinated %s Genes", COORD_ARROW_LABEL),
    subtitle = sprintf("K119ub: P12 | Coordinated pattern: %s", COORD_TEXT_LABEL),
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40")
    )
  )

save_multiformat_ggplot(p_14c, file.path(OUTPUT_DIR, "14p12c_k119ub_p12_coordinated_genes"),
                        width = 15, height = 9)

write.table(coordinated_k119ub, file.path(TABLES_DIR, "k119ub_p12_coordinated_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: k119ub_p12_coordinated_genes.tsv\n")

# -----------------------------------------------------------------------
# FIGURE 14p12d: 5mC change vs K119ub logFC
# -----------------------------------------------------------------------
cat("\nCreating Figure 14p12d: mC change vs K119ub logFC scatter...\n")

scatter_14d <- mc_sig_tested %>%
  dplyr::mutate(
    mc_pct = mod_difference * 100,
    label_gene = ifelse(gene %in% KEY_GENES_P12, gene, "")
  )
cor_14d <- cor.test(scatter_14d$mc_pct, scatter_14d$logFC, method = "spearman")
cat(sprintf("  Spearman rho = %.3f, p = %.2e, n = %d\n",
            cor_14d$estimate, cor_14d$p.value, nrow(scatter_14d)))

q_up_gain   <- sum(scatter_14d$mc_pct > 0 & scatter_14d$logFC > 0)
q_down_gain <- sum(scatter_14d$mc_pct < 0 & scatter_14d$logFC > 0)
q_down_loss <- sum(scatter_14d$mc_pct < 0 & scatter_14d$logFC < 0)
q_up_loss   <- sum(scatter_14d$mc_pct > 0 & scatter_14d$logFC < 0)

p_14d <- ggplot(scatter_14d, aes(x = mc_pct, y = logFC)) +
  geom_point(aes(color = direction), alpha = 0.4, size = 1.5) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", linewidth = 0.8,
              se = TRUE, alpha = 0.15) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_text_repel(aes(label = label_gene), size = 3, max.overlaps = 15,
                  fontface = "italic", color = "grey20",
                  segment.color = "grey60", segment.size = 0.3) +
  scale_color_manual(values = COLORS$direction, name = "DMR Direction") +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5, size = 3,
           label = sprintf("mC↑ K119ub↑ n=%d", q_up_gain)) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, size = 3,
           label = sprintf("mC↓ K119ub↑ n=%d", q_down_gain)) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.1, vjust = -1, size = 3,
           label = sprintf("mC↓ K119ub↓ n=%d", q_down_loss)) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -1, size = 3,
           label = sprintf("mC↑ K119ub↓ n=%d", q_up_loss)) +
  labs(
    title = "5mC Change vs H2AK119ub Change at Significant DMR Genes",
    subtitle = sprintf("Spearman ρ = %.3f, p = %.2e, n = %d | K119ub: P12",
                       cor_14d$estimate, cor_14d$p.value, nrow(scatter_14d)),
    x = "5mC Change (Mutant - Control, %)",
    y = "K119ub log2 fold change (Mutant - Control)"
  ) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p_14d, file.path(OUTPUT_DIR, "14p12d_mc_vs_k119ub_p12_logfc_scatter"),
                        width = 10, height = 9)

gene_level_table <- mc_sig_k %>%
  dplyr::select(gene, chr, start, end, mod_difference, dmr_qvalue, direction,
                tested, ctrl_mean_norm, mut_mean_norm, logFC, adj.P.Val, k119ub_class) %>%
  dplyr::arrange(dmr_qvalue)
write.table(gene_level_table, file.path(TABLES_DIR, "k119ub_p12_gene_level_annotation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: k119ub_p12_gene_level_annotation.tsv\n")

# -----------------------------------------------------------------------
# FIGURE 14p12e: 5mC direction x sign of K119ub logFC
# -----------------------------------------------------------------------
cat("\nCreating Figure 14p12e: integration heatmap...\n")

cat(sprintf("  Genes with logFC exactly 0 (left out): %d\n", sum(mc_sig_tested$logFC == 0)))
integration_14e <- mc_sig_tested %>%
  dplyr::filter(logFC != 0) %>%
  dplyr::mutate(
    mc_direction = factor(ifelse(mod_difference > 0, "mC Up", "mC Down"),
                          levels = c("mC Up", "mC Down")),
    k119ub_direction = factor(ifelse(logFC > 0, "K119ub logFC > 0", "K119ub logFC < 0"),
                              levels = c("K119ub logFC > 0", "K119ub logFC < 0"))
  )
quad_table <- table(integration_14e$mc_direction, integration_14e$k119ub_direction)
cat("  Contingency table:\n")
print(quad_table)
if (any(rowSums(quad_table) == 0) || any(colSums(quad_table) == 0)) {
  stop("14p12e: the 2x2 table has an empty row or column (table above)")
}

fisher_14e <- fisher.test(quad_table)
cat(sprintf("  Fisher's exact test: OR = %.2f, p = %.2e, n = %d\n",
            fisher_14e$estimate, fisher_14e$p.value, sum(quad_table)))

expected_14e <- outer(rowSums(quad_table), colSums(quad_table)) / sum(quad_table)
heatmap_14e <- as.data.frame(quad_table)
colnames(heatmap_14e) <- c("mc_direction", "k119ub_direction", "Observed")
heatmap_14e$Expected <- as.vector(expected_14e)
heatmap_14e$Obs_Exp <- heatmap_14e$Observed / heatmap_14e$Expected
heatmap_14e$label <- sprintf("Obs: %d\nExp: %.1f\nObs/Exp: %.2f",
                             heatmap_14e$Observed, heatmap_14e$Expected, heatmap_14e$Obs_Exp)

p_14e <- ggplot(heatmap_14e, aes(x = k119ub_direction, y = mc_direction, fill = Obs_Exp)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = label), size = 4, lineheight = 1.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 1, name = "Obs/Exp") +
  labs(
    title = "Integration: 5mC Direction x H2AK119ub Direction",
    subtitle = sprintf("Fisher's exact test: OR = %.2f, p = %.2e, n = %d | sign of logFC, no FDR cut | K119ub: P12",
                       fisher_14e$estimate, fisher_14e$p.value, sum(quad_table)),
    x = "Sign of K119ub logFC (Mutant - Control)",
    y = "5mC DMR Direction"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    axis.text = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    panel.grid = element_blank(),
    legend.position = "right"
  )

save_multiformat_ggplot(p_14e, file.path(OUTPUT_DIR, "14p12e_k119ub_p12_integration_heatmap"),
                        width = 9, height = 7)

integration_14e_table <- heatmap_14e %>%
  dplyr::select(mc_direction, k119ub_direction, Observed, Expected, Obs_Exp) %>%
  dplyr::mutate(Fisher_OR = unname(fisher_14e$estimate), Fisher_pvalue = fisher_14e$p.value)
write.table(integration_14e_table, file.path(TABLES_DIR, "k119ub_p12_integration_table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: k119ub_p12_integration_table.tsv\n")

# -----------------------------------------------------------------------
# Print summary
# -----------------------------------------------------------------------
cat("\n")
cat("================================================================================\n")
cat("SECTION 14 (P12) SUMMARY\n")
cat("================================================================================\n")
cat(sprintf("K119ub genes (gene window): %d | tested: %d | Gained: %d | Lost: %d\n",
            nrow(k119ub), sum(k119ub$tested), sum(k119ub$k119ub_class == "Gained"),
            sum(k119ub$k119ub_class == "Lost")))
cat(sprintf("Significant mC genes with a tested K119ub value: %d (hyper %d, hypo %d)\n",
            nrow(mc_sig_tested), n_hyper, n_hypo))
cat(sprintf("14p12a: Wilcoxon logFC hyper vs hypo: p = %.2e\n", wilcox_14a$p.value))
cat(sprintf("14p12b: Fisher OR = %.2f, p = %.2e\n", fisher_14b$estimate, fisher_14b$p.value))
cat(sprintf("14p12c: Wilcoxon logFC coordinated vs other: p = %.2e (n = %d vs %d)\n",
            wilcox_14c$p.value, n_coord, n_other))
cat(sprintf("14p12d: Spearman rho = %.3f, p = %.2e, n = %d\n",
            cor_14d$estimate, cor_14d$p.value, nrow(scatter_14d)))
cat(sprintf("14p12e: Fisher OR = %.2f, p = %.2e, n = %d\n",
            fisher_14e$estimate, fisher_14e$p.value, sum(quad_table)))

cat("\nSection 14 (P12) complete.\n\n")
