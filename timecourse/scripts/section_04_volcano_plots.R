# timecourse/scripts/section_04_volcano_plots.R
# Section 4: Volcano Plots (P12 vs P60 timecourse)
GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

cat("================================================================================\n")
cat("SECTION 4: VOLCANO PLOTS\n")
cat("================================================================================\n\n")

select_key_genes <- function(df) {
  df$gene[df$gene %in% KEY_GENES_TIMECOURSE & df$significant]
}

select_top_genes <- function(df, n_per_direction) {
  df %>%
    dplyr::filter(significant) %>%
    dplyr::arrange(dmr_qvalue, dplyr::desc(abs(mod_difference))) %>%
    dplyr::group_by(direction) %>%
    dplyr::slice_head(n = n_per_direction) %>%
    dplyr::ungroup() %>%
    dplyr::pull(gene)
}

create_volcano <- function(df, title, subtitle, meth_type = "5mC") {
  key_genes <- select_key_genes(df)
  top_genes <- select_top_genes(df, TOP_N_LABEL)
  cat(sprintf("  %s key genes labeled (%d): %s\n", meth_type, length(key_genes),
              paste(key_genes, collapse = ", ")))
  cat(sprintf("  %s top genes labeled (%d): %s\n", meth_type, length(top_genes),
              paste(top_genes, collapse = ", ")))

  df$label <- ifelse(df$gene %in% c(key_genes, top_genes), df$gene, "")
  df$label_fontface <- ifelse(df$gene %in% key_genes, "bold", "plain")

  df$color_group <- case_when(
    !df$significant ~ "Not Significant",
    df$mod_difference > 0 ~ "Hypermethylated",
    TRUE ~ "Hypomethylated"
  )

  df$neg_log10_q_capped <- pmin(df$neg_log10_q, 300)

  p <- ggplot(df, aes(x = mod_difference * 100, y = neg_log10_q_capped)) +
    geom_point(aes(color = color_group), alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = -log10(Q_THRESHOLD), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40") +
    geom_text_repel(
      aes(label = label, fontface = label_fontface),
      size = 3.5, max.overlaps = Inf,
      box.padding = 0.5, segment.color = "grey50"
    ) +
    scale_color_manual(
      values = c("Hypermethylated" = "#D7191C",
                 "Hypomethylated" = "#2C7BB6",
                 "Not Significant" = "grey70"),
      labels = c("Hypermethylated" = "Higher at P60",
                 "Hypomethylated" = "Higher at P12",
                 "Not Significant" = "Not Significant"),
      name = "Direction"
    ) +
    labs(title = title, subtitle = subtitle,
         x = sprintf("%s difference (P60 − P12, %%)", meth_type),
         y = expression(-log[10](q-value))) +
    theme_biomodal() +
    theme(legend.position = "bottom")

  return(p)
}

cat("Creating 5mC volcano plot...\n")
p_volcano_mc <- create_volcano(
  mc_dmr,
  "Gene Body 5mC Differential Methylation",
  sprintf("P12 vs P60 (%s) | %d significant (q < %.2f)",
          GENOTYPE_LABEL, sum(mc_dmr$significant), Q_THRESHOLD),
  "5mC"
)

save_multiformat_ggplot(p_volcano_mc, file.path(OUTPUT_DIR, "04a_volcano_mc"),
                        width = 10, height = 8)

cat("Creating 5hmC volcano plot...\n")
p_volcano_hmc <- create_volcano(
  hmc_dmr,
  "Gene Body 5hmC Differential Methylation",
  sprintf("P12 vs P60 (%s) | %d significant (q < %.2f)",
          GENOTYPE_LABEL, sum(hmc_dmr$significant), Q_THRESHOLD),
  "5hmC"
)

save_multiformat_ggplot(p_volcano_hmc, file.path(OUTPUT_DIR, "04b_volcano_hmc"),
                        width = 10, height = 8)

cat("Creating combined volcano panel...\n")
labeled_key_genes <- union(select_key_genes(mc_dmr), select_key_genes(hmc_dmr))
p_volcano_combined <- p_volcano_mc + p_volcano_hmc +
  plot_annotation(
    title = sprintf("P12 vs P60 Differential Methylation (%s): 5mC vs 5hmC", GENOTYPE_LABEL),
    subtitle = sprintf("Bold: top %s genes (%s) | Plain: top %d per direction by q-value",
                       COORD_ARROW_LABEL,
                       paste(labeled_key_genes, collapse = ", "), TOP_N_LABEL),
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )

save_multiformat_ggplot(p_volcano_combined, file.path(OUTPUT_DIR, "04_volcano_plots"),
                        width = 16, height = 8)

cat("Section 4 complete.\n\n")
