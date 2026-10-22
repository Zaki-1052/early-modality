# viz_sections/section_66e_bivalent_methylation.R
# Bivalent promoter methylation analysis (H3K4me3 + H3K27me3 definition)
#
# Classifies each gene body by overlap with early H3K4me3 and H3K27me3 peaks
# (bivalent = both), then plots significant 5mC and 5hmC DMR direction per
# class and runs a Fisher's test of bivalent vs non-bivalent genes for each
# mark's dominant direction (COORD_MC_SIGN for 5mC, COORD_HMC_SIGN for 5hmC).

source("viz_sections/_shared_config.R")

cat("\n")
cat("================================================================================\n")
cat("SECTION 66e: BIVALENT PROMOTER METHYLATION (H3K4me3 + H3K27me3)\n")
cat("================================================================================\n\n")

# =============================================================================
# Load marks and classify gene bodies
# =============================================================================

k4me3_gr  <- load_chip_peaks(CHIP_PEAK_FILES$h3k4me3,  "H3K4me3")
k27me3_gr <- load_chip_peaks(CHIP_PEAK_FILES$h3k27me3, "H3K27me3")

stopifnot(!is.null(k4me3_gr), !is.null(k27me3_gr))

mc_gr  <- dmr_to_granges(mc_dmr)
hmc_gr <- dmr_to_granges(hmc_dmr)

mc_dmr$k4me3_overlap  <- countOverlaps(mc_gr, k4me3_gr) > 0
mc_dmr$k27me3_overlap <- countOverlaps(mc_gr, k27me3_gr) > 0

hmc_dmr$k4me3_overlap  <- countOverlaps(hmc_gr, k4me3_gr) > 0
hmc_dmr$k27me3_overlap <- countOverlaps(hmc_gr, k27me3_gr) > 0

classify_bivalent <- function(df) {
  dplyr::mutate(df, bivalent_category = dplyr::case_when(
    k4me3_overlap & k27me3_overlap ~ "Bivalent\n(K4me3+K27me3)",
    k4me3_overlap                  ~ "K4me3 only\n(Active)",
    k27me3_overlap                 ~ "K27me3 only\n(Repressed)",
    TRUE                           ~ "Neither"
  ))
}

mc_dmr  <- classify_bivalent(mc_dmr)
hmc_dmr <- classify_bivalent(hmc_dmr)

CAT_ORDER <- c("K4me3 only\n(Active)",
               "Bivalent\n(K4me3+K27me3)",
               "K27me3 only\n(Repressed)",
               "Neither")

cat("  5mC gene body classification:\n")
for (cat_name in CAT_ORDER) {
  n <- sum(mc_dmr$bivalent_category == cat_name)
  n_sig <- sum(mc_dmr$bivalent_category == cat_name & mc_dmr$significant)
  cat(sprintf("    %-30s: %5d total, %4d sig (%.1f%%)\n",
              gsub("\n", " ", cat_name), n, n_sig, 100 * n_sig / max(n, 1)))
}

# =============================================================================
# Panel A: 5mC direction by bivalent status
# =============================================================================

build_direction_bar <- function(dmr_df, mod_label, dominant_sign) {
  summary_df <- dmr_df %>%
    dplyr::group_by(bivalent_category) %>%
    dplyr::summarise(
      total = dplyr::n(),
      sig   = sum(significant),
      hyper = sum(significant & mod_difference > 0),
      hypo  = sum(significant & mod_difference < 0),
      .groups = "drop"
    )

  bar_df <- summary_df %>%
    tidyr::pivot_longer(cols = c(hyper, hypo), names_to = "direction", values_to = "count") %>%
    dplyr::mutate(
      pct = 100 * count / total,
      direction = factor(
        ifelse(direction == "hyper", "Hypermethylated", "Hypomethylated"),
        levels = c("Hypermethylated", "Hypomethylated")
      ),
      bivalent_category = factor(bivalent_category, levels = CAT_ORDER)
    )

  # Fisher's: bivalent vs non-bivalent enrichment for dominant direction
  biv_sig <- dmr_df %>% dplyr::filter(significant & bivalent_category == "Bivalent\n(K4me3+K27me3)")
  non_sig <- dmr_df %>% dplyr::filter(significant & bivalent_category != "Bivalent\n(K4me3+K27me3)")
  biv_dom <- sum(sign(biv_sig$mod_difference) == dominant_sign)
  biv_opp <- nrow(biv_sig) - biv_dom
  non_dom <- sum(sign(non_sig$mod_difference) == dominant_sign)
  non_opp <- nrow(non_sig) - non_dom

  fisher_res <- NULL
  if (biv_dom + biv_opp > 0 && non_dom + non_opp > 0) {
    fisher_res <- fisher.test(matrix(c(biv_dom, biv_opp, non_dom, non_opp), nrow = 2))
    cat(sprintf("  %s bivalent vs non-bivalent dominant-direction (%s) Fisher's: OR=%.2f, p=%.2e\n",
                mod_label, if (dominant_sign > 0) "increase" else "decrease",
                fisher_res$estimate, fisher_res$p.value))
    cat(sprintf("    counts: bivalent %d dominant / %d other; non-bivalent %d dominant / %d other\n",
                biv_dom, biv_opp, non_dom, non_opp))
  }

  fisher_label <- if (!is.null(fisher_res)) {
    sprintf("Bivalent vs rest (dominant dir: %s): OR=%.2f, p=%.2e",
            if (dominant_sign > 0) "increase" else "decrease",
            fisher_res$estimate, fisher_res$p.value)
  } else {
    ""
  }

  p <- ggplot(bar_df, aes(x = bivalent_category, y = pct, fill = direction)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.7),
             width = 0.6, color = "black", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%d\n(%.1f%%)", count, pct)),
              position = position_dodge(width = 0.7), vjust = -0.3, size = 3) +
    scale_fill_manual(values = COLORS$direction, name = "Direction") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(
      title = sprintf("Significant %s DMRs by Bivalent Status", mod_label),
      subtitle = sprintf("Early P12 peaks | %s", fisher_label),
      x = "Chromatin Category (H3K4me3 / H3K27me3)", y = "% of Gene Bodies with Sig DMR"
    ) +
    theme_biomodal() +
    theme(legend.position = "top",
          axis.text.x = element_text(size = 9))

  list(plot = p, summary = summary_df, fisher = fisher_res)
}

cat("\nBuilding 5mC direction plot...\n")
mc_result  <- build_direction_bar(mc_dmr, "5mC", COORD_MC_SIGN)

cat("\nBuilding 5hmC direction plot...\n")
hmc_result <- build_direction_bar(hmc_dmr, "5hmC", COORD_HMC_SIGN)

# =============================================================================
# Save individual panels
# =============================================================================

SEC_DIR <- file.path(OUTPUT_DIR, "66e_bivalent_methylation")
dir.create(SEC_DIR, recursive = TRUE, showWarnings = FALSE)

save_multiformat_ggplot(mc_result$plot,
  file.path(SEC_DIR, "66e_mc_bivalent_direction"), width = 10, height = 7)

save_multiformat_ggplot(hmc_result$plot,
  file.path(SEC_DIR, "66e_hmc_bivalent_direction"), width = 10, height = 7)

# =============================================================================
# Combined panel
# =============================================================================

p_combined <- (mc_result$plot / hmc_result$plot) +
  plot_annotation(
    title = "Bivalent Promoter Methylation in BAP1-KO (Early P12)",
    subtitle = sprintf("Bivalent = H3K4me3 + H3K27me3 co-marked | Dominant: %s",
                       COORD_TEXT_LABEL),
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40")
    )
  )

save_multiformat_ggplot(p_combined,
  file.path(SEC_DIR, "66e_bivalent_combined"), width = 10, height = 13)

# =============================================================================
# Summary table
# =============================================================================

export_df <- dplyr::bind_rows(
  mc_result$summary %>% dplyr::mutate(modification = "5mC"),
  hmc_result$summary %>% dplyr::mutate(modification = "5hmC")
)

write.table(export_df, file.path(TABLES_DIR, "66e_bivalent_dmr_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\n  Saved: 66e_bivalent_dmr_summary.tsv (%d rows)\n", nrow(export_df)))

cat("\nSection 66e complete.\n\n")
