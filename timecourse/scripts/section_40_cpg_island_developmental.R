# timecourse/scripts/section_40_cpg_island_developmental.R
# Section 40: CpG Island Developmental Methylation Changes
#
# Analyzes CpG island mC and hmC DMRs from P12 to P60. Each island is
# annotated with its nearest TSS gene via TxDb. Produces volcano plots,
# coordinated-change scatter, island-vs-gene-body concordance, and saves
# lists of significant islands.
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_40_cpg_island_developmental.R <genotype>

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

# =============================================================================
# SECTION 40 CONFIGURATION
# =============================================================================

cat("================================================================================\n")
cat(sprintf("SECTION 40: CpG ISLAND DEVELOPMENTAL CHANGES (%s, P12 vs P60)\n", GENOTYPE_LABEL))
cat("================================================================================\n\n")

SEC40_DIR <- file.path(OUTPUT_DIR, "40_cpg_island_developmental")
dir.create(SEC40_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC40_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# STEP 1: LOAD CpG ISLAND DMRs
# =============================================================================

cat("--- Loading CpG island DMRs ---\n\n")

cpgi_mc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_islands_mc), "CpG island mC")
cpgi_hmc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_islands_hmc), "CpG island hmC")

cat(sprintf("  mC: %d islands, %d significant (%.1f%%)\n",
            nrow(cpgi_mc), sum(cpgi_mc$significant),
            100 * sum(cpgi_mc$significant) / nrow(cpgi_mc)))
cat(sprintf("  hmC: %d islands, %d significant (%.1f%%)\n",
            nrow(cpgi_hmc), sum(cpgi_hmc$significant),
            100 * sum(cpgi_hmc$significant) / nrow(cpgi_hmc)))

# =============================================================================
# STEP 2: ANNOTATE WITH NEAREST TSS GENE
# =============================================================================

cat("\n--- Annotating CpG islands with nearest TSS gene ---\n\n")

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
all_genes_gr <- GenomicFeatures::genes(txdb)

entrez_to_symbol <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = names(all_genes_gr),
  columns = "SYMBOL",
  keytype = "ENTREZID"
)
tss_symbols <- setNames(entrez_to_symbol$SYMBOL, entrez_to_symbol$ENTREZID)
cat(sprintf("  %d Entrez IDs mapped to %d gene symbols\n",
            length(tss_symbols), sum(!is.na(tss_symbols))))

annotate_nearest_gene <- function(cpgi_df, label) {
  cpgi_gr <- GRanges(
    seqnames = cpgi_df$chr,
    ranges = IRanges(start = cpgi_df$start, end = cpgi_df$end)
  )
  nearest_idx <- GenomicRanges::nearest(cpgi_gr, all_genes_gr)
  cpgi_df$nearest_entrez <- names(all_genes_gr)[nearest_idx]
  cpgi_df$nearest_gene <- tss_symbols[cpgi_df$nearest_entrez]
  cpgi_df$dist_to_tss <- GenomicRanges::distance(cpgi_gr, all_genes_gr[nearest_idx])
  cpgi_df$is_promoter <- cpgi_df$dist_to_tss <= TSS_THRESHOLD &
    !is.na(cpgi_df$nearest_gene)

  n_annotated <- sum(!is.na(cpgi_df$nearest_gene))
  n_promoter <- sum(cpgi_df$is_promoter)
  cat(sprintf("  %s: %d / %d annotated (%.1f%%), %d within %d bp of TSS (%.1f%%)\n",
              label, n_annotated, nrow(cpgi_df),
              100 * n_annotated / nrow(cpgi_df),
              n_promoter, TSS_THRESHOLD,
              100 * n_promoter / nrow(cpgi_df)))
  cpgi_df
}

cpgi_mc <- annotate_nearest_gene(cpgi_mc, "mC")
cpgi_hmc <- annotate_nearest_gene(cpgi_hmc, "hmC")

# =============================================================================
# STEP 3: MERGE mC AND hmC PER ISLAND
# =============================================================================

cat("\n--- Merging mC and hmC per island ---\n\n")

cpgi_merged <- dplyr::inner_join(
  cpgi_mc %>% dplyr::select(chr, start, end,
    nearest_gene, dist_to_tss, is_promoter,
    mc_diff = mod_difference, mc_q = dmr_qvalue,
    mc_sig = significant, mc_direction = direction,
    mc_p12 = mean_mod_group1, mc_p60 = mean_mod_group2,
    mc_neg_log10_q = neg_log10_q),
  cpgi_hmc %>% dplyr::select(chr, start, end,
    hmc_diff = mod_difference, hmc_q = dmr_qvalue,
    hmc_sig = significant, hmc_direction = direction,
    hmc_p12 = mean_mod_group1, hmc_p60 = mean_mod_group2,
    hmc_neg_log10_q = neg_log10_q),
  by = c("chr", "start", "end")
)

cpgi_merged <- cpgi_merged %>%
  dplyr::mutate(
    both_sig = mc_sig & hmc_sig,
    coordinated_pattern = both_sig &
      sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN,
    opposite_pattern = both_sig &
      sign(mc_diff) == -COORD_MC_SIGN & sign(hmc_diff) == -COORD_HMC_SIGN,
    combined_effect = abs(mc_diff) + abs(hmc_diff),
    coord_class = dplyr::case_when(
      coordinated_pattern ~ "Coordinated",
      opposite_pattern    ~ "Opposite",
      both_sig            ~ "Other",
      mc_sig | hmc_sig    ~ "One mark",
      TRUE                ~ "Neither"
    )
  )

n_both <- sum(cpgi_merged$both_sig)
n_coord <- sum(cpgi_merged$coordinated_pattern)
n_opposite <- sum(cpgi_merged$opposite_pattern)

cat(sprintf("  %d islands merged\n", nrow(cpgi_merged)))
cat(sprintf("  %d significant in both marks (%.1f%%)\n",
            n_both, 100 * n_both / nrow(cpgi_merged)))
cat(sprintf("  %d coordinated %s (%.1f%% of both-sig)\n",
            n_coord, COORD_ARROW_LABEL,
            if (n_both > 0) 100 * n_coord / n_both else 0))
cat(sprintf("  %d opposite pattern\n", n_opposite))

# Direction counts
mc_sig_n  <- sum(cpgi_mc$significant)
mc_hypo   <- sum(cpgi_mc$significant & cpgi_mc$mod_difference < 0)
mc_hyper  <- sum(cpgi_mc$significant & cpgi_mc$mod_difference > 0)
hmc_sig_n <- sum(cpgi_hmc$significant)
hmc_hypo  <- sum(cpgi_hmc$significant & cpgi_hmc$mod_difference < 0)
hmc_hyper <- sum(cpgi_hmc$significant & cpgi_hmc$mod_difference > 0)

cat(sprintf("\n  CpG island mC: %d sig — %d decreased, %d increased\n",
            mc_sig_n, mc_hypo, mc_hyper))
cat(sprintf("  CpG island hmC: %d sig — %d decreased, %d increased\n",
            hmc_sig_n, hmc_hypo, hmc_hyper))

# Gene-body comparison
gb_mc_pct  <- 100 * sum(mc_dmr$significant) / nrow(mc_dmr)
gb_hmc_pct <- 100 * sum(hmc_dmr$significant) / nrow(hmc_dmr)
ci_mc_pct  <- 100 * mc_sig_n / nrow(cpgi_mc)
ci_hmc_pct <- 100 * hmc_sig_n / nrow(cpgi_hmc)

cat(sprintf("\n  Significance rates: gene body mC %.1f%%, hmC %.1f%% | CpG island mC %.1f%%, hmC %.1f%%\n",
            gb_mc_pct, gb_hmc_pct, ci_mc_pct, ci_hmc_pct))

# =============================================================================
# PANEL 40a: SIGNIFICANCE OVERVIEW
# =============================================================================

cat("\n--- Panel 40a: significance overview ---\n")

overview_df <- data.frame(
  region = rep(c("Gene body", "CpG island"), each = 2),
  mark = rep(c("5mC", "5hmC"), 2),
  significant = c(sum(mc_dmr$significant), sum(hmc_dmr$significant),
                  mc_sig_n, hmc_sig_n),
  total = c(nrow(mc_dmr), nrow(hmc_dmr), nrow(cpgi_mc), nrow(cpgi_hmc)),
  stringsAsFactors = FALSE
)
overview_df$pct <- 100 * overview_df$significant / overview_df$total
overview_df$region <- factor(overview_df$region, levels = c("Gene body", "CpG island"))

p40a <- ggplot(overview_df, aes(x = mark, y = pct, fill = region)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\n(%s)", pct,
                                 formatC(significant, big.mark = ","))),
            position = position_dodge(0.7), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = c("Gene body" = "#7570B3", "CpG island" = "#D95F02"),
                    name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = sprintf("Significant DMRs: Gene Body vs CpG Island (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("P12 vs P60 | q < %.2f", Q_THRESHOLD),
    x = NULL, y = "Significant (%)"
  ) +
  theme_biomodal()

save_plot(p40a, "40a_significance_overview", w = 10, h = 6)

# =============================================================================
# PANEL 40b: DIRECTION BARS
# =============================================================================

cat("\n--- Panel 40b: direction bars ---\n")

dir_df <- data.frame(
  mark = c("5mC", "5mC", "5hmC", "5hmC"),
  direction = c("Higher at P12", "Higher at P60", "Higher at P12", "Higher at P60"),
  count = c(mc_hypo, mc_hyper, hmc_hypo, hmc_hyper),
  stringsAsFactors = FALSE
)
dir_df$pct <- ave(dir_df$count, dir_df$mark, FUN = function(x) 100 * x / sum(x))
dir_df$direction <- factor(dir_df$direction, levels = c("Higher at P12", "Higher at P60"))

p40b <- ggplot(dir_df, aes(x = mark, y = count, fill = direction)) +
  geom_col(position = "fill", width = 0.6) +
  geom_text(aes(label = sprintf("%s (%.1f%%)", formatC(count, big.mark = ","), pct)),
            position = position_fill(vjust = 0.5), size = 3.5, color = "white",
            fontface = "bold") +
  scale_fill_manual(values = c("Higher at P12" = "#2C7BB6", "Higher at P60" = "#D7191C"),
                    name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = sprintf("CpG Island DMR Direction (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("P12 vs P60 | Significant islands only (q < %.2f)", Q_THRESHOLD),
    x = NULL, y = "Fraction"
  ) +
  theme_biomodal() +
  theme(legend.position = "bottom")

save_plot(p40b, "40b_direction_bars", w = 10, h = 5)

# =============================================================================
# PANEL 40c: VOLCANO PLOTS
# =============================================================================

cat("\n--- Panel 40c: volcano plots ---\n")

create_island_volcano <- function(df, mark_label) {
  top_per_dir <- df %>%
    dplyr::filter(significant, !is.na(nearest_gene)) %>%
    dplyr::arrange(dmr_qvalue, dplyr::desc(abs(mod_difference))) %>%
    dplyr::group_by(direction) %>%
    dplyr::slice_head(n = TOP_N_LABEL) %>%
    dplyr::ungroup() %>%
    dplyr::pull(nearest_gene)

  df$label <- ifelse(!is.na(df$nearest_gene) & df$nearest_gene %in% top_per_dir,
                     df$nearest_gene, "")
  df$color_group <- dplyr::case_when(
    !df$significant ~ "Not Significant",
    df$mod_difference > 0 ~ "Higher at P60",
    TRUE ~ "Higher at P12"
  )
  df$y_capped <- pmin(df$neg_log10_q, 300)

  ggplot(df, aes(x = mod_difference * 100, y = y_capped)) +
    geom_point(aes(color = color_group), alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = -log10(Q_THRESHOLD), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40") +
    ggrepel::geom_text_repel(
      aes(label = label),
      size = 3.2, max.overlaps = 20,
      box.padding = 0.5, segment.color = "grey50"
    ) +
    scale_color_manual(
      values = c("Higher at P60" = "#D7191C", "Higher at P12" = "#2C7BB6",
                 "Not Significant" = "grey70"),
      name = "Direction"
    ) +
    labs(
      title = sprintf("CpG Island %s (%s)", mark_label, GENOTYPE_LABEL),
      subtitle = sprintf("P12 vs P60 | %d significant (q < %.2f) | labeled: top %d per direction",
                         sum(df$significant), Q_THRESHOLD, TOP_N_LABEL),
      x = sprintf("%s difference (P60 − P12, %%)", mark_label),
      y = expression(-log[10](q-value))
    ) +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")
}

p_vol_mc <- create_island_volcano(cpgi_mc, "5mC")
p_vol_hmc <- create_island_volcano(cpgi_hmc, "5hmC")

save_plot(p_vol_mc, "40c_volcano_mc", w = 10, h = 8)
save_plot(p_vol_hmc, "40c_volcano_hmc", w = 10, h = 8)

p40c <- p_vol_mc + p_vol_hmc +
  plot_annotation(
    title = sprintf("CpG Island Differential Methylation: P12 vs P60 (%s)", GENOTYPE_LABEL),
    subtitle = "Islands labeled with nearest TSS gene",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )
save_plot(p40c, "40c_volcano_combined", w = 16, h = 8)

# =============================================================================
# PANEL 40d: COORDINATED CHANGES SCATTER
# =============================================================================

cat("\n--- Panel 40d: coordinated changes scatter ---\n")

both_sig_islands <- cpgi_merged %>% dplyr::filter(both_sig)

if (nrow(both_sig_islands) >= 10) {
  top_coord <- both_sig_islands %>%
    dplyr::filter(coordinated_pattern, !is.na(nearest_gene)) %>%
    dplyr::arrange(dplyr::desc(combined_effect)) %>%
    head(TOP_N_LABEL)

  both_sig_islands$label <- ifelse(
    paste(both_sig_islands$chr, both_sig_islands$start, both_sig_islands$end) %in%
      paste(top_coord$chr, top_coord$start, top_coord$end),
    both_sig_islands$nearest_gene, ""
  )
  both_sig_islands$label[is.na(both_sig_islands$label)] <- ""

  x_rng <- range(both_sig_islands$mc_diff * 100)
  y_rng <- range(both_sig_islands$hmc_diff * 100)
  x_pad <- diff(x_rng) * 0.05
  y_pad <- diff(y_rng) * 0.05

  q_tl <- sum(both_sig_islands$mc_diff < 0 & both_sig_islands$hmc_diff > 0)
  q_tr <- sum(both_sig_islands$mc_diff > 0 & both_sig_islands$hmc_diff > 0)
  q_bl <- sum(both_sig_islands$mc_diff < 0 & both_sig_islands$hmc_diff < 0)
  q_br <- sum(both_sig_islands$mc_diff > 0 & both_sig_islands$hmc_diff < 0)
  n_tot <- nrow(both_sig_islands)

  coord_clr <- function(mc_s, hmc_s) {
    if (mc_s == COORD_MC_SIGN && hmc_s == COORD_HMC_SIGN) "#8E44AD" else "grey40"
  }

  p40d <- ggplot(both_sig_islands, aes(x = mc_diff * 100, y = hmc_diff * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    annotate("rect",
             xmin = if (COORD_MC_SIGN == 1) 0 else -Inf,
             xmax = if (COORD_MC_SIGN == 1) Inf else 0,
             ymin = if (COORD_HMC_SIGN == 1) 0 else -Inf,
             ymax = if (COORD_HMC_SIGN == 1) Inf else 0,
             alpha = 0.08, fill = "#8E44AD") +
    geom_point(aes(color = coordinated_pattern), alpha = 0.6, size = 2) +
    ggrepel::geom_text_repel(
      aes(label = label),
      size = 3.5, max.overlaps = 15, box.padding = 0.5, fontface = "bold"
    ) +
    scale_color_manual(
      values = c("TRUE" = "#8E44AD", "FALSE" = "grey60"),
      labels = c("TRUE" = COORD_ARROW_LABEL, "FALSE" = "Other"),
      name = "Pattern"
    ) +
    annotate("text", x = x_rng[1] + x_pad, y = y_rng[2] - y_pad,
             label = sprintf("mC↓/hmC↑\nn=%d (%.1f%%)", q_tl, 100 * q_tl / n_tot),
             hjust = 0, vjust = 1, size = 3.2, fontface = "bold",
             color = coord_clr(-1, 1)) +
    annotate("text", x = x_rng[2] - x_pad, y = y_rng[2] - y_pad,
             label = sprintf("mC↑/hmC↑\nn=%d (%.1f%%)", q_tr, 100 * q_tr / n_tot),
             hjust = 1, vjust = 1, size = 3.2, fontface = "bold",
             color = coord_clr(1, 1)) +
    annotate("text", x = x_rng[1] + x_pad, y = y_rng[1] + y_pad,
             label = sprintf("mC↓/hmC↓\nn=%d (%.1f%%)", q_bl, 100 * q_bl / n_tot),
             hjust = 0, vjust = 0, size = 3.2, fontface = "bold",
             color = coord_clr(-1, -1)) +
    annotate("text", x = x_rng[2] - x_pad, y = y_rng[1] + y_pad,
             label = sprintf("mC↑/hmC↓\nn=%d (%.1f%%)", q_br, 100 * q_br / n_tot),
             hjust = 1, vjust = 0, size = 3.2, fontface = "bold",
             color = coord_clr(1, -1)) +
    labs(
      title = sprintf("Coordinated CpG Island Changes (%s)", GENOTYPE_LABEL),
      subtitle = sprintf("P12 vs P60 | %d islands significant in both marks | %.0f%% show %s",
                         n_tot, 100 * n_coord / max(n_tot, 1), COORD_ARROW_LABEL),
      x = "5mC Change (P60 − P12, %)",
      y = "5hmC Change (P60 − P12, %)"
    ) +
    theme_biomodal()

  save_plot(p40d, "40d_coordinated_scatter", w = 10, h = 8)
} else {
  cat("  Too few islands significant in both marks for scatter plot\n")
}

# =============================================================================
# PANEL 40e: CpG ISLAND vs GENE-BODY CONCORDANCE
# =============================================================================

cat("\n--- Panel 40e: CpG island vs gene-body concordance ---\n")

promoter_islands <- cpgi_merged %>%
  dplyr::filter(is_promoter) %>%
  dplyr::group_by(nearest_gene) %>%
  dplyr::slice_min(mc_q, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

gb_for_join <- mc_dmr %>%
  dplyr::select(gene, gb_mc_diff = mod_difference)
gb_hmc_for_join <- hmc_dmr %>%
  dplyr::select(gene, gb_hmc_diff = mod_difference)

concordance <- promoter_islands %>%
  dplyr::inner_join(gb_for_join, by = c("nearest_gene" = "gene")) %>%
  dplyr::inner_join(gb_hmc_for_join, by = c("nearest_gene" = "gene"))

cat(sprintf("  %d promoter islands, %d unique genes, %d matched to gene-body DMRs\n",
            sum(cpgi_merged$is_promoter),
            nrow(promoter_islands),
            nrow(concordance)))

if (nrow(concordance) >= 20) {
  mc_cor <- cor.test(concordance$mc_diff, concordance$gb_mc_diff, method = "spearman")
  hmc_cor <- cor.test(concordance$hmc_diff, concordance$gb_hmc_diff, method = "spearman")

  cat(sprintf("  mC concordance: rho = %.3f (p = %.2e, n = %d)\n",
              mc_cor$estimate, mc_cor$p.value, nrow(concordance)))
  cat(sprintf("  hmC concordance: rho = %.3f (p = %.2e, n = %d)\n",
              hmc_cor$estimate, hmc_cor$p.value, nrow(concordance)))

  fmt_p <- function(p) {
    if (p < 2.2e-16) return("p < 2.2e-16")
    sprintf("p = %.2e", p)
  }

  p_conc_mc <- ggplot(concordance, aes(x = mc_diff * 100, y = gb_mc_diff * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(alpha = 0.3, size = 1.5, color = "#E41A1C") +
    geom_smooth(method = "lm", se = TRUE, color = "grey30", linewidth = 0.7) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5, size = 3.5,
             label = sprintf("ρ = %.3f\n%s\nn = %d",
                             mc_cor$estimate, fmt_p(mc_cor$p.value), nrow(concordance))) +
    labs(title = "5mC", x = "CpG island change (%)", y = "Gene body change (%)") +
    theme_biomodal(base_size = 10)

  p_conc_hmc <- ggplot(concordance, aes(x = hmc_diff * 100, y = gb_hmc_diff * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(alpha = 0.3, size = 1.5, color = "#377EB8") +
    geom_smooth(method = "lm", se = TRUE, color = "grey30", linewidth = 0.7) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5, size = 3.5,
             label = sprintf("ρ = %.3f\n%s\nn = %d",
                             hmc_cor$estimate, fmt_p(hmc_cor$p.value), nrow(concordance))) +
    labs(title = "5hmC", x = "CpG island change (%)", y = "Gene body change (%)") +
    theme_biomodal(base_size = 10)

  p40e <- p_conc_mc + p_conc_hmc +
    plot_annotation(
      title = sprintf("CpG Island vs Gene-Body Concordance (%s)", GENOTYPE_LABEL),
      subtitle = sprintf("Promoter islands (within %d bp of TSS), one per gene, matched to gene-body DMR",
                         TSS_THRESHOLD),
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                    plot.subtitle = element_text(hjust = 0.5))
    )
  save_plot(p40e, "40e_concordance", w = 12, h = 5)
} else {
  cat("  Too few matched islands for concordance plot\n")
}

# =============================================================================
# PANEL 40f: TOP COORDINATED ISLANDS
# =============================================================================

cat("\n--- Panel 40f: top coordinated islands ---\n")

top_islands <- cpgi_merged %>%
  dplyr::filter(coordinated_pattern, !is.na(nearest_gene)) %>%
  dplyr::arrange(dplyr::desc(combined_effect)) %>%
  head(20)

if (nrow(top_islands) >= 5) {
  top_long <- top_islands %>%
    dplyr::mutate(
      island_label = sprintf("%s (chr%s:%s)",
                             nearest_gene,
                             gsub("^chr", "", chr),
                             formatC(start, big.mark = ",")),
      island_label = factor(island_label,
                            levels = rev(island_label))
    ) %>%
    dplyr::select(island_label, `5mC` = mc_diff, `5hmC` = hmc_diff) %>%
    tidyr::pivot_longer(c(`5mC`, `5hmC`), names_to = "mark", values_to = "change")

  p40f <- ggplot(top_long, aes(x = change * 100, y = island_label, fill = mark)) +
    geom_col(position = position_dodge(0.7), width = 0.6) +
    geom_vline(xintercept = 0, color = "grey40") +
    scale_fill_manual(values = COLORS$methylation, name = NULL) +
    labs(
      title = sprintf("Top %d Coordinated CpG Islands (%s)", nrow(top_islands), GENOTYPE_LABEL),
      subtitle = sprintf("P12 vs P60 | %s pattern | ranked by |mC| + |hmC| change",
                         COORD_ARROW_LABEL),
      x = "Change (P60 − P12, %)", y = NULL
    ) +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")

  save_plot(p40f, "40f_top_coordinated_islands", w = 10, h = 7)
} else {
  cat("  Too few coordinated islands for top-gene plot\n")
}

# =============================================================================
# OUTPUT TABLES
# =============================================================================

cat("\n--- Writing output tables ---\n")

write.table(cpgi_merged,
            file.path(TABLES_DIR, "40_cpg_island_dmr_annotated.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  40_cpg_island_dmr_annotated.tsv: %d rows\n", nrow(cpgi_merged)))

sig_mc <- cpgi_mc %>%
  dplyr::filter(significant) %>%
  dplyr::select(chr, start, end, nearest_gene, dist_to_tss, is_promoter,
                mod_difference, dmr_qvalue, direction, mean_mod_group1, mean_mod_group2)
write.table(sig_mc,
            file.path(TABLES_DIR, "40_cpg_island_significant_mc.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  40_cpg_island_significant_mc.tsv: %d rows\n", nrow(sig_mc)))

sig_hmc <- cpgi_hmc %>%
  dplyr::filter(significant) %>%
  dplyr::select(chr, start, end, nearest_gene, dist_to_tss, is_promoter,
                mod_difference, dmr_qvalue, direction, mean_mod_group1, mean_mod_group2)
write.table(sig_hmc,
            file.path(TABLES_DIR, "40_cpg_island_significant_hmc.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  40_cpg_island_significant_hmc.tsv: %d rows\n", nrow(sig_hmc)))

coord_islands <- cpgi_merged %>%
  dplyr::filter(both_sig) %>%
  dplyr::select(chr, start, end, nearest_gene, dist_to_tss, is_promoter,
                mc_diff, mc_q, hmc_diff, hmc_q, combined_effect, coord_class)
write.table(coord_islands,
            file.path(TABLES_DIR, "40_cpg_island_coordinated.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  40_cpg_island_coordinated.tsv: %d rows\n", nrow(coord_islands)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 40 COMPLETE\n")
cat("================================================================================\n\n")
cat(sprintf("  Genotype: %s\n", GENOTYPE_LABEL))
cat(sprintf("  CpG islands tested: %d (mC), %d (hmC)\n", nrow(cpgi_mc), nrow(cpgi_hmc)))
cat(sprintf("  Significant mC: %d (%.1f%%) — %d decreased, %d increased\n",
            mc_sig_n, ci_mc_pct, mc_hypo, mc_hyper))
cat(sprintf("  Significant hmC: %d (%.1f%%) — %d decreased, %d increased\n",
            hmc_sig_n, ci_hmc_pct, hmc_hypo, hmc_hyper))
cat(sprintf("  Both marks significant: %d\n", n_both))
cat(sprintf("  Coordinated %s: %d\n", COORD_ARROW_LABEL, n_coord))
cat(sprintf("  Opposite pattern: %d\n", n_opposite))
if (exists("mc_cor") && exists("hmc_cor")) {
  cat(sprintf("  Concordance with gene body: mC rho=%.3f, hmC rho=%.3f\n",
              mc_cor$estimate, hmc_cor$estimate))
}
cat(sprintf("\n  Output: %s\n", SEC40_DIR))
cat("================================================================================\n")
