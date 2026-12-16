# viz_sections/section_101_cpg_island_genotype_late.R
# Section 101: CpG Island Genotype Comparison at the Adult (Late) Timepoint
#
# Deep-dive into CpG island mC and hmC DMRs from the adult Control-vs-Mutant
# genotype comparison. Each island annotated with nearest TSS gene via TxDb.
# Produces significance overview, direction bars, volcano plots, coordinated-
# change scatter, and top coordinated islands.
#
# Run from the repo root:
#   Rscript viz_sections/section_101_cpg_island_genotype_late.R

source("viz_sections/_shared_config.R")

select    <- dplyr::select
filter    <- dplyr::filter
slice_min <- dplyr::slice_min

# =============================================================================
# SECTION 101 CONFIGURATION
# =============================================================================

cat("================================================================================\n")
cat("SECTION 101: CpG ISLAND GENOTYPE COMPARISON (ADULT TIMEPOINT)\n")
cat("  Control vs Mutant at CpG islands | CG context | biomodal DUET evoC | mm10\n")
cat("================================================================================\n\n")

SEC101_DIR <- file.path(OUTPUT_DIR, "101_cpg_island_genotype_late")
dir.create(SEC101_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC101_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# Adult CpG island DMR paths (same files section 97 uses)
ADULT_CPGI_DMR_DIR <- file.path(
  REPO_ROOT, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
  "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_190821"
)
ADULT_CPGI_PATHS <- list(
  mc  = file.path(ADULT_CPGI_DMR_DIR, "DMR_mc_control__mutant_20260402_190821.bed"),
  hmc = file.path(ADULT_CPGI_DMR_DIR, "DMR_hmc_control__mutant_20260402_190821.bed")
)

# Adult gene body DMR paths (for significance comparison)
ADULT_GB_DMR_DIR <- file.path(
  REPO_ROOT, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
  "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818"
)
ADULT_GB_PATHS <- list(
  mc  = file.path(ADULT_GB_DMR_DIR, "DMR_mc_control__mutant_20260402_191818.bed"),
  hmc = file.path(ADULT_GB_DMR_DIR, "DMR_hmc_control__mutant_20260402_191818.bed")
)

# Verify all files exist
for (nm in names(ADULT_CPGI_PATHS)) {
  stopifnot(file.exists(ADULT_CPGI_PATHS[[nm]]))
}
for (nm in names(ADULT_GB_PATHS)) {
  stopifnot(file.exists(ADULT_GB_PATHS[[nm]]))
}

# =============================================================================
# STEP 1: LOAD CpG ISLAND DMRs
# =============================================================================

cat("--- Loading adult CpG island DMRs ---\n\n")

cpgi_mc  <- dedup_by_coordinates(load_dmr_bed(ADULT_CPGI_PATHS$mc),  "Adult CpG island mC")
cpgi_hmc <- dedup_by_coordinates(load_dmr_bed(ADULT_CPGI_PATHS$hmc), "Adult CpG island hmC")

cat(sprintf("  mC: %d islands, %d significant (%.1f%%)\n",
            nrow(cpgi_mc), sum(cpgi_mc$significant),
            100 * sum(cpgi_mc$significant) / nrow(cpgi_mc)))
cat(sprintf("  hmC: %d islands, %d significant (%.1f%%)\n",
            nrow(cpgi_hmc), sum(cpgi_hmc$significant),
            100 * sum(cpgi_hmc$significant) / nrow(cpgi_hmc)))

# =============================================================================
# STEP 1b: LOAD ADULT GENE BODY DMRs (for significance comparison only)
# =============================================================================

cat("\n--- Loading adult gene body DMRs ---\n\n")

gb_mc  <- dedup_by_gene(load_dmr_bed(ADULT_GB_PATHS$mc))
gb_hmc <- dedup_by_gene(load_dmr_bed(ADULT_GB_PATHS$hmc))

cat(sprintf("  Gene body mC: %d genes, %d significant (%.1f%%)\n",
            nrow(gb_mc), sum(gb_mc$significant),
            100 * sum(gb_mc$significant) / nrow(gb_mc)))
cat(sprintf("  Gene body hmC: %d genes, %d significant (%.1f%%)\n",
            nrow(gb_hmc), sum(gb_hmc$significant),
            100 * sum(gb_hmc$significant) / nrow(gb_hmc)))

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

cpgi_mc  <- annotate_nearest_gene(cpgi_mc,  "mC")
cpgi_hmc <- annotate_nearest_gene(cpgi_hmc, "hmC")

# =============================================================================
# STEP 3: MERGE mC AND hmC PER ISLAND
# =============================================================================

cat("\n--- Merging mC and hmC per island ---\n\n")

cpgi_merged <- dplyr::inner_join(
  cpgi_mc %>% select(chr, start, end,
    nearest_gene, dist_to_tss, is_promoter,
    mc_diff = mod_difference, mc_q = dmr_qvalue,
    mc_sig = significant, mc_direction = direction,
    mc_ctrl = mean_mod_group1, mc_mut = mean_mod_group2,
    mc_neg_log10_q = neg_log10_q),
  cpgi_hmc %>% select(chr, start, end,
    hmc_diff = mod_difference, hmc_q = dmr_qvalue,
    hmc_sig = significant, hmc_direction = direction,
    hmc_ctrl = mean_mod_group1, hmc_mut = mean_mod_group2,
    hmc_neg_log10_q = neg_log10_q),
  by = c("chr", "start", "end")
)

# Direction detection: data-driven from significant CpG island DMRs
mc_hypo_n  <- sum(cpgi_mc$significant & cpgi_mc$mod_difference < 0)
mc_hyper_n <- sum(cpgi_mc$significant & cpgi_mc$mod_difference > 0)
hmc_hypo_n  <- sum(cpgi_hmc$significant & cpgi_hmc$mod_difference < 0)
hmc_hyper_n <- sum(cpgi_hmc$significant & cpgi_hmc$mod_difference > 0)

CPGI_MC_SIGN  <- if (mc_hyper_n > mc_hypo_n) 1L else -1L
CPGI_HMC_SIGN <- if (hmc_hyper_n > hmc_hypo_n) 1L else -1L

MC_DIR_ARROW  <- if (CPGI_MC_SIGN == 1) "↑" else "↓"
HMC_DIR_ARROW <- if (CPGI_HMC_SIGN == 1) "↑" else "↓"
COORD_LABEL <- sprintf("mC%s/hmC%s", MC_DIR_ARROW, HMC_DIR_ARROW)

cat(sprintf("  Dominant CpG island direction: mC %s in mutant (%d vs %d), hmC %s (%d vs %d)\n",
            if (CPGI_MC_SIGN == -1) "decreases" else "increases", mc_hypo_n, mc_hyper_n,
            if (CPGI_HMC_SIGN == -1) "decreases" else "increases", hmc_hypo_n, hmc_hyper_n))
cat(sprintf("  Coordinated pattern label: %s\n", COORD_LABEL))

cpgi_merged <- cpgi_merged %>%
  dplyr::mutate(
    both_sig = mc_sig & hmc_sig,
    coordinated_pattern = both_sig &
      sign(mc_diff) == CPGI_MC_SIGN & sign(hmc_diff) == CPGI_HMC_SIGN,
    opposite_pattern = both_sig &
      sign(mc_diff) == -CPGI_MC_SIGN & sign(hmc_diff) == -CPGI_HMC_SIGN,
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
            n_coord, COORD_LABEL,
            if (n_both > 0) 100 * n_coord / n_both else 0))
cat(sprintf("  %d opposite pattern\n", n_opposite))

# Full direction summary
mc_sig_n  <- sum(cpgi_mc$significant)
hmc_sig_n <- sum(cpgi_hmc$significant)

cat(sprintf("\n  CpG island mC: %d sig — %d decreased, %d increased (%.1f%% decreased)\n",
            mc_sig_n, mc_hypo_n, mc_hyper_n, 100 * mc_hypo_n / mc_sig_n))
cat(sprintf("  CpG island hmC: %d sig — %d decreased, %d increased (%.1f%% decreased)\n",
            hmc_sig_n, hmc_hypo_n, hmc_hyper_n, 100 * hmc_hypo_n / hmc_sig_n))

# Gene-body comparison
gb_mc_sig  <- sum(gb_mc$significant)
gb_hmc_sig <- sum(gb_hmc$significant)
gb_mc_pct  <- 100 * gb_mc_sig / nrow(gb_mc)
gb_hmc_pct <- 100 * gb_hmc_sig / nrow(gb_hmc)
ci_mc_pct  <- 100 * mc_sig_n / nrow(cpgi_mc)
ci_hmc_pct <- 100 * hmc_sig_n / nrow(cpgi_hmc)

cat(sprintf("\n  Gene body significance: mC %d/%.0f (%.1f%%), hmC %d/%d (%.1f%%)\n",
            gb_mc_sig, nrow(gb_mc), gb_mc_pct, gb_hmc_sig, nrow(gb_hmc), gb_hmc_pct))
cat(sprintf("  CpG island significance: mC %d/%d (%.1f%%), hmC %d/%d (%.1f%%)\n",
            mc_sig_n, nrow(cpgi_mc), ci_mc_pct, hmc_sig_n, nrow(cpgi_hmc), ci_hmc_pct))

# =============================================================================
# PANEL 101a: SIGNIFICANCE OVERVIEW
# =============================================================================

cat("\n--- Panel 101a: significance overview ---\n")

overview_df <- data.frame(
  region = rep(c("Gene body", "CpG island"), each = 2),
  mark = rep(c("5mC", "5hmC"), 2),
  significant = c(gb_mc_sig, gb_hmc_sig, mc_sig_n, hmc_sig_n),
  total = c(nrow(gb_mc), nrow(gb_hmc), nrow(cpgi_mc), nrow(cpgi_hmc)),
  stringsAsFactors = FALSE
)
overview_df$pct <- 100 * overview_df$significant / overview_df$total
overview_df$region <- factor(overview_df$region, levels = c("Gene body", "CpG island"))

p101a <- ggplot(overview_df, aes(x = mark, y = pct, fill = region)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\n(%s)", pct,
                                 formatC(significant, big.mark = ","))),
            position = position_dodge(0.7), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = c("Gene body" = "#7570B3", "CpG island" = "#D95F02"),
                    name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Significant DMRs: Gene Body vs CpG Island (Adult Genotype Comparison)",
    subtitle = sprintf("Control vs Mutant | q < %.2f", Q_THRESHOLD),
    x = NULL, y = "Significant (%)"
  ) +
  theme_biomodal()

save_plot(p101a, "101a_significance_overview", w = 10, h = 6)

# =============================================================================
# PANEL 101b: DIRECTION BARS
# =============================================================================

cat("\n--- Panel 101b: direction bars ---\n")

dir_df <- data.frame(
  mark = c("5mC", "5mC", "5hmC", "5hmC"),
  direction = c("Lower in Mutant", "Higher in Mutant", "Lower in Mutant", "Higher in Mutant"),
  count = c(mc_hypo_n, mc_hyper_n, hmc_hypo_n, hmc_hyper_n),
  stringsAsFactors = FALSE
)
dir_df$pct <- ave(dir_df$count, dir_df$mark, FUN = function(x) 100 * x / sum(x))
dir_df$direction <- factor(dir_df$direction, levels = c("Lower in Mutant", "Higher in Mutant"))

p101b <- ggplot(dir_df, aes(x = mark, y = count, fill = direction)) +
  geom_col(position = "fill", width = 0.6) +
  geom_text(aes(label = sprintf("%s (%.1f%%)", formatC(count, big.mark = ","), pct)),
            position = position_fill(vjust = 0.5), size = 3.5, color = "white",
            fontface = "bold") +
  scale_fill_manual(values = c("Lower in Mutant" = "#2C7BB6", "Higher in Mutant" = "#D7191C"),
                    name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = "CpG Island DMR Direction (Adult Genotype Comparison)",
    subtitle = sprintf("Control vs Mutant | Significant islands only (q < %.2f)", Q_THRESHOLD),
    x = NULL, y = "Fraction"
  ) +
  theme_biomodal() +
  theme(legend.position = "bottom")

save_plot(p101b, "101b_direction_bars", w = 10, h = 5)

# =============================================================================
# PANEL 101c: VOLCANO PLOTS
# =============================================================================

cat("\n--- Panel 101c: volcano plots ---\n")

create_island_volcano <- function(df, mark_label) {
  top_per_dir <- df %>%
    filter(significant, !is.na(nearest_gene)) %>%
    dplyr::arrange(dmr_qvalue, dplyr::desc(abs(mod_difference))) %>%
    dplyr::group_by(direction) %>%
    dplyr::slice_head(n = TOP_N_LABEL) %>%
    dplyr::ungroup() %>%
    dplyr::pull(nearest_gene)

  df$label <- ifelse(!is.na(df$nearest_gene) & df$nearest_gene %in% top_per_dir,
                     df$nearest_gene, "")
  df$color_group <- dplyr::case_when(
    !df$significant ~ "Not Significant",
    df$mod_difference > 0 ~ "Higher in Mutant",
    TRUE ~ "Lower in Mutant"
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
      values = c("Higher in Mutant" = "#D7191C", "Lower in Mutant" = "#2C7BB6",
                 "Not Significant" = "grey70"),
      name = "Direction"
    ) +
    labs(
      title = sprintf("CpG Island %s (Adult Genotype Comparison)", mark_label),
      subtitle = sprintf("Control vs Mutant | %d significant (q < %.2f) | labeled: top %d per direction",
                         sum(df$significant), Q_THRESHOLD, TOP_N_LABEL),
      x = sprintf("%s difference (Mutant − Control, %%)", mark_label),
      y = expression(-log[10](q-value))
    ) +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")
}

p_vol_mc  <- create_island_volcano(cpgi_mc,  "5mC")
p_vol_hmc <- create_island_volcano(cpgi_hmc, "5hmC")

save_plot(p_vol_mc,  "101c_volcano_mc",  w = 10, h = 8)
save_plot(p_vol_hmc, "101c_volcano_hmc", w = 10, h = 8)

p101c <- p_vol_mc + p_vol_hmc +
  plot_annotation(
    title = "CpG Island Differential Methylation: Control vs Mutant (Adult)",
    subtitle = "Islands labeled with nearest TSS gene",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )
save_plot(p101c, "101c_volcano_combined", w = 16, h = 8)

# =============================================================================
# PANEL 101d: COORDINATED CHANGES SCATTER
# =============================================================================

cat("\n--- Panel 101d: coordinated changes scatter ---\n")

both_sig_islands <- cpgi_merged %>% filter(both_sig)

if (nrow(both_sig_islands) >= 10) {
  top_coord <- both_sig_islands %>%
    filter(coordinated_pattern, !is.na(nearest_gene)) %>%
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
    if (mc_s == CPGI_MC_SIGN && hmc_s == CPGI_HMC_SIGN) "#8E44AD" else "grey40"
  }

  p101d <- ggplot(both_sig_islands, aes(x = mc_diff * 100, y = hmc_diff * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    annotate("rect",
             xmin = if (CPGI_MC_SIGN == 1) 0 else -Inf,
             xmax = if (CPGI_MC_SIGN == 1) Inf else 0,
             ymin = if (CPGI_HMC_SIGN == 1) 0 else -Inf,
             ymax = if (CPGI_HMC_SIGN == 1) Inf else 0,
             alpha = 0.08, fill = "#8E44AD") +
    geom_point(aes(color = coordinated_pattern), alpha = 0.6, size = 2) +
    ggrepel::geom_text_repel(
      aes(label = label),
      size = 3.5, max.overlaps = 15, box.padding = 0.5, fontface = "bold"
    ) +
    scale_color_manual(
      values = c("TRUE" = "#8E44AD", "FALSE" = "grey60"),
      labels = c("TRUE" = COORD_LABEL, "FALSE" = "Other"),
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
      title = "Coordinated CpG Island Changes (Adult Genotype Comparison)",
      subtitle = sprintf("Control vs Mutant | %d islands significant in both marks | %.0f%% show %s",
                         n_tot, 100 * n_coord / max(n_tot, 1), COORD_LABEL),
      x = "5mC Change (Mutant − Control, %)",
      y = "5hmC Change (Mutant − Control, %)"
    ) +
    theme_biomodal()

  save_plot(p101d, "101d_coordinated_scatter", w = 10, h = 8)
} else {
  cat("  Too few islands significant in both marks for scatter plot\n")
}

# =============================================================================
# PANEL 101e: TOP COORDINATED ISLANDS
# =============================================================================

cat("\n--- Panel 101e: top coordinated islands ---\n")

top_islands <- cpgi_merged %>%
  filter(coordinated_pattern, !is.na(nearest_gene)) %>%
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
    select(island_label, `5mC` = mc_diff, `5hmC` = hmc_diff) %>%
    tidyr::pivot_longer(c(`5mC`, `5hmC`), names_to = "mark", values_to = "change")

  p101e <- ggplot(top_long, aes(x = change * 100, y = island_label, fill = mark)) +
    geom_col(position = position_dodge(0.7), width = 0.6) +
    geom_vline(xintercept = 0, color = "grey40") +
    scale_fill_manual(values = COLORS$methylation, name = NULL) +
    labs(
      title = sprintf("Top %d Coordinated CpG Islands (Adult Genotype Comparison)",
                      nrow(top_islands)),
      subtitle = sprintf("Control vs Mutant | %s pattern | ranked by |mC| + |hmC| change",
                         COORD_LABEL),
      x = "Change (Mutant − Control, %)", y = NULL
    ) +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")

  save_plot(p101e, "101e_top_coordinated_islands", w = 10, h = 7)
} else {
  cat("  Too few coordinated islands for top-gene plot\n")
}

# =============================================================================
# OUTPUT TABLES
# =============================================================================

cat("\n--- Writing output tables ---\n")

write.table(cpgi_merged,
            file.path(TABLES_DIR, "101_cpg_island_genotype_late_annotated.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  101_cpg_island_genotype_late_annotated.tsv: %d rows\n", nrow(cpgi_merged)))

sig_mc <- cpgi_mc %>%
  filter(significant) %>%
  select(chr, start, end, nearest_gene, dist_to_tss, is_promoter,
         mod_difference, dmr_qvalue, direction, mean_mod_group1, mean_mod_group2)
write.table(sig_mc,
            file.path(TABLES_DIR, "101_cpg_island_genotype_late_significant_mc.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  101_cpg_island_genotype_late_significant_mc.tsv: %d rows\n", nrow(sig_mc)))

sig_hmc <- cpgi_hmc %>%
  filter(significant) %>%
  select(chr, start, end, nearest_gene, dist_to_tss, is_promoter,
         mod_difference, dmr_qvalue, direction, mean_mod_group1, mean_mod_group2)
write.table(sig_hmc,
            file.path(TABLES_DIR, "101_cpg_island_genotype_late_significant_hmc.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  101_cpg_island_genotype_late_significant_hmc.tsv: %d rows\n", nrow(sig_hmc)))

coord_islands <- cpgi_merged %>%
  filter(coordinated_pattern) %>%
  dplyr::arrange(dplyr::desc(combined_effect))
write.table(coord_islands,
            file.path(TABLES_DIR, "101_cpg_island_genotype_late_coordinated.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  101_cpg_island_genotype_late_coordinated.tsv: %d rows\n", nrow(coord_islands)))

cat("\n================================================================================\n")
cat("SECTION 101 COMPLETE\n")
cat("================================================================================\n")
