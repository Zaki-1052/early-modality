# viz_sections/section_2128_quadrant_characterization.R
# Section 2128: mC/hmC Quadrant Characterization (merged ports of sections 21 and 28)
# Standalone script - sources shared config for all dependencies and data
#
# Genes significant for both mC and hmC (join_significant_mc_hmc) are split by
# the signs of mc_diff and hmc_diff into four quadrants. The dominant quadrant
# has signs COORD_MC_SIGN / COORD_HMC_SIGN; the opposite quadrant has both signs
# reversed; the other two have the same sign for both marks.
#
# Comparisons:
#   1. Dominant quadrant vs all other quadrants        (adult section 28)
#   2. Opposite quadrant vs dominant quadrant          (adult section 21)
#   3. All four quadrants
#
# Dimensions for each comparison:
#   - |mc_diff| and |hmc_diff|
#   - P12 RNA-seq log2FC (Wilcoxon) and up/down counts at padj < 0.05 (Fisher)
#   - Two-window gene-body chromatin state, early peaks (annotate_gene_body_chromatin)
#   - Early differential loop involvement: the gene's own Gencode TSS within an
#     anchor (LOOP_FILES$early_characterized) extended by LOOP_ANCHOR_FLANK on each side
#   - GO BP (comparisons 1 and 2): first group vs universe = both groups
# Adult ATAC, H3K27ac and MeCP2 dimensions are not run (no P12 data).
# The H2AK119ub dimension is not run.
#
# Figures (plots/visualizations/2128_quadrant_characterization/):
#   2128a: dominant vs other quadrants, composite + panels
#   2128b: opposite vs dominant quadrant, composite + panels
#   2128c: all four quadrants, composite
#   2128d: mc_diff vs hmc_diff scatter by quadrant
#   2128e: mc_diff vs RNA-seq log2FC, one facet per quadrant
#   2128f: GO BP dot plots (comparisons 1 and 2, when terms pass the cutoffs)
#
# Run from the repo root:
#   Rscript viz_sections/section_2128_quadrant_characterization.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(readxl)
})

# =============================================================================
# CONFIGURATION
# =============================================================================

RNA_SEQ_FILE <- file.path(BASE_DIR, "data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx")
LOOPS_FILE   <- LOOP_FILES$early_characterized
RNA_PADJ     <- 0.05
LOOP_ANCHOR_FLANK <- 5000          # bp added to each side of a loop anchor
GO_PVALUE_CUTOFF  <- 0.1
GO_QVALUE_CUTOFF  <- 0.2
GO_MIN_MAPPED     <- 5             # stop if a GO input set maps fewer Entrez IDs
FISHER_SIM_B      <- 10000         # Monte Carlo replicates for r x c Fisher tests
SEED              <- 42            # fixes the Monte Carlo Fisher p-values

SECTION_DIR <- file.path(OUTPUT_DIR, "2128_quadrant_characterization")
dir.create(SECTION_DIR, recursive = TRUE, showWarnings = FALSE)

fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

quadrant_label <- function(mc_sign, hmc_sign) {
  sprintf("mC %s / hmC %s", ifelse(mc_sign > 0, "up", "down"), ifelse(hmc_sign > 0, "up", "down"))
}

DOMINANT_Q <- quadrant_label(COORD_MC_SIGN, COORD_HMC_SIGN)
OPPOSITE_Q <- quadrant_label(-COORD_MC_SIGN, -COORD_HMC_SIGN)
SAME_SIGN_Q <- c(quadrant_label(1, 1), quadrant_label(-1, -1))
QUADRANT_ORDER <- c(DOMINANT_Q, OPPOSITE_Q, SAME_SIGN_Q)
QUADRANT_COLORS <- setNames(c("#4DAF4A", "#E41A1C", "#FF7F00", "#377EB8"), QUADRANT_ORDER)
OTHER_LABEL <- "Other quadrants"
OTHER_COLOR <- "#984EA3"

cat("================================================================================\n")
cat("SECTION 2128: mC/hmC QUADRANT CHARACTERIZATION\n")
cat("================================================================================\n\n")
cat(sprintf("Dominant quadrant: %s | Opposite quadrant: %s\n", DOMINANT_Q, OPPOSITE_Q))

stopifnot("RNA-seq file not found" = file.exists(RNA_SEQ_FILE))
stopifnot("Loops file not found" = file.exists(LOOPS_FILE))

# =============================================================================
# QUADRANTS
# =============================================================================

cat("\n--- Quadrants (genes significant for both mC and hmC) ---\n")

stopifnot("coordinated sign pattern has no direction" = COORD_MC_SIGN != 0 && COORD_HMC_SIGN != 0)

both_sig <- join_significant_mc_hmc(mc_dmr, hmc_dmr) %>%
  dplyr::inner_join(mc_dmr %>% dplyr::select(gene, chr, start, end), by = "gene")
stopifnot("join_significant_mc_hmc has a zero mc_diff or hmc_diff" =
            all(both_sig$mc_diff != 0 & both_sig$hmc_diff != 0))
stopifnot("duplicate genes after the coordinate join" = !anyDuplicated(both_sig$gene))

both_sig$quadrant <- factor(quadrant_label(sign(both_sig$mc_diff), sign(both_sig$hmc_diff)),
                            levels = QUADRANT_ORDER)
for (q in QUADRANT_ORDER) {
  cat(sprintf("  %s: %d genes\n", q, sum(both_sig$quadrant == q)))
}
cat(sprintf("  Total: %d genes\n", nrow(both_sig)))

# =============================================================================
# DATA SOURCES
# =============================================================================

cat("\n--- Loading data sources ---\n")

# P12 RNA-seq. The column named ensembl_gene_id holds gene symbols.
rna_all <- readxl::read_excel(RNA_SEQ_FILE) %>%
  dplyr::select(gene = ensembl_gene_id, log2FC = log2FoldChange, padj, baseMean) %>%
  dplyr::filter(!is.na(gene) & gene != "")
stopifnot("RNA-seq has duplicate gene symbols" = !anyDuplicated(rna_all$gene))
cat(sprintf("  RNA-seq: %d genes (%s)\n", nrow(rna_all), basename(RNA_SEQ_FILE)))

# Early ChIP peaks for the two-window chromatin state
chip_peaks <- list(
  ctcf     = load_chip_peaks(CHIP_PEAK_FILES$ctcf, "CTCF"),
  h3k27ac  = load_chip_peaks(CHIP_PEAK_FILES$h3k27ac, "H3K27ac"),
  h3k27me3 = load_chip_peaks(CHIP_PEAK_FILES$h3k27me3, "H3K27me3"),
  h3k4me1  = load_chip_peaks(CHIP_PEAK_FILES$h3k4me1, "H3K4me1"),
  h3k4me3  = load_chip_peaks(CHIP_PEAK_FILES$h3k4me3, "H3K4me3"),
  bivalent = load_chip_peaks(CHIP_PEAK_FILES$bivalent, "Bivalent")
)

# Early differential loops
loops <- read.table(LOOPS_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
stopifnot("Loops file has a direction other than down_in_mutant / up_in_mutant" =
            all(loops$direction %in% c("down_in_mutant", "up_in_mutant")))
cat(sprintf("  Early loops: %d (%d down_in_mutant, %d up_in_mutant)\n", nrow(loops),
            sum(loops$direction == "down_in_mutant"), sum(loops$direction == "up_in_mutant")))

# =============================================================================
# PER-GENE ANNOTATION: CHROMATIN STATE, TSS, LOOPS, RNA-seq
# =============================================================================

cat("\n--- Annotating genes ---\n")

# Two-window chromatin state; also returns each gene's own TSS and strand.
# Row order is preserved.
annot <- annotate_gene_body_chromatin(both_sig %>% dplyr::select(gene, chr, start, end), chip_peaks)
stopifnot(identical(annot$gene, both_sig$gene))
both_sig$chromatin_state <- annot$chromatin_state
both_sig$tss <- annot$tss
both_sig$strand <- annot$strand

# Loop involvement: the gene's TSS lies in an anchor extended by LOOP_ANCHOR_FLANK
anchor_gr <- GRanges(
  seqnames = c(loops$anchor1_chr, loops$anchor2_chr),
  ranges = IRanges(start = pmax(1, c(loops$anchor1_start, loops$anchor2_start) - LOOP_ANCHOR_FLANK),
                   end = c(loops$anchor1_end, loops$anchor2_end) + LOOP_ANCHOR_FLANK),
  direction = rep(loops$direction, 2)
)
tss_gr <- GRanges(seqnames = both_sig$chr, ranges = IRanges(start = both_sig$tss, width = 1))
both_sig$at_lost_anchor   <- countOverlaps(tss_gr, anchor_gr[anchor_gr$direction == "down_in_mutant"]) > 0
both_sig$at_gained_anchor <- countOverlaps(tss_gr, anchor_gr[anchor_gr$direction == "up_in_mutant"]) > 0
both_sig$loop_involved    <- both_sig$at_lost_anchor | both_sig$at_gained_anchor
cat(sprintf("  Genes with TSS at an early loop anchor (+/- %d bp): %d / %d (lost %d, gained %d)\n",
            LOOP_ANCHOR_FLANK, sum(both_sig$loop_involved), nrow(both_sig),
            sum(both_sig$at_lost_anchor), sum(both_sig$at_gained_anchor)))

master <- both_sig %>%
  dplyr::left_join(rna_all, by = "gene") %>%
  dplyr::mutate(rna_direction = dplyr::case_when(
    is.na(padj) | padj >= RNA_PADJ ~ "Not significant",
    log2FC > 0 ~ "Up",
    TRUE ~ "Down"
  ))
stopifnot(nrow(master) == nrow(both_sig))
cat(sprintf("  Genes with RNA-seq data: %d / %d\n", sum(!is.na(master$log2FC)), nrow(master)))

# =============================================================================
# TWO-GROUP COMPARISON
# =============================================================================

set.seed(SEED)

#' GO BP enrichment of test_genes against universe_genes (gene symbols).
#' Stops if either set maps fewer than GO_MIN_MAPPED Entrez IDs.
run_go_bp <- function(test_genes, universe_genes, label) {
  test_map <- bitr(test_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  universe_map <- bitr(universe_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  cat(sprintf("  GO (%s): %d / %d test genes and %d / %d universe genes mapped to Entrez\n",
              label, length(unique(test_map$SYMBOL)), length(test_genes),
              length(unique(universe_map$SYMBOL)), length(universe_genes)))
  if (nrow(test_map) < GO_MIN_MAPPED || nrow(universe_map) < GO_MIN_MAPPED) {
    stop(sprintf("GO (%s): fewer than %d mapped genes", label, GO_MIN_MAPPED))
  }
  enrichGO(gene = unique(test_map$ENTREZID), universe = unique(universe_map$ENTREZID),
           OrgDb = org.Mm.eg.db, ont = "BP", pAdjustMethod = "BH",
           pvalueCutoff = GO_PVALUE_CUTOFF, qvalueCutoff = GO_QVALUE_CUTOFF, readable = TRUE)
}

#' Compare two gene groups across all dimensions.
#' @return list(tests = data.frame, plots = named list of ggplots, go = enrichResult)
compare_two_groups <- function(group_a, group_b, label_a, label_b, colors, comp_id) {
  stopifnot(nrow(group_a) > 0, nrow(group_b) > 0)
  cat(sprintf("\n--- Comparison %s: %s (n=%d) vs %s (n=%d) ---\n",
              comp_id, label_a, nrow(group_a), label_b, nrow(group_b)))
  both <- dplyr::bind_rows(group_a %>% dplyr::mutate(group = label_a),
                           group_b %>% dplyr::mutate(group = label_b)) %>%
    dplyr::mutate(group = factor(group, levels = c(label_a, label_b)))
  tests <- list()
  add_test <- function(dimension, test, value_a, value_b, estimate, p) {
    tests[[length(tests) + 1]] <<- data.frame(
      comparison = comp_id, group_a = label_a, group_b = label_b,
      n_a = nrow(group_a), n_b = nrow(group_b), dimension = dimension, test = test,
      value_a = as.character(value_a), value_b = as.character(value_b),
      estimate = estimate, p_value = p,
      stringsAsFactors = FALSE)
  }

  # 1. Methylation effect size
  wt_mc  <- wilcox.test(abs(group_a$mc_diff), abs(group_b$mc_diff))
  wt_hmc <- wilcox.test(abs(group_a$hmc_diff), abs(group_b$hmc_diff))
  add_test("abs_mc_diff", "Wilcoxon (medians)", median(abs(group_a$mc_diff)),
           median(abs(group_b$mc_diff)), NA, wt_mc$p.value)
  add_test("abs_hmc_diff", "Wilcoxon (medians)", median(abs(group_a$hmc_diff)),
           median(abs(group_b$hmc_diff)), NA, wt_hmc$p.value)
  cat(sprintf("  |mc_diff| medians %.4f vs %.4f, %s\n", median(abs(group_a$mc_diff)),
              median(abs(group_b$mc_diff)), fmt_p(wt_mc$p.value)))
  cat(sprintf("  |hmc_diff| medians %.4f vs %.4f, %s\n", median(abs(group_a$hmc_diff)),
              median(abs(group_b$hmc_diff)), fmt_p(wt_hmc$p.value)))

  box_panel <- function(y_expr, title, ylab, p) {
    ggplot(both, aes(x = group, y = {{ y_expr }}, fill = group)) +
      geom_boxplot(outlier.size = 0.5, width = 0.6) +
      geom_jitter(width = 0.15, alpha = 0.08, size = 0.4) +
      scale_fill_manual(values = colors, guide = "none") +
      labs(title = title, subtitle = fmt_p(p), x = NULL, y = ylab) +
      theme_biomodal(base_size = 10)
  }
  p_mc  <- box_panel(abs(mc_diff) * 100, "|mC diff|", "|mC difference| (%)", wt_mc$p.value)
  p_hmc <- box_panel(abs(hmc_diff) * 100, "|hmC diff|", "|hmC difference| (%)", wt_hmc$p.value)

  # 2. RNA-seq
  lfc_a <- group_a$log2FC[!is.na(group_a$log2FC)]
  lfc_b <- group_b$log2FC[!is.na(group_b$log2FC)]
  wt_lfc <- wilcox.test(lfc_a, lfc_b)
  add_test("rna_log2FC", "Wilcoxon (medians)", median(lfc_a), median(lfc_b), NA, wt_lfc$p.value)
  cat(sprintf("  log2FC medians %.4f (n=%d) vs %.4f (n=%d), %s\n",
              median(lfc_a), length(lfc_a), median(lfc_b), length(lfc_b), fmt_p(wt_lfc$p.value)))

  up_a <- sum(group_a$rna_direction == "Up");  dn_a <- sum(group_a$rna_direction == "Down")
  up_b <- sum(group_b$rna_direction == "Up");  dn_b <- sum(group_b$rna_direction == "Down")
  fisher_rna <- fisher.test(matrix(c(up_a, dn_a, up_b, dn_b), nrow = 2, byrow = TRUE))
  add_test("rna_up_vs_down", "Fisher (up/down counts)", sprintf("%d up / %d down", up_a, dn_a),
           sprintf("%d up / %d down", up_b, dn_b), unname(fisher_rna$estimate), fisher_rna$p.value)
  cat(sprintf("  RNA padj<%.2f: %d up / %d down vs %d up / %d down, OR = %.2f, %s\n",
              RNA_PADJ, up_a, dn_a, up_b, dn_b, fisher_rna$estimate, fmt_p(fisher_rna$p.value)))

  p_lfc <- ggplot(both %>% dplyr::filter(!is.na(log2FC)),
                  aes(x = group, y = log2FC, fill = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.5, width = 0.6) +
    geom_jitter(width = 0.15, alpha = 0.08, size = 0.4) +
    scale_fill_manual(values = colors, guide = "none") +
    labs(title = "RNA-seq log2FC (P12)", subtitle = fmt_p(wt_lfc$p.value), x = NULL, y = "log2FC") +
    theme_biomodal(base_size = 10)

  rna_bar <- both %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(Up = 100 * mean(rna_direction == "Up"),
                     Down = 100 * mean(rna_direction == "Down"), .groups = "drop") %>%
    tidyr::pivot_longer(c(Up, Down), names_to = "direction", values_to = "pct")
  p_rna_dir <- ggplot(rna_bar, aes(x = group, y = pct, fill = direction)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", linewidth = 0.2) +
    scale_fill_manual(values = c("Up" = "#B2182B", "Down" = "#2166AC"), name = "Expression") +
    labs(title = sprintf("Expression change (padj < %.2f)", RNA_PADJ),
         subtitle = sprintf("Fisher up/down: OR = %.2f, %s", fisher_rna$estimate, fmt_p(fisher_rna$p.value)),
         x = NULL, y = "% of genes") +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom", legend.key.size = unit(0.4, "cm"))

  # 3. Chromatin state
  chrom_tab <- rbind(table(factor(group_a$chromatin_state, levels = CHROMATIN_STATE_ORDER)),
                     table(factor(group_b$chromatin_state, levels = CHROMATIN_STATE_ORDER)))
  chrom_tab <- chrom_tab[, colSums(chrom_tab) > 0, drop = FALSE]
  fisher_chrom <- fisher.test(chrom_tab, simulate.p.value = TRUE, B = FISHER_SIM_B)
  add_test("chromatin_state", sprintf("Fisher (Monte Carlo, B=%d)", FISHER_SIM_B),
           paste(colnames(chrom_tab), chrom_tab[1, ], sep = "=", collapse = ";"),
           paste(colnames(chrom_tab), chrom_tab[2, ], sep = "=", collapse = ";"),
           NA, fisher_chrom$p.value)
  cat(sprintf("  Chromatin state: Fisher %s\n", fmt_p(fisher_chrom$p.value)))

  chrom_bar <- both %>%
    dplyr::count(group, chromatin_state) %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(pct = 100 * n / sum(n)) %>%
    dplyr::ungroup()
  p_chrom <- ggplot(chrom_bar, aes(x = group, y = pct, fill = chromatin_state)) +
    geom_col(position = "stack", width = 0.7) +
    scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin state") +
    labs(title = "Chromatin state (two-window, early peaks)", subtitle = fmt_p(fisher_chrom$p.value),
         x = NULL, y = "% of genes") +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
          legend.text = element_text(size = 7))

  # 4. Loop involvement
  loop_a <- sum(group_a$loop_involved); loop_b <- sum(group_b$loop_involved)
  fisher_loop <- fisher.test(matrix(c(loop_a, nrow(group_a) - loop_a,
                                      loop_b, nrow(group_b) - loop_b), nrow = 2, byrow = TRUE))
  add_test("loop_involved", "Fisher (at anchor / not)",
           sprintf("%d / %d", loop_a, nrow(group_a)), sprintf("%d / %d", loop_b, nrow(group_b)),
           unname(fisher_loop$estimate), fisher_loop$p.value)
  cat(sprintf("  Early loop anchor: %d/%d (%.1f%%) vs %d/%d (%.1f%%), OR = %.2f, %s\n",
              loop_a, nrow(group_a), 100 * loop_a / nrow(group_a),
              loop_b, nrow(group_b), 100 * loop_b / nrow(group_b),
              fisher_loop$estimate, fmt_p(fisher_loop$p.value)))

  loop_bar <- data.frame(group = factor(c(label_a, label_b), levels = c(label_a, label_b)),
                         n = c(loop_a, loop_b), total = c(nrow(group_a), nrow(group_b))) %>%
    dplyr::mutate(pct = 100 * n / total)
  p_loop <- ggplot(loop_bar, aes(x = group, y = pct, fill = group)) +
    geom_col(width = 0.6, color = "black", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%d / %d", n, total)), vjust = -0.3, size = 3) +
    scale_fill_manual(values = colors, guide = "none") +
    labs(title = "TSS at early loop anchor", subtitle = fmt_p(fisher_loop$p.value),
         x = NULL, y = "% of genes") +
    theme_biomodal(base_size = 10)

  # 5. GO BP: group a vs universe = both groups
  ego <- run_go_bp(group_a$gene, c(group_a$gene, group_b$gene), comp_id)
  n_terms <- nrow(as.data.frame(ego))
  cat(sprintf("  GO BP terms (p < %.2f, q < %.2f): %d\n", GO_PVALUE_CUTOFF, GO_QVALUE_CUTOFF, n_terms))

  list(tests = dplyr::bind_rows(tests),
       plots = list(mc = p_mc, hmc = p_hmc, lfc = p_lfc, rna_dir = p_rna_dir,
                    chrom = p_chrom, loop = p_loop),
       go = ego)
}

#' Save a comparison's composite, its panels, and its GO dot plot and table
save_comparison <- function(res, prefix, title, subtitle) {
  pl <- res$plots
  composite <- (pl$mc | pl$hmc | pl$lfc) / (pl$rna_dir | pl$chrom | pl$loop) +
    plot_annotation(title = title, subtitle = subtitle,
                    theme = theme(plot.title = element_text(size = 14, face = "bold"),
                                  plot.subtitle = element_text(size = 11, color = "grey40")))
  save_multiformat_ggplot(composite, file.path(SECTION_DIR, paste0(prefix, "_composite")),
                          width = 16, height = 11)
  for (nm in names(pl)) {
    save_multiformat_ggplot(pl[[nm]], file.path(SECTION_DIR, paste0(prefix, "_panel_", nm)),
                            width = 6, height = 5)
  }

  go_df <- as.data.frame(res$go)
  go_file <- file.path(TABLES_DIR, paste0(prefix, "_go_bp.tsv"))
  write.table(go_df, go_file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  Saved: %s (%d terms)\n", basename(go_file), nrow(go_df)))
  if (nrow(go_df) > 0) {
    p_go <- dotplot(res$go, showCategory = 15) +
      labs(title = paste("GO BP:", title), subtitle = "Universe: both compared groups") +
      theme_biomodal()
    save_multiformat_ggplot(p_go, file.path(SECTION_DIR, paste0("2128f_", prefix, "_go_bp")),
                            width = 10, height = 9)
  }
}

# =============================================================================
# COMPARISON 1: DOMINANT vs OTHER QUADRANTS (adult 28)
# =============================================================================

dominant <- master %>% dplyr::filter(quadrant == DOMINANT_Q)
non_dominant <- master %>% dplyr::filter(quadrant != DOMINANT_Q)

res_1 <- compare_two_groups(dominant, non_dominant, DOMINANT_Q, OTHER_LABEL,
                            setNames(c(QUADRANT_COLORS[[DOMINANT_Q]], OTHER_COLOR),
                                     c(DOMINANT_Q, OTHER_LABEL)),
                            "dominant_vs_other")
save_comparison(res_1, "2128a_dominant_vs_other",
                sprintf("%s vs other quadrants", DOMINANT_Q),
                sprintf("Genes significant for both marks | %s: %d | other: %d",
                        DOMINANT_Q, nrow(dominant), nrow(non_dominant)))

# =============================================================================
# COMPARISON 2: OPPOSITE vs DOMINANT QUADRANT (adult 21)
# =============================================================================

opposite <- master %>% dplyr::filter(quadrant == OPPOSITE_Q)

res_2 <- compare_two_groups(opposite, dominant, OPPOSITE_Q, DOMINANT_Q,
                            QUADRANT_COLORS[c(OPPOSITE_Q, DOMINANT_Q)],
                            "opposite_vs_dominant")
save_comparison(res_2, "2128b_opposite_vs_dominant",
                sprintf("%s vs %s", OPPOSITE_Q, DOMINANT_Q),
                sprintf("Genes significant for both marks | %s: %d | %s: %d",
                        OPPOSITE_Q, nrow(opposite), DOMINANT_Q, nrow(dominant)))

# =============================================================================
# COMPARISON 3: ALL FOUR QUADRANTS
# =============================================================================

cat("\n--- Comparison all_quadrants ---\n")

kw_mc  <- kruskal.test(abs(mc_diff) ~ quadrant, data = master)
kw_hmc <- kruskal.test(abs(hmc_diff) ~ quadrant, data = master)
kw_lfc <- kruskal.test(log2FC ~ quadrant, data = master %>% dplyr::filter(!is.na(log2FC)))
chrom_tab_4 <- table(master$quadrant, factor(master$chromatin_state, levels = CHROMATIN_STATE_ORDER))
chrom_tab_4 <- chrom_tab_4[, colSums(chrom_tab_4) > 0, drop = FALSE]
fisher_chrom_4 <- fisher.test(chrom_tab_4, simulate.p.value = TRUE, B = FISHER_SIM_B)
loop_tab_4 <- table(master$quadrant, master$loop_involved)
fisher_loop_4 <- fisher.test(loop_tab_4, simulate.p.value = TRUE, B = FISHER_SIM_B)
rna_tab_4 <- table(master$quadrant, factor(master$rna_direction, levels = c("Up", "Down", "Not significant")))
fisher_rna_4 <- fisher.test(rna_tab_4, simulate.p.value = TRUE, B = FISHER_SIM_B)

cat(sprintf("  |mc_diff| Kruskal-Wallis %s\n", fmt_p(kw_mc$p.value)))
cat(sprintf("  |hmc_diff| Kruskal-Wallis %s\n", fmt_p(kw_hmc$p.value)))
cat(sprintf("  log2FC Kruskal-Wallis %s\n", fmt_p(kw_lfc$p.value)))
cat(sprintf("  RNA up/down/not significant: Fisher (Monte Carlo) %s\n", fmt_p(fisher_rna_4$p.value)))
cat(sprintf("  Chromatin state: Fisher (Monte Carlo) %s\n", fmt_p(fisher_chrom_4$p.value)))
cat(sprintf("  Early loop anchor: Fisher (Monte Carlo) %s\n", fmt_p(fisher_loop_4$p.value)))
cat("  Per-quadrant counts:\n")
print(master %>%
        dplyr::group_by(quadrant) %>%
        dplyr::summarise(n = dplyr::n(),
                         n_rna = sum(!is.na(log2FC)),
                         rna_up = sum(rna_direction == "Up"),
                         rna_down = sum(rna_direction == "Down"),
                         loop_involved = sum(loop_involved),
                         median_abs_mc = median(abs(mc_diff)),
                         median_abs_hmc = median(abs(hmc_diff)),
                         .groups = "drop") %>%
        as.data.frame())

tests_4 <- data.frame(
  comparison = "all_quadrants", group_a = "all four", group_b = NA,
  n_a = nrow(master), n_b = NA,
  dimension = c("abs_mc_diff", "abs_hmc_diff", "rna_log2FC", "rna_direction",
                "chromatin_state", "loop_involved"),
  test = c("Kruskal-Wallis", "Kruskal-Wallis", "Kruskal-Wallis",
           rep(sprintf("Fisher (Monte Carlo, B=%d)", FISHER_SIM_B), 3)),
  value_a = NA, value_b = NA, estimate = NA,
  p_value = c(kw_mc$p.value, kw_hmc$p.value, kw_lfc$p.value, fisher_rna_4$p.value,
              fisher_chrom_4$p.value, fisher_loop_4$p.value),
  stringsAsFactors = FALSE
)

quad_box <- function(data, y_expr, title, ylab, p) {
  ggplot(data, aes(x = quadrant, y = {{ y_expr }}, fill = quadrant)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.5, width = 0.6) +
    scale_fill_manual(values = QUADRANT_COLORS, guide = "none") +
    labs(title = title, subtitle = sprintf("Kruskal-Wallis %s", fmt_p(p)), x = NULL, y = ylab) +
    theme_biomodal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
}
pc_mc  <- quad_box(master, abs(mc_diff) * 100, "|mC diff|", "|mC difference| (%)", kw_mc$p.value)
pc_hmc <- quad_box(master, abs(hmc_diff) * 100, "|hmC diff|", "|hmC difference| (%)", kw_hmc$p.value)
pc_lfc <- quad_box(master %>% dplyr::filter(!is.na(log2FC)), log2FC, "RNA-seq log2FC (P12)",
                   "log2FC", kw_lfc$p.value)

chrom_quad <- master %>%
  dplyr::count(quadrant, chromatin_state) %>%
  dplyr::group_by(quadrant) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup()
pc_chrom <- ggplot(chrom_quad, aes(x = quadrant, y = pct, fill = chromatin_state)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin") +
  labs(title = "Chromatin state", subtitle = sprintf("Fisher (Monte Carlo) %s", fmt_p(fisher_chrom_4$p.value)),
       x = NULL, y = "% of genes") +
  theme_biomodal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
        legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 6))

loop_quad <- master %>%
  dplyr::group_by(quadrant) %>%
  dplyr::summarise(n = sum(loop_involved), total = dplyr::n(), .groups = "drop") %>%
  dplyr::mutate(pct = 100 * n / total)
pc_loop <- ggplot(loop_quad, aes(x = quadrant, y = pct, fill = quadrant)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%d / %d", n, total)), vjust = -0.3, size = 3) +
  scale_fill_manual(values = QUADRANT_COLORS, guide = "none") +
  labs(title = "TSS at early loop anchor", subtitle = sprintf("Fisher (Monte Carlo) %s", fmt_p(fisher_loop_4$p.value)),
       x = NULL, y = "% of genes") +
  theme_biomodal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8))

rna_quad <- master %>%
  dplyr::group_by(quadrant) %>%
  dplyr::summarise(Up = 100 * mean(rna_direction == "Up"),
                   Down = 100 * mean(rna_direction == "Down"), .groups = "drop") %>%
  tidyr::pivot_longer(c(Up, Down), names_to = "direction", values_to = "pct")
pc_rna_dir <- ggplot(rna_quad, aes(x = quadrant, y = pct, fill = direction)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = c("Up" = "#B2182B", "Down" = "#2166AC"), name = "Expression") +
  labs(title = sprintf("Expression change (padj < %.2f)", RNA_PADJ),
       subtitle = sprintf("Fisher (Monte Carlo) %s", fmt_p(fisher_rna_4$p.value)),
       x = NULL, y = "% of genes") +
  theme_biomodal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
        legend.position = "bottom", legend.key.size = unit(0.4, "cm"))

p_2128c <- (pc_mc | pc_hmc | pc_lfc) / (pc_rna_dir | pc_chrom | pc_loop) +
  plot_annotation(
    title = "All four quadrants (genes significant for both marks)",
    subtitle = paste(sprintf("%s: %d", QUADRANT_ORDER, as.integer(table(master$quadrant)[QUADRANT_ORDER])),
                     collapse = " | "),
    theme = theme(plot.title = element_text(size = 14, face = "bold"),
                  plot.subtitle = element_text(size = 11, color = "grey40")))
save_multiformat_ggplot(p_2128c, file.path(SECTION_DIR, "2128c_all_quadrants"), width = 16, height = 11)

# =============================================================================
# 2128d: mc_diff vs hmc_diff SCATTER
# =============================================================================

cat("\n--- 2128d: mC vs hmC scatter ---\n")

background <- dplyr::inner_join(
  mc_dmr %>% dplyr::select(gene, mc_diff = mod_difference),
  hmc_dmr %>% dplyr::select(gene, hmc_diff = mod_difference),
  by = "gene") %>%
  dplyr::filter(!(gene %in% master$gene))

p_2128d <- ggplot() +
  geom_point(data = background, aes(x = mc_diff * 100, y = hmc_diff * 100),
             color = "grey85", alpha = 0.3, size = 0.8) +
  geom_point(data = master, aes(x = mc_diff * 100, y = hmc_diff * 100, color = quadrant),
             alpha = 0.6, size = 1.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  scale_color_manual(values = QUADRANT_COLORS, name = "Quadrant") +
  labs(title = "mC vs hmC change by quadrant",
       subtitle = sprintf("Coloured: %d genes significant for both marks | grey: %d other genes tested for both",
                          nrow(master), nrow(background)),
       x = "5mC change (%)", y = "5hmC change (%)") +
  theme_biomodal() +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 3)))
save_multiformat_ggplot(p_2128d, file.path(SECTION_DIR, "2128d_mc_hmc_quadrant_scatter"), width = 10, height = 9)

# =============================================================================
# 2128e: mc_diff vs RNA-seq log2FC PER QUADRANT
# =============================================================================

cat("\n--- 2128e: mC change vs expression per quadrant ---\n")

expr_data <- master %>% dplyr::filter(!is.na(log2FC))
expr_cor <- expr_data %>%
  dplyr::group_by(quadrant) %>%
  dplyr::summarise(n = dplyr::n(),
                   rho = cor.test(mc_diff, log2FC, method = "spearman")$estimate,
                   p_value = cor.test(mc_diff, log2FC, method = "spearman")$p.value,
                   .groups = "drop") %>%
  dplyr::mutate(label = sprintf("rho = %.3f\n%s\nn = %d", rho, sapply(p_value, fmt_p), n))
for (i in seq_len(nrow(expr_cor))) {
  cat(sprintf("  %s: Spearman rho = %.3f, %s, n = %d\n", as.character(expr_cor$quadrant[i]),
              expr_cor$rho[i], fmt_p(expr_cor$p_value[i]), expr_cor$n[i]))
}

p_2128e <- ggplot(expr_data, aes(x = mc_diff * 100, y = log2FC, color = quadrant)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_point(alpha = 0.4, size = 1.2) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15, linewidth = 0.8) +
  geom_text(data = expr_cor, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 3) +
  facet_wrap(~quadrant, scales = "free_x") +
  scale_color_manual(values = QUADRANT_COLORS, guide = "none") +
  labs(title = "5mC change vs P12 RNA-seq log2FC by quadrant",
       x = "5mC change (%)", y = "RNA-seq log2FC") +
  theme_biomodal() +
  theme(strip.text = element_text(size = 11, face = "bold"))
save_multiformat_ggplot(p_2128e, file.path(SECTION_DIR, "2128e_mc_vs_expression_by_quadrant"),
                        width = 12, height = 10)

# =============================================================================
# TABLES
# =============================================================================

cat("\n--- Tables ---\n")

tests_all <- dplyr::bind_rows(res_1$tests, res_2$tests, tests_4,
                              data.frame(comparison = "all_quadrants", group_a = as.character(expr_cor$quadrant),
                                         group_b = NA, n_a = expr_cor$n, n_b = NA,
                                         dimension = "mc_diff_vs_log2FC", test = "Spearman",
                                         value_a = NA, value_b = NA, estimate = expr_cor$rho,
                                         p_value = expr_cor$p_value, stringsAsFactors = FALSE))
write.table(tests_all, file.path(TABLES_DIR, "2128_quadrant_comparison_tests.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved: 2128_quadrant_comparison_tests.tsv (%d rows)\n", nrow(tests_all)))

export_df <- master %>%
  dplyr::select(gene, chr, start, end, strand, tss, quadrant,
                mc_diff, mc_q, hmc_diff, hmc_q, combined_effect,
                log2FC, padj, baseMean, rna_direction,
                chromatin_state, at_lost_anchor, at_gained_anchor, loop_involved) %>%
  dplyr::arrange(quadrant, dplyr::desc(combined_effect))
write.table(export_df, file.path(TABLES_DIR, "2128_quadrant_gene_characteristics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved: 2128_quadrant_gene_characteristics.tsv (%d rows)\n", nrow(export_df)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 2128 SUMMARY\n")
cat("================================================================================\n\n")
for (q in QUADRANT_ORDER) cat(sprintf("  %s: %d genes\n", q, sum(master$quadrant == q)))
cat("\nAll tests:\n")
print(tests_all %>% dplyr::select(comparison, group_a, dimension, test, estimate, p_value) %>%
        as.data.frame(), row.names = FALSE)
cat(sprintf("\nFigures: %s\n", SECTION_DIR))
cat("\n=== Section 2128 complete ===\n")
