# viz_sections/section_30_polycomb_target_enrichment.R
# Section 30: Polycomb Target Genes and Methylation Changes
# Tests whether Polycomb target genes are enriched or depleted in each DMR set
# (mC hyper, mC hypo, hmC hyper, hmC hypo), with Fisher's exact tests.
#
# Input: tables/demethylation_ratio_all_genes.tsv (section 22). Its genes are the
# universe, and its chromatin_state column is the two-window gene-body state.
#
# Polycomb definitions:
#   Chromatin State: Repressed_Promoter + Polycomb + Bivalent_Promoter
#   Strict:          Repressed_Promoter + Polycomb
#   H3K27me3:        gene body overlaps a CHIP_PEAK_FILES$h3k27me3 peak
#
# Sub-analyses:
#   30a: Stacked bar — mC DMR status, Polycomb vs Non-Polycomb
#   30b: Forest plot — Fisher's OR, each Polycomb definition x each DMR set
#   30c: Violin — mC change magnitude, Polycomb vs Non-Polycomb by direction
#   30d: Bar chart — % genes in each DMR set per chromatin state (one facet per set)
#   30e: Violin — hmC change magnitude, same layout as 30c
#   30f: Composite summary panel (30a + 30b + 30d)
#
# Run from the repo root:
#   Rscript viz_sections/section_30_polycomb_target_enrichment.R

source("viz_sections/_shared_config.R")

cat("\n")
cat("================================================================================\n")
cat("SECTION 30: POLYCOMB TARGET GENE SYSTEMATIC ENRICHMENT\n")
cat("================================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

RATIO_FILE <- file.path(TABLES_DIR, "demethylation_ratio_all_genes.tsv")

SECTION_DIR <- file.path(OUTPUT_DIR, "30_polycomb_enrichment")
dir.create(SECTION_DIR, recursive = TRUE, showWarnings = FALSE)

# Helper: format p-value
fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

# Helper: significance stars
sig_stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  return("ns")
}

# =============================================================================
# STEP 1: LOAD & VALIDATE DATA
# =============================================================================

cat("================================================================================\n")
cat("STEP 1: Load and validate data\n")
cat("================================================================================\n\n")

stopifnot("Ratio file not found" = file.exists(RATIO_FILE))

all_genes <- read.table(RATIO_FILE, header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE, quote = "")

# Validate required columns
required_cols <- c("gene", "chromatin_state", "mc_diff", "mc_sig",
                   "hmc_diff", "hmc_sig", "dmr_status")
missing_cols <- setdiff(required_cols, colnames(all_genes))
stopifnot("Missing required columns" = length(missing_cols) == 0)

cat(sprintf("  Loaded %d genes from %s\n", nrow(all_genes), basename(RATIO_FILE)))
cat(sprintf("  Chromatin state breakdown:\n"))
cs_counts <- table(all_genes$chromatin_state)
for (state in names(sort(cs_counts, decreasing = TRUE))) {
  cat(sprintf("    %s: %d\n", state, cs_counts[state]))
}

# =============================================================================
# STEP 2: DEFINE POLYCOMB GENE SETS (Task 17a)
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("STEP 2: Define Polycomb gene sets\n")
cat("================================================================================\n\n")

# --- Set 1: Chromatin State Polycomb (Repressed_Promoter + Polycomb + Bivalent_Promoter) ---
all_genes$is_polycomb_broad <- all_genes$chromatin_state %in%
  c("Repressed_Promoter", "Polycomb", "Bivalent_Promoter")

# --- Set 2: Strict Polycomb (excludes Bivalent) ---
all_genes$is_polycomb_strict <- all_genes$chromatin_state %in%
  c("Repressed_Promoter", "Polycomb")

# --- Set 3: Broad H3K27me3 overlap (gene body overlaps H3K27me3 peak) ---
cat("  Computing H3K27me3 gene body overlaps...\n")
h3k27me3_gr <- load_chip_peaks(CHIP_PEAK_FILES$h3k27me3, "H3K27me3")
stopifnot("H3K27me3 peaks not loaded" = !is.null(h3k27me3_gr))

gene_gr <- GRanges(
  seqnames = all_genes$chr,
  ranges = IRanges(start = all_genes$start, end = all_genes$end)
)
all_genes$h3k27me3_overlap <- countOverlaps(gene_gr, h3k27me3_gr) > 0

# Print summary
cat(sprintf("\n  Polycomb gene set summary:\n"))
cat(sprintf("    Chromatin State Polycomb (Rep+Pol+Biv): %d genes\n",
            sum(all_genes$is_polycomb_broad)))
cat(sprintf("    Strict Polycomb (Rep+Pol only):          %d genes\n",
            sum(all_genes$is_polycomb_strict)))
cat(sprintf("    Broad H3K27me3 (gene body overlap):     %d genes\n",
            sum(all_genes$h3k27me3_overlap)))

# Overlap between sets
overlap_strict_h3k27me3 <- sum(all_genes$is_polycomb_strict & all_genes$h3k27me3_overlap)
cat(sprintf("    Strict ∩ H3K27me3: %d genes\n", overlap_strict_h3k27me3))
cat(sprintf("    Broad chromatin ∩ H3K27me3: %d genes\n",
            sum(all_genes$is_polycomb_broad & all_genes$h3k27me3_overlap)))

# =============================================================================
# STEP 3: DEFINE DMR CATEGORIES
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("STEP 3: Define DMR categories\n")
cat("================================================================================\n\n")

all_genes$mc_hyper <- all_genes$mc_sig & all_genes$mc_diff > 0
all_genes$mc_hypo  <- all_genes$mc_sig & all_genes$mc_diff < 0
all_genes$hmc_hyper <- all_genes$hmc_sig & all_genes$hmc_diff > 0
all_genes$hmc_hypo  <- all_genes$hmc_sig & all_genes$hmc_diff < 0

# DMR sets in plot order: dominant direction (COORD signs) first for each mark
MC_DOMINANT_SET   <- if (COORD_MC_SIGN > 0) "mC hyper" else "mC hypo"
MC_MINORITY_SET   <- if (COORD_MC_SIGN > 0) "mC hypo" else "mC hyper"
HMC_DOMINANT_SET  <- if (COORD_HMC_SIGN > 0) "hmC hyper" else "hmC hypo"
HMC_MINORITY_SET  <- if (COORD_HMC_SIGN > 0) "hmC hypo" else "hmC hyper"
DMR_SET_ORDER <- c(MC_DOMINANT_SET, MC_MINORITY_SET, HMC_DOMINANT_SET, HMC_MINORITY_SET)

dmr_sets <- list(
  "mC hyper"  = all_genes$mc_hyper,
  "mC hypo"   = all_genes$mc_hypo,
  "hmC hyper" = all_genes$hmc_hyper,
  "hmC hypo"  = all_genes$hmc_hypo
)[DMR_SET_ORDER]

cat(sprintf("  Dominant pattern: %s (mC dominant set: %s, hmC dominant set: %s)\n",
            COORD_ARROW_LABEL, MC_DOMINANT_SET, HMC_DOMINANT_SET))
cat(sprintf("  mC hyper: %d | mC hypo: %d | mC not-sig: %d\n",
            sum(all_genes$mc_hyper), sum(all_genes$mc_hypo),
            sum(!all_genes$mc_sig)))
cat(sprintf("  hmC hyper: %d | hmC hypo: %d | hmC not-sig: %d\n",
            sum(all_genes$hmc_hyper), sum(all_genes$hmc_hypo),
            sum(!all_genes$hmc_sig)))
cat(sprintf("  Universe: %d genes\n", nrow(all_genes)))

# =============================================================================
# STEP 4: FISHER'S EXACT TESTS (Task 17b)
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("STEP 4: Fisher's exact tests — Polycomb x DMR enrichment\n")
cat("================================================================================\n\n")

# Reusable Fisher's test helper
run_polycomb_fisher <- function(universe_df, polycomb_flag, dmr_flag, test_name) {
  a <- sum(polycomb_flag & dmr_flag)
  b <- sum(!polycomb_flag & dmr_flag)
  c <- sum(polycomb_flag & !dmr_flag)
  d <- sum(!polycomb_flag & !dmr_flag)

  fisher_mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                       dimnames = list(c("DMR+", "DMR-"),
                                       c("Polycomb+", "Polycomb-")))
  fisher_res <- fisher.test(fisher_mat)

  pct_polycomb_dmr <- ifelse((a + c) > 0, 100 * a / (a + c), 0)
  pct_non_polycomb_dmr <- ifelse((b + d) > 0, 100 * b / (b + d), 0)

  cat(sprintf("  %s:\n", test_name))
  cat(sprintf("    OR = %.3f (95%% CI: %.3f-%.3f), %s\n",
              fisher_res$estimate, fisher_res$conf.int[1], fisher_res$conf.int[2],
              fmt_p(fisher_res$p.value)))
  cat(sprintf("    Polycomb+ DMR rate: %.1f%% | Non-Polycomb DMR rate: %.1f%%\n",
              pct_polycomb_dmr, pct_non_polycomb_dmr))
  cat(sprintf("    2x2: a=%d, b=%d, c=%d, d=%d\n\n", a, b, c, d))

  data.frame(
    test = test_name,
    n_universe = nrow(universe_df),
    n_polycomb = sum(polycomb_flag),
    n_dmr = sum(dmr_flag),
    a = a, b = b, c = c, d = d,
    odds_ratio = as.numeric(fisher_res$estimate),
    ci_lower = fisher_res$conf.int[1],
    ci_upper = fisher_res$conf.int[2],
    p_value = fisher_res$p.value,
    pct_polycomb_dmr = pct_polycomb_dmr,
    pct_non_polycomb_dmr = pct_non_polycomb_dmr,
    stringsAsFactors = FALSE
  )
}

# --- Core tests: per Polycomb definition × direction × mark ---
fisher_results <- list()

polycomb_defs <- list(
  "Chromatin State" = all_genes$is_polycomb_broad,
  "Strict (no Bivalent)" = all_genes$is_polycomb_strict,
  "H3K27me3 overlap" = all_genes$h3k27me3_overlap
)

for (def_name in names(polycomb_defs)) {
  pc_flag <- polycomb_defs[[def_name]]
  for (set_name in DMR_SET_ORDER) {
    res <- run_polycomb_fisher(all_genes, pc_flag, dmr_sets[[set_name]],
                               sprintf("%s × %s", def_name, set_name))
    res$polycomb_def <- def_name
    res$dmr_set <- set_name
    res$chromatin_state <- NA_character_
    fisher_results <- c(fisher_results, list(res))
  }
}

# --- Per-chromatin-state tests: each state vs all other states, each DMR set ---
cat("  --- Per-chromatin-state enrichment, each DMR set ---\n\n")

per_state_results <- list()
for (set_name in DMR_SET_ORDER) {
  for (state in CHROMATIN_STATE_ORDER) {
    is_state <- all_genes$chromatin_state == state
    res <- run_polycomb_fisher(all_genes, is_state, dmr_sets[[set_name]],
                               sprintf("State:%s × %s", state, set_name))
    res$polycomb_def <- NA_character_
    res$dmr_set <- set_name
    res$chromatin_state <- state
    per_state_results <- c(per_state_results, list(res))
  }
}

# Combine all Fisher's results
fisher_all <- dplyr::bind_rows(c(fisher_results, per_state_results))

# BH FDR correction across all tests
fisher_all$q_value <- p.adjust(fisher_all$p_value, method = "BH")

cat(sprintf("  Total Fisher's tests: %d (BH-corrected)\n\n", nrow(fisher_all)))

# Save Fisher's results
write.table(fisher_all,
            file.path(TABLES_DIR, "polycomb_fisher_tests.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved: polycomb_fisher_tests.tsv (%d tests)\n", nrow(fisher_all)))

# =============================================================================
# STEP 5: METHYLATION MAGNITUDE COMPARISON (Task 17c)
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("STEP 5: Methylation magnitude comparison — Polycomb vs Non-Polycomb\n")
cat("================================================================================\n\n")

# Use the broad chromatin-state definition for magnitude analysis
magnitude_results <- list()

for (mark in c("mc", "hmc")) {
  diff_col <- paste0(mark, "_diff")
  sig_col <- paste0(mark, "_sig")

  for (direction in c("hyper", "hypo")) {
    if (direction == "hyper") {
      subset_idx <- all_genes[[sig_col]] & all_genes[[diff_col]] > 0
    } else {
      subset_idx <- all_genes[[sig_col]] & all_genes[[diff_col]] < 0
    }

    polycomb_vals <- abs(all_genes[[diff_col]][subset_idx & all_genes$is_polycomb_broad])
    non_polycomb_vals <- abs(all_genes[[diff_col]][subset_idx & !all_genes$is_polycomb_broad])

    if (length(polycomb_vals) < 3 || length(non_polycomb_vals) < 3) {
      stop(sprintf("%s %s: fewer than 3 Polycomb (%d) or Non-Polycomb (%d) genes for the Wilcoxon test",
                   mark, direction, length(polycomb_vals), length(non_polycomb_vals)))
    }

    wilcox_res <- wilcox.test(polycomb_vals, non_polycomb_vals)

    cat(sprintf("  %s %s: Polycomb median=%.4f (n=%d) vs Non-Polycomb median=%.4f (n=%d), %s\n",
                toupper(mark), direction,
                median(polycomb_vals), length(polycomb_vals),
                median(non_polycomb_vals), length(non_polycomb_vals),
                fmt_p(wilcox_res$p.value)))

    magnitude_results <- c(magnitude_results, list(data.frame(
      mark = toupper(mark),
      direction = direction,
      polycomb_n = length(polycomb_vals),
      polycomb_median = median(polycomb_vals),
      polycomb_mean = mean(polycomb_vals),
      non_polycomb_n = length(non_polycomb_vals),
      non_polycomb_median = median(non_polycomb_vals),
      non_polycomb_mean = mean(non_polycomb_vals),
      wilcox_p = wilcox_res$p.value,
      wilcox_stat = wilcox_res$statistic,
      stringsAsFactors = FALSE
    )))
  }
}

magnitude_df <- dplyr::bind_rows(magnitude_results)
magnitude_df$wilcox_q <- p.adjust(magnitude_df$wilcox_p, method = "BH")

write.table(magnitude_df,
            file.path(TABLES_DIR, "polycomb_methylation_magnitude.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\n  Saved: polycomb_methylation_magnitude.tsv (%d comparisons)\n", nrow(magnitude_df)))

# =============================================================================
# STEP 6: VISUALIZATIONS
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("STEP 6: Generating visualizations\n")
cat("================================================================================\n\n")

# --- 30a: Stacked bar — Polycomb vs Non-Polycomb DMR proportions ---
cat("  30a: Stacked bar — Polycomb vs Non-Polycomb...\n")

all_genes$polycomb_label <- ifelse(all_genes$is_polycomb_broad,
                                    "Polycomb\ntargets", "Non-Polycomb")
all_genes$mc_status <- case_when(
  all_genes$mc_hyper ~ "Hypermethylated",
  all_genes$mc_hypo  ~ "Hypomethylated",
  TRUE               ~ "Not significant"
)
all_genes$mc_status <- factor(all_genes$mc_status,
                               levels = c("Hypermethylated", "Hypomethylated", "Not significant"))

# Fisher's results for annotation (Chromatin State definition, both mC sets)
fisher_broad_hyper <- fisher_all %>%
  dplyr::filter(test == "Chromatin State × mC hyper")
fisher_broad_hypo <- fisher_all %>%
  dplyr::filter(test == "Chromatin State × mC hypo")
stopifnot(nrow(fisher_broad_hyper) == 1, nrow(fisher_broad_hypo) == 1)

bar_data_30a <- all_genes %>%
  dplyr::count(polycomb_label, mc_status) %>%
  dplyr::group_by(polycomb_label) %>%
  dplyr::mutate(pct = 100 * n / sum(n),
                total = sum(n)) %>%
  dplyr::ungroup()

p_30a <- ggplot(bar_data_30a, aes(x = polycomb_label, y = pct, fill = mc_status)) +
  geom_col(position = "stack", width = 0.7) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", n, pct)),
            position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_manual(values = c(COLORS$direction, "Not significant" = "grey80")) +
  annotate("text", x = 1.5, y = 104,
           label = sprintf("Fisher's mC hyper: OR=%.2f, %s\nFisher's mC hypo: OR=%.2f, %s",
                            fisher_broad_hyper$odds_ratio,
                            fmt_p(fisher_broad_hyper$p_value),
                            fisher_broad_hypo$odds_ratio,
                            fmt_p(fisher_broad_hypo$p_value)),
           size = 3.2, fontface = "italic") +
  labs(
    title = "mC DMR Status: Polycomb Targets vs Non-Polycomb",
    subtitle = sprintf("Polycomb = Repressed_Promoter + Polycomb + Bivalent (n=%d) | Non-Polycomb (n=%d)",
                       sum(all_genes$is_polycomb_broad),
                       sum(!all_genes$is_polycomb_broad)),
    x = NULL, y = "Percentage of genes",
    fill = "mC status"
  ) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p_30a, file.path(SECTION_DIR, "30a_polycomb_vs_non_polycomb_stacked_bar"),
                        width = 8, height = 7)

# --- 30b: Forest plot — Fisher's ORs across definitions ---
cat("  30b: Forest plot — Fisher's ORs...\n")

# Select core tests for forest plot (exclude per-state tests)
core_tests <- fisher_all %>%
  dplyr::filter(!grepl("^State:", test))

core_tests$sig_label <- sapply(core_tests$q_value, sig_stars)

# Clean test names for display
core_tests$test_clean <- core_tests$test %>%
  gsub("Chromatin State", "ChrmSt", .) %>%
  gsub("Strict \\(no Bivalent\\)", "Strict", .) %>%
  gsub("H3K27me3 overlap", "H3K27me3", .)

p_30b <- ggplot(core_tests, aes(x = odds_ratio, y = reorder(test_clean, odds_ratio))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), width = 0.2, linewidth = 0.7) +
  geom_point(aes(color = ifelse(q_value < 0.05, "Significant", "Not significant")),
             size = 3) +
  geom_text(aes(label = sprintf("%.2f %s", odds_ratio, sig_label)),
            hjust = -0.15, size = 3) +
  scale_x_log10() +
  scale_color_manual(values = c("Significant" = "#E41A1C", "Not significant" = "grey50")) +
  labs(
    title = "Polycomb Target Enrichment in DMRs",
    subtitle = "Odds Ratios with 95% CI (BH-corrected significance)",
    x = "Odds Ratio (log scale)", y = NULL,
    color = "BH-adjusted"
  ) +
  theme_biomodal() +
  theme(axis.text.y = element_text(size = 8),
        legend.position = "bottom")

save_multiformat_ggplot(p_30b, file.path(SECTION_DIR, "30b_fisher_forest_plot"),
                        width = 11, height = 8)

# --- 30c: Violin — mC change magnitude, Polycomb vs Non-Polycomb ---
cat("  30c: mC magnitude violin...\n")

mc_sig_genes <- all_genes %>%
  dplyr::filter(mc_sig) %>%
  dplyr::mutate(
    mc_direction = ifelse(mc_diff > 0, "Hypermethylated", "Hypomethylated"),
    polycomb_group = ifelse(is_polycomb_broad, "Polycomb", "Non-Polycomb"),
    abs_mc_diff = abs(mc_diff)
  )

mc_sig_genes$polycomb_group <- factor(mc_sig_genes$polycomb_group,
                                       levels = c("Non-Polycomb", "Polycomb"))
mc_sig_genes$mc_direction <- factor(mc_sig_genes$mc_direction,
                                     levels = c("Hypermethylated", "Hypomethylated"))

# Pairwise Wilcoxon for subtitle
wilcox_mc_hyper <- wilcox.test(
  abs_mc_diff ~ polycomb_group,
  data = mc_sig_genes %>% dplyr::filter(mc_direction == "Hypermethylated")
)
wilcox_mc_hypo <- wilcox.test(
  abs_mc_diff ~ polycomb_group,
  data = mc_sig_genes %>% dplyr::filter(mc_direction == "Hypomethylated")
)

p_30c <- ggplot(mc_sig_genes, aes(x = polycomb_group, y = abs_mc_diff, fill = polycomb_group)) +
  geom_violin(alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.3) +
  facet_wrap(~mc_direction) +
  scale_fill_manual(values = c("Non-Polycomb" = "#4575b4", "Polycomb" = "#756bb1")) +
  labs(
    title = "mC Change Magnitude: Polycomb vs Non-Polycomb Targets",
    subtitle = sprintf("Hyper Wilcoxon %s | Hypo Wilcoxon %s",
                       fmt_p(wilcox_mc_hyper$p.value),
                       fmt_p(wilcox_mc_hypo$p.value)),
    x = NULL, y = "|mC mod_difference|",
    fill = NULL
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_30c, file.path(SECTION_DIR, "30c_mc_magnitude_violin"),
                        width = 10, height = 7)

# --- 30d: Bar chart — % genes in each DMR set per chromatin state ---
cat("  30d: Per-chromatin-state DMR rates, each DMR set...\n")

# One row per (DMR set, chromatin state): gene counts and the per-state Fisher's test
per_state_enrichment <- fisher_all %>%
  dplyr::filter(!is.na(chromatin_state)) %>%
  dplyr::transmute(
    dmr_set = factor(dmr_set, levels = DMR_SET_ORDER),
    chromatin_state = factor(chromatin_state, levels = CHROMATIN_STATE_ORDER),
    n_total = a + c,
    n_dmr = a,
    pct_dmr = 100 * a / (a + c),
    or_state = odds_ratio,
    p_state = p_value,
    q_state = q_value
  )

per_state_enrichment$sig_label <- sapply(per_state_enrichment$q_state, sig_stars)

# Rate of each DMR set across all genes (dashed line in each facet)
genome_wide_rates <- data.frame(
  dmr_set = factor(DMR_SET_ORDER, levels = DMR_SET_ORDER),
  rate = sapply(DMR_SET_ORDER, function(s) 100 * mean(dmr_sets[[s]]))
)

p_30d <- ggplot(per_state_enrichment,
                aes(x = chromatin_state, y = pct_dmr, fill = chromatin_state)) +
  geom_col(width = 0.7) +
  geom_hline(data = genome_wide_rates, aes(yintercept = rate),
             linetype = "dashed", color = "grey30", linewidth = 0.7) +
  geom_text(data = genome_wide_rates,
            aes(x = 0.6, y = rate, label = sprintf("All genes: %.1f%%", rate)),
            inherit.aes = FALSE, hjust = 0, vjust = -0.5, size = 3, fontface = "italic") +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)\n%s", pct_dmr, n_total, sig_label)),
            vjust = -0.2, size = 2.6) +
  facet_wrap(~dmr_set, ncol = 2, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  scale_fill_manual(values = CHROMATIN_STATE_COLORS) +
  labs(
    title = "DMR Rate by Chromatin State",
    subtitle = sprintf("Dominant pattern %s | Fisher's exact test, each state vs all other states (BH-corrected: *** <0.001, ** <0.01, * <0.05)",
                       COORD_ARROW_LABEL),
    x = NULL, y = "% genes in DMR set",
    fill = "Chromatin state"
  ) +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none")

save_multiformat_ggplot(p_30d, file.path(SECTION_DIR, "30d_per_state_dmr_rate"),
                        width = 14, height = 10)

# Save per-state enrichment table
write.table(per_state_enrichment,
            file.path(TABLES_DIR, "polycomb_per_chromatin_state_enrichment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: polycomb_per_chromatin_state_enrichment.tsv\n")

# --- 30e: Violin — hmC change magnitude ---
cat("  30e: hmC magnitude violin...\n")

hmc_sig_genes <- all_genes %>%
  dplyr::filter(hmc_sig) %>%
  dplyr::mutate(
    hmc_direction = ifelse(hmc_diff > 0, "hmC gain", "hmC loss"),
    polycomb_group = ifelse(is_polycomb_broad, "Polycomb", "Non-Polycomb"),
    abs_hmc_diff = abs(hmc_diff)
  )

hmc_sig_genes$polycomb_group <- factor(hmc_sig_genes$polycomb_group,
                                        levels = c("Non-Polycomb", "Polycomb"))
hmc_sig_genes$hmc_direction <- factor(hmc_sig_genes$hmc_direction,
                                       levels = c("hmC gain", "hmC loss"))

wilcox_hmc_gain <- wilcox.test(
  abs_hmc_diff ~ polycomb_group,
  data = hmc_sig_genes %>% dplyr::filter(hmc_direction == "hmC gain")
)
wilcox_hmc_loss <- wilcox.test(
  abs_hmc_diff ~ polycomb_group,
  data = hmc_sig_genes %>% dplyr::filter(hmc_direction == "hmC loss")
)
subtitle_parts <- c(sprintf("Gain Wilcoxon %s", fmt_p(wilcox_hmc_gain$p.value)),
                    sprintf("Loss Wilcoxon %s", fmt_p(wilcox_hmc_loss$p.value)))

p_30e <- ggplot(hmc_sig_genes, aes(x = polycomb_group, y = abs_hmc_diff, fill = polycomb_group)) +
  geom_violin(alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.3) +
  facet_wrap(~hmc_direction) +
  scale_fill_manual(values = c("Non-Polycomb" = "#4575b4", "Polycomb" = "#756bb1")) +
  labs(
    title = "hmC Change Magnitude: Polycomb vs Non-Polycomb Targets",
    subtitle = paste(subtitle_parts, collapse = " | "),
    x = NULL, y = "|hmC mod_difference|",
    fill = NULL
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_30e, file.path(SECTION_DIR, "30e_hmc_magnitude_violin"),
                        width = 10, height = 7)

# --- 30f: Composite panel ---
cat("  30f: Composite panel...\n")

p_30f <- (p_30a | p_30b) / p_30d +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(
    title = "Polycomb Target Genes and BAP1-KO Methylation Changes",
    subtitle = sprintf("Dominant pattern %s | Polycomb = Repressed_Promoter + Polycomb + Bivalent_Promoter (two-window gene-body state)",
                       COORD_ARROW_LABEL),
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11, face = "italic")
    )
  )

save_multiformat_ggplot(p_30f, file.path(SECTION_DIR, "30f_composite_polycomb_summary"),
                        width = 18, height = 18)

# =============================================================================
# STEP 7: EXPORT GENE CLASSIFICATION TABLE
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("STEP 7: Exporting gene classification table\n")
cat("================================================================================\n\n")

gene_classification <- all_genes %>%
  dplyr::select(gene, chr, start, end, chromatin_state,
                is_polycomb_broad, is_polycomb_strict, h3k27me3_overlap,
                mc_diff, mc_sig, mc_hyper, mc_hypo,
                hmc_diff, hmc_sig, hmc_hyper, hmc_hypo,
                dmr_status)

write.table(gene_classification,
            file.path(TABLES_DIR, "polycomb_gene_classification.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved: polycomb_gene_classification.tsv (%d genes)\n", nrow(gene_classification)))

# =============================================================================
# STEP 8: CONSOLE SUMMARY
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("SECTION 30 SUMMARY: POLYCOMB TARGET GENE ENRICHMENT\n")
cat("================================================================================\n\n")

cat(sprintf("Universe: %d genes with chromatin state and DMR data\n\n", nrow(all_genes)))

cat("--- Polycomb Gene Set Sizes ---\n")
cat(sprintf("  Chromatin State (Rep+Pol+Biv): %d genes (%.1f%%)\n",
            sum(all_genes$is_polycomb_broad),
            100 * mean(all_genes$is_polycomb_broad)))
cat(sprintf("  Strict (Rep+Pol):              %d genes (%.1f%%)\n",
            sum(all_genes$is_polycomb_strict),
            100 * mean(all_genes$is_polycomb_strict)))
cat(sprintf("  H3K27me3 gene body overlap:    %d genes (%.1f%%)\n",
            sum(all_genes$h3k27me3_overlap),
            100 * mean(all_genes$h3k27me3_overlap)))

for (set_name in DMR_SET_ORDER) {
  cat(sprintf("\n--- Fisher's Tests (Polycomb definition × %s) ---\n", set_name))
  set_tests <- fisher_all %>%
    dplyr::filter(dmr_set == set_name & !is.na(polycomb_def))
  for (i in seq_len(nrow(set_tests))) {
    row <- set_tests[i, ]
    cat(sprintf("  %s: OR = %.3f (%.3f-%.3f), %s, q = %.2e\n",
                row$test, row$odds_ratio, row$ci_lower, row$ci_upper,
                fmt_p(row$p_value), row$q_value))
  }
}

for (set_name in DMR_SET_ORDER) {
  cat(sprintf("\n--- Per-Chromatin-State Rates (%s) ---\n", set_name))
  cat(sprintf("  %-22s %8s %8s %8s %6s\n", "State", "N genes", "N in set", "% in set", "OR"))
  set_rows <- per_state_enrichment %>%
    dplyr::filter(dmr_set == set_name) %>%
    dplyr::arrange(chromatin_state)
  for (i in seq_len(nrow(set_rows))) {
    row <- set_rows[i, ]
    cat(sprintf("  %-22s %8d %8d %7.1f%% %6.2f %s\n",
                as.character(row$chromatin_state), row$n_total, row$n_dmr,
                row$pct_dmr, row$or_state, row$sig_label))
  }
  cat(sprintf("  %-22s %8d %8d %7.1f%%\n",
              "ALL GENES", nrow(all_genes), sum(dmr_sets[[set_name]]),
              100 * mean(dmr_sets[[set_name]])))
}

cat(sprintf("\n  Plots saved to: %s\n", SECTION_DIR))
cat(sprintf("  Tables saved to: %s\n", TABLES_DIR))
cat("\nSection 30 complete.\n")
