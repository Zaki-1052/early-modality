# viz_sections/section_47_ctcf_anchor_methylation_overlay.R
# Section 47: CTCF Anchor Methylation Overlay
# Regional mC/hmC DMRs (CpG islands, shores, shelves, promoters) at the anchors
# of early differential loops whose anchor overlaps a CTCF peak
# (LOOP_FILES$early, anchor{1,2}_CTCF_overlap). Region groups: at lost-loop
# anchors (down_in_mutant), at gained-loop anchors (up_in_mutant), background.
# "Dynamic" regions = CpG shores + shelves.
#
# The tested direction per mark is the dominant one (COORD_MC_SIGN /
# COORD_HMC_SIGN): MC_DOM_DIR for mC, HMC_DOM_DIR for hmC.
# Every test runs at whatever n it has; n is printed and stored with each
# result. Loop-distance bins with no regions on one side get an NA row.
#
# Distinct from Section 27 (gene-level methylation at all anchors): this
# section uses regional DMR coordinates at CTCF-anchored loops.
#
# Sub-analyses:
#   47a: Dominant-direction DMRs at CTCF loop anchors (CpG islands + dynamic regions)
#   47b: Multi-region comparison (CpG islands, shores, shelves, promoters)
#   47c: Coordinated sign pattern at CTCF anchor dynamic CpG regions
#   47d: Loop-distance-stratified analysis, with a Cochran-Mantel-Haenszel test
#   47e: Methylation change vs loop logFC correlation (CTCF at both anchors)
#
# Run from the repo root:
#   Rscript viz_sections/section_47_ctcf_anchor_methylation_overlay.R

source("viz_sections/_shared_config.R")

cat("\n")
cat("================================================================================\n")
cat("SECTION 47: CTCF ANCHOR METHYLATION OVERLAY\n")
cat("================================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

SECTION_DIR <- file.path(OUTPUT_DIR, "47_ctcf_anchor_methylation_overlay")
dir.create(SECTION_DIR, recursive = TRUE, showWarnings = FALSE)

DISTANCE_BINS <- c(0, 200e3, 500e3, 1e6, Inf)
DISTANCE_LABELS <- c("<200kb", "200-500kb", "500kb-1Mb", ">1Mb")

ANCHOR_COLORS <- c(
  "Lost CTCF anchor" = "#d73027",
  "Gained CTCF anchor" = "#4575b4",
  "Background" = "grey70"
)

STANDARD_CHROMS <- paste0("chr", c(1:19, "X"))

# Dominant direction per mark (load_dmr_bed direction labels)
MC_DOM_DIR  <- if (COORD_MC_SIGN > 0) "Hypermethylated" else "Hypomethylated"
HMC_DOM_DIR <- if (COORD_HMC_SIGN > 0) "Hypermethylated" else "Hypomethylated"
MC_DOM_LABEL  <- sprintf("mC %s", if (COORD_MC_SIGN > 0) "increase" else "decrease")
HMC_DOM_LABEL <- sprintf("hmC %s", if (COORD_HMC_SIGN > 0) "increase" else "decrease")
cat(sprintf("Tested directions: %s, %s\n", MC_DOM_LABEL, HMC_DOM_LABEL))

# =============================================================================
# LOCAL HELPERS
# =============================================================================

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  if (p < 0.001) return(sprintf("p = %.2e", p))
  if (p < 0.01) return(sprintf("p = %.3f", p))
  sprintf("p = %.2f", p)
}

extract_ctcf_anchors_local <- function(loops_df, ctcf_col_prefix = "CTCF_overlap") {
  a1_col <- paste0("anchor1_", ctcf_col_prefix)
  a2_col <- paste0("anchor2_", ctcf_col_prefix)

  a1 <- loops_df %>%
    filter(.data[[a1_col]] == TRUE) %>%
    transmute(chr = chr1, start = start1, end = end1,
              direction = direction, loop_distance = loop_distance,
              loop_id = loop_id)

  a2 <- loops_df %>%
    filter(.data[[a2_col]] == TRUE) %>%
    transmute(chr = chr2, start = start2, end = end2,
              direction = direction, loop_distance = loop_distance,
              loop_id = loop_id)

  anchors <- bind_rows(a1, a2)

  anchors <- anchors %>%
    group_by(chr, start, end, direction) %>%
    summarise(
      loop_distance = max(loop_distance),
      n_loops = n(),
      .groups = "drop"
    )

  anchors
}

region_dmr_to_granges <- function(dmr_df) {
  gr <- GRanges(
    seqnames = dmr_df$chr,
    ranges = IRanges(start = dmr_df$start, end = dmr_df$end)
  )
  mcols(gr)$mod_difference <- dmr_df$mod_difference
  mcols(gr)$dmr_qvalue <- dmr_df$dmr_qvalue
  mcols(gr)$significant <- dmr_df$significant
  mcols(gr)$direction <- dmr_df$direction
  mcols(gr)$dmr_idx <- seq_len(nrow(dmr_df))
  gr
}

run_fisher_2x2 <- function(n_test_pos, n_test_total, n_ref_pos, n_ref_total,
                            test_label, ref_label) {
  mat <- matrix(c(n_test_pos, n_ref_pos,
                  n_test_total - n_test_pos, n_ref_total - n_ref_pos),
                nrow = 2,
                dimnames = list(c("positive", "negative"),
                               c(test_label, ref_label)))
  ft <- fisher.test(mat)
  tibble(
    test_label = test_label,
    ref_label = ref_label,
    test_n = n_test_total,
    test_pos = n_test_pos,
    test_pct = 100 * n_test_pos / n_test_total,
    ref_n = n_ref_total,
    ref_pos = n_ref_pos,
    ref_pct = 100 * n_ref_pos / n_ref_total,
    odds_ratio = as.numeric(ft$estimate),
    ci_lower = ft$conf.int[1],
    ci_upper = ft$conf.int[2],
    p_value = ft$p.value
  )
}

assign_anchor_groups <- function(dmr_df, lost_gr, gained_gr) {
  dmr_gr <- region_dmr_to_granges(dmr_df)
  at_lost <- unique(queryHits(findOverlaps(dmr_gr, lost_gr, ignore.strand = TRUE)))
  at_gained <- unique(queryHits(findOverlaps(dmr_gr, gained_gr, ignore.strand = TRUE)))
  at_both <- intersect(at_lost, at_gained)

  dmr_df$anchor_group <- "Background"
  dmr_df$anchor_group[at_lost] <- "Lost CTCF anchor"
  dmr_df$anchor_group[at_gained] <- "Gained CTCF anchor"
  dmr_df$anchor_group[at_both] <- "Both"
  dmr_df
}

# =============================================================================
# INPUT VALIDATION
# =============================================================================

cat("--- Validating inputs ---\n")
stopifnot("Loop file not found" = file.exists(LOOP_FILES$early))
stopifnot("CpG island mC DMRs not found" = file.exists(DATA_PATHS$cpg_islands_mc))
stopifnot("CpG island hmC DMRs not found" = file.exists(DATA_PATHS$cpg_islands_hmc))
stopifnot("CpG shores mC DMRs not found" = file.exists(DATA_PATHS$cpg_shores_mc))
stopifnot("CpG shores hmC DMRs not found" = file.exists(DATA_PATHS$cpg_shores_hmc))
stopifnot("CpG shelves mC DMRs not found" = file.exists(DATA_PATHS$cpg_shelves_mc))
stopifnot("CpG shelves hmC DMRs not found" = file.exists(DATA_PATHS$cpg_shelves_hmc))
stopifnot("Promoter mC DMRs not found" = file.exists(DATA_PATHS$promoters_mc))
stopifnot("Promoter hmC DMRs not found" = file.exists(DATA_PATHS$promoters_hmc))
cat("  All inputs validated.\n")

# =============================================================================
# DATA LOADING
# =============================================================================

cat("\n--- Loading data ---\n")

loops <- read.table(LOOP_FILES$early, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
stopifnot("Loops file has a direction other than down_in_mutant / up_in_mutant" =
            all(loops$direction %in% c("down_in_mutant", "up_in_mutant")))
cat(sprintf("  Loops: %d total (%d lost, %d gained) from %s\n",
            nrow(loops),
            sum(loops$direction == "down_in_mutant"),
            sum(loops$direction == "up_in_mutant"),
            LOOP_FILES$early))

# One row per coordinate set (dedup_by_coordinates in _shared_config.R)
cpgi_mc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_islands_mc), "CpG islands mC")
cpgi_hmc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_islands_hmc), "CpG islands hmC")
shores_mc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_shores_mc), "CpG shores mC")
shores_hmc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_shores_hmc), "CpG shores hmC")
shelves_mc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_shelves_mc), "CpG shelves mC")
shelves_hmc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_shelves_hmc), "CpG shelves hmC")
promoters_mc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$promoters_mc), "Promoters mC")
promoters_hmc <- dedup_by_coordinates(load_dmr_bed(DATA_PATHS$promoters_hmc), "Promoters hmC")

cat(sprintf("  CpG islands: %d mC DMRs, %d hmC DMRs\n", nrow(cpgi_mc), nrow(cpgi_hmc)))
cat(sprintf("  CpG shores:  %d mC DMRs, %d hmC DMRs\n", nrow(shores_mc), nrow(shores_hmc)))
cat(sprintf("  CpG shelves: %d mC DMRs, %d hmC DMRs\n", nrow(shelves_mc), nrow(shelves_hmc)))
cat(sprintf("  Promoters:   %d mC DMRs, %d hmC DMRs\n", nrow(promoters_mc), nrow(promoters_hmc)))

# Extract CTCF ChIP+ anchors
cat("\n--- Extracting CTCF anchors ---\n")

anchors_lost <- extract_ctcf_anchors_local(
  loops %>% filter(direction == "down_in_mutant"), "CTCF_overlap")
anchors_gained <- extract_ctcf_anchors_local(
  loops %>% filter(direction == "up_in_mutant"), "CTCF_overlap")

cat(sprintf("  Unique CTCF anchors (ChIP): %d lost, %d gained\n",
            nrow(anchors_lost), nrow(anchors_gained)))

lost_gr <- GRanges(seqnames = anchors_lost$chr,
                   ranges = IRanges(start = anchors_lost$start, end = anchors_lost$end))
mcols(lost_gr)$loop_distance <- anchors_lost$loop_distance
mcols(lost_gr)$n_loops <- anchors_lost$n_loops

gained_gr <- GRanges(seqnames = anchors_gained$chr,
                     ranges = IRanges(start = anchors_gained$start, end = anchors_gained$end))
mcols(gained_gr)$loop_distance <- anchors_gained$loop_distance
mcols(gained_gr)$n_loops <- anchors_gained$n_loops

# Motif-based anchors (for sensitivity in 47a)
anchors_motif_lost <- extract_ctcf_anchors_local(
  loops %>% filter(direction == "down_in_mutant"), "CTCF_motif_overlap")
anchors_motif_gained <- extract_ctcf_anchors_local(
  loops %>% filter(direction == "up_in_mutant"), "CTCF_motif_overlap")
cat(sprintf("  Unique CTCF anchors (motif): %d lost, %d gained\n",
            nrow(anchors_motif_lost), nrow(anchors_motif_gained)))

# Assign anchor groups to all region types
cat("\n--- Assigning anchor groups ---\n")

cpgi_mc <- assign_anchor_groups(cpgi_mc, lost_gr, gained_gr)
cpgi_hmc <- assign_anchor_groups(cpgi_hmc, lost_gr, gained_gr)
shores_mc <- assign_anchor_groups(shores_mc, lost_gr, gained_gr)
shores_hmc <- assign_anchor_groups(shores_hmc, lost_gr, gained_gr)
shelves_mc <- assign_anchor_groups(shelves_mc, lost_gr, gained_gr)
shelves_hmc <- assign_anchor_groups(shelves_hmc, lost_gr, gained_gr)
promoters_mc <- assign_anchor_groups(promoters_mc, lost_gr, gained_gr)
promoters_hmc <- assign_anchor_groups(promoters_hmc, lost_gr, gained_gr)

# Build combined dynamic CpG regions (shores + shelves)
dynamic_mc <- bind_rows(
  shores_mc %>% mutate(region_type = "Shore"),
  shelves_mc %>% mutate(region_type = "Shelf")
)
dynamic_hmc <- bind_rows(
  shores_hmc %>% mutate(region_type = "Shore"),
  shelves_hmc %>% mutate(region_type = "Shelf")
)
dynamic_mc_gr <- region_dmr_to_granges(dynamic_mc)
dynamic_hmc_gr <- region_dmr_to_granges(dynamic_hmc)

cat(sprintf("  Dynamic CpG regions (shores+shelves): %d mC, %d hmC\n",
            nrow(dynamic_mc), nrow(dynamic_hmc)))
cat(sprintf("    At lost anchors:  %d mC, %d hmC\n",
            sum(dynamic_mc$anchor_group == "Lost CTCF anchor"),
            sum(dynamic_hmc$anchor_group == "Lost CTCF anchor")))
cat(sprintf("    At gained anchors: %d mC, %d hmC\n",
            sum(dynamic_mc$anchor_group == "Gained CTCF anchor"),
            sum(dynamic_hmc$anchor_group == "Gained CTCF anchor")))


# =============================================================================
# 47a: METHYLATION AT CTCF LOOP ANCHORS
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("47a: METHYLATION AT CTCF LOOP ANCHORS\n")
cat("================================================================================\n\n")

# --- CpG islands ---
cat("  CpG Islands:\n")
lost_cpgi <- cpgi_mc %>% filter(anchor_group == "Lost CTCF anchor")
gained_cpgi <- cpgi_mc %>% filter(anchor_group == "Gained CTCF anchor")

fisher_cpgi <- run_fisher_2x2(
  sum(lost_cpgi$significant & lost_cpgi$direction == MC_DOM_DIR), nrow(lost_cpgi),
  sum(gained_cpgi$significant & gained_cpgi$direction == MC_DOM_DIR), nrow(gained_cpgi),
  "Lost", "Gained")
cat(sprintf("    n=%d lost, n=%d gained; %s OR=%.2f, %s\n",
            nrow(lost_cpgi), nrow(gained_cpgi), MC_DOM_LABEL,
            fisher_cpgi$odds_ratio, fmt_p(fisher_cpgi$p_value)))

# --- Dynamic CpG regions (shores + shelves: the core test) ---
cat("\n  Dynamic CpG Regions (shores + shelves):\n")

lost_dyn_mc <- dynamic_mc %>% filter(anchor_group == "Lost CTCF anchor")
gained_dyn_mc <- dynamic_mc %>% filter(anchor_group == "Gained CTCF anchor")
bg_dyn_mc <- dynamic_mc %>% filter(anchor_group == "Background")

cat(sprintf("    Regions at lost anchors: %d\n", nrow(lost_dyn_mc)))
cat(sprintf("    Regions at gained anchors: %d\n", nrow(gained_dyn_mc)))
cat(sprintf("    Background: %d\n", nrow(bg_dyn_mc)))

fisher_47a <- list()

# mC dominant direction: lost vs gained
fisher_47a[[1]] <- run_fisher_2x2(
  sum(lost_dyn_mc$significant & lost_dyn_mc$direction == MC_DOM_DIR), nrow(lost_dyn_mc),
  sum(gained_dyn_mc$significant & gained_dyn_mc$direction == MC_DOM_DIR), nrow(gained_dyn_mc),
  "Lost_vs_Gained", "mC_dominant")
fisher_47a[[1]]$modality <- "mC"
fisher_47a[[1]]$comparison <- "lost_vs_gained"
fisher_47a[[1]]$region <- "dynamic"

cat(sprintf("    %s (lost vs gained): OR=%.2f [%.2f-%.2f], %s\n", MC_DOM_LABEL,
            fisher_47a[[1]]$odds_ratio, fisher_47a[[1]]$ci_lower,
            fisher_47a[[1]]$ci_upper, fmt_p(fisher_47a[[1]]$p_value)))

# mC dominant direction: lost vs background
fisher_47a[[2]] <- run_fisher_2x2(
  sum(lost_dyn_mc$significant & lost_dyn_mc$direction == MC_DOM_DIR), nrow(lost_dyn_mc),
  sum(bg_dyn_mc$significant & bg_dyn_mc$direction == MC_DOM_DIR), nrow(bg_dyn_mc),
  "Lost_vs_BG", "mC_dominant")
fisher_47a[[2]]$modality <- "mC"
fisher_47a[[2]]$comparison <- "lost_vs_background"
fisher_47a[[2]]$region <- "dynamic"

cat(sprintf("    %s (lost vs BG): OR=%.2f [%.2f-%.2f], %s\n", MC_DOM_LABEL,
            fisher_47a[[2]]$odds_ratio, fisher_47a[[2]]$ci_lower,
            fisher_47a[[2]]$ci_upper, fmt_p(fisher_47a[[2]]$p_value)))

# hmC dominant direction: lost vs gained
lost_dyn_hmc <- dynamic_hmc %>% filter(anchor_group == "Lost CTCF anchor")
gained_dyn_hmc <- dynamic_hmc %>% filter(anchor_group == "Gained CTCF anchor")

fisher_47a[[3]] <- run_fisher_2x2(
  sum(lost_dyn_hmc$significant & lost_dyn_hmc$direction == HMC_DOM_DIR), nrow(lost_dyn_hmc),
  sum(gained_dyn_hmc$significant & gained_dyn_hmc$direction == HMC_DOM_DIR), nrow(gained_dyn_hmc),
  "Lost_vs_Gained", "hmC_dominant")
fisher_47a[[3]]$modality <- "hmC"
fisher_47a[[3]]$comparison <- "lost_vs_gained"
fisher_47a[[3]]$region <- "dynamic"

cat(sprintf("    %s (lost vs gained): OR=%.2f [%.2f-%.2f], %s\n", HMC_DOM_LABEL,
            fisher_47a[[3]]$odds_ratio, fisher_47a[[3]]$ci_lower,
            fisher_47a[[3]]$ci_upper, fmt_p(fisher_47a[[3]]$p_value)))

# Motif-based sensitivity
motif_lost_gr <- GRanges(seqnames = anchors_motif_lost$chr,
                         ranges = IRanges(start = anchors_motif_lost$start,
                                          end = anchors_motif_lost$end))
motif_gained_gr <- GRanges(seqnames = anchors_motif_gained$chr,
                           ranges = IRanges(start = anchors_motif_gained$start,
                                            end = anchors_motif_gained$end))

motif_group <- rep("Background", nrow(dynamic_mc))
motif_group[unique(queryHits(findOverlaps(dynamic_mc_gr, motif_lost_gr)))] <- "Lost"
motif_group[unique(queryHits(findOverlaps(dynamic_mc_gr, motif_gained_gr)))] <- "Gained"

fisher_47a[[4]] <- run_fisher_2x2(
  sum(dynamic_mc$significant[motif_group == "Lost"] &
      dynamic_mc$direction[motif_group == "Lost"] == MC_DOM_DIR),
  sum(motif_group == "Lost"),
  sum(dynamic_mc$significant[motif_group == "Gained"] &
      dynamic_mc$direction[motif_group == "Gained"] == MC_DOM_DIR),
  sum(motif_group == "Gained"),
  "Motif_Lost_vs_Gained", "mC_dominant")
fisher_47a[[4]]$modality <- "mC_motif"
fisher_47a[[4]]$comparison <- "lost_vs_gained_motif"
fisher_47a[[4]]$region <- "dynamic"

cat(sprintf("    CTCF motif anchors (%s): OR=%.2f [%.2f-%.2f], %s\n", MC_DOM_LABEL,
            fisher_47a[[4]]$odds_ratio, fisher_47a[[4]]$ci_lower,
            fisher_47a[[4]]$ci_upper, fmt_p(fisher_47a[[4]]$p_value)))

fisher_47a_df <- bind_rows(fisher_47a)
fisher_47a_df$fdr <- p.adjust(fisher_47a_df$p_value, method = "BH")

write.table(fisher_47a_df, file.path(TABLES_DIR, "47a_fisher_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- Wilcoxon tests ---
cat("\n  Wilcoxon rank-sum tests (mod_difference, dynamic CpG regions):\n")

wt_mc <- wilcox.test(lost_dyn_mc$mod_difference, gained_dyn_mc$mod_difference)
cat(sprintf("    mC: %s (lost median=%.4f, gained median=%.4f)\n",
            fmt_p(wt_mc$p.value),
            median(lost_dyn_mc$mod_difference), median(gained_dyn_mc$mod_difference)))

wt_hmc <- wilcox.test(lost_dyn_hmc$mod_difference, gained_dyn_hmc$mod_difference)
cat(sprintf("    hmC: %s (lost median=%.4f, gained median=%.4f)\n",
            fmt_p(wt_hmc$p.value),
            median(lost_dyn_hmc$mod_difference), median(gained_dyn_hmc$mod_difference)))

# --- Per-region overlay table (join within region type to avoid many-to-many) ---
join_mc_hmc_overlay <- function(mc_df, hmc_df) {
  left_join(
    mc_df %>%
      dplyr::select(chr, start, end, mod_difference, dmr_qvalue, significant,
                    direction, anchor_group) %>%
      dplyr::rename(mc_mod_difference = mod_difference, mc_qvalue = dmr_qvalue,
                    mc_significant = significant, mc_direction = direction),
    hmc_df %>%
      dplyr::select(chr, start, end, mod_difference, dmr_qvalue, significant, direction) %>%
      dplyr::rename(hmc_mod_difference = mod_difference, hmc_qvalue = dmr_qvalue,
                    hmc_significant = significant, hmc_direction = direction),
    by = c("chr", "start", "end")
  )
}
overlay_47a <- bind_rows(
  join_mc_hmc_overlay(shores_mc, shores_hmc) %>% mutate(region_type = "Shore"),
  join_mc_hmc_overlay(shelves_mc, shelves_hmc) %>% mutate(region_type = "Shelf")
)

write.table(overlay_47a, file.path(TABLES_DIR, "47a_dynamic_ctcf_anchor_methylation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- Plots ---
cat("\n  Generating plots...\n")

# Plot 47a.1: Grouped bar chart of % significant mC change in the dominant direction (dynamic regions)
bar_data <- dynamic_mc %>%
  filter(anchor_group != "Both") %>%
  mutate(anchor_group = factor(anchor_group,
                               levels = c("Lost CTCF anchor", "Gained CTCF anchor", "Background"))) %>%
  group_by(anchor_group) %>%
  summarise(
    n = n(),
    n_dom = sum(significant & direction == MC_DOM_DIR),
    pct_dom = 100 * n_dom / n,
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("%d/%d", n_dom, n))

p47a_bar <- ggplot(bar_data, aes(x = anchor_group, y = pct_dom, fill = anchor_group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = label), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = ANCHOR_COLORS, guide = "none") +
  labs(x = NULL,
       y = sprintf("%% significant %s (q<0.05)", MC_DOM_LABEL),
       title = sprintf("Significant %s at Dynamic CpG Regions (Shores+Shelves)", MC_DOM_LABEL),
       subtitle = sprintf("Fisher's OR (lost vs gained) = %.2f, %s",
                          fisher_47a[[1]]$odds_ratio,
                          fmt_p(fisher_47a[[1]]$p_value))) +
  theme_biomodal() +
  coord_cartesian(ylim = c(0, max(bar_data$pct_dom) * 1.2))

save_multiformat_ggplot(p47a_bar,
                        file.path(SECTION_DIR, "47a_dynamic_mc_direction_barchart"),
                        width = 8, height = 6)

# Plot 47a.2: mC mod_difference violin (dynamic regions)
violin_mc_data <- dynamic_mc %>%
  filter(anchor_group != "Both") %>%
  mutate(anchor_group = factor(anchor_group,
                               levels = c("Lost CTCF anchor", "Gained CTCF anchor", "Background")))

mc_medians <- violin_mc_data %>%
  group_by(anchor_group) %>%
  summarise(med = median(mod_difference), n = n(), .groups = "drop") %>%
  mutate(label = sprintf("n=%s\nmed=%.4f", format(n, big.mark = ","), med))

mc_ylim <- quantile(violin_mc_data$mod_difference, c(0.005, 0.995))

p47a_mc <- ggplot(violin_mc_data, aes(x = anchor_group, y = mod_difference, fill = anchor_group)) +
  geom_violin(alpha = 0.3, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_text(data = mc_medians, aes(x = anchor_group, y = mc_ylim[1] * 0.85, label = label),
            inherit.aes = FALSE, size = 3.2, lineheight = 0.9) +
  scale_fill_manual(values = ANCHOR_COLORS, guide = "none") +
  labs(x = NULL,
       y = "mC Modification Difference (mutant - control)",
       title = "5mC at Dynamic CpG Regions (Shores+Shelves)",
       subtitle = sprintf("Wilcoxon lost vs gained: %s", fmt_p(wt_mc$p.value))) +
  theme_biomodal() +
  coord_cartesian(ylim = mc_ylim)

save_multiformat_ggplot(p47a_mc,
                        file.path(SECTION_DIR, "47a_dynamic_mc_violin"),
                        width = 8, height = 6)

# Plot 47a.3: hmC mod_difference violin (dynamic regions)
violin_hmc_data <- dynamic_hmc %>%
  filter(anchor_group != "Both") %>%
  mutate(anchor_group = factor(anchor_group,
                               levels = c("Lost CTCF anchor", "Gained CTCF anchor", "Background")))

hmc_medians <- violin_hmc_data %>%
  group_by(anchor_group) %>%
  summarise(med = median(mod_difference), n = n(), .groups = "drop") %>%
  mutate(label = sprintf("n=%s\nmed=%.4f", format(n, big.mark = ","), med))

hmc_ylim <- quantile(violin_hmc_data$mod_difference, c(0.005, 0.995))

p47a_hmc <- ggplot(violin_hmc_data, aes(x = anchor_group, y = mod_difference, fill = anchor_group)) +
  geom_violin(alpha = 0.3, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_text(data = hmc_medians, aes(x = anchor_group, y = hmc_ylim[1] * 0.85, label = label),
            inherit.aes = FALSE, size = 3.2, lineheight = 0.9) +
  scale_fill_manual(values = ANCHOR_COLORS, guide = "none") +
  labs(x = NULL,
       y = "hmC Modification Difference (mutant - control)",
       title = "5hmC at Dynamic CpG Regions (Shores+Shelves)",
       subtitle = sprintf("Wilcoxon lost vs gained: %s", fmt_p(wt_hmc$p.value))) +
  theme_biomodal() +
  coord_cartesian(ylim = hmc_ylim)

save_multiformat_ggplot(p47a_hmc,
                        file.path(SECTION_DIR, "47a_dynamic_hmc_violin"),
                        width = 8, height = 6)


# =============================================================================
# 47b: MULTI-REGION COMPARISON
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("47b: MULTI-REGION COMPARISON\n")
cat("================================================================================\n\n")

region_list <- list(
  "CpG islands" = list(mc = cpgi_mc, hmc = cpgi_hmc),
  "CpG shores"  = list(mc = shores_mc, hmc = shores_hmc),
  "CpG shelves" = list(mc = shelves_mc, hmc = shelves_hmc),
  "Promoters"   = list(mc = promoters_mc, hmc = promoters_hmc)
)

fisher_47b <- list()
wilcox_47b <- list()
idx <- 1

for (region_name in names(region_list)) {
  for (modality in c("mc", "hmc")) {
    dmr_df <- region_list[[region_name]][[modality]]

    lost_subset <- dmr_df %>% filter(anchor_group == "Lost CTCF anchor")
    gained_subset <- dmr_df %>% filter(anchor_group == "Gained CTCF anchor")

    if (modality == "mc") {
      pos_direction <- MC_DOM_DIR
      test_label <- "mC_dominant"
    } else {
      pos_direction <- HMC_DOM_DIR
      test_label <- "hmC_dominant"
    }

    n_lost_pos <- sum(lost_subset$significant & lost_subset$direction == pos_direction)
    n_gained_pos <- sum(gained_subset$significant & gained_subset$direction == pos_direction)

    # Every region/modality is tested at its own n (n stored in the tables).
    # A group with no regions cannot be tested: it gets an NA row and a reason.
    if (nrow(lost_subset) == 0 || nrow(gained_subset) == 0) {
      reason <- sprintf("no regions (lost n=%d, gained n=%d)", nrow(lost_subset), nrow(gained_subset))
      cat(sprintf("  %s %s: not tested, %s\n", region_name, modality, reason))
      fisher_47b[[idx]] <- tibble(test_label = "Lost", ref_label = "Gained",
                                  test_n = nrow(lost_subset), ref_n = nrow(gained_subset),
                                  region = region_name, modality = modality,
                                  test_type = test_label, not_tested_reason = reason)
      wilcox_47b[[idx]] <- tibble(region = region_name, modality = modality,
                                  lost_n = nrow(lost_subset), gained_n = nrow(gained_subset),
                                  not_tested_reason = reason)
      idx <- idx + 1
      next
    }

    ft <- run_fisher_2x2(n_lost_pos, nrow(lost_subset),
                          n_gained_pos, nrow(gained_subset),
                          "Lost", "Gained")
    ft$region <- region_name
    ft$modality <- modality
    ft$test_type <- test_label
    ft$not_tested_reason <- NA_character_
    fisher_47b[[idx]] <- ft

    wt <- wilcox.test(lost_subset$mod_difference, gained_subset$mod_difference)
    wilcox_47b[[idx]] <- tibble(
      region = region_name, modality = modality,
      lost_n = nrow(lost_subset), gained_n = nrow(gained_subset),
      lost_median = median(lost_subset$mod_difference),
      gained_median = median(gained_subset$mod_difference),
      W = as.numeric(wt$statistic), p_value = wt$p.value,
      not_tested_reason = NA_character_
    )

    cat(sprintf("  %s %s: lost %d/%d (%.1f%%) vs gained %d/%d (%.1f%%), OR=%.2f, %s\n",
                region_name, modality,
                n_lost_pos, nrow(lost_subset),
                100 * n_lost_pos / nrow(lost_subset),
                n_gained_pos, nrow(gained_subset),
                100 * n_gained_pos / nrow(gained_subset),
                ft$odds_ratio, fmt_p(ft$p_value)))
    idx <- idx + 1
  }
}

fisher_47b_df <- bind_rows(fisher_47b)
fisher_47b_df$fdr <- p.adjust(fisher_47b_df$p_value, method = "BH")
write.table(fisher_47b_df, file.path(TABLES_DIR, "47b_multiregion_fisher.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

wilcox_47b_df <- bind_rows(wilcox_47b)
wilcox_47b_df$fdr <- p.adjust(wilcox_47b_df$p_value, method = "BH")
write.table(wilcox_47b_df, file.path(TABLES_DIR, "47b_multiregion_wilcoxon.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Plot 47b.1: Forest plot of ORs
cat("\n  Generating plots...\n")

forest_data <- fisher_47b_df %>%
  filter(is.na(not_tested_reason)) %>%
  mutate(
    log2_or = log2(odds_ratio),
    log2_ci_lower = log2(ci_lower),
    log2_ci_upper = log2(ci_upper),
    sig_label = ifelse(fdr < 0.05, "*", ""),
    modality_label = ifelse(modality == "mc", MC_DOM_LABEL, HMC_DOM_LABEL),
    label = paste(region, modality_label, sep = " - ")
  ) %>%
  mutate(label = factor(label, levels = rev(label)))

p47b_forest <- ggplot(forest_data, aes(x = log2_or, y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = log2_ci_lower, xmax = log2_ci_upper),
                 height = 0.25, color = "grey30") +
  geom_point(aes(color = fdr < 0.05, size = -log10(fdr)), shape = 16) +
  scale_color_manual(values = c("TRUE" = "#d73027", "FALSE" = "grey60"),
                     name = "FDR < 0.05") +
  scale_size_continuous(name = "-log10(FDR)", range = c(2, 6)) +
  labs(x = "log2(Odds Ratio) - Lost vs Gained CTCF Anchors",
       y = NULL,
       title = "Dominant-direction DMRs: Lost vs Gained CTCF Anchors",
       subtitle = "Fisher's exact test per region type (BH FDR across tests)") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p47b_forest,
                        file.path(SECTION_DIR, "47b_multiregion_OR_forest"),
                        width = 10, height = 7)

# Plot 47b.2: Heatmap of % significant in the dominant direction per mark
heatmap_data <- fisher_47b_df %>%
  dplyr::select(region, modality, test_pct, ref_pct) %>%
  pivot_longer(cols = c(test_pct, ref_pct),
               names_to = "anchor", values_to = "pct") %>%
  mutate(anchor = ifelse(anchor == "test_pct", "Lost", "Gained"),
         modality_label = ifelse(modality == "mc", paste0(MC_DOM_LABEL, " %"),
                                 paste0(HMC_DOM_LABEL, " %")))

for (region_name in names(region_list)) {
  for (modality in c("mc", "hmc")) {
    dmr_df <- region_list[[region_name]][[modality]]
    bg_df <- dmr_df %>% filter(anchor_group == "Background")
    pos_dir <- ifelse(modality == "mc", MC_DOM_DIR, HMC_DOM_DIR)
    bg_pct <- 100 * sum(bg_df$significant & bg_df$direction == pos_dir) / nrow(bg_df)
    heatmap_data <- bind_rows(heatmap_data, tibble(
      region = region_name, modality = modality,
      anchor = "Background", pct = bg_pct,
      modality_label = ifelse(modality == "mc", paste0(MC_DOM_LABEL, " %"),
                              paste0(HMC_DOM_LABEL, " %"))
    ))
  }
}

heatmap_data <- heatmap_data %>%
  mutate(anchor = factor(anchor, levels = c("Lost", "Gained", "Background")))

p47b_heatmap <- ggplot(heatmap_data, aes(x = anchor, y = region, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), size = 3.5) +
  facet_wrap(~modality_label) +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C",
                       midpoint = median(heatmap_data$pct, na.rm = TRUE),
                       name = "% Sig.") +
  labs(x = NULL, y = NULL,
       title = "Significant DMR Rates at CTCF Anchors by Region Type") +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_multiformat_ggplot(p47b_heatmap,
                        file.path(SECTION_DIR, "47b_multiregion_pct_heatmap"),
                        width = 9, height = 6)


# =============================================================================
# 47c: COORDINATED SIGN PATTERN (COORD_MC_SIGN / COORD_HMC_SIGN) AT DYNAMIC CpG REGIONS
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat(sprintf("47c: COORDINATED %s AT DYNAMIC CpG REGIONS\n", COORD_ARROW_LABEL))
cat("================================================================================\n\n")

join_mc_hmc_coord <- function(mc_df, hmc_df) {
  inner_join(
    mc_df %>%
      dplyr::select(chr, start, end, mod_difference, dmr_qvalue, significant,
                    direction, anchor_group) %>%
      dplyr::rename(mc_diff = mod_difference, mc_q = dmr_qvalue,
                    mc_sig = significant, mc_dir = direction),
    hmc_df %>%
      dplyr::select(chr, start, end, mod_difference, dmr_qvalue, significant, direction) %>%
      dplyr::rename(hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                    hmc_sig = significant, hmc_dir = direction),
    by = c("chr", "start", "end")
  )
}
dyn_coord <- bind_rows(
  join_mc_hmc_coord(shores_mc, shores_hmc) %>% mutate(region_type = "Shore"),
  join_mc_hmc_coord(shelves_mc, shelves_hmc) %>% mutate(region_type = "Shelf")
)

dyn_coord <- dyn_coord %>%
  mutate(
    coordinated = sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN,
    coordinated_sig = coordinated & mc_sig
  )

cat(sprintf("  Joined dynamic CpG regions: %d\n", nrow(dyn_coord)))
cat(sprintf("  Coordinated (%s signs, any significance): %d (%.1f%%)\n", COORD_ARROW_LABEL,
            sum(dyn_coord$coordinated),
            100 * sum(dyn_coord$coordinated) / nrow(dyn_coord)))

coord_rates <- dyn_coord %>%
  filter(anchor_group != "Both") %>%
  group_by(anchor_group) %>%
  summarise(
    n = n(),
    n_coordinated = sum(coordinated),
    pct_coordinated = 100 * n_coordinated / n,
    n_coordinated_sig = sum(coordinated_sig),
    pct_coordinated_sig = 100 * n_coordinated_sig / n,
    .groups = "drop"
  )

cat("\n  Coordinated rates by anchor group:\n")
for (i in 1:nrow(coord_rates)) {
  cat(sprintf("    %s: %d/%d (%.1f%%) coordinated, %d sig-coordinated\n",
              coord_rates$anchor_group[i],
              coord_rates$n_coordinated[i], coord_rates$n[i],
              coord_rates$pct_coordinated[i],
              coord_rates$n_coordinated_sig[i]))
}

lost_coord <- dyn_coord %>% filter(anchor_group == "Lost CTCF anchor")
gained_coord <- dyn_coord %>% filter(anchor_group == "Gained CTCF anchor")
bg_coord <- dyn_coord %>% filter(anchor_group == "Background")

fisher_47c <- list()

fisher_47c[[1]] <- run_fisher_2x2(
  sum(lost_coord$coordinated), nrow(lost_coord),
  sum(gained_coord$coordinated), nrow(gained_coord),
  "Lost", "Gained")
fisher_47c[[1]]$test <- "coordinated_lost_vs_gained"

fisher_47c[[2]] <- run_fisher_2x2(
  sum(lost_coord$coordinated), nrow(lost_coord),
  sum(bg_coord$coordinated), nrow(bg_coord),
  "Lost", "Background")
fisher_47c[[2]]$test <- "coordinated_lost_vs_background"

fisher_47c[[3]] <- run_fisher_2x2(
  sum(lost_coord$coordinated_sig), nrow(lost_coord),
  sum(gained_coord$coordinated_sig), nrow(gained_coord),
  "Lost", "Gained")
fisher_47c[[3]]$test <- "coordinated_sig_lost_vs_gained"

fisher_47c_df <- bind_rows(fisher_47c)
fisher_47c_df$fdr <- p.adjust(fisher_47c_df$p_value, method = "BH")

cat(sprintf("\n  Fisher's (coordinated, lost vs gained): OR=%.2f, %s\n",
            fisher_47c[[1]]$odds_ratio, fmt_p(fisher_47c[[1]]$p_value)))
cat(sprintf("  Fisher's (coordinated, lost vs BG): OR=%.2f, %s\n",
            fisher_47c[[2]]$odds_ratio, fmt_p(fisher_47c[[2]]$p_value)))
cat(sprintf("  Fisher's (sig-coordinated, lost vs gained): OR=%.2f, %s\n",
            fisher_47c[[3]]$odds_ratio, fmt_p(fisher_47c[[3]]$p_value)))

write.table(dyn_coord, file.path(TABLES_DIR, "47c_dynamic_coordinated_pattern.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(fisher_47c_df, file.path(TABLES_DIR, "47c_coordinated_enrichment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- Plots ---
cat("\n  Generating plots...\n")

coord_bar_data <- coord_rates %>%
  mutate(anchor_group = factor(anchor_group,
                               levels = c("Lost CTCF anchor", "Gained CTCF anchor", "Background")),
         label = sprintf("%d/%d", n_coordinated, n))

p47c_bar <- ggplot(coord_bar_data, aes(x = anchor_group, y = pct_coordinated, fill = anchor_group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = label), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = ANCHOR_COLORS, guide = "none") +
  labs(x = NULL,
       y = sprintf("%% with coordinated %s signs", COORD_ARROW_LABEL),
       title = "Coordinated Methylation at Dynamic CpG Regions (Shores+Shelves)",
       subtitle = sprintf("Fisher's OR (lost vs gained) = %.2f, %s",
                          fisher_47c[[1]]$odds_ratio,
                          fmt_p(fisher_47c[[1]]$p_value))) +
  theme_biomodal() +
  coord_cartesian(ylim = c(0, max(coord_bar_data$pct_coordinated) * 1.2))

save_multiformat_ggplot(p47c_bar,
                        file.path(SECTION_DIR, "47c_coordinated_barchart"),
                        width = 7, height = 6)

scatter_data <- dyn_coord %>%
  filter(anchor_group != "Both") %>%
  mutate(anchor_group = factor(anchor_group,
                               levels = c("Lost CTCF anchor", "Gained CTCF anchor", "Background")))

p47c_scatter <- ggplot(scatter_data, aes(x = mc_diff, y = hmc_diff, color = anchor_group)) +
  geom_point(data = scatter_data %>% filter(anchor_group == "Background"),
             alpha = 0.05, size = 0.5) +
  geom_point(data = scatter_data %>% filter(anchor_group != "Background"),
             alpha = 0.4, size = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = ANCHOR_COLORS, name = "Anchor Group") +
  labs(x = "mC Modification Difference (mutant - control)",
       y = "hmC Modification Difference (mutant - control)",
       title = "mC vs hmC at Dynamic CpG Regions by CTCF Anchor Group",
       subtitle = sprintf("Coordinated %s = the quadrant with mC change sign %+d and hmC change sign %+d",
                          COORD_ARROW_LABEL, COORD_MC_SIGN, COORD_HMC_SIGN)) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p47c_scatter,
                        file.path(SECTION_DIR, "47c_scatter_mc_vs_hmc"),
                        width = 9, height = 8)

dyn_coord_plot <- dyn_coord %>%
  filter(anchor_group != "Both") %>%
  mutate(
    combined_effect = abs(mc_diff) + abs(hmc_diff),
    anchor_group = factor(anchor_group,
                          levels = c("Lost CTCF anchor", "Gained CTCF anchor", "Background"))
  )

wt_combined <- wilcox.test(
  dyn_coord_plot$combined_effect[dyn_coord_plot$anchor_group == "Lost CTCF anchor"],
  dyn_coord_plot$combined_effect[dyn_coord_plot$anchor_group == "Gained CTCF anchor"]
)

p47c_combined <- ggplot(dyn_coord_plot, aes(x = anchor_group, y = combined_effect, fill = anchor_group)) +
  geom_violin(alpha = 0.3, color = NA) +
  geom_boxplot(width = 0.15, outlier.size = 0.5, alpha = 0.8) +
  scale_fill_manual(values = ANCHOR_COLORS, guide = "none") +
  labs(x = NULL,
       y = "|mC diff| + |hmC diff|",
       title = "Combined Methylation Effect Size at Dynamic CpG Regions",
       subtitle = sprintf("Wilcoxon lost vs gained: %s", fmt_p(wt_combined$p.value))) +
  theme_biomodal()

save_multiformat_ggplot(p47c_combined,
                        file.path(SECTION_DIR, "47c_combined_effect_violin"),
                        width = 7, height = 6)


# =============================================================================
# 47d: DISTANCE-STRATIFIED ANALYSIS (DYNAMIC CpG REGIONS)
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("47d: DISTANCE-STRATIFIED ANALYSIS (DYNAMIC CpG REGIONS)\n")
cat("================================================================================\n\n")

anchors_lost$distance_bin <- cut(anchors_lost$loop_distance,
                                 breaks = DISTANCE_BINS,
                                 labels = DISTANCE_LABELS,
                                 include.lowest = TRUE)
anchors_gained$distance_bin <- cut(anchors_gained$loop_distance,
                                   breaks = DISTANCE_BINS,
                                   labels = DISTANCE_LABELS,
                                   include.lowest = TRUE)

hits_lost_47d <- findOverlaps(dynamic_mc_gr, lost_gr)
hits_gained_47d <- findOverlaps(dynamic_mc_gr, gained_gr)

dyn_lost_dist <- tibble(
  dyn_idx = queryHits(hits_lost_47d),
  anchor_idx = subjectHits(hits_lost_47d),
  group = "lost",
  distance_bin = anchors_lost$distance_bin[subjectHits(hits_lost_47d)]
) %>%
  group_by(dyn_idx) %>%
  slice_min(order_by = anchors_lost$loop_distance[anchor_idx], n = 1, with_ties = FALSE) %>%
  ungroup()

dyn_gained_dist <- tibble(
  dyn_idx = queryHits(hits_gained_47d),
  anchor_idx = subjectHits(hits_gained_47d),
  group = "gained",
  distance_bin = anchors_gained$distance_bin[subjectHits(hits_gained_47d)]
) %>%
  group_by(dyn_idx) %>%
  slice_min(order_by = anchors_gained$loop_distance[anchor_idx], n = 1, with_ties = FALSE) %>%
  ungroup()

dyn_lost_dist$mc_dom <- dynamic_mc$significant[dyn_lost_dist$dyn_idx] &
  dynamic_mc$direction[dyn_lost_dist$dyn_idx] == MC_DOM_DIR
dyn_gained_dist$mc_dom <- dynamic_mc$significant[dyn_gained_dist$dyn_idx] &
  dynamic_mc$direction[dyn_gained_dist$dyn_idx] == MC_DOM_DIR
dyn_lost_dist$mc_diff <- dynamic_mc$mod_difference[dyn_lost_dist$dyn_idx]
dyn_gained_dist$mc_diff <- dynamic_mc$mod_difference[dyn_gained_dist$dyn_idx]

strat_results <- list()
cmh_arrays <- list()

# Every bin is tested at its own n. A bin with no regions on one side cannot be
# tested: it gets an NA row and a reason, and is left out of the CMH test.
cat(sprintf("  Per-distance-bin Fisher's tests (%s):\n", MC_DOM_LABEL))
for (bin in DISTANCE_LABELS) {
  lost_bin <- dyn_lost_dist %>% filter(distance_bin == bin)
  gained_bin <- dyn_gained_dist %>% filter(distance_bin == bin)

  if (nrow(lost_bin) == 0 || nrow(gained_bin) == 0) {
    reason <- sprintf("no regions (lost n=%d, gained n=%d)", nrow(lost_bin), nrow(gained_bin))
    cat(sprintf("    %s: not tested, %s\n", bin, reason))
    strat_results[[bin]] <- tibble(test_label = paste0("lost_", bin), ref_label = paste0("gained_", bin),
                                   test_n = nrow(lost_bin), ref_n = nrow(gained_bin),
                                   distance_bin = bin, not_tested_reason = reason)
    next
  }

  n_lost_dom <- sum(lost_bin$mc_dom)
  n_gained_dom <- sum(gained_bin$mc_dom)

  ft <- run_fisher_2x2(n_lost_dom, nrow(lost_bin),
                        n_gained_dom, nrow(gained_bin),
                        paste0("lost_", bin), paste0("gained_", bin))
  ft$distance_bin <- bin
  ft$not_tested_reason <- NA_character_
  strat_results[[bin]] <- ft

  cmh_arrays[[bin]] <- matrix(
    c(n_lost_dom, nrow(lost_bin) - n_lost_dom,
      n_gained_dom, nrow(gained_bin) - n_gained_dom),
    nrow = 2,
    dimnames = list(c("mc_dom", "not_mc_dom"), c("lost", "gained"))
  )

  cat(sprintf("    %s: lost %d/%d (%.1f%%) vs gained %d/%d (%.1f%%), OR=%.2f, %s\n",
              bin, n_lost_dom, nrow(lost_bin),
              100 * n_lost_dom / nrow(lost_bin),
              n_gained_dom, nrow(gained_bin),
              100 * n_gained_dom / nrow(gained_bin),
              ft$odds_ratio, fmt_p(ft$p_value)))
}

strat_df <- bind_rows(strat_results)
strat_df$fdr <- p.adjust(strat_df$p_value, method = "BH")

# CMH pools at least 2 strata; with fewer tested bins it is not computed
cmh_result <- NULL
if (length(cmh_arrays) >= 2) {
  cmh_array <- array(
    unlist(cmh_arrays),
    dim = c(2, 2, length(cmh_arrays)),
    dimnames = list(c("mc_dom", "not_mc_dom"), c("lost", "gained"),
                    names(cmh_arrays))
  )

  cmh_test <- mantelhaen.test(cmh_array, correct = TRUE)
  cmh_result <- tibble(
    test = "Cochran-Mantel-Haenszel",
    n_strata = length(cmh_arrays),
    common_OR = as.numeric(cmh_test$estimate),
    ci_lower = cmh_test$conf.int[1],
    ci_upper = cmh_test$conf.int[2],
    chi_sq = as.numeric(cmh_test$statistic),
    p_value = cmh_test$p.value
  )
  cat(sprintf("\n  CMH test (%d strata): common OR=%.2f [%.2f-%.2f], %s\n",
              length(cmh_arrays), cmh_result$common_OR, cmh_result$ci_lower,
              cmh_result$ci_upper, fmt_p(cmh_result$p_value)))
} else {
  cat(sprintf("\n  CMH test not computed: %d tested bin(s), CMH needs at least 2\n",
              length(cmh_arrays)))
}

strat_output <- strat_df
if (!is.null(cmh_result)) {
  strat_output$cmh_OR <- cmh_result$common_OR
  strat_output$cmh_p <- cmh_result$p_value
}
write.table(strat_output, file.path(TABLES_DIR, "47d_distance_stratified_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- Plots ---
cat("\n  Generating plots...\n")

{
  forest_47d <- strat_df %>%
    filter(is.na(not_tested_reason)) %>%
    mutate(
      log2_or = log2(odds_ratio),
      log2_ci_lower = log2(ci_lower),
      log2_ci_upper = log2(ci_upper),
      distance_bin = factor(distance_bin, levels = rev(DISTANCE_LABELS))
    )

  if (!is.null(cmh_result)) {
    cmh_row <- tibble(
      distance_bin = factor("CMH Overall", levels = c("CMH Overall", rev(DISTANCE_LABELS))),
      log2_or = log2(cmh_result$common_OR),
      log2_ci_lower = log2(cmh_result$ci_lower),
      log2_ci_upper = log2(cmh_result$ci_upper),
      fdr = cmh_result$p_value
    )
    forest_47d$distance_bin <- factor(as.character(forest_47d$distance_bin),
                                      levels = c("CMH Overall", rev(DISTANCE_LABELS)))
    forest_47d <- bind_rows(forest_47d, cmh_row)
  }

  p47d_forest <- ggplot(forest_47d, aes(x = log2_or, y = distance_bin)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_errorbarh(aes(xmin = log2_ci_lower, xmax = log2_ci_upper),
                   height = 0.25, color = "grey30") +
    geom_point(aes(color = fdr < 0.05), size = 4, shape = 16) +
    scale_color_manual(values = c("TRUE" = "#d73027", "FALSE" = "grey60"),
                       name = "FDR < 0.05") +
    labs(x = sprintf("log2(Odds Ratio) - %s at Lost vs Gained CTCF Anchors", MC_DOM_LABEL),
         y = "Loop Distance Bin",
         title = sprintf("Loop-Distance-Stratified %s (Dynamic CpG Regions)", MC_DOM_LABEL),
         subtitle = sprintf("Per-bin Fisher's tests; CMH across %d tested bins at bottom; untested bins: %s",
                            length(cmh_arrays),
                            if (any(!is.na(strat_df$not_tested_reason))) {
                              paste(strat_df$distance_bin[!is.na(strat_df$not_tested_reason)], collapse = ", ")
                            } else "none")) +
    theme_biomodal()

  save_multiformat_ggplot(p47d_forest,
                          file.path(SECTION_DIR, "47d_distance_stratified_OR"),
                          width = 9, height = 6)
}

dyn_dist_combined <- bind_rows(
  dyn_lost_dist %>% mutate(group_label = "Lost"),
  dyn_gained_dist %>% mutate(group_label = "Gained")
) %>%
  filter(!is.na(distance_bin)) %>%
  mutate(group_label = factor(group_label, levels = c("Lost", "Gained")))

{
  p47d_violin <- ggplot(dyn_dist_combined, aes(x = group_label, y = mc_diff, fill = group_label)) +
    geom_violin(alpha = 0.3, color = NA) +
    geom_boxplot(width = 0.2, outlier.size = 0.5, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    facet_wrap(~distance_bin, nrow = 1) +
    scale_fill_manual(values = c("Lost" = "#d73027", "Gained" = "#4575b4"),
                      guide = "none") +
    labs(x = NULL,
         y = "mC Modification Difference",
         title = "mC at Dynamic CpG Regions by Loop Distance Bin",
         subtitle = "CTCF anchor shores+shelves, lost vs gained") +
    theme_biomodal() +
    theme(strip.text = element_text(size = 10))

  save_multiformat_ggplot(p47d_violin,
                          file.path(SECTION_DIR, "47d_mc_violin_by_distance"),
                          width = 12, height = 6)
}


# =============================================================================
# 47e: METHYLATION EFFECT SIZE vs LOOP logFC CORRELATION
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("47e: METHYLATION EFFECT SIZE vs LOOP logFC CORRELATION\n")
cat("================================================================================\n\n")

ctcf_ctcf_loops <- loops %>%
  filter(anchor1_CTCF_overlap == TRUE & anchor2_CTCF_overlap == TRUE)

cat(sprintf("  CTCF-CTCF loops: %d (%d lost, %d gained)\n",
            nrow(ctcf_ctcf_loops),
            sum(ctcf_ctcf_loops$direction == "down_in_mutant"),
            sum(ctcf_ctcf_loops$direction == "up_in_mutant")))

loop_meth <- lapply(seq_len(nrow(ctcf_ctcf_loops)), function(i) {
  row <- ctcf_ctcf_loops[i, ]

  a1_gr <- GRanges(seqnames = row$chr1, ranges = IRanges(start = row$start1, end = row$end1))
  a2_gr <- GRanges(seqnames = row$chr2, ranges = IRanges(start = row$start2, end = row$end2))
  both_gr <- c(a1_gr, a2_gr)

  mc_hits <- findOverlaps(dynamic_mc_gr, both_gr)
  hmc_hits <- findOverlaps(dynamic_hmc_gr, both_gr)

  mc_idx <- unique(queryHits(mc_hits))
  hmc_idx <- unique(queryHits(hmc_hits))

  tibble(
    loop_id = row$loop_id,
    direction = row$direction,
    logFC = row$logFC,
    loop_distance = row$loop_distance,
    n_dynamic_regions = length(mc_idx),
    mean_mc_diff = if (length(mc_idx) > 0) mean(dynamic_mc$mod_difference[mc_idx]) else NA_real_,
    mean_hmc_diff = if (length(hmc_idx) > 0) mean(dynamic_hmc$mod_difference[hmc_idx]) else NA_real_,
    any_mc_dom = if (length(mc_idx) > 0) any(dynamic_mc$significant[mc_idx] & dynamic_mc$direction[mc_idx] == MC_DOM_DIR) else FALSE,
    any_hmc_dom = if (length(hmc_idx) > 0) any(dynamic_hmc$significant[hmc_idx] & dynamic_hmc$direction[hmc_idx] == HMC_DOM_DIR) else FALSE
  )
})

loop_meth_df <- bind_rows(loop_meth)
loop_meth_with <- loop_meth_df %>% filter(!is.na(mean_mc_diff) & n_dynamic_regions > 0)

cat(sprintf("  Loops with dynamic CpG regions at anchors: %d / %d (%.1f%%)\n",
            nrow(loop_meth_with), nrow(ctcf_ctcf_loops),
            100 * nrow(loop_meth_with) / nrow(ctcf_ctcf_loops)))

write.table(loop_meth_df, file.path(TABLES_DIR, "47e_loop_methylation_correlation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Every correlation runs at its own n; cor.test stops the run if n < 3
spearman_row <- function(x, y, test_name) {
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  cat(sprintf("  Spearman (%s): rho=%.3f, %s, n=%d\n", test_name, ct$estimate,
              fmt_p(ct$p.value), length(x)))
  tibble(test = test_name, rho = unname(ct$estimate), p_value = ct$p.value, n = length(x))
}

lost_loops <- loop_meth_with %>% filter(direction == "down_in_mutant")
gained_loops <- loop_meth_with %>% filter(direction == "up_in_mutant")
hmc_with <- loop_meth_with %>% filter(!is.na(mean_hmc_diff))

corr_results <- list(
  spearman_row(loop_meth_with$mean_mc_diff, loop_meth_with$logFC, "mC_vs_logFC_all"),
  spearman_row(lost_loops$mean_mc_diff, lost_loops$logFC, "mC_vs_logFC_lost"),
  spearman_row(gained_loops$mean_mc_diff, gained_loops$logFC, "mC_vs_logFC_gained"),
  spearman_row(hmc_with$mean_hmc_diff, hmc_with$logFC, "hmC_vs_logFC_all")
)

partial_fit <- lm(logFC ~ mean_mc_diff + log10(loop_distance), data = loop_meth_with)
mc_coef <- summary(partial_fit)$coefficients["mean_mc_diff", ]
corr_results[[length(corr_results) + 1]] <- tibble(
  test = "partial_mC_vs_logFC_adj_distance (lm beta)",
  rho = unname(mc_coef["Estimate"]),
  p_value = unname(mc_coef["Pr(>|t|)"]),
  n = nrow(loop_meth_with)
)
cat(sprintf("  Partial (mC diff | distance): beta=%.3f, %s, n=%d\n",
            mc_coef["Estimate"], fmt_p(mc_coef["Pr(>|t|)"]), nrow(loop_meth_with)))

corr_results_df <- bind_rows(corr_results)
write.table(corr_results_df, file.path(TABLES_DIR, "47e_correlation_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- Plots ---
cat("\n  Generating plots...\n")

{
  plot_df <- loop_meth_with %>%
    mutate(dir_label = ifelse(direction == "down_in_mutant", "Lost", "Gained"),
           dir_label = factor(dir_label, levels = c("Lost", "Gained")))

  rho_label <- sprintf("rho = %.3f, %s, n = %d loops",
                        corr_results_df$rho[corr_results_df$test == "mC_vs_logFC_all"],
                        fmt_p(corr_results_df$p_value[corr_results_df$test == "mC_vs_logFC_all"]),
                        nrow(loop_meth_with))

  p47e_mc <- ggplot(plot_df, aes(x = mean_mc_diff, y = logFC, color = dir_label)) +
    geom_point(alpha = 0.5, size = 1.5) +
    geom_smooth(method = "loess", se = TRUE, linewidth = 1, alpha = 0.2) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    scale_color_manual(values = c("Lost" = "#d73027", "Gained" = "#4575b4"),
                       name = "Loop Direction") +
    labs(x = "Mean mC Difference at Anchor Dynamic CpG Regions",
         y = "Loop logFC (mutant / control)",
         title = "Loop Strength vs Methylation at CTCF Anchors",
         subtitle = rho_label) +
    theme_biomodal() +
    theme(legend.position = "top")

  save_multiformat_ggplot(p47e_mc,
                          file.path(SECTION_DIR, "47e_logfc_vs_mc_scatter"),
                          width = 8, height = 7)

  hmc_plot_df <- plot_df %>% filter(!is.na(mean_hmc_diff))

  {
    hmc_rho_row <- corr_results_df %>% filter(test == "hmC_vs_logFC_all")
    hmc_rho_label <- sprintf("rho = %.3f, %s, n = %d loops", hmc_rho_row$rho,
                             fmt_p(hmc_rho_row$p_value), hmc_rho_row$n)

    p47e_hmc <- ggplot(hmc_plot_df, aes(x = mean_hmc_diff, y = logFC, color = dir_label)) +
      geom_point(alpha = 0.5, size = 1.5) +
      geom_smooth(method = "loess", se = TRUE, linewidth = 1, alpha = 0.2) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      scale_color_manual(values = c("Lost" = "#d73027", "Gained" = "#4575b4"),
                         name = "Loop Direction") +
      labs(x = "Mean hmC Difference at Anchor Dynamic CpG Regions",
           y = "Loop logFC (mutant / control)",
           title = "Loop Strength vs Hydroxymethylation at CTCF Anchors",
           subtitle = hmc_rho_label) +
      theme_biomodal() +
      theme(legend.position = "top")

    save_multiformat_ggplot(p47e_hmc,
                            file.path(SECTION_DIR, "47e_logfc_vs_hmc_scatter"),
                            width = 8, height = 7)
  }

  {
    resid_mc <- residuals(lm(mean_mc_diff ~ log10(loop_distance),
                             data = loop_meth_with))
    resid_logfc <- residuals(lm(logFC ~ log10(loop_distance),
                                data = loop_meth_with))

    partial_df <- tibble(
      resid_mc = resid_mc,
      resid_logfc = resid_logfc,
      dir_label = ifelse(loop_meth_with$direction == "down_in_mutant", "Lost", "Gained")
    ) %>%
      mutate(dir_label = factor(dir_label, levels = c("Lost", "Gained")))

    partial_cor <- cor.test(resid_mc, resid_logfc, method = "spearman", exact = FALSE)

    p47e_partial <- ggplot(partial_df, aes(x = resid_mc, y = resid_logfc, color = dir_label)) +
      geom_point(alpha = 0.5, size = 1.5) +
      geom_smooth(method = "lm", se = TRUE, linewidth = 1, alpha = 0.2, color = "grey30") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      scale_color_manual(values = c("Lost" = "#d73027", "Gained" = "#4575b4"),
                         name = "Loop Direction") +
      labs(x = "mC Difference (residual, distance-adjusted)",
           y = "logFC (residual, distance-adjusted)",
           title = "Partial Correlation: Methylation vs Loop Strength",
           subtitle = sprintf("Distance-adjusted Spearman rho = %.3f, %s",
                              partial_cor$estimate, fmt_p(partial_cor$p.value))) +
      theme_biomodal() +
      theme(legend.position = "top")

    save_multiformat_ggplot(p47e_partial,
                            file.path(SECTION_DIR, "47e_residual_partial_correlation"),
                            width = 7, height = 6)
  }
}


# =============================================================================
# SECTION 47 SUMMARY
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("SECTION 47 SUMMARY\n")
cat("================================================================================\n\n")

cat("47a -- Methylation at CTCF Anchors:\n")
cat(sprintf("  CpG islands (%s, lost n=%d vs gained n=%d): OR=%.2f, %s\n",
            MC_DOM_LABEL, nrow(lost_cpgi), nrow(gained_cpgi),
            fisher_cpgi$odds_ratio, fmt_p(fisher_cpgi$p_value)))
cat(sprintf("  Dynamic CpG regions at lost anchors: %d, gained: %d\n",
            nrow(lost_dyn_mc), nrow(gained_dyn_mc)))
cat(sprintf("  %s Fisher's (lost vs gained): OR=%.2f, %s\n", MC_DOM_LABEL,
            fisher_47a_df$odds_ratio[1], fmt_p(fisher_47a_df$p_value[1])))
cat(sprintf("  %s Fisher's (lost vs gained): OR=%.2f, %s\n", HMC_DOM_LABEL,
            fisher_47a_df$odds_ratio[3], fmt_p(fisher_47a_df$p_value[3])))
cat(sprintf("  mC Wilcoxon: %s (lost median=%.4f, gained median=%.4f)\n",
            fmt_p(wt_mc$p.value), median(lost_dyn_mc$mod_difference),
            median(gained_dyn_mc$mod_difference)))

cat("\n47b -- Multi-Region Comparison:\n")
for (i in 1:nrow(fisher_47b_df)) {
  cat(sprintf("  %s %s: lost n=%d, gained n=%d, OR=%.2f, FDR=%.2e%s\n",
              fisher_47b_df$region[i], fisher_47b_df$modality[i],
              fisher_47b_df$test_n[i], fisher_47b_df$ref_n[i],
              fisher_47b_df$odds_ratio[i], fisher_47b_df$fdr[i],
              ifelse(is.na(fisher_47b_df$not_tested_reason[i]), "",
                     paste0(" (not tested: ", fisher_47b_df$not_tested_reason[i], ")"))))
}

cat("\n47c -- Coordinated Pattern (dynamic CpG regions):\n")
cat(sprintf("  Fisher's (coordinated, lost vs gained): OR=%.2f, %s\n",
            fisher_47c_df$odds_ratio[1], fmt_p(fisher_47c_df$p_value[1])))
cat(sprintf("  Fisher's (coordinated, lost vs BG): OR=%.2f, %s\n",
            fisher_47c_df$odds_ratio[2], fmt_p(fisher_47c_df$p_value[2])))
cat(sprintf("  Combined effect Wilcoxon: %s\n", fmt_p(wt_combined$p.value)))

cat("\n47d -- Distance-Stratified (dynamic CpG regions):\n")
for (i in seq_len(nrow(strat_df))) {
  cat(sprintf("  %s: lost n=%d, gained n=%d, OR=%.2f, p=%s%s\n",
              strat_df$distance_bin[i], strat_df$test_n[i], strat_df$ref_n[i],
              strat_df$odds_ratio[i], format(signif(strat_df$p_value[i], 3)),
              ifelse(is.na(strat_df$not_tested_reason[i]), "",
                     paste0(" (not tested: ", strat_df$not_tested_reason[i], ")"))))
}
if (!is.null(cmh_result)) {
  cat(sprintf("  CMH common OR=%.2f [%.2f-%.2f], %s\n",
              cmh_result$common_OR, cmh_result$ci_lower, cmh_result$ci_upper,
              fmt_p(cmh_result$p_value)))
} else {
  cat(sprintf("  CMH test not computed: %d tested bin(s), CMH needs at least 2\n", length(cmh_arrays)))
}

cat("\n47e -- logFC vs Methylation Correlation (dynamic CpG regions):\n")
if (nrow(corr_results_df) > 0) {
  for (i in 1:nrow(corr_results_df)) {
    cat(sprintf("  %s: rho/beta=%.3f, %s (n=%d)\n",
                corr_results_df$test[i], corr_results_df$rho[i],
                fmt_p(corr_results_df$p_value[i]), corr_results_df$n[i]))
  }
}

cat("\n--- Output files ---\n")
cat(sprintf("Figures (13 panels in %s):\n", SECTION_DIR))
cat("  47a_dynamic_mc_direction_barchart/\n")
cat("  47a_dynamic_mc_violin/\n")
cat("  47a_dynamic_hmc_violin/\n")
cat("  47b_multiregion_OR_forest/\n")
cat("  47b_multiregion_pct_heatmap/\n")
cat("  47c_coordinated_barchart/\n")
cat("  47c_scatter_mc_vs_hmc/\n")
cat("  47c_combined_effect_violin/\n")
cat("  47d_distance_stratified_OR/\n")
cat("  47d_mc_violin_by_distance/\n")
cat("  47e_logfc_vs_mc_scatter/\n")
cat("  47e_logfc_vs_hmc_scatter/\n")
cat("  47e_residual_partial_correlation/\n")
cat(sprintf("\nTables (in %s):\n", TABLES_DIR))
cat("  47a_fisher_results.tsv\n")
cat("  47a_dynamic_ctcf_anchor_methylation.tsv\n")
cat("  47b_multiregion_fisher.tsv\n")
cat("  47b_multiregion_wilcoxon.tsv\n")
cat("  47c_dynamic_coordinated_pattern.tsv\n")
cat("  47c_coordinated_enrichment.tsv\n")
cat("  47d_distance_stratified_results.tsv\n")
cat("  47e_loop_methylation_correlation.tsv\n")
cat("  47e_correlation_results.tsv\n")

cat("\n================================================================================\n")
cat("SECTION 47 COMPLETE\n")
cat("================================================================================\n\n")
