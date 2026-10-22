# viz_sections/section_79_methylation_phenotype.R
# =============================================================================
# Section 79: gene-body methylation phenotype composite (panels A-E)
#
# Panels:
#   A  Sec 64  Per-sample global autosomal CpG 5mC / 5hmC / modC, condition
#              mean bars; delta and Cohen's d from 64_statistics.tsv. Samples
#              are not paired (section 64 records no pairing), so no lines join them.
#   B  Sec 03  % significant 5mC DMRs in each of the 6 region classes of region_dmrs.
#   C  Sec 04  Dual 5mC | 5hmC volcano (mod_difference x 100 vs -log10 q),
#              KEY_GENES_P12 labelled, Q_THRESHOLD dashed.
#   D  Sec 05  mC-vs-hmC quadrant scatter of coordinated_changes.tsv; the
#              dominant quadrant (COORD_MC_SIGN / COORD_HMC_SIGN) is coloured first.
#   E  Sec 07  Effect-size densities of significant 5mC vs 5hmC DMRs, with
#              dashed lines at the medians.
#
# Inputs:
#   - From _shared_config.R: mc_dmr, hmc_dmr, region_dmrs, KEY_GENES_P12,
#     COLORS, Q_THRESHOLD, COORD_* variables
#   - Tables (TABLES_DIR): 64_global_methylation_summary.tsv, 64_statistics.tsv
#     (section 64), coordinated_changes.tsv (section 05)
#
# mod_difference, mc_diff and hmc_diff are multiplied by 100 for the percent
# axes of panels C, D and E. Panel A uses the section 64 percentages as they are.
#
# Output: plots/visualizations/79_methylation_phenotype/ (PDF + SVG + JPG)
#
# Run from the repo root:
#   Rscript viz_sections/section_79_methylation_phenotype.R
# =============================================================================

source("viz_sections/_shared_config.R")
source("viz_sections/_figure_config.R")

SEC79_DIR <- file.path(OUTPUT_DIR, "79_methylation_phenotype")
dir.create(SEC79_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC79_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

cat("\n")
cat("================================================================================\n")
cat("SECTION 79: GENE-BODY METHYLATION PHENOTYPE COMPOSITE (PANELS A-E)\n")
cat("================================================================================\n\n")

stopifnot(
  exists("mc_dmr"), exists("hmc_dmr"), exists("region_dmrs"),
  exists("SAMPLES"), exists("KEY_GENES_P12"), exists("COLORS"),
  exists("COORD_MC_SIGN"), exists("COORD_HMC_SIGN"), exists("COORD_ARROW_LABEL"),
  !is.null(mc_dmr), !is.null(hmc_dmr)
)

# Canonical per-modality colours (5mC red / 5hmC blue) and direction colours.
MC_COL   <- COLORS$methylation[["5mC"]]
HMC_COL  <- COLORS$methylation[["5hmC"]]
HYPER_COL <- COLORS$direction[["Hypermethylated"]]
HYPO_COL  <- COLORS$direction[["Hypomethylated"]]

# =============================================================================
# PANEL A -- Section 64: global methylation per sample
# =============================================================================
# Per-sample autosomal CG percentages (already in %) + delta and Cohen's d.
cat("Panel A: global methylation per sample (Section 64)...\n")

global_summary <- read_table_tsv("64_global_methylation_summary.tsv")
global_stats   <- read_table_tsv("64_statistics.tsv")

required_global_cols <- c("sample_id", "condition", "sex", "batch",
                          "5mC_pct", "5hmC_pct", "modC_pct")
if (!all(required_global_cols %in% colnames(global_summary))) {
  stop("Panel A: 64_global_methylation_summary.tsv missing expected columns: ",
       paste(setdiff(required_global_cols, colnames(global_summary)), collapse = ", "))
}
if (!all(c("modality", "delta_mean", "cohens_d") %in% colnames(global_stats))) {
  stop("Panel A: 64_statistics.tsv missing modality/delta_mean/cohens_d columns.")
}

# Long form: one row per (sample, modality)
global_long <- global_summary %>%
  dplyr::transmute(
    sample_id, condition, sex, batch,
    `5mC`  = `5mC_pct`,
    `5hmC` = `5hmC_pct`,
    modC   = `modC_pct`
  ) %>%
  tidyr::pivot_longer(c(`5mC`, `5hmC`, modC),
                      names_to = "modality", values_to = "pct")

modality_levels <- c("5mC", "5hmC", "modC")
global_long$modality  <- factor(global_long$modality, levels = modality_levels)
global_long$condition <- factor(global_long$condition, levels = c("Control", "Mutant"))

# Condition means per modality (drawn as wide cross-bars behind the points).
global_means <- global_long %>%
  dplyr::group_by(modality, condition) %>%
  dplyr::summarise(mean_pct = mean(pct), .groups = "drop")

# Cohen's d + delta annotation strip, one label per modality facet.
stats_lab <- global_stats %>%
  dplyr::filter(modality %in% modality_levels) %>%
  dplyr::transmute(
    modality = factor(modality, levels = modality_levels),
    label = sprintf("Delta = %+.2f%%\nCohen's d = %.2f", delta_mean, cohens_d)
  )

panel_a <- ggplot(global_long, aes(x = condition, y = pct)) +
  geom_crossbar(
    data = global_means,
    aes(x = condition, y = mean_pct, ymin = mean_pct, ymax = mean_pct,
        colour = condition),
    width = 0.55, middle.linewidth = 0, linewidth = 0.6, show.legend = FALSE
  ) +
  geom_point(aes(colour = condition, shape = sex), size = 1.6, stroke = 0.6) +
  geom_text(
    data = stats_lab,
    aes(x = 1.5, y = Inf, label = label),
    inherit.aes = FALSE, vjust = 1.2, size = 2.1, lineheight = 0.9
  ) +
  facet_wrap(~ modality, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = COLORS$condition, name = "Condition") +
  scale_shape_manual(values = c("Female" = 16, "Male" = 17), name = "Sex") +
  labs(
    title = "Global CpG methylation",
    x = NULL, y = "Autosomal CpG (%)"
  ) +
  theme_pub() +
  theme(legend.position = "right")

# =============================================================================
# PANEL B -- Section 03: % significant DMRs by region class
# =============================================================================
# sum(significant) / nrow for each region_dmrs entry ("Gene bodies" = mc_dmr,
# one row per gene; the other five are the regional mC DMR BEDs, one row per
# coordinate set after dedup_by_coordinates in _shared_config.R).
cat("Panel B: %-significant DMRs by region (Section 03 / region_dmrs)...\n")

region_order <- c("Gene bodies", "CpG shores", "CpG shelves",
                  "Promoters", "CpG islands", "TSS regions")
region_rows <- lapply(region_order, function(rn) {
  df <- region_dmrs[[rn]]
  if (is.null(df)) {
    stop("Panel B: region_dmrs[['", rn, "']] is NULL -- expected all 6 regions.")
  }
  data.frame(
    region  = rn,
    n_sig   = sum(df$significant, na.rm = TRUE),
    n_total = nrow(df),
    stringsAsFactors = FALSE
  )
})
region_df <- do.call(rbind, region_rows)
region_df$pct <- 100 * region_df$n_sig / region_df$n_total
region_df$region <- factor(region_df$region, levels = rev(region_order))
# Gene bodies drawn in the 5mC colour, other regions grey
region_df$is_genebody <- region_df$region == "Gene bodies"

panel_b <- ggplot(region_df, aes(x = pct, y = region, fill = is_genebody)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", pct)),
            hjust = -0.15, size = 2.3) +
  scale_fill_manual(values = c("TRUE" = MC_COL, "FALSE" = "grey60")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18)),
                     limits = c(0, max(region_df$pct) * 1.18)) +
  labs(
    title = "Significant 5mC DMRs by region",
    x = "Significant DMRs (%)", y = NULL
  ) +
  theme_pub()

# =============================================================================
# PANEL C -- Section 04: dual 5mC | 5hmC volcano
# =============================================================================
# mc_dmr / hmc_dmr from _shared_config.R; mod_difference x 100 for the % axis.
cat("Panel C: dual volcano (Section 04)...\n")

build_volcano_df <- function(dmr, meth_label) {
  d <- dmr
  d$diff_pct <- d$mod_difference * 100
  d$status <- dplyr::case_when(
    !d$significant ~ "Not Significant",
    d$mod_difference > 0 ~ "Hypermethylated",
    TRUE ~ "Hypomethylated"
  )
  d$status <- factor(d$status,
                     levels = c("Hypermethylated", "Hypomethylated", "Not Significant"))
  d$methylation <- meth_label
  d
}

mc_volc  <- build_volcano_df(mc_dmr,  "5mC")
hmc_volc <- build_volcano_df(hmc_dmr, "5hmC")
volc_df  <- dplyr::bind_rows(mc_volc, hmc_volc)
volc_df$methylation <- factor(volc_df$methylation, levels = c("5mC", "5hmC"))

n_sig_mc  <- sum(mc_dmr$significant,  na.rm = TRUE)
n_sig_hmc <- sum(hmc_dmr$significant, na.rm = TRUE)

# KEY_GENES_P12 labels (one row per gene per facet, only if present & significant).
key_label_df <- volc_df %>%
  dplyr::filter(gene %in% KEY_GENES_P12, significant) %>%
  dplyr::group_by(methylation, gene) %>%
  dplyr::slice_max(neg_log10_q, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

# Per-facet significance counts for subtitles.
facet_counts <- data.frame(
  methylation = factor(c("5mC", "5hmC"), levels = c("5mC", "5hmC")),
  label = c(sprintf("%s significant (q < %.2f)", format(n_sig_mc, big.mark = ","), Q_THRESHOLD),
            sprintf("%s significant (q < %.2f)", format(n_sig_hmc, big.mark = ","), Q_THRESHOLD))
)

volcano_colors <- c("Hypermethylated" = HYPER_COL,
                    "Hypomethylated"  = HYPO_COL,
                    "Not Significant" = "grey80")

panel_c <- ggplot(volc_df, aes(x = diff_pct, y = neg_log10_q, colour = status)) +
  geom_point(size = 0.3, alpha = 0.4) +
  geom_hline(yintercept = -log10(Q_THRESHOLD), linetype = "dashed",
             colour = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dotted",
             colour = "grey40", linewidth = 0.3) +
  ggrepel::geom_text_repel(
    data = key_label_df, aes(label = gene),
    size = 2, colour = "black", fontface = "italic",
    max.overlaps = Inf, segment.color = NA,
    box.padding = 0.3, show.legend = FALSE
  ) +
  geom_text(
    data = facet_counts, aes(x = 0, y = Inf, label = label),
    inherit.aes = FALSE, vjust = 1.3, size = 2.1
  ) +
  facet_wrap(~ methylation, nrow = 1) +
  scale_colour_manual(values = volcano_colors, name = "Direction",
                      drop = FALSE) +
  labs(
    title = "Per-gene differential methylation",
    x = "Methylation change (mutant - control, %)",
    y = expression(-log[10]~"(q-value)")
  ) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  theme_pub()

# =============================================================================
# PANEL D -- Section 05: mC-vs-hmC quadrant scatter
# =============================================================================
# coordinated_changes.tsv (section 05): genes significant for both marks.
# mc_diff / hmc_diff x 100 for the % axes. coordinated_pattern = the dominant
# quadrant (COORD_MC_SIGN / COORD_HMC_SIGN).
cat("Panel D: coordinated quadrant scatter (Section 05)...\n")

coord <- read_table_tsv("coordinated_changes.tsv")
required_coord_cols <- c("gene", "mc_diff", "hmc_diff", "coordinated_pattern")
if (!all(required_coord_cols %in% colnames(coord))) {
  stop("Panel D: coordinated_changes.tsv missing columns: ",
       paste(setdiff(required_coord_cols, colnames(coord)), collapse = ", "))
}

coord$mc_pct  <- coord$mc_diff  * 100
coord$hmc_pct <- coord$hmc_diff * 100
# Quadrant label from the signs of mc_diff and hmc_diff
quadrant_label <- function(mc_sign, hmc_sign) {
  sprintf("mC %s / hmC %s", ifelse(mc_sign > 0, "up", "down"), ifelse(hmc_sign > 0, "up", "down"))
}
stopifnot("coordinated_changes.tsv has a zero mc_diff or hmc_diff" =
            all(coord$mc_diff != 0 & coord$hmc_diff != 0))
coord$quadrant <- quadrant_label(sign(coord$mc_diff), sign(coord$hmc_diff))

DOMINANT_QUADRANT <- quadrant_label(COORD_MC_SIGN, COORD_HMC_SIGN)
OPPOSITE_QUADRANT <- quadrant_label(-COORD_MC_SIGN, -COORD_HMC_SIGN)
SAME_SIGN_QUADRANTS <- c(quadrant_label(1, 1), quadrant_label(-1, -1))
coord$quadrant <- factor(coord$quadrant, levels = c(
  DOMINANT_QUADRANT, OPPOSITE_QUADRANT, SAME_SIGN_QUADRANTS))
stopifnot(identical(coord$coordinated_pattern, coord$quadrant == DOMINANT_QUADRANT))

n_coord_true  <- sum(coord$coordinated_pattern)
n_coord_total <- nrow(coord)
pct_coord     <- 100 * n_coord_true / n_coord_total

# Dominant quadrant in the colour of its mC direction, opposite in the other
quadrant_colors <- setNames(
  c(if (COORD_MC_SIGN > 0) HYPER_COL else HYPO_COL,
    if (COORD_MC_SIGN > 0) HYPO_COL else HYPER_COL,
    "grey55", "grey75"),
  c(DOMINANT_QUADRANT, OPPOSITE_QUADRANT, SAME_SIGN_QUADRANTS))

coord_key <- coord %>% dplyr::filter(gene %in% KEY_GENES_P12)

coord_annot <- sprintf("Coordinated %s\n%s of %s (%.1f%%)",
                       DOMINANT_QUADRANT,
                       format(n_coord_true, big.mark = ","),
                       format(n_coord_total, big.mark = ","), pct_coord)

panel_d <- ggplot(coord, aes(x = mc_pct, y = hmc_pct, colour = quadrant)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_point(size = 0.4, alpha = 0.45) +
  ggrepel::geom_text_repel(
    data = coord_key, aes(label = gene),
    size = 2, colour = "black", fontface = "italic",
    max.overlaps = Inf, segment.color = NA,
    box.padding = 0.3, show.legend = FALSE
  ) +
  annotate("text", x = Inf, y = -Inf, label = coord_annot,
           hjust = 1.05, vjust = -0.4, size = 2.1, lineheight = 0.9) +
  scale_colour_manual(values = quadrant_colors, name = "Quadrant") +
  labs(
    title = "Coordinated 5mC / 5hmC changes",
    x = "5mC change (%)", y = "5hmC change (%)"
  ) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  theme_pub()

# =============================================================================
# PANEL E -- Section 07: mirror-image effect-size densities (significant only)
# =============================================================================
# Computed live from the deduped significant DMRs; medians annotated with the
# live-computed values (never hardcoded) so the labels always match the data.
cat("Panel E: effect-size densities (Section 07)...\n")

mc_sig  <- mc_dmr  %>% dplyr::filter(significant)
hmc_sig <- hmc_dmr %>% dplyr::filter(significant)

eff_df <- dplyr::bind_rows(
  data.frame(diff_pct = mc_sig$mod_difference  * 100, methylation = "5mC"),
  data.frame(diff_pct = hmc_sig$mod_difference * 100, methylation = "5hmC")
)
eff_df$methylation <- factor(eff_df$methylation, levels = c("5mC", "5hmC"))

median_mc  <- median(mc_sig$mod_difference  * 100, na.rm = TRUE)
median_hmc <- median(hmc_sig$mod_difference * 100, na.rm = TRUE)

median_lines <- data.frame(
  methylation = factor(c("5mC", "5hmC"), levels = c("5mC", "5hmC")),
  med = c(median_mc, median_hmc)
)
eff_annot <- sprintf("Median 5mC %+.2f%%\nMedian 5hmC %+.2f%%", median_mc, median_hmc)

panel_e <- ggplot(eff_df, aes(x = diff_pct, fill = methylation, colour = methylation)) +
  geom_density(alpha = 0.35, linewidth = 0.4) +
  geom_vline(data = median_lines, aes(xintercept = med, colour = methylation),
             linetype = "dashed", linewidth = 0.4, show.legend = FALSE) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  annotate("text", x = Inf, y = Inf, label = eff_annot,
           hjust = 1.05, vjust = 1.3, size = 2.1, lineheight = 0.9) +
  scale_fill_manual(values = c("5mC" = MC_COL, "5hmC" = HMC_COL),
                    name = "Modification") +
  scale_colour_manual(values = c("5mC" = MC_COL, "5hmC" = HMC_COL),
                      name = "Modification") +
  labs(
    title = "Effect-size distribution (significant DMRs)",
    x = "Methylation change (%)", y = "Density"
  ) +
  theme_pub()

# =============================================================================
# COMPOSE -- 5 ggplot panels (A-E)
# =============================================================================
cat("Composing Section 79 (5-panel patchwork)...\n")

design <- "AABB
CCCC
DDEE"

sec79_composite <- panel_a + panel_b + panel_c + panel_d + panel_e +
  patchwork::plot_layout(design = design, heights = c(1, 1.3, 1))

sec79_composite <- sec79_composite +
  patchwork::plot_annotation(
    tag_levels = "A",
    title = sprintf("Section 79: gene-body 5mC / 5hmC changes in BAP1-KO cerebellum (dominant pattern %s)",
                    COORD_ARROW_LABEL),
    theme = theme(plot.title = element_text(face = "bold", size = 11, hjust = 0))
  )

save_plot(panel_a, "79a_global_shift", w = 8, h = 6)
save_plot(panel_b, "79b_region_breakdown", w = 8, h = 5)
save_plot(panel_c, "79c_dual_volcano", w = 14, h = 7)
save_plot(panel_d, "79d_quadrant_scatter", w = 8, h = 7)
save_plot(panel_e, "79e_effect_size_density", w = 8, h = 5)
save_plot(sec79_composite, "79_composite", w = 14, h = 14)

cat("\nSection 79 complete.\n")
cat(sprintf("  Panel A: delta 5mC %+.2f%% / 5hmC %+.2f%% (Cohen's d %.2f / %.2f)\n",
            global_stats$delta_mean[global_stats$modality == "5mC"],
            global_stats$delta_mean[global_stats$modality == "5hmC"],
            global_stats$cohens_d[global_stats$modality == "5mC"],
            global_stats$cohens_d[global_stats$modality == "5hmC"]))
cat(sprintf("  Panel B: gene bodies %.1f%% vs promoters %.1f%% significant\n",
            region_df$pct[region_df$region == "Gene bodies"],
            region_df$pct[region_df$region == "Promoters"]))
cat(sprintf("  Panel C: %s 5mC / %s 5hmC significant\n",
            format(n_sig_mc, big.mark = ","), format(n_sig_hmc, big.mark = ",")))
cat(sprintf("  Panel D: %s of %s genes in %s (%.1f%%)\n",
            format(n_coord_true, big.mark = ","), format(n_coord_total, big.mark = ","),
            DOMINANT_QUADRANT, pct_coord))
cat("  Panel D quadrant counts:\n")
for (q in levels(coord$quadrant)) {
  cat(sprintf("    %s: %d\n", q, sum(coord$quadrant == q)))
}
cat(sprintf("  Panel E: median 5mC %+.2f%% / 5hmC %+.2f%%\n", median_mc, median_hmc))
cat("================================================================================\n")
