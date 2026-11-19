# timecourse/scripts/section_99_ctrl_reference_figures.R
# Section 99: Standalone control timecourse publication figures
#
# Creates multi-panel composite figures from the existing ctrl timecourse
# output tables. All panels use standalone biology titles — no genotype
# comparison framing. Adds two new analysis panels (per-chromosome
# coordinated gene count, mC-loss vs hmC-gain stoichiometry scatter).
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_99_ctrl_reference_figures.R ctrl

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(GENOTYPE) || GENOTYPE != "ctrl") {
  stop("Section 99 is a control-only reference. Pass 'ctrl' as the genotype argument.")
}
source("timecourse/scripts/_timecourse_config.R")

# =============================================================================
# OUTPUT DIRECTORY SETUP
# =============================================================================

CTRL_REF_DIR <- file.path(TIMECOURSE_DIR, "plots", "ctrl_reference")
PANELS_DIR   <- file.path(CTRL_REF_DIR, "panels")
dir.create(PANELS_DIR, recursive = TRUE, showWarnings = FALSE)

cat("\n")
cat("================================================================================\n")
cat("SECTION 99: CONTROL TIMECOURSE REFERENCE FIGURES\n")
cat("================================================================================\n\n")
cat("Output directory:", CTRL_REF_DIR, "\n\n")

# =============================================================================
# READ EXISTING TABLES
# =============================================================================

cat("Reading existing output tables...\n")

global_summary <- read.table(file.path(TABLES_DIR, "64_global_methylation_summary.tsv"),
                             header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                             check.names = FALSE)
colnames(global_summary)[colnames(global_summary) == "5mC_frac"] <- "mc"
colnames(global_summary)[colnames(global_summary) == "5hmC_frac"] <- "hmc"
colnames(global_summary)[colnames(global_summary) == "modC_frac"] <- "modc"
colnames(global_summary)[colnames(global_summary) == "unmethylated_frac"] <- "unmethylated"
global_stats <- read.table(file.path(TABLES_DIR, "64_statistics.tsv"),
                           header = TRUE, sep = "\t", stringsAsFactors = FALSE)
coord_table <- read.table(file.path(TABLES_DIR, "coordinated_changes.tsv"),
                          header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ratio_all <- read.table(file.path(TABLES_DIR, "demethylation_ratio_all_genes.tsv"),
                        header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ratio_chromatin <- read.table(file.path(TABLES_DIR, "demethylation_ratio_by_chromatin_state.tsv"),
                              header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ratio_per_sample <- read.table(file.path(TABLES_DIR, "demethylation_ratio_per_sample.tsv"),
                               header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                               check.names = FALSE)

enrich_coord_bp <- tryCatch(
  read.table(file.path(TABLES_DIR, "enrichment_coord_dominant_go_bp.tsv"),
             header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = ""),
  error = function(e) { cat("  Warning: enrichment_coord_dominant_go_bp.tsv not found\n"); NULL })

enrich_decile_bp <- tryCatch(
  read.table(file.path(TABLES_DIR, "enrichment_delta_ratio_compare_go_bp.tsv"),
             header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = ""),
  error = function(e) { cat("  Warning: enrichment_delta_ratio_compare_go_bp.tsv not found\n"); NULL })

cat(sprintf("  global_summary: %d rows\n", nrow(global_summary)))
cat(sprintf("  coordinated_changes: %d rows\n", nrow(coord_table)))
cat(sprintf("  demethylation_ratio_all_genes: %d rows\n", nrow(ratio_all)))
cat("Tables loaded.\n\n")

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

parse_gene_ratio <- function(x) {
  parts <- strsplit(as.character(x), "/")
  sapply(parts, function(p) as.numeric(p[1]) / as.numeric(p[2]))
}

create_enrichment_dotplot <- function(enrich_df, n_show, title, subtitle = NULL) {
  if (is.null(enrich_df) || nrow(enrich_df) == 0) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No enrichment data") +
             theme_void() + labs(title = title))
  }
  top <- enrich_df %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = n_show) %>%
    dplyr::mutate(
      GeneRatioNum = parse_gene_ratio(GeneRatio),
      Description = stringr::str_wrap(Description, width = 45),
      Description = factor(Description, levels = rev(Description))
    )
  ggplot(top, aes(x = GeneRatioNum, y = Description, size = Count, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "#D7191C", high = "#2C7BB6", name = "Adjusted\np-value",
                         trans = "log10") +
    scale_size_continuous(name = "Gene count", range = c(3, 8)) +
    labs(title = title, subtitle = subtitle, x = "Gene Ratio", y = NULL) +
    theme_biomodal() +
    theme(axis.text.y = element_text(size = 9))
}

create_compare_enrichment_dotplot <- function(enrich_df, n_per_cluster, title, subtitle = NULL) {
  if (is.null(enrich_df) || nrow(enrich_df) == 0) {
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No enrichment data") +
             theme_void() + labs(title = title))
  }
  top <- enrich_df %>%
    dplyr::group_by(Cluster) %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = n_per_cluster) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      GeneRatioNum = parse_gene_ratio(GeneRatio),
      Description = stringr::str_wrap(Description, width = 40),
      Description = factor(Description, levels = rev(unique(Description)))
    )
  ggplot(top, aes(x = GeneRatioNum, y = Description, size = Count, color = p.adjust)) +
    geom_point() +
    facet_wrap(~Cluster, scales = "free_y") +
    scale_color_gradient(low = "#D7191C", high = "#2C7BB6", name = "Adjusted\np-value",
                         trans = "log10") +
    scale_size_continuous(name = "Gene count", range = c(3, 7)) +
    labs(title = title, subtitle = subtitle, x = "Gene Ratio", y = NULL) +
    theme_biomodal() +
    theme(axis.text.y = element_text(size = 8), strip.text = element_text(size = 10))
}

fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

save_panel <- function(plot, name, width, height) {
  save_multiformat_ggplot(plot, file.path(PANELS_DIR, name), width = width, height = height)
}

# =============================================================================
# FIGURE 1 PANELS
# =============================================================================

cat("================================================================================\n")
cat("FIGURE 1: Postnatal 5mC/5hmC Dynamics\n")
cat("================================================================================\n\n")

# ---- Panel 1A: Composition stacked bar ----------------------------------

cat("Panel 1A: Composition stacked bar...\n")

comp_data <- global_summary %>%
  dplyr::mutate(unmethylated = 1 - mc - hmc) %>%
  dplyr::group_by(timepoint) %>%
  dplyr::summarise(
    `5mC` = mean(mc), `5hmC` = mean(hmc), Unmethylated = mean(unmethylated),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(-timepoint, names_to = "Component", values_to = "Fraction") %>%
  dplyr::mutate(
    Component = factor(Component, levels = c("5mC", "5hmC", "Unmethylated")),
    timepoint = factor(timepoint, levels = c("P12", "P60"))
  )

p_1a <- ggplot(comp_data, aes(x = timepoint, y = Fraction, fill = Component)) +
  geom_bar(stat = "identity", width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", Fraction * 100)),
            position = position_stack(vjust = 0.5), size = 3.8, fontface = "bold") +
  scale_fill_manual(values = c("5mC" = "#E41A1C", "5hmC" = "#377EB8",
                                "Unmethylated" = "grey70"),
                    name = "CpG State") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(title = "CpG modification composition",
       subtitle = "Gene-body CpG fractions, mean across biological replicates",
       x = "Timepoint", y = "Fraction") +
  theme_biomodal() +
  theme(legend.position = "right")

save_panel(p_1a, "1a_composition_bar", 7, 7)

# ---- Panel 1B: Per-sample dotbar (5mC and 5hmC only) ---------------------

cat("Panel 1B: Per-sample dotbar...\n")

meth_long_b <- global_summary %>%
  tidyr::pivot_longer(cols = c(mc, hmc), names_to = "modality_key", values_to = "value") %>%
  dplyr::mutate(
    modality = factor(dplyr::recode(modality_key, mc = "5mC", hmc = "5hmC"),
                      levels = c("5mC", "5hmC")),
    timepoint = factor(timepoint, levels = c("P12", "P60"))
  )

cond_summary_b <- meth_long_b %>%
  dplyr::group_by(modality, timepoint) %>%
  dplyr::summarise(mean_val = mean(value), se_val = sd(value) / sqrt(dplyr::n()),
                   .groups = "drop")

zoom_layout <- function(mod) {
  vals <- meth_long_b$value[meth_long_b$modality == mod]
  summ <- cond_summary_b[cond_summary_b$modality == mod, ]
  lo <- min(vals, summ$mean_val - summ$se_val)
  hi <- max(vals, summ$mean_val + summ$se_val)
  pad <- 0.15 * (hi - lo)
  list(ylim = c(lo - pad, hi + 3 * pad), bracket_y = hi + pad, label_y = hi + 2 * pad)
}
zoom_ranges <- lapply(setNames(nm = c("5mC", "5hmC")), zoom_layout)

p_1b_list <- list()
for (mod in c("5mC", "5hmC")) {
  mod_data <- meth_long_b %>% dplyr::filter(modality == mod)
  mod_summary <- cond_summary_b %>% dplyr::filter(modality == mod)
  mod_stats <- global_stats %>% dplyr::filter(modality == mod)

  p_label <- sprintf("Welch %s\nlm (+ sex) %s",
                     fmt_p(mod_stats$welch_p), fmt_p(mod_stats$lm_timepoint_p))

  p_facet <- ggplot(mod_data, aes(x = timepoint, y = value)) +
    geom_bar(data = mod_summary, aes(x = timepoint, y = mean_val, fill = timepoint),
             stat = "identity", width = 0.6, alpha = 0.7) +
    geom_errorbar(data = mod_summary,
                  aes(x = timepoint, y = mean_val,
                      ymin = mean_val - se_val, ymax = mean_val + se_val),
                  width = 0.2, linewidth = 0.6) +
    geom_jitter(aes(shape = sex), width = 0.12, size = 3, alpha = 0.9) +
    annotate("text", x = 1.5, y = zoom_ranges[[mod]]$label_y,
             label = p_label, size = 3.2, fontface = "italic") +
    annotate("segment", x = 1, xend = 2,
             y = zoom_ranges[[mod]]$bracket_y,
             yend = zoom_ranges[[mod]]$bracket_y, linewidth = 0.4) +
    scale_fill_manual(values = COLORS$timepoint, guide = "none") +
    scale_shape_manual(values = c("Female" = 16, "Male" = 17), guide = "none") +
    coord_cartesian(ylim = zoom_ranges[[mod]]$ylim) +
    labs(title = mod, x = "", y = "Gene-body CpG fraction") +
    theme_biomodal() +
    theme(plot.title = element_text(size = 14, face = "bold"))

  p_1b_list[[mod]] <- p_facet
}

p_1b <- (p_1b_list[["5mC"]] | p_1b_list[["5hmC"]]) +
  plot_annotation(
    title = "Gene-body CpG methylation levels (P12 vs P60)",
    subtitle = "Bars = mean ± SE | Dots = samples (● = female, ▲ = male)",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                  plot.subtitle = element_text(hjust = 0.5, size = 9.5))
  )

save_panel(p_1b, "1b_global_dotbar", 10, 7)

# ---- Panels 1C/1D: Volcano plots ----------------------------------------

cat("Panels 1C/1D: Volcano plots...\n")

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

create_volcano_pub <- function(df, title, meth_type = "5mC") {
  key_genes <- select_key_genes(df)
  top_genes <- select_top_genes(df, TOP_N_LABEL)

  df$label <- ifelse(df$gene %in% c(key_genes, top_genes), df$gene, "")
  df$label_fontface <- ifelse(df$gene %in% key_genes, "bold", "plain")
  df$color_group <- dplyr::case_when(
    !df$significant ~ "Not Significant",
    df$mod_difference > 0 ~ "Higher at P60",
    TRUE ~ "Higher at P12"
  )
  df$neg_log10_q_capped <- pmin(df$neg_log10_q, 300)

  n_sig <- sum(df$significant)
  subtitle <- sprintf("%s significant genes (q < %.2f)", format(n_sig, big.mark = ","), Q_THRESHOLD)

  ggplot(df, aes(x = mod_difference * 100, y = neg_log10_q_capped)) +
    geom_point(aes(color = color_group), alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = -log10(Q_THRESHOLD), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40") +
    geom_text_repel(aes(label = label, fontface = label_fontface),
                    size = 3.5, max.overlaps = Inf,
                    box.padding = 0.5, segment.color = "grey50") +
    scale_color_manual(
      values = c("Higher at P60" = "#D7191C", "Higher at P12" = "#2C7BB6",
                 "Not Significant" = "grey70"),
      name = "Direction"
    ) +
    labs(title = title, subtitle = subtitle,
         x = sprintf("%s difference (P60 − P12, %%)", meth_type),
         y = expression(-log[10](q-value))) +
    theme_biomodal() +
    theme(legend.position = "bottom")
}

p_1c <- create_volcano_pub(mc_dmr, "Gene-body 5mC changes (P12 vs P60)", "5mC")
p_1d <- create_volcano_pub(hmc_dmr, "Gene-body 5hmC changes (P12 vs P60)", "5hmC")

save_panel(p_1c, "1c_volcano_mc", 10, 8)
save_panel(p_1d, "1d_volcano_hmc", 10, 8)

# ---- Panel 1E: Coordinated scatter --------------------------------------

cat("Panel 1E: Coordinated mC/hmC scatter...\n")

coord_table$label <- ""
coord_table$label[coord_table$gene %in% KEY_GENES_TIMECOURSE] <-
  coord_table$gene[coord_table$gene %in% KEY_GENES_TIMECOURSE]

n_total_coord <- nrow(coord_table)
q_tl <- sum(coord_table$mc_diff < 0 & coord_table$hmc_diff > 0)
q_tr <- sum(coord_table$mc_diff > 0 & coord_table$hmc_diff > 0)
q_bl <- sum(coord_table$mc_diff < 0 & coord_table$hmc_diff < 0)
q_br <- sum(coord_table$mc_diff > 0 & coord_table$hmc_diff < 0)
x_rng <- range(coord_table$mc_diff * 100)
y_rng <- range(coord_table$hmc_diff * 100)
x_pad <- diff(x_rng) * 0.05
y_pad <- diff(y_rng) * 0.05

p_1e <- ggplot(coord_table, aes(x = mc_diff * 100, y = hmc_diff * 100)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf,
           alpha = 0.08, fill = "#8E44AD") +
  geom_point(aes(color = coordinated_pattern), alpha = 0.6, size = 2) +
  geom_text_repel(aes(label = label), size = 4, max.overlaps = 15,
                  box.padding = 0.5, fontface = "bold") +
  scale_color_manual(values = c("TRUE" = "#8E44AD", "FALSE" = "grey60"),
                     labels = c("TRUE" = COORD_ARROW_LABEL, "FALSE" = "Other"),
                     name = "Pattern") +
  annotate("text", x = x_rng[1] + x_pad, y = y_rng[2] - y_pad,
           label = sprintf("mC↓/hmC↑\nn=%d (%.1f%%)", q_tl, 100 * q_tl / n_total_coord),
           hjust = 0, vjust = 1, size = 3.2, fontface = "bold", color = "#8E44AD") +
  annotate("text", x = x_rng[2] - x_pad, y = y_rng[2] - y_pad,
           label = sprintf("mC↑/hmC↑\nn=%d (%.1f%%)", q_tr, 100 * q_tr / n_total_coord),
           hjust = 1, vjust = 1, size = 3.2, fontface = "bold", color = "grey40") +
  annotate("text", x = x_rng[1] + x_pad, y = y_rng[1] + y_pad,
           label = sprintf("mC↓/hmC↓\nn=%d (%.1f%%)", q_bl, 100 * q_bl / n_total_coord),
           hjust = 0, vjust = 0, size = 3.2, fontface = "bold", color = "grey40") +
  annotate("text", x = x_rng[2] - x_pad, y = y_rng[1] + y_pad,
           label = sprintf("mC↑/hmC↓\nn=%d (%.1f%%)", q_br, 100 * q_br / n_total_coord),
           hjust = 1, vjust = 0, size = 3.2, fontface = "bold", color = "grey40") +
  labs(title = "Coordinated 5mC and 5hmC changes across postnatal development",
       subtitle = sprintf("%s genes significant in both marks | %.0f%% show %s",
                          format(n_total_coord, big.mark = ","),
                          100 * mean(coord_table$coordinated_pattern), COORD_ARROW_LABEL),
       x = "5mC Change (P60 − P12, %)",
       y = "5hmC Change (P60 − P12, %)") +
  theme_biomodal()

save_panel(p_1e, "1e_coordinated_scatter", 10, 9)

# ---- Panel 1F: Demethylation ratio violin --------------------------------

cat("Panel 1F: Demethylation ratio violin...\n")

ratio_long <- ratio_all %>%
  dplyr::select(gene, ratio_p12, ratio_p60) %>%
  tidyr::pivot_longer(cols = c(ratio_p12, ratio_p60),
                      names_to = "timepoint", values_to = "ratio") %>%
  dplyr::mutate(timepoint = factor(ifelse(timepoint == "ratio_p12", "P12", "P60"),
                                   levels = c("P12", "P60")))

wilcox_ratio <- wilcox.test(ratio_all$ratio_p12, ratio_all$ratio_p60, paired = TRUE)
cd_ratio <- (sum(ratio_all$ratio_p12 > ratio_all$ratio_p60) -
               sum(ratio_all$ratio_p12 < ratio_all$ratio_p60)) / nrow(ratio_all)

p_1f <- ggplot(ratio_long, aes(x = timepoint, y = ratio, fill = timepoint)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  scale_fill_manual(values = COLORS$timepoint) +
  annotate("text", x = 1.5, y = max(ratio_long$ratio, na.rm = TRUE) * 0.98,
           label = sprintf("Wilcoxon signed-rank\n%s\nCliff's delta = %.3f",
                           fmt_p(wilcox_ratio$p.value), cd_ratio),
           size = 3.5, hjust = 0.5) +
  labs(title = "5hmC/(5mC+5hmC) ratio across postnatal development",
       subtitle = sprintf("%s genes | Paired comparison (P12 vs P60)",
                          format(nrow(ratio_all), big.mark = ",")),
       x = "Timepoint", y = "5hmC / (5mC + 5hmC) ratio") +
  theme_biomodal() +
  theme(legend.position = "none")

save_panel(p_1f, "1f_ratio_violin", 8, 8)

# ---- Panel 1G: Delta-ratio histogram ------------------------------------

cat("Panel 1G: Delta-ratio histogram...\n")

ratio_all$delta_sign <- ifelse(ratio_all$delta_ratio < 0, "Decreased", "Increased")
pct_inc <- 100 * mean(ratio_all$delta_ratio > 0, na.rm = TRUE)
pct_dec <- 100 * mean(ratio_all$delta_ratio < 0, na.rm = TRUE)
med_delta <- median(ratio_all$delta_ratio, na.rm = TRUE)

p_1g <- ggplot(ratio_all, aes(x = delta_ratio, fill = delta_sign)) +
  geom_histogram(bins = 100, color = "black", linewidth = 0.2, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  geom_vline(xintercept = med_delta, linetype = "dotted", color = "grey30", linewidth = 0.6) +
  scale_fill_manual(values = c("Decreased" = "#B2182B", "Increased" = "#2166AC"),
                    name = "Direction") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.5,
           label = sprintf("%.1f%% decreased | %.1f%% increased\nMedian = %.4f",
                           pct_dec, pct_inc, med_delta)) +
  labs(title = "Postnatal shift in 5hmC/(5mC+5hmC)",
       subtitle = "Positive = higher ratio at P60 (more hmC relative to total modified C)",
       x = expression(Delta ~ "ratio (P60 − P12)"),
       y = "Number of genes") +
  theme_biomodal()

save_panel(p_1g, "1g_delta_ratio_histogram", 10, 7)

# ---- Panel 1H: Top 10 coordinated genes --------------------------------

cat("Panel 1H: Top 10 coordinated genes...\n")

top10_coord <- coord_table %>%
  dplyr::filter(coordinated_pattern) %>%
  dplyr::arrange(dplyr::desc(combined_effect)) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::mutate(gene = factor(gene, levels = rev(gene)))

top10_long <- top10_coord %>%
  dplyr::select(gene, mc_diff, hmc_diff) %>%
  tidyr::pivot_longer(cols = c(mc_diff, hmc_diff), names_to = "type", values_to = "change") %>%
  dplyr::mutate(type = ifelse(type == "mc_diff", "5mC", "5hmC"),
                change_pct = change * 100)

p_1h <- ggplot(top10_long, aes(x = gene, y = change_pct, fill = type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "black") +
  scale_fill_manual(values = COLORS$methylation, name = "Modification") +
  coord_flip() +
  labs(title = "Top genes with coordinated mC decrease / hmC increase",
       subtitle = "Ranked by |mC change| + |hmC change| (P60 vs P12)",
       x = "", y = "Change (P60 − P12, %)") +
  theme_biomodal()

save_panel(p_1h, "1h_top_coordinated_genes", 10, 7)

# =============================================================================
# FIGURE 2 PANELS
# =============================================================================

cat("\n================================================================================\n")
cat("FIGURE 2: Genomic Context\n")
cat("================================================================================\n\n")

# ---- Panel 2A: DMR counts by region ------------------------------------

cat("Panel 2A: DMR counts by region...\n")

region_stats <- data.frame(
  Region = character(), Significant = integer(), Percentage = numeric(),
  stringsAsFactors = FALSE
)
for (region in names(region_dmrs)) {
  region_stats <- rbind(region_stats, data.frame(
    Region = region,
    Significant = sum(region_dmrs[[region]]$significant),
    Percentage = 100 * sum(region_dmrs[[region]]$significant) / nrow(region_dmrs[[region]])
  ))
}
region_stats <- region_stats %>%
  dplyr::mutate(Region = factor(Region, levels = Region[order(Significant, decreasing = TRUE)]))

p_2a <- ggplot(region_stats, aes(x = Region, y = Significant, fill = Region)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%s\n(%.1f%%)", format(Significant, big.mark = ","), Percentage)),
            vjust = -0.3, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Significant 5mC DMRs by genomic region",
       subtitle = sprintf("P12 vs P60 | q < %.2f | CG context", Q_THRESHOLD),
       x = "", y = "Number of Significant DMRs") +
  theme_biomodal() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

save_panel(p_2a, "2a_dmr_by_region", 10, 7)

# ---- Panel 2B: Direction comparison ------------------------------------

cat("Panel 2B: Direction comparison...\n")

mc_sig_n <- sum(mc_dmr$significant)
hmc_sig_n <- sum(hmc_dmr$significant)

direction_data <- data.frame(
  Modification = c("5mC", "5mC", "5hmC", "5hmC"),
  Direction = c("Higher at P60", "Higher at P12", "Higher at P60", "Higher at P12"),
  Count = c(sum(mc_dmr$significant & mc_dmr$direction == "Hypermethylated"),
            sum(mc_dmr$significant & mc_dmr$direction == "Hypomethylated"),
            sum(hmc_dmr$significant & hmc_dmr$direction == "Hypermethylated"),
            sum(hmc_dmr$significant & hmc_dmr$direction == "Hypomethylated")),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    Total = ifelse(Modification == "5mC", mc_sig_n, hmc_sig_n),
    Percentage = 100 * Count / Total,
    Modification = factor(Modification, levels = c("5mC", "5hmC")),
    Direction = factor(Direction, levels = c("Higher at P60", "Higher at P12"))
  )

p_2b <- ggplot(direction_data, aes(x = Modification, y = Percentage, fill = Direction)) +
  geom_bar(stat = "identity", position = "dodge", color = "black", linewidth = 0.5, width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%s)", Percentage, format(Count, big.mark = ","))),
            position = position_dodge(width = 0.7), vjust = -0.3, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("Higher at P60" = "#D7191C", "Higher at P12" = "#2C7BB6"),
                    name = "Direction") +
  scale_y_continuous(limits = c(0, 105), expand = c(0, 0)) +
  labs(title = "Direction of postnatal methylation changes",
       subtitle = sprintf("5mC: %s significant | 5hmC: %s significant",
                          format(mc_sig_n, big.mark = ","), format(hmc_sig_n, big.mark = ",")),
       x = "Methylation Type", y = "Percentage of Significant DMRs (%)") +
  theme_biomodal(base_size = 14) +
  theme(legend.position = "right",
        axis.text.x = element_text(size = 14, face = "bold"))

save_panel(p_2b, "2b_direction_comparison", 10, 8)

# ---- Panel 2C: Delta-ratio by chromatin state ---------------------------

cat("Panel 2C: Delta-ratio by chromatin state...\n")

ratio_all$chromatin_state <- factor(ratio_all$chromatin_state, levels = CHROMATIN_STATE_ORDER)

state_tests <- ratio_chromatin %>%
  dplyr::mutate(
    sig_label = dplyr::case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    ),
    chromatin_state = factor(chromatin_state, levels = CHROMATIN_STATE_ORDER)
  )

y_max_f <- max(ratio_all$delta_ratio, na.rm = TRUE)

p_2c <- ggplot(ratio_all, aes(x = chromatin_state, y = delta_ratio, fill = chromatin_state)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.6) +
  scale_fill_manual(values = CHROMATIN_STATE_COLORS) +
  geom_text(data = state_tests,
            aes(x = chromatin_state, y = y_max_f * 1.05, label = sig_label),
            size = 5, vjust = 0) +
  geom_text(data = state_tests,
            aes(x = chromatin_state, y = -Inf,
                label = sprintf("n=%s", format(n, big.mark = ","))),
            vjust = -0.3, size = 2.8) +
  labs(title = "Postnatal 5hmC/(5mC+5hmC) shift by chromatin state",
       subtitle = "Wilcoxon vs 0 (BH-corrected): *** p<0.001, ** p<0.01, * p<0.05",
       x = "Chromatin State (early-timepoint ChIP peaks)",
       y = expression(Delta ~ "ratio (P60 − P12)")) +
  theme_biomodal() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))

save_panel(p_2c, "2c_delta_ratio_chromatin_state", 12, 9)

# ---- Panel 2D: Top 30 genes lollipop ------------------------------------

cat("Panel 2D: Top 30 genes lollipop...\n")

top30 <- ratio_all %>%
  dplyr::arrange(dplyr::desc(delta_ratio)) %>%
  dplyr::slice_head(n = 30) %>%
  dplyr::mutate(
    is_key = gene %in% KEY_GENES_TIMECOURSE,
    gene_label = factor(gene, levels = rev(gene)),
    chromatin_state = factor(chromatin_state, levels = CHROMATIN_STATE_ORDER)
  )

level_order <- levels(top30$gene_label)
is_key_ordered <- top30$is_key[match(level_order, top30$gene)]
y_face  <- ifelse(is_key_ordered, "bold", "plain")
y_color <- ifelse(is_key_ordered, "red", "black")

p_2d <- ggplot(top30, aes(x = delta_ratio, y = gene_label, color = chromatin_state)) +
  geom_segment(aes(x = 0, xend = delta_ratio, y = gene_label, yend = gene_label),
               linewidth = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = CHROMATIN_STATE_COLORS, name = "Chromatin State") +
  labs(title = "Top 30 genes with largest postnatal 5hmC/(5mC+5hmC) increase",
       subtitle = "Red labels = top coordinated-pattern genes",
       x = expression(Delta ~ "ratio (P60 − P12)"), y = NULL) +
  theme_biomodal() +
  theme(axis.text.y = element_text(face = y_face, color = y_color, size = 9))

save_panel(p_2d, "2d_top30_genes_lollipop", 10, 10)

# ---- Panel 2E: GO BP dotplot for coordinated genes ----------------------

cat("Panel 2E: GO BP enrichment for coordinated genes...\n")

p_2e <- create_enrichment_dotplot(
  enrich_coord_bp, n_show = 15,
  title = "Biological processes enriched in mC-down / hmC-up genes",
  subtitle = sprintf("%s coordinated genes",
                     format(sum(coord_table$coordinated_pattern), big.mark = ","))
)

save_panel(p_2e, "2e_enrichment_coordinated_go_bp", 10, 10)

# ---- Panel 2F: CompareCluster D10 vs D1 --------------------------------

cat("Panel 2F: CompareCluster D10 vs D1...\n")

p_2f <- create_compare_enrichment_dotplot(
  enrich_decile_bp, n_per_cluster = 10,
  title = "GO biological process: highest vs lowest 5hmC conversion decile",
  subtitle = "D10 (most increased ratio) vs D1 (most decreased ratio)"
)

save_panel(p_2f, "2f_enrichment_decile_compare", 14, 10)

# =============================================================================
# SUPPLEMENTARY FIGURE PANELS
# =============================================================================

cat("\n================================================================================\n")
cat("SUPPLEMENTARY FIGURE S1: QC and Supporting Detail\n")
cat("================================================================================\n\n")

# ---- Panel S1A: 5mC correlation heatmap ---------------------------------

cat("Panel S1A: 5mC correlation heatmap...\n")

corr_data <- bioqc$correlation_data
mc_idx <- which(corr_data$methylation_type == "5mC")
hmc_idx <- which(corr_data$methylation_type == "5hmC")

mc_corr_mat <- corr_data$correlation_matrix$data[[mc_idx]]
hmc_corr_mat <- corr_data$correlation_matrix$data[[hmc_idx]]
sample_names <- corr_data$correlation_matrix$index[[mc_idx]]
sample_names_short <- SAMPLES$short_name[match(sample_names, SAMPLES$sample_id)]

n_samples <- length(sample_names)
for (i in 1:n_samples) {
  for (j in 1:n_samples) {
    if (is.na(mc_corr_mat[i, j]) && !is.na(mc_corr_mat[j, i]))
      mc_corr_mat[i, j] <- mc_corr_mat[j, i]
    if (is.na(hmc_corr_mat[i, j]) && !is.na(hmc_corr_mat[j, i]))
      hmc_corr_mat[i, j] <- hmc_corr_mat[j, i]
  }
}
rownames(mc_corr_mat) <- colnames(mc_corr_mat) <- sample_names_short
rownames(hmc_corr_mat) <- colnames(hmc_corr_mat) <- sample_names_short

timepoint_lookup <- SAMPLES$timepoint[match(sample_names, SAMPLES$sample_id)]
sex_lookup <- SAMPLES$sex[match(sample_names, SAMPLES$sample_id)]

annotation_df <- data.frame(
  Timepoint = timepoint_lookup,
  Sex = sex_lookup,
  row.names = sample_names_short
)
annotation_colors <- list(Timepoint = COLORS$timepoint, Sex = COLORS$sex)

save_multiformat_pheatmap(
  quote(pheatmap(
    mc_corr_mat,
    main = "5mC sample correlation (all CpGs)",
    display_numbers = TRUE, number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Blues"))(100),
    breaks = seq(0.5, 1, length.out = 101),
    cluster_rows = FALSE, cluster_cols = FALSE,
    annotation_row = annotation_df, annotation_colors = annotation_colors,
    fontsize = 12, fontsize_number = 10
  )),
  file.path(PANELS_DIR, "s1a_mc_correlation_heatmap"),
  width = 8, height = 7
)

# ---- Panel S1B: 5hmC correlation heatmap --------------------------------

cat("Panel S1B: 5hmC correlation heatmap...\n")

save_multiformat_pheatmap(
  quote(pheatmap(
    hmc_corr_mat,
    main = "5hmC sample correlation (all CpGs)",
    display_numbers = TRUE, number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Greens"))(100),
    breaks = seq(0.3, 1, length.out = 101),
    cluster_rows = FALSE, cluster_cols = FALSE,
    annotation_row = annotation_df, annotation_colors = annotation_colors,
    fontsize = 12, fontsize_number = 10
  )),
  file.path(PANELS_DIR, "s1b_hmc_correlation_heatmap"),
  width = 8, height = 7
)

# ---- Panel S1C: Within/between correlation comparison -------------------

cat("Panel S1C: Correlation comparison...\n")

p12_samples <- sample_names_short[timepoint_lookup == "P12"]
p60_samples <- sample_names_short[timepoint_lookup == "P60"]

corr_rows <- list()
for (mod_type in c("5mC", "5hmC")) {
  mat <- if (mod_type == "5mC") mc_corr_mat else hmc_corr_mat
  if (length(p12_samples) >= 2) {
    for (pair in combn(p12_samples, 2, simplify = FALSE)) {
      corr_rows[[length(corr_rows) + 1]] <- data.frame(
        Type = mod_type, Comparison = paste(pair[1], "vs", pair[2]),
        Correlation = mat[pair[1], pair[2]], Group = "Within-P12",
        stringsAsFactors = FALSE)
    }
  }
  if (length(p60_samples) >= 2) {
    for (pair in combn(p60_samples, 2, simplify = FALSE)) {
      corr_rows[[length(corr_rows) + 1]] <- data.frame(
        Type = mod_type, Comparison = paste(pair[1], "vs", pair[2]),
        Correlation = mat[pair[1], pair[2]], Group = "Within-P60",
        stringsAsFactors = FALSE)
    }
  }
  for (s_p12 in p12_samples) {
    for (s_p60 in p60_samples) {
      corr_rows[[length(corr_rows) + 1]] <- data.frame(
        Type = mod_type, Comparison = paste(s_p12, "vs", s_p60),
        Correlation = mat[s_p12, s_p60], Group = "Between",
        stringsAsFactors = FALSE)
    }
  }
}
corr_summary <- do.call(rbind, corr_rows)

p_s1c <- ggplot(corr_summary, aes(x = Comparison, y = Correlation, fill = Type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = c(0.5, 0.75), linetype = "dashed", color = "grey50", alpha = 0.5) +
  scale_fill_manual(values = COLORS$methylation) +
  facet_wrap(~Group, scales = "free_x") +
  labs(title = "Sample correlations (P12 vs P60)",
       subtitle = sprintf("%d samples — within-timepoint vs between-timepoint (all CpGs)",
                          n_samples),
       x = "", y = "Pearson Correlation") +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

save_panel(p_s1c, "s1c_correlation_comparison", 16, 7)

# ---- Panel S1D: Effect size distributions --------------------------------

cat("Panel S1D: Effect size distributions...\n")

effect_subtitle <- function(df, sign_dominant) {
  sig_diff <- df$mod_difference[df$significant]
  dom_diff <- sig_diff[sign(sig_diff) == sign_dominant]
  sprintf("Net mean: %+.2f%% (all %d sig.) | %s-only: %+.2f%% (n=%d, %.0f%%)",
          mean(sig_diff) * 100, length(sig_diff),
          if (sign_dominant > 0) "Increase" else "Decrease",
          mean(dom_diff) * 100, length(dom_diff),
          100 * length(dom_diff) / length(sig_diff))
}

p_hist_mc <- ggplot(mc_dmr, aes(x = mod_difference * 100, fill = significant)) +
  geom_histogram(bins = 50, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey70"),
                    labels = c("TRUE" = "Significant", "FALSE" = "Not Significant"), name = "") +
  labs(title = "5mC effect size distribution",
       subtitle = effect_subtitle(mc_dmr, COORD_MC_SIGN),
       x = "5mC Change (P60 − P12, %)", y = "Count") +
  theme_biomodal()

p_hist_hmc <- ggplot(hmc_dmr, aes(x = mod_difference * 100, fill = significant)) +
  geom_histogram(bins = 50, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("TRUE" = "#377EB8", "FALSE" = "grey70"),
                    labels = c("TRUE" = "Significant", "FALSE" = "Not Significant"), name = "") +
  labs(title = "5hmC effect size distribution",
       subtitle = effect_subtitle(hmc_dmr, COORD_HMC_SIGN),
       x = "5hmC Change (P60 − P12, %)", y = "Count") +
  theme_biomodal()

violin_data <- data.frame(
  Type = c(rep("5mC", sum(mc_dmr$significant)), rep("5hmC", sum(hmc_dmr$significant))),
  Change = c(mc_dmr$mod_difference[mc_dmr$significant] * 100,
             hmc_dmr$mod_difference[hmc_dmr$significant] * 100)
)

p_violin_eff <- ggplot(violin_data, aes(x = Type, y = Change, fill = Type)) +
  geom_violin(alpha = 0.7, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_fill_manual(values = COLORS$methylation) +
  labs(title = "Effect size comparison: 5mC vs 5hmC",
       subtitle = "Positive = higher at P60 | Quartile lines shown",
       x = "", y = "Change (P60 − P12, %)") +
  theme_biomodal() +
  theme(legend.position = "none")

p_s1d <- (p_hist_mc | p_hist_hmc) / p_violin_eff +
  plot_annotation(
    title = "Effect size distributions (P12 vs P60)",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
  )

save_panel(p_s1d, "s1d_effect_size_distributions", 14, 12)

# ---- Panel S1E: Venn diagram -------------------------------------------

cat("Panel S1E: Venn diagram...\n")

mc_genes <- mc_dmr$gene[mc_dmr$significant]
hmc_genes <- hmc_dmr$gene[hmc_dmr$significant]

venn_list <- list("5mC Significant" = mc_genes, "5hmC Significant" = hmc_genes)

p_s1e <- ggVennDiagram(venn_list, label_alpha = 0) +
  scale_fill_gradient(low = "white", high = "#4DBBD5") +
  labs(title = "Overlap of significant 5mC and 5hmC genes",
       subtitle = sprintf("5mC: %s | 5hmC: %s | Both: %s",
                          format(length(mc_genes), big.mark = ","),
                          format(length(hmc_genes), big.mark = ","),
                          format(length(intersect(mc_genes, hmc_genes)), big.mark = ","))) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

save_panel(p_s1e, "s1e_venn_overlap", 8, 7)

# ---- Panel S1F: Per-sample ratio distributions --------------------------

cat("Panel S1F: Per-sample ratio distributions...\n")

ratio_cols <- grep("^ratio_", colnames(ratio_per_sample), value = TRUE)
ratio_cols <- setdiff(ratio_cols, c("ratio_p12_avg", "ratio_p60_avg"))

per_sample_ratio_long <- ratio_per_sample %>%
  dplyr::select(gene, dplyr::all_of(ratio_cols)) %>%
  tidyr::pivot_longer(-gene, names_to = "sample_key", values_to = "ratio") %>%
  dplyr::mutate(short_name = sub("^ratio_", "", sample_key))

per_sample_ratio_long <- per_sample_ratio_long %>%
  dplyr::left_join(
    SAMPLES %>% dplyr::select(short_name, timepoint),
    by = "short_name"
  ) %>%
  dplyr::filter(!is.na(timepoint)) %>%
  dplyr::mutate(short_name = factor(short_name, levels = SAMPLES$short_name))

sample_meds <- per_sample_ratio_long %>%
  dplyr::group_by(short_name, timepoint) %>%
  dplyr::summarise(median_ratio = median(ratio, na.rm = TRUE), .groups = "drop")

p_s1f <- ggplot(per_sample_ratio_long, aes(x = short_name, y = ratio, fill = timepoint)) +
  geom_violin(alpha = 0.6, width = 0.8) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", alpha = 0.8) +
  scale_fill_manual(values = COLORS$timepoint) +
  geom_text(data = sample_meds,
            aes(x = short_name, y = -Inf, label = sprintf("%.4f", median_ratio)),
            vjust = -0.3, size = 2.8, inherit.aes = FALSE) +
  labs(title = "Per-sample 5hmC/(5mC+5hmC) ratio distributions",
       subtitle = sprintf("%s genes per sample",
                          format(length(unique(per_sample_ratio_long$gene)), big.mark = ",")),
       x = "Sample", y = "5hmC / (5mC + 5hmC) ratio") +
  theme_biomodal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1))

save_panel(p_s1f, "s1f_per_sample_ratio", 10, 8)

# =============================================================================
# NEW PANELS
# =============================================================================

cat("\n================================================================================\n")
cat("NEW PANELS\n")
cat("================================================================================\n\n")

# ---- Per-chromosome coordinated gene count ------------------------------

cat("New panel: Per-chromosome coordinated gene count...\n")

coord_genes <- coord_table$gene[coord_table$coordinated_pattern]
chr_data <- ratio_all %>%
  dplyr::filter(!is.na(chr)) %>%
  dplyr::mutate(is_coordinated = gene %in% coord_genes,
                chr_label = sub("^chr", "", chr))

valid_chrs <- c(as.character(1:19), "X")
chr_data <- chr_data %>% dplyr::filter(chr_label %in% valid_chrs)
chr_data$chr_label <- factor(chr_data$chr_label, levels = valid_chrs)

chr_counts <- chr_data %>%
  dplyr::group_by(chr_label) %>%
  dplyr::summarise(total = dplyr::n(), coordinated = sum(is_coordinated),
                   pct = 100 * coordinated / total, .groups = "drop")

p_chr <- ggplot(chr_counts, aes(x = chr_label)) +
  geom_bar(aes(y = total), stat = "identity", fill = "grey80", color = "grey50",
           width = 0.8, alpha = 0.6) +
  geom_bar(aes(y = coordinated), stat = "identity", fill = "#8E44AD", color = "#6C3483",
           width = 0.8, alpha = 0.8) +
  geom_text(aes(y = coordinated, label = sprintf("%.0f%%", pct)),
            vjust = -0.3, size = 2.8, color = "#6C3483") +
  labs(title = "Coordinated mC-down / hmC-up genes are genome-wide",
       subtitle = sprintf("Purple = coordinated genes (%s of %s tested) | Grey = all tested genes",
                          format(sum(chr_counts$coordinated), big.mark = ","),
                          format(sum(chr_counts$total), big.mark = ",")),
       x = "Chromosome", y = "Number of genes") +
  theme_biomodal() +
  theme(panel.grid.major.x = element_blank())

save_panel(p_chr, "new_per_chromosome_coordinated", 12, 6)

# ---- mC loss vs hmC gain stoichiometry scatter --------------------------

cat("New panel: mC loss vs hmC gain stoichiometry scatter...\n")

stoich_data <- coord_table %>%
  dplyr::filter(coordinated_pattern) %>%
  dplyr::mutate(mc_loss_pct = abs(mc_diff) * 100,
                hmc_gain_pct = hmc_diff * 100,
                is_key = gene %in% KEY_GENES_TIMECOURSE,
                label = ifelse(is_key, gene, ""))

rho_stoich <- cor.test(stoich_data$mc_loss_pct, stoich_data$hmc_gain_pct, method = "spearman")

p_stoich <- ggplot(stoich_data, aes(x = mc_loss_pct, y = hmc_gain_pct)) +
  geom_point(alpha = 0.25, size = 1.5, color = "#8E44AD") +
  geom_density_2d(color = "grey30", linewidth = 0.3, bins = 8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
  geom_point(data = dplyr::filter(stoich_data, is_key),
             color = "#D7191C", size = 3) +
  geom_text_repel(aes(label = label), size = 3.5, max.overlaps = 20,
                  fontface = "bold", color = "#D7191C") +
  annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5, size = 4,
           label = sprintf("Spearman rho = %.3f\n%s\nn = %s genes",
                           rho_stoich$estimate, fmt_p(rho_stoich$p.value),
                           format(nrow(stoich_data), big.mark = ","))) +
  labs(title = "5mC loss versus 5hmC gain per gene",
       subtitle = "Dashed line = 1:1 stoichiometry | Coordinated mC-down/hmC-up genes only",
       x = "|5mC decrease| (P60 vs P12, %)",
       y = "5hmC increase (P60 vs P12, %)") +
  theme_biomodal()

save_panel(p_stoich, "new_stoichiometry_scatter", 9, 9)

# =============================================================================
# COMPOSITE FIGURES
# =============================================================================

cat("\n================================================================================\n")
cat("COMPOSING MULTI-PANEL FIGURES\n")
cat("================================================================================\n\n")

# ---- Figure 1 -----------------------------------------------------------

cat("Composing Figure 1...\n")

fig1 <- (p_1a | p_1b) /
  (p_1c | p_1d) /
  (p_1e | p_1f) /
  (p_1g | p_1h) +
  plot_layout(heights = c(1, 1.2, 1.2, 1)) +
  plot_annotation(
    tag_levels = "A",
    title = "Postnatal 5mC and 5hmC dynamics in mouse cerebellar granule neurons",
    subtitle = "P12 (postnatal day 12) to P60 (adult) | duet evoC CG gene-body methylation",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      plot.subtitle = element_text(hjust = 0.5, size = 13, color = "grey30")
    )
  )

save_multiformat_ggplot(fig1, file.path(CTRL_REF_DIR, "figure_1_postnatal_dynamics"),
                        width = 20, height = 26)

# ---- Figure 2 -----------------------------------------------------------

cat("Composing Figure 2...\n")

fig2 <- (p_2a | p_2b) /
  (p_2c | p_2d) /
  (p_2e | p_2f) +
  plot_layout(heights = c(1, 1.2, 1.2)) +
  plot_annotation(
    tag_levels = "A",
    title = "Genomic context of postnatal mC-to-hmC conversion",
    subtitle = "Chromatin state annotation from early-timepoint (P12) ChIP peaks",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      plot.subtitle = element_text(hjust = 0.5, size = 13, color = "grey30")
    )
  )

save_multiformat_ggplot(fig2, file.path(CTRL_REF_DIR, "figure_2_genomic_context"),
                        width = 20, height = 24)

# ---- Supplementary Figure S1 -------------------------------------------

cat("Composing Supplementary Figure S1...\n")

p_s1a_grob <- wrap_elements(pheatmap(
  mc_corr_mat, main = "5mC sample correlation (all CpGs)",
  display_numbers = TRUE, number_format = "%.2f",
  color = colorRampPalette(brewer.pal(9, "Blues"))(100),
  breaks = seq(0.5, 1, length.out = 101),
  cluster_rows = FALSE, cluster_cols = FALSE,
  annotation_row = annotation_df, annotation_colors = annotation_colors,
  fontsize = 10, fontsize_number = 8, silent = TRUE
)$gtable)

p_s1b_grob <- wrap_elements(pheatmap(
  hmc_corr_mat, main = "5hmC sample correlation (all CpGs)",
  display_numbers = TRUE, number_format = "%.2f",
  color = colorRampPalette(brewer.pal(9, "Greens"))(100),
  breaks = seq(0.3, 1, length.out = 101),
  cluster_rows = FALSE, cluster_cols = FALSE,
  annotation_row = annotation_df, annotation_colors = annotation_colors,
  fontsize = 10, fontsize_number = 8, silent = TRUE
)$gtable)

fig_s1 <- (p_s1a_grob | p_s1b_grob) /
  p_s1c /
  (p_s1d | p_s1e) /
  p_s1f +
  plot_layout(heights = c(1, 0.8, 1.5, 1)) +
  plot_annotation(
    tag_levels = "A",
    title = "Supplementary: QC and supporting detail",
    subtitle = "P12 vs P60 control timecourse (n = 4 per timepoint)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      plot.subtitle = element_text(hjust = 0.5, size = 13, color = "grey30")
    )
  )

save_multiformat_ggplot(fig_s1, file.path(CTRL_REF_DIR, "figure_s1_qc_supporting"),
                        width = 20, height = 30)

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("SECTION 99 COMPLETE\n")
cat("================================================================================\n\n")

cat("Composite figures:\n")
cat(sprintf("  Figure 1: %s/figure_1_postnatal_dynamics/\n", CTRL_REF_DIR))
cat(sprintf("  Figure 2: %s/figure_2_genomic_context/\n", CTRL_REF_DIR))
cat(sprintf("  Figure S1: %s/figure_s1_qc_supporting/\n", CTRL_REF_DIR))

panel_dirs <- list.dirs(PANELS_DIR, recursive = FALSE, full.names = FALSE)
cat(sprintf("\nIndividual panels (%d):\n", length(panel_dirs)))
for (d in sort(panel_dirs)) cat(sprintf("  %s/\n", d))

cat(sprintf("\nNew analysis panels:\n"))
cat("  new_per_chromosome_coordinated: coordinated mC-down/hmC-up count per chromosome\n")
cat("  new_stoichiometry_scatter: |mC loss| vs hmC gain with 1:1 reference line\n")

cat("\n=== Section 99 complete ===\n")
