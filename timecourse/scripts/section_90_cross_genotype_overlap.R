# timecourse/scripts/section_90_cross_genotype_overlap.R
# Section 90: Genes that change from P12 to P60 in one genotype and not the other
#
# Each gene gets one class per definition: Mutant-unique, Control-unique, Shared or Neither.
#   coord_class     member = significant in both marks with mC down and hmC up
#   any_sig_class   member = significant in mC or hmC, in either direction
#   opposite_class  member = significant in both marks with mC up and hmC down
#
# Gene universe: genes in demethylation_ratio_all_genes.tsv for both genotypes.
#
# Run from the repo root (needs sections 05 and 22 for ctrl and mut):
#   Rscript timecourse/scripts/section_90_cross_genotype_overlap.R

GENOTYPE <- "cross"
source("timecourse/scripts/_timecourse_config.R")

SEC90_DIR <- file.path(OUTPUT_DIR, "90_cross_genotype_overlap")
TOP_N_GENES <- 20

cat("================================================================================\n")
cat("SECTION 90: CROSS-GENOTYPE TIMECOURSE OVERLAP\n")
cat("================================================================================\n\n")

# =============================================================================
# BUILD THE GENE TABLE
# =============================================================================

cat("Loading per-genotype tables...\n")
ctrl <- load_genotype_summary("ctrl")
mut  <- load_genotype_summary("mut")

genes_in_both <- intersect(ctrl$all_genes$gene, mut$all_genes$gene)
cat(sprintf("\nUniverse: %d genes in both genotypes (%d in ctrl only, %d in mut only, both excluded)\n",
            length(genes_in_both),
            length(setdiff(ctrl$all_genes$gene, mut$all_genes$gene)),
            length(setdiff(mut$all_genes$gene, ctrl$all_genes$gene))))

genotype_columns <- function(summary, prefix) {
  summary$all_genes %>%
    dplyr::filter(gene %in% genes_in_both) %>%
    dplyr::transmute(
      gene, chr, start, end,
      mc_diff, mc_q, mc_sig, hmc_diff, hmc_q, hmc_sig,
      dmr_status, chromatin_state,
      coord_dominant = gene %in% summary$coord_dominant_genes,
      coord_opposite = gene %in% summary$coord_opposite_genes,
      any_sig = mc_sig | hmc_sig
    ) %>%
    dplyr::rename_with(~ paste0(prefix, "_", .x), -gene)
}

classify_membership <- function(in_mut, in_ctrl) {
  dplyr::case_when(
    in_mut & in_ctrl ~ "Shared",
    in_mut           ~ "Mutant-unique",
    in_ctrl          ~ "Control-unique",
    TRUE             ~ "Neither"
  )
}

cross <- dplyr::inner_join(genotype_columns(ctrl, "ctrl"), genotype_columns(mut, "mut"),
                           by = "gene") %>%
  dplyr::mutate(
    coord_class    = classify_membership(mut_coord_dominant, ctrl_coord_dominant),
    any_sig_class  = classify_membership(mut_any_sig, ctrl_any_sig),
    opposite_class = classify_membership(mut_coord_opposite, ctrl_coord_opposite),
    gene_length = mut_end - mut_start,
    same_coordinates = ctrl_chr == mut_chr & ctrl_start == mut_start & ctrl_end == mut_end,
    mut_combined_effect = abs(mut_mc_diff) + abs(mut_hmc_diff),
    ctrl_combined_effect = abs(ctrl_mc_diff) + abs(ctrl_hmc_diff)
  ) %>%
  dplyr::arrange(dplyr::desc(mut_combined_effect))

stopifnot(nrow(cross) == length(genes_in_both))
cat(sprintf("Genes with different coordinates in ctrl and mut: %d\n", sum(!cross$same_coordinates)))

mut_unique_coord <- cross %>% dplyr::filter(coord_class == "Mutant-unique")
mut_unique_any   <- cross %>% dplyr::filter(any_sig_class == "Mutant-unique")

cat("\nHeadline counts:\n")
cat(sprintf("  Mutant-unique, mC down / hmC up (coord_class): %d\n", nrow(mut_unique_coord)))
cat(sprintf("  Mutant-unique, any significant DMR, none in control (any_sig_class): %d\n",
            nrow(mut_unique_any)))

write.table(cross, file.path(TABLES_DIR, "90_cross_genotype_gene_table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mut_unique_coord, file.path(TABLES_DIR, "90_mutant_unique_coordinated_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mut_unique_any, file.path(TABLES_DIR, "90_mutant_unique_any_sig_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# OVERLAP COUNTS
# =============================================================================

membership_sets <- function(prefix) {
  column <- function(name) cross[[paste0(prefix, "_", name)]]
  list(
    "5mC significant"  = column("mc_sig"),
    "5hmC significant" = column("hmc_sig"),
    "5mC decreased"    = column("mc_sig") & column("mc_diff") < 0,
    "5mC increased"    = column("mc_sig") & column("mc_diff") > 0,
    "5hmC increased"   = column("hmc_sig") & column("hmc_diff") > 0,
    "5hmC decreased"   = column("hmc_sig") & column("hmc_diff") < 0,
    "mC↓/hmC↑ both marks" = column("coord_dominant"),
    "mC↑/hmC↓ both marks" = column("coord_opposite"),
    "Any significant DMR" = column("any_sig")
  )
}
ctrl_sets <- membership_sets("ctrl")
mut_sets  <- membership_sets("mut")

overlap_counts <- dplyr::bind_rows(lapply(names(ctrl_sets), function(category) {
  in_ctrl <- ctrl_sets[[category]]
  in_mut  <- mut_sets[[category]]
  data.frame(category = category,
             n_control = sum(in_ctrl), n_mutant = sum(in_mut),
             shared = sum(in_ctrl & in_mut),
             mutant_unique = sum(in_mut & !in_ctrl),
             control_unique = sum(in_ctrl & !in_mut),
             stringsAsFactors = FALSE)
}))
stopifnot(all(overlap_counts$shared + overlap_counts$mutant_unique == overlap_counts$n_mutant),
          all(overlap_counts$shared + overlap_counts$control_unique == overlap_counts$n_control))
print(overlap_counts, row.names = FALSE)
write.table(overlap_counts, file.path(TABLES_DIR, "90_overlap_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("\nGenes significant in both genotypes with opposite signs: 5mC %d, 5hmC %d\n",
            sum(cross$ctrl_mc_sig & cross$mut_mc_sig & sign(cross$ctrl_mc_diff) != sign(cross$mut_mc_diff)),
            sum(cross$ctrl_hmc_sig & cross$mut_hmc_sig & sign(cross$ctrl_hmc_diff) != sign(cross$mut_hmc_diff))))

# =============================================================================
# WHAT CONTROL DOES AT THE MUTANT-UNIQUE GENES
# =============================================================================

control_status <- mut_unique_coord %>%
  dplyr::group_by(ctrl_dmr_status) %>%
  dplyr::summarise(
    n = dplyr::n(),
    ctrl_same_direction_both_marks = sum(ctrl_mc_diff < 0 & ctrl_hmc_diff > 0),
    median_ctrl_mc_q = median(ctrl_mc_q), median_ctrl_hmc_q = median(ctrl_hmc_q),
    median_ctrl_mc_diff = median(ctrl_mc_diff), median_mut_mc_diff = median(mut_mc_diff),
    median_ctrl_hmc_diff = median(ctrl_hmc_diff), median_mut_hmc_diff = median(mut_hmc_diff),
    .groups = "drop"
  )
cat("\nControl status of Mutant-unique mC down / hmC up genes:\n")
print(as.data.frame(control_status), row.names = FALSE)
write.table(control_status, file.path(TABLES_DIR, "90_mutant_unique_coordinated_control_status.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

summarise_class <- function(class_col) {
  cross %>%
    dplyr::group_by(class = .data[[class_col]]) %>%
    dplyr::summarise(
      n = dplyr::n(),
      median_gene_length = median(gene_length),
      median_ctrl_mc_diff = median(ctrl_mc_diff), median_mut_mc_diff = median(mut_mc_diff),
      median_ctrl_hmc_diff = median(ctrl_hmc_diff), median_mut_hmc_diff = median(mut_hmc_diff),
      .groups = "drop"
    ) %>%
    dplyr::mutate(definition = class_col, .before = 1)
}
class_summary <- dplyr::bind_rows(lapply(c("coord_class", "any_sig_class", "opposite_class"),
                                         summarise_class))
cat("\nClass summary:\n")
print(as.data.frame(class_summary), row.names = FALSE)
write.table(class_summary, file.path(TABLES_DIR, "90_class_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

class_by_chromatin <- cross %>%
  dplyr::count(coord_class, mut_chromatin_state, name = "n") %>%
  dplyr::group_by(coord_class) %>%
  dplyr::mutate(percent_of_class = 100 * n / sum(n)) %>%
  dplyr::ungroup()
write.table(class_by_chromatin, file.path(TABLES_DIR, "90_class_by_chromatin_state.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# 90a: VENN DIAGRAMS
# =============================================================================

cat("\nCreating Figure 90a: Venn diagrams...\n")

venn_panel <- function(category) {
  ggVennDiagram(list(Control = cross$gene[ctrl_sets[[category]]],
                     Mutant = cross$gene[mut_sets[[category]]]),
                label_alpha = 0) +
    scale_fill_gradient(low = "white", high = "#4DBBD5") +
    labs(title = category) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

p_venn <- (venn_panel("5mC significant") | venn_panel("5hmC significant")) /
  (venn_panel("mC↓/hmC↑ both marks") | venn_panel("Any significant DMR")) +
  plot_annotation(
    title = "Genes Changing From P12 to P60: Control vs Mutant",
    subtitle = sprintf("Universe: %d genes in both timecourses | q < %.2f", nrow(cross), Q_THRESHOLD),
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                  plot.subtitle = element_text(hjust = 0.5))
  )
save_multiformat_ggplot(p_venn, file.path(SEC90_DIR, "90a_venn_overlap"), width = 12, height = 11)

# =============================================================================
# 90b: SUMMARY BAR
# =============================================================================

cat("Creating Figure 90b: summary bar...\n")

bar_categories <- c("5mC decreased", "5mC increased", "5hmC increased", "5hmC decreased",
                    "mC↓/hmC↑ both marks", "mC↑/hmC↓ both marks", "Any significant DMR")
bar_data <- overlap_counts %>%
  dplyr::filter(category %in% bar_categories) %>%
  dplyr::select(category, Shared = shared, `Mutant-unique` = mutant_unique,
                `Control-unique` = control_unique) %>%
  tidyr::pivot_longer(-category, names_to = "class", values_to = "n") %>%
  dplyr::mutate(category = factor(category, levels = bar_categories),
                class = factor(class, levels = c("Mutant-unique", "Control-unique", "Shared")))

p_bar <- ggplot(bar_data, aes(x = category, y = n, fill = class)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = comma(n)),
            position = position_dodge(width = 0.8), vjust = -0.3, size = 2.8) +
  scale_fill_manual(values = COLORS$cross_class, name = NULL) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Shared and Genotype-Unique Timecourse Genes",
       subtitle = "P60 relative to P12 | a gene must have the same direction in both genotypes to count as Shared",
       x = NULL, y = "Genes") +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top")
save_multiformat_ggplot(p_bar, file.path(SEC90_DIR, "90b_summary_bar"), width = 12, height = 7)

# =============================================================================
# 90c: EFFECT SIZES BY CLASS
# =============================================================================

cat("Creating Figure 90c: effect sizes by class...\n")

effects_long <- function(class_col) {
  cross %>%
    dplyr::filter(.data[[class_col]] != "Neither") %>%
    dplyr::transmute(class = .data[[class_col]], ctrl_mc_diff, mut_mc_diff, ctrl_hmc_diff, mut_hmc_diff) %>%
    tidyr::pivot_longer(-class, names_to = c("genotype", "mark"),
                        names_pattern = "(ctrl|mut)_(mc|hmc)_diff", values_to = "diff") %>%
    dplyr::mutate(
      class = factor(class, levels = c("Mutant-unique", "Shared", "Control-unique")),
      genotype = factor(ifelse(genotype == "ctrl", "Control", "Mutant"), levels = c("Control", "Mutant")),
      mark = factor(ifelse(mark == "mc", "5mC change", "5hmC change"), levels = c("5mC change", "5hmC change"))
    )
}

plot_effect_violin <- function(class_col, definition_label) {
  ggplot(effects_long(class_col), aes(x = class, y = diff * 100, fill = genotype)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_violin(position = position_dodge(width = 0.8), alpha = 0.6, scale = "width", linewidth = 0.3) +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.15, outlier.shape = NA,
                 alpha = 0.8, linewidth = 0.4) +
    facet_wrap(~mark, scales = "free_y") +
    scale_fill_manual(values = COLORS$genotype, name = NULL) +
    labs(title = sprintf("Effect Sizes by Class: %s", definition_label),
         subtitle = "Each class is drawn with its change in both genotypes",
         x = NULL, y = "Change (P60 − P12, %)") +
    theme_biomodal() +
    theme(legend.position = "top")
}

save_multiformat_ggplot(plot_effect_violin("coord_class", "mC↓/hmC↑ in both marks"),
                        file.path(SEC90_DIR, "90c_effect_sizes_coordinated"), width = 12, height = 7)
save_multiformat_ggplot(plot_effect_violin("any_sig_class", "any significant DMR"),
                        file.path(SEC90_DIR, "90c_effect_sizes_any_sig"), width = 12, height = 7)

effect_summary <- dplyr::bind_rows(lapply(c("coord_class", "any_sig_class"), function(class_col) {
  effects_long(class_col) %>%
    dplyr::group_by(class, genotype, mark) %>%
    dplyr::summarise(n = dplyr::n(), median_diff = median(diff),
                     q25 = quantile(diff, 0.25), q75 = quantile(diff, 0.75), .groups = "drop") %>%
    dplyr::mutate(definition = class_col, .before = 1)
}))
write.table(effect_summary, file.path(TABLES_DIR, "90_effect_size_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# 90d: TOP MUTANT-UNIQUE GENES
# =============================================================================

cat("Creating Figure 90d: top Mutant-unique genes...\n")

top_genes <- mut_unique_coord %>% head(TOP_N_GENES)
top_long <- top_genes %>%
  dplyr::select(gene, ctrl_mc_diff, mut_mc_diff, ctrl_hmc_diff, mut_hmc_diff) %>%
  tidyr::pivot_longer(-gene, names_to = c("genotype", "mark"),
                      names_pattern = "(ctrl|mut)_(mc|hmc)_diff", values_to = "diff") %>%
  dplyr::mutate(
    gene = factor(gene, levels = rev(top_genes$gene)),
    genotype = factor(ifelse(genotype == "mut", "Mutant", "Control"), levels = c("Mutant", "Control")),
    mark = ifelse(mark == "mc", "5mC", "5hmC")
  )

p_top <- ggplot(top_long, aes(x = gene, y = diff * 100, fill = mark)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "black") +
  facet_wrap(~genotype) +
  scale_fill_manual(values = COLORS$methylation, name = "Modification") +
  coord_flip() +
  labs(title = sprintf("Top %d Mutant-Unique mC↓/hmC↑ Genes", nrow(top_genes)),
       subtitle = "Ranked by |mC change| + |hmC change| in Mutant",
       x = NULL, y = "Change (P60 − P12, %)") +
  theme_biomodal()
save_multiformat_ggplot(p_top, file.path(SEC90_DIR, "90d_top_mutant_unique_genes"), width = 12, height = 9)

# =============================================================================
# 90e: MUTANT VS CONTROL EFFECT SCATTER
# =============================================================================

cat("Creating Figure 90e: effect scatter...\n")

plot_effect_scatter <- function(class_col, definition_label) {
  class_levels <- rev(names(COLORS$cross_class))
  scatter_data <- cross %>%
    dplyr::transmute(class = factor(.data[[class_col]], levels = class_levels),
                     `5mC change_mut` = mut_mc_diff, `5mC change_ctrl` = ctrl_mc_diff,
                     `5hmC change_mut` = mut_hmc_diff, `5hmC change_ctrl` = ctrl_hmc_diff) %>%
    tidyr::pivot_longer(-class, names_to = c("mark", ".value"), names_sep = "_") %>%
    dplyr::mutate(mark = factor(mark, levels = c("5mC change", "5hmC change"))) %>%
    dplyr::arrange(class)

  ggplot(scatter_data, aes(x = mut * 100, y = ctrl * 100, color = class)) +
    geom_point(size = 0.6, alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey40", linewidth = 0.3) +
    facet_wrap(~mark, scales = "free") +
    scale_color_manual(values = COLORS$cross_class, name = NULL,
                       labels = function(x) sprintf("%s (n = %s)", x,
                         format(as.integer(table(cross[[class_col]])[x]), big.mark = ","))) +
    guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(title = sprintf("Mutant vs Control Timecourse Change: %s", definition_label),
         subtitle = sprintf("%d genes | dashed line = equal change in both genotypes", nrow(cross)),
         x = "Mutant change (P60 − P12, %)", y = "Control change (P60 − P12, %)") +
    theme_biomodal() +
    theme(legend.position = "top")
}

save_multiformat_ggplot(plot_effect_scatter("coord_class", "mC↓/hmC↑ in both marks"),
                        file.path(SEC90_DIR, "90e_effect_scatter_coordinated"), width = 13, height = 7)
save_multiformat_ggplot(plot_effect_scatter("any_sig_class", "any significant DMR"),
                        file.path(SEC90_DIR, "90e_effect_scatter_any_sig"), width = 13, height = 7)

cat("\nSection 90 complete.\n\n")
