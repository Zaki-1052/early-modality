# timecourse/scripts/section_94_hmc_rise_lost_in_mutant.R
# Section 94: Genes that gain 5hmC from P12 to P60 in Control and not in Mutant
#
# hmc_rise_class, from q < 0.05 and a positive change in each genotype:
#   Control only  focal set: significant 5hmC increase in Control, none in Mutant
#   Mutant only   comparison set: significant 5hmC increase in Mutant, none in Control
#   Both, Neither
# Concordant subset: focal genes with a significant 5mC increase in Mutant.
#
#   94a  5mC status per genotype, for each hmC rise class
#   94b  Mutant vs Control change per gene, 5hmC and 5mC
#   94c  observed vs expected overlap with K119ub (P12, adult, dev), MeCP2 aging and late DMR set
#   94d  forest plot of the same tests
#   94e  K119ub DiffBind class composition per hmC rise class
#   94f  top focal genes by Control minus Mutant 5hmC change
#   94g  GO BP and KEGG of the focal set
#
# Run from the repo root (needs sections 90, 92 and 93):
#   Rscript timecourse/scripts/section_94_hmc_rise_lost_in_mutant.R

GENOTYPE <- "cross"
source("timecourse/scripts/_timecourse_config.R")

SEC94_DIR <- file.path(OUTPUT_DIR, "94_hmc_rise_lost_in_mutant")
TOP_N_GENES <- 20
GO_Q_CUTOFF <- 0.05
KEGG_Q_CUTOFF <- 0.1
SHOW_CATEGORY <- 15

HMC_RISE_TITLES <- c("Control only" = "5hmC rise in Control only",
                     "Mutant only"  = "5hmC rise in Mutant only",
                     "Both"         = "5hmC rise in both genotypes")
HMC_RISE_COLORS <- c("Control only" = COLORS$genotype[["Control"]],
                     "Mutant only"  = COLORS$genotype[["Mutant"]],
                     "Both"         = "grey70",
                     "Neither"      = "grey88")
MC_STATUS_LEVELS <- c("5mC increased", "5mC not significant", "5mC decreased")
MC_STATUS_COLORS <- c("5mC increased" = COLORS$direction[["Hypermethylated"]],
                      "5mC not significant" = "grey80",
                      "5mC decreased" = COLORS$direction[["Hypomethylated"]])
K119UB_CLASS_COLORS <- c("Gained" = "#756BB1", "Lost" = "#74C476",
                         "Invariant" = "grey70", "No peak" = "grey90")

cat("================================================================================\n")
cat("SECTION 94: 5hmC RISE IN CONTROL AND NOT IN MUTANT\n")
cat("================================================================================\n\n")

# =============================================================================
# BUILD THE GENE TABLE
# =============================================================================

genes_k119ub <- read_gene_table(
  file.path(TABLES_DIR, "92_cross_genotype_genes_with_k119ub.tsv"),
  c("gene", "ctrl_hmc_sig", "ctrl_hmc_diff", "ctrl_hmc_q", "mut_hmc_sig", "mut_hmc_diff", "mut_hmc_q",
    "ctrl_mc_sig", "ctrl_mc_diff", "ctrl_mc_q", "mut_mc_sig", "mut_mc_diff", "mut_mc_q",
    "gene_length", "mut_chromatin_state", "p12_k119ub", "adult_k119ub", "dev_k119ub",
    "k119ub_trajectory"))
genes_mecp2 <- read_gene_table(
  file.path(TABLES_DIR, "93_mecp2_x_timecourse_genes.tsv"),
  c("gene", "mecp2_aging_class", "in_late_coordinated", "in_universe"))
stopifnot(anyDuplicated(genes_k119ub$gene) == 0,
          setequal(genes_k119ub$gene, genes_mecp2$gene))

mc_status <- function(sig, diff) {
  dplyr::case_when(
    sig & diff > 0 ~ "5mC increased",
    sig & diff < 0 ~ "5mC decreased",
    TRUE           ~ "5mC not significant"
  )
}

genes <- genes_k119ub %>%
  dplyr::inner_join(
    genes_mecp2 %>% dplyr::select(gene, mecp2_aging_class, in_late_coordinated, in_universe),
    by = "gene") %>%
  dplyr::mutate(
    ctrl_hmc_up = ctrl_hmc_sig & ctrl_hmc_diff > 0,
    mut_hmc_up  = mut_hmc_sig & mut_hmc_diff > 0,
    hmc_rise_class = dplyr::case_when(
      ctrl_hmc_up & mut_hmc_up ~ "Both",
      ctrl_hmc_up              ~ "Control only",
      mut_hmc_up               ~ "Mutant only",
      TRUE                     ~ "Neither"
    ),
    ctrl_mc_status = mc_status(ctrl_mc_sig, ctrl_mc_diff),
    mut_mc_status  = mc_status(mut_mc_sig, mut_mc_diff),
    concordant = hmc_rise_class == "Control only" & mut_mc_status == "5mC increased",
    hmc_gap = ctrl_hmc_diff - mut_hmc_diff,
    mut_hmc_status = dplyr::case_when(
      mut_hmc_sig & mut_hmc_diff > 0 ~ "Significant increase",
      mut_hmc_sig & mut_hmc_diff < 0 ~ "Significant decrease",
      mut_hmc_diff > 0               ~ "Not significant, change above 0",
      TRUE                           ~ "Not significant, change at or below 0"
    )
  )

overlap_counts <- read_gene_table(file.path(TABLES_DIR, "90_overlap_counts.tsv"),
                                  c("category", "control_unique", "mutant_unique"))
hmc_row <- overlap_counts[overlap_counts$category == "5hmC increased", ]
stopifnot(nrow(hmc_row) == 1,
          sum(genes$hmc_rise_class == "Control only") == hmc_row$control_unique,
          sum(genes$hmc_rise_class == "Mutant only") == hmc_row$mutant_unique)

focal <- genes %>%
  dplyr::filter(hmc_rise_class == "Control only") %>%
  dplyr::arrange(dplyr::desc(hmc_gap))

rise_summary <- genes %>%
  dplyr::group_by(hmc_rise_class) %>%
  dplyr::summarise(
    n = dplyr::n(),
    percent_of_universe = 100 * dplyr::n() / nrow(genes),
    median_ctrl_hmc_diff = median(ctrl_hmc_diff), median_mut_hmc_diff = median(mut_hmc_diff),
    median_ctrl_mc_diff = median(ctrl_mc_diff), median_mut_mc_diff = median(mut_mc_diff),
    median_gene_length = median(gene_length),
    .groups = "drop"
  )
cat("hmC rise classes:\n")
print(as.data.frame(rise_summary), row.names = FALSE)
write.table(rise_summary, file.path(TABLES_DIR, "94_hmc_rise_class_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

focal_hmc_status <- focal %>%
  dplyr::group_by(mut_hmc_status) %>%
  dplyr::summarise(n = dplyr::n(),
                   median_ctrl_hmc_diff = median(ctrl_hmc_diff),
                   median_mut_hmc_diff = median(mut_hmc_diff),
                   median_mut_hmc_q = median(mut_hmc_q),
                   .groups = "drop")
cat("\nMutant 5hmC status of the focal genes:\n")
print(as.data.frame(focal_hmc_status), row.names = FALSE)
write.table(focal_hmc_status, file.path(TABLES_DIR, "94_focal_mutant_hmc_status.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

focal_table <- focal %>%
  dplyr::select(gene, hmc_gap, ctrl_hmc_diff, ctrl_hmc_q, mut_hmc_diff, mut_hmc_q, mut_hmc_status,
                ctrl_mc_diff, ctrl_mc_q, ctrl_mc_status, mut_mc_diff, mut_mc_q, mut_mc_status,
                concordant, p12_k119ub, adult_k119ub, dev_k119ub, k119ub_trajectory, mecp2_aging_class,
                in_late_coordinated, gene_length, mut_chromatin_state)
write.table(focal_table, file.path(TABLES_DIR, "94_hmc_rise_control_only_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nFocal genes: %d | concordant (5mC increased in Mutant): %d\n",
            nrow(focal), sum(focal$concordant)))

# =============================================================================
# 94a: 5mC STATUS PER GENOTYPE
# =============================================================================

cat("\nCreating Figure 94a: 5mC status per genotype...\n")

panel_label <- function(class_name) {
  sprintf("%s\nn = %s", HMC_RISE_TITLES[[class_name]],
          comma(sum(genes$hmc_rise_class == class_name)))
}
panel_levels <- vapply(names(HMC_RISE_TITLES), panel_label, character(1))

mc_status_counts <- genes %>%
  dplyr::filter(hmc_rise_class %in% names(HMC_RISE_TITLES)) %>%
  dplyr::select(hmc_rise_class, Control = ctrl_mc_status, Mutant = mut_mc_status) %>%
  tidyr::pivot_longer(c(Control, Mutant), names_to = "genotype", values_to = "mc_status") %>%
  dplyr::count(hmc_rise_class, genotype, mc_status, name = "n") %>%
  dplyr::group_by(hmc_rise_class, genotype) %>%
  dplyr::mutate(percent = 100 * n / sum(n)) %>%
  dplyr::ungroup()
write.table(mc_status_counts, file.path(TABLES_DIR, "94_mc_status_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

mc_status_crosstab <- genes %>%
  dplyr::filter(hmc_rise_class %in% names(HMC_RISE_TITLES)) %>%
  dplyr::count(hmc_rise_class, ctrl_mc_status, mut_mc_status, name = "n")
write.table(mc_status_crosstab, file.path(TABLES_DIR, "94_mc_status_control_by_mutant.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Focal genes, Control 5mC status (rows) by Mutant 5mC status (columns):\n")
print(table(control = focal$ctrl_mc_status, mutant = focal$mut_mc_status))

paired_mc_test <- function(class_name, status) {
  class_genes <- genes %>% dplyr::filter(hmc_rise_class == class_name)
  in_ctrl <- class_genes$ctrl_mc_status == status
  in_mut  <- class_genes$mut_mc_status == status
  n_mutant_only  <- sum(in_mut & !in_ctrl)
  n_control_only <- sum(in_ctrl & !in_mut)
  data.frame(hmc_rise_class = class_name, mc_status = status, n_genes = nrow(class_genes),
             n_control = sum(in_ctrl), n_mutant = sum(in_mut),
             n_mutant_only = n_mutant_only, n_control_only = n_control_only,
             p_value = binom.test(n_mutant_only, n_mutant_only + n_control_only)$p.value,
             stringsAsFactors = FALSE)
}

paired_tests <- dplyr::bind_rows(lapply(names(HMC_RISE_TITLES), function(class_name) {
  dplyr::bind_rows(lapply(c("5mC increased", "5mC decreased"), function(status) {
    paired_mc_test(class_name, status)
  }))
})) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))
cat("\nPaired binomial tests, genes with the 5mC status in one genotype only:\n")
print(paired_tests, row.names = FALSE)
write.table(paired_tests, file.path(TABLES_DIR, "94_mc_status_paired_tests.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

status_plot_data <- mc_status_counts %>%
  dplyr::mutate(panel = factor(unname(panel_levels[hmc_rise_class]), levels = unname(panel_levels)),
                mc_status = factor(mc_status, levels = MC_STATUS_LEVELS))

p_status <- ggplot(status_plot_data, aes(x = genotype, y = percent, fill = mc_status)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%s\n(%.1f%%)", comma(n), percent)),
            position = position_stack(vjust = 0.5), size = 3, lineheight = 0.9) +
  facet_wrap(~panel) +
  scale_fill_manual(values = MC_STATUS_COLORS, name = NULL) +
  labs(title = "5mC Change at Genes by Where 5hmC Rises",
       subtitle = "P60 relative to P12 | 5mC status uses q < 0.05 within each genotype",
       x = NULL, y = "Percent of genes in class") +
  theme_biomodal() +
  theme(legend.position = "top")
save_multiformat_ggplot(p_status, file.path(SEC94_DIR, "94a_mc_status_by_genotype"),
                        width = 12, height = 7)

# =============================================================================
# 94b: MUTANT VS CONTROL CHANGE
# =============================================================================

cat("Creating Figure 94b: Mutant vs Control change...\n")

class_counts <- table(genes$hmc_rise_class)
scatter_data <- genes %>%
  dplyr::transmute(hmc_rise_class = factor(hmc_rise_class,
                                           levels = c("Neither", "Both", "Mutant only", "Control only")),
                   `5hmC change_ctrl` = ctrl_hmc_diff, `5hmC change_mut` = mut_hmc_diff,
                   `5mC change_ctrl` = ctrl_mc_diff, `5mC change_mut` = mut_mc_diff) %>%
  tidyr::pivot_longer(-hmc_rise_class, names_to = c("mark", ".value"), names_sep = "_") %>%
  dplyr::mutate(mark = factor(mark, levels = c("5hmC change", "5mC change"))) %>%
  dplyr::arrange(hmc_rise_class)

p_scatter <- ggplot(scatter_data, aes(x = ctrl * 100, y = mut * 100, color = hmc_rise_class)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey40", linewidth = 0.3) +
  facet_wrap(~mark, scales = "free") +
  scale_color_manual(values = HMC_RISE_COLORS, name = NULL,
                     labels = function(x) sprintf("%s (n = %s)", x, comma(as.integer(class_counts[x])))) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(title = "Mutant vs Control Change, Colored by Where 5hmC Rises",
       subtitle = "P60 relative to P12 | dashed line = equal change in both genotypes",
       x = "Control change (P60 − P12, %)", y = "Mutant change (P60 − P12, %)") +
  theme_biomodal() +
  theme(legend.position = "top")
save_multiformat_ggplot(p_scatter, file.path(SEC94_DIR, "94b_mutant_vs_control_change"),
                        width = 13, height = 7)

# =============================================================================
# 94c, 94d: FISHER TESTS
# =============================================================================

cat("\nFisher exact tests:\n")

rise_sets <- list(
  "Control-only rise" = focal$gene,
  "Control-only rise + Mutant 5mC up" = focal$gene[focal$concordant],
  "Mutant-only rise" = genes$gene[genes$hmc_rise_class == "Mutant only"]
)

p12_gained   <- genes$gene[genes$p12_k119ub == "Gained"]
p12_with_peak <- genes$gene[genes$p12_k119ub != "No peak"]
adult_gained   <- genes$gene[genes$adult_k119ub == "Gained"]
adult_with_peak <- genes$gene[genes$adult_k119ub != "No peak"]
dev_up_genes    <- genes$gene[genes$dev_k119ub == "Gained"]
dev_with_peak   <- genes$gene[genes$dev_k119ub != "No peak"]

trajectory_universe <- intersect(p12_with_peak, adult_with_peak)
emerging_genes <- intersect(setdiff(adult_gained, p12_gained), trajectory_universe)
cat(sprintf("Trajectory universe: %d | Emerging (Adult Gained, not P12): %d\n",
            length(trajectory_universe), length(emerging_genes)))

mark_sets <- list(
  list(label = "P12 K119ub Gained",    genes = p12_gained,   universe = p12_with_peak),
  list(label = "Adult K119ub Gained",   genes = adult_gained, universe = adult_with_peak),
  list(label = "Dev K119ub Up",         genes = dev_up_genes, universe = dev_with_peak),
  list(label = "K119ub Emerging",       genes = emerging_genes, universe = trajectory_universe),
  list(label = "MeCP2 Mutant-unique aging",
       genes = genes$gene[genes$mecp2_aging_class == "Mutant-unique"],
       universe = genes$gene[genes$in_universe]),
  list(label = "Late mC↑/hmC↓",
       genes = genes$gene[genes$in_late_coordinated],
       universe = genes$gene)
)

fisher_results <- dplyr::bind_rows(lapply(mark_sets, function(mark) {
  dplyr::bind_rows(lapply(names(rise_sets), function(set_name) {
    fisher_overlap(test = sprintf("%s x %s", set_name, mark$label),
                   group = mark$label,
                   set_a = rise_sets[[set_name]],
                   set_b = mark$genes,
                   universe = mark$universe)
  }))
})) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))
write.table(fisher_results, file.path(TABLES_DIR, "94_fisher_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

fisher_subtitle <- "K119ub: PI DiffBind peaks | Emerging = Adult Gained, not P12 | MeCP2: TxDb universe | Late set shares P60 samples"
save_multiformat_ggplot(
  plot_observed_vs_expected(fisher_results, "Where 5hmC Rises x K119ub, MeCP2 and the Late DMR Set",
                            fisher_subtitle, ncol = 3),
  file.path(SEC94_DIR, "94c_observed_vs_expected"), width = 14, height = 14)
save_multiformat_ggplot(
  plot_fisher_forest(fisher_results, "Where 5hmC Rises x K119ub, MeCP2 and the Late DMR Set",
                     fisher_subtitle),
  file.path(SEC94_DIR, "94d_forest"), width = 12, height = 9)

# =============================================================================
# 94e: K119ub CLASS COMPOSITION PER HMC RISE CLASS
# =============================================================================

cat("\nCreating Figure 94e: K119ub class composition per hmC rise class...\n")

composition_data <- dplyr::bind_rows(
  genes %>%
    dplyr::filter(p12_k119ub != "No peak") %>%
    dplyr::count(hmc_rise_class, k119ub_class = p12_k119ub, name = "n") %>%
    dplyr::mutate(timepoint = "P12"),
  genes %>%
    dplyr::filter(adult_k119ub != "No peak") %>%
    dplyr::count(hmc_rise_class, k119ub_class = adult_k119ub, name = "n") %>%
    dplyr::mutate(timepoint = "Adult"),
  genes %>%
    dplyr::filter(dev_k119ub != "No peak") %>%
    dplyr::count(hmc_rise_class, k119ub_class = dev_k119ub, name = "n") %>%
    dplyr::mutate(timepoint = "Dev")
) %>%
  dplyr::group_by(hmc_rise_class, timepoint) %>%
  dplyr::mutate(percent = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    k119ub_class = factor(k119ub_class, levels = c("Gained", "Lost", "Invariant")),
    hmc_rise_class = factor(hmc_rise_class, levels = names(HMC_RISE_COLORS))
  )

write.table(composition_data, file.path(TABLES_DIR, "94_k119ub_class_composition.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_comp <- ggplot(composition_data, aes(x = hmc_rise_class, y = percent, fill = k119ub_class)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = ifelse(percent > 3, sprintf("%.0f%%", percent), "")),
            position = position_stack(vjust = 0.5), size = 2.8) +
  facet_wrap(~timepoint) +
  scale_fill_manual(values = K119UB_CLASS_COLORS, name = "K119ub DiffBind class") +
  labs(title = "K119ub Class Composition per hmC Rise Class (PI DiffBind)",
       subtitle = "Genes with any K119ub peak, by where 5hmC rises",
       x = NULL, y = "Percent of class genes with a peak") +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top")
save_multiformat_ggplot(p_comp, file.path(SEC94_DIR, "94e_k119ub_class_composition"),
                        width = 14, height = 7)

# =============================================================================
# 94f: TOP FOCAL GENES
# =============================================================================

cat("Creating Figure 94f: top focal genes...\n")

top_genes <- focal %>% head(TOP_N_GENES)
top_long <- top_genes %>%
  dplyr::select(gene, ctrl_mc_diff, mut_mc_diff, ctrl_hmc_diff, mut_hmc_diff) %>%
  tidyr::pivot_longer(-gene, names_to = c("genotype", "mark"),
                      names_pattern = "(ctrl|mut)_(mc|hmc)_diff", values_to = "diff") %>%
  dplyr::mutate(
    gene = factor(gene, levels = rev(top_genes$gene)),
    genotype = factor(ifelse(genotype == "ctrl", "Control", "Mutant"), levels = c("Control", "Mutant")),
    mark = ifelse(mark == "mc", "5mC", "5hmC")
  )

p_top <- ggplot(top_long, aes(x = gene, y = diff * 100, fill = mark)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "black") +
  facet_wrap(~genotype) +
  scale_fill_manual(values = COLORS$methylation, name = "Modification") +
  coord_flip() +
  labs(title = sprintf("Top %d Genes With a 5hmC Rise in Control and Not in Mutant", nrow(top_genes)),
       subtitle = "Ranked by Control minus Mutant 5hmC change",
       x = NULL, y = "Change (P60 − P12, %)") +
  theme_biomodal()
save_multiformat_ggplot(p_top, file.path(SEC94_DIR, "94f_top_focal_genes"), width = 12, height = 9)

# =============================================================================
# 94g: GO BP AND KEGG OF THE FOCAL SET
# =============================================================================

cat("\nRunning GO BP and KEGG on the focal genes...\n")

symbols_to_entrez <- function(symbols, label) {
  ids <- suppressWarnings(bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
                               OrgDb = org.Mm.eg.db))
  cat(sprintf("  %s: %d / %d symbols converted to Entrez IDs\n", label,
              length(unique(ids$SYMBOL)), length(unique(symbols))))
  unique(ids$ENTREZID)
}
universe_entrez <- symbols_to_entrez(genes$gene, "universe")
focal_entrez <- symbols_to_entrez(focal$gene, "focal genes")

save_enrichment <- function(res, analysis, title) {
  if (is.null(res)) stop(sprintf("Enrichment returned NULL for %s", analysis))
  write.table(res@result, file.path(TABLES_DIR, sprintf("94_enrichment_%s.tsv", analysis)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  significant_terms <- as.data.frame(res)
  cat(sprintf("  %s: %d terms tested, %d pass cutoff\n", analysis, nrow(res@result),
              nrow(significant_terms)))
  if (nrow(significant_terms) == 0) return(invisible(NULL))
  cat(sprintf("    top terms: %s\n", paste(head(significant_terms$Description, 10), collapse = "; ")))
  p <- dotplot(res, showCategory = SHOW_CATEGORY) +
    labs(title = sprintf("%s: 5hmC Rise in Control and Not in Mutant", title),
         subtitle = sprintf("n = %d genes | universe: %d genes in both timecourses",
                            nrow(focal), nrow(genes))) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))
  save_multiformat_ggplot(p, file.path(SEC94_DIR, sprintf("94g_%s", analysis)), width = 10, height = 10)
}

save_enrichment(enrichGO(gene = focal_entrez, universe = universe_entrez, OrgDb = org.Mm.eg.db,
                         ont = "BP", pAdjustMethod = "BH", qvalueCutoff = GO_Q_CUTOFF, readable = TRUE),
                "go_bp", "GO BP")
save_enrichment(enrichKEGG(gene = focal_entrez, universe = universe_entrez, organism = "mmu",
                           pAdjustMethod = "BH", qvalueCutoff = KEGG_Q_CUTOFF),
                "kegg", "KEGG")

cat("\nSection 94 complete.\n\n")
