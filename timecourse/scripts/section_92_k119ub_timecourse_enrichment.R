# timecourse/scripts/section_92_k119ub_timecourse_enrichment.R
# Section 92: Do the section 90 gene classes overlap H2AK119ub DiffBind peaks?
#
# K119ub input: data/PI/{p12,adult,dev}/ BED files from the PI's DiffBind analysis.
# Up = gained in mutant. Peaks annotated to nearest gene via ChIPseeker.
# Universe per timepoint: genes annotated from all peaks at that timepoint,
# intersected with section 90 genes.
#
#   92a  observed vs expected overlap per Fisher test
#   92b  forest plot of odds ratios
#   92c  K119ub class composition per timecourse class
#   92d  K119ub developmental trajectory (Persistent/Emerging/Resolving/Neither)
#
# Run from the repo root (needs section 90):
#   Rscript timecourse/scripts/section_92_k119ub_timecourse_enrichment.R

GENOTYPE <- "cross"
source("timecourse/scripts/_timecourse_config.R")

SEC92_DIR <- file.path(OUTPUT_DIR, "92_k119ub_timecourse_enrichment")

cat("================================================================================\n")
cat("SECTION 92: H2AK119ub x CROSS-GENOTYPE CLASSES\n")
cat("================================================================================\n\n")

cross <- load_cross_genotype_table()

# =============================================================================
# ANNOTATE DIFFBIND PEAKS TO GENES
# =============================================================================

cat("Annotating PI DiffBind peaks to genes...\n\n")

cat("P12 (Mutant vs Control):\n")
p12_up   <- diffbind_peaks_to_genes(PI_K119UB_FILES$p12_up,   "P12 Gained")
p12_down <- diffbind_peaks_to_genes(PI_K119UB_FILES$p12_down, "P12 Lost")
p12_inv  <- diffbind_peaks_to_genes(PI_K119UB_FILES$p12_invariant, "P12 Invariant")
p12_universe <- intersect(unique(c(p12_up, p12_down, p12_inv)), cross$gene)

cat("\nAdult (Mutant vs Control):\n")
adult_up   <- diffbind_peaks_to_genes(PI_K119UB_FILES$adult_up,   "Adult Gained")
adult_down <- diffbind_peaks_to_genes(PI_K119UB_FILES$adult_down, "Adult Lost")
adult_inv  <- diffbind_peaks_to_genes(PI_K119UB_FILES$adult_invariant, "Adult Invariant")
adult_universe <- intersect(unique(c(adult_up, adult_down, adult_inv)), cross$gene)

cat("\nDev (P12 vs Adult):\n")
dev_up   <- diffbind_peaks_to_genes(PI_K119UB_FILES$dev_up,   "Dev Up")
dev_down <- diffbind_peaks_to_genes(PI_K119UB_FILES$dev_down, "Dev Down")
dev_all  <- diffbind_peaks_to_genes(PI_K119UB_FILES$dev_all,  "Dev All")
dev_universe <- intersect(dev_all, cross$gene)

cat(sprintf("\nUniverse sizes (intersected with section 90 genes):\n"))
cat(sprintf("  P12: %d | Adult: %d | Dev: %d\n", length(p12_universe), length(adult_universe), length(dev_universe)))

# Classify each section 90 gene by its K119ub status at each timepoint
classify_k119ub <- function(gene_vec, up, down, inv) {
  dplyr::case_when(
    gene_vec %in% up   ~ "Gained",
    gene_vec %in% down ~ "Lost",
    gene_vec %in% inv  ~ "Invariant",
    TRUE               ~ "No peak"
  )
}

cross_k119ub <- cross %>%
  dplyr::mutate(
    p12_k119ub   = classify_k119ub(gene, p12_up, p12_down, p12_inv),
    adult_k119ub = classify_k119ub(gene, adult_up, adult_down, adult_inv),
    dev_k119ub   = classify_k119ub(gene, dev_up, dev_down, dev_all),
    k119ub_trajectory = dplyr::case_when(
      gene %in% p12_up & gene %in% adult_up ~ "Persistent",
      !(gene %in% p12_up) & gene %in% adult_up ~ "Emerging",
      gene %in% p12_up & !(gene %in% adult_up) ~ "Resolving",
      TRUE ~ "Neither"
    )
  )

cat("\nP12 K119ub status of section 90 genes:\n")
print(table(cross_k119ub$p12_k119ub))
cat("\nAdult K119ub status:\n")
print(table(cross_k119ub$adult_k119ub))
cat("\nDev K119ub status:\n")
print(table(cross_k119ub$dev_k119ub))

cat("\nK119ub developmental trajectory (P12 Gained x Adult Gained):\n")
print(table(cross_k119ub$k119ub_trajectory))

write.table(cross_k119ub, file.path(TABLES_DIR, "92_cross_genotype_genes_with_k119ub.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =============================================================================
# FISHER TESTS
# =============================================================================

k119ub_sets <- list(
  list(label = "P12 K119ub Gained",  genes = p12_up,    universe = p12_universe,   group = "P12"),
  list(label = "P12 K119ub Lost",    genes = p12_down,  universe = p12_universe,   group = "P12"),
  list(label = "Adult K119ub Gained", genes = adult_up,  universe = adult_universe, group = "Adult"),
  list(label = "Adult K119ub Lost",   genes = adult_down, universe = adult_universe, group = "Adult"),
  list(label = "Dev K119ub Up",      genes = dev_up,    universe = dev_universe,   group = "Dev"),
  list(label = "Dev K119ub Down",    genes = dev_down,  universe = dev_universe,   group = "Dev")
)

class_sets <- list(
  "Mutant-unique mC↓/hmC↑"  = cross$gene[cross$coord_class == "Mutant-unique"],
  "Control-unique mC↓/hmC↑" = cross$gene[cross$coord_class == "Control-unique"],
  "Shared mC↓/hmC↑"         = cross$gene[cross$coord_class == "Shared"]
)

cat("\nFisher exact tests:\n")
fisher_results <- dplyr::bind_rows(lapply(k119ub_sets, function(mark) {
  dplyr::bind_rows(lapply(names(class_sets), function(class_name) {
    fisher_overlap(test = sprintf("%s x %s", class_name, mark$label),
                   group = mark$group,
                   set_a = intersect(class_sets[[class_name]], mark$universe),
                   set_b = intersect(mark$genes, mark$universe),
                   universe = mark$universe)
  }))
})) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))

# --- Developmental trajectory tests (Emerging = Adult Gained, not P12 Gained) ---
trajectory_universe <- intersect(p12_universe, adult_universe)
cat(sprintf("\nTrajectory universe (genes with any K119ub peak at both P12 and Adult): %d\n",
            length(trajectory_universe)))

trajectory_sets <- list(
  list(label = "K119ub Emerging (Adult Gained, not P12)", genes = intersect(setdiff(adult_up, p12_up), trajectory_universe), group = "Trajectory"),
  list(label = "K119ub Persistent (Gained at both)",      genes = intersect(intersect(p12_up, adult_up), trajectory_universe), group = "Trajectory"),
  list(label = "K119ub Resolving (P12 Gained, not Adult)", genes = intersect(setdiff(p12_up, adult_up), trajectory_universe), group = "Trajectory")
)

cat("\nTrajectory Fisher exact tests:\n")
trajectory_results <- dplyr::bind_rows(lapply(trajectory_sets, function(mark) {
  dplyr::bind_rows(lapply(names(class_sets), function(class_name) {
    fisher_overlap(test = sprintf("%s x %s", class_name, mark$label),
                   group = mark$group,
                   set_a = intersect(class_sets[[class_name]], trajectory_universe),
                   set_b = mark$genes,
                   universe = trajectory_universe)
  }))
})) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))

fisher_results <- dplyr::bind_rows(fisher_results, trajectory_results)

write.table(fisher_results, file.path(TABLES_DIR, "92_k119ub_fisher_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

subtitle_text <- sprintf("P12: %d | Adult: %d | Dev: %d | Trajectory (P12+Adult): %d genes",
                         length(p12_universe), length(adult_universe), length(dev_universe), length(trajectory_universe))

save_multiformat_ggplot(
  plot_observed_vs_expected(fisher_results, "Cross-Genotype Classes x H2AK119ub (PI DiffBind)",
                            subtitle_text, ncol = 3),
  file.path(SEC92_DIR, "92a_observed_vs_expected"), width = 14, height = 16)

save_multiformat_ggplot(
  plot_fisher_forest(fisher_results, "Cross-Genotype Classes x H2AK119ub (PI DiffBind)", subtitle_text),
  file.path(SEC92_DIR, "92b_forest"), width = 12, height = 11)

# =============================================================================
# 92c: K119ub CLASS COMPOSITION PER TIMECOURSE CLASS
# =============================================================================

cat("\nCreating Figure 92c: K119ub class composition per timecourse class...\n")

composition_data <- dplyr::bind_rows(
  cross_k119ub %>%
    dplyr::filter(gene %in% p12_universe) %>%
    dplyr::count(coord_class, k119ub_class = p12_k119ub, name = "n") %>%
    dplyr::mutate(timepoint = "P12"),
  cross_k119ub %>%
    dplyr::filter(gene %in% adult_universe) %>%
    dplyr::count(coord_class, k119ub_class = adult_k119ub, name = "n") %>%
    dplyr::mutate(timepoint = "Adult"),
  cross_k119ub %>%
    dplyr::filter(gene %in% dev_universe) %>%
    dplyr::count(coord_class, k119ub_class = dev_k119ub, name = "n") %>%
    dplyr::mutate(timepoint = "Dev")
) %>%
  dplyr::group_by(coord_class, timepoint) %>%
  dplyr::mutate(percent = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    k119ub_class = factor(k119ub_class, levels = c("Gained", "Lost", "Invariant", "No peak")),
    coord_class = factor(coord_class, levels = names(COLORS$cross_class))
  )

write.table(composition_data, file.path(TABLES_DIR, "92_k119ub_class_composition.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

K119UB_CLASS_COLORS <- c("Gained" = "#756BB1", "Lost" = "#74C476",
                         "Invariant" = "grey70", "No peak" = "grey90")

p_comp <- ggplot(composition_data %>% dplyr::filter(coord_class != "Neither"),
                 aes(x = coord_class, y = percent, fill = k119ub_class)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = ifelse(percent > 3, sprintf("%.0f%%", percent), "")),
            position = position_stack(vjust = 0.5), size = 2.8) +
  facet_wrap(~timepoint) +
  scale_fill_manual(values = K119UB_CLASS_COLORS, name = "K119ub DiffBind class") +
  labs(title = "K119ub Class Composition per Timecourse Class (PI DiffBind)",
       subtitle = "Genes with any K119ub peak, by coord_class",
       x = NULL, y = "Percent of class genes with a peak") +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top")
save_multiformat_ggplot(p_comp, file.path(SEC92_DIR, "92c_k119ub_class_composition"),
                        width = 14, height = 7)

# =============================================================================
# 92d: K119ub DEVELOPMENTAL TRAJECTORY PER TIMECOURSE CLASS
# =============================================================================

cat("\nCreating Figure 92d: K119ub developmental trajectory per timecourse class...\n")

TRAJECTORY_COLORS <- c("Emerging" = "#E07060", "Persistent" = "#756BB1",
                       "Resolving" = "#74C476", "Neither" = "grey85")

trajectory_data <- cross_k119ub %>%
  dplyr::filter(gene %in% trajectory_universe, coord_class != "Neither") %>%
  dplyr::count(coord_class, k119ub_trajectory, name = "n") %>%
  dplyr::group_by(coord_class) %>%
  dplyr::mutate(percent = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    k119ub_trajectory = factor(k119ub_trajectory, levels = names(TRAJECTORY_COLORS)),
    coord_class = factor(coord_class, levels = names(COLORS$cross_class))
  )

write.table(trajectory_data, file.path(TABLES_DIR, "92_k119ub_trajectory_composition.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Trajectory composition per coord_class:\n")
print(as.data.frame(trajectory_data), row.names = FALSE)

p_trajectory <- ggplot(trajectory_data, aes(x = coord_class, y = percent, fill = k119ub_trajectory)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = ifelse(percent > 2, sprintf("%d\n(%.0f%%)", n, percent), "")),
            position = position_stack(vjust = 0.5), size = 2.8, lineheight = 0.9) +
  scale_fill_manual(values = TRAJECTORY_COLORS, name = "K119ub trajectory\n(P12 vs Adult Gained)") +
  labs(title = "K119ub Developmental Trajectory per Timecourse Class",
       subtitle = sprintf("Emerging = Adult Gained, not P12 Gained (K119ub difference grew over development) | %d genes with peaks at both timepoints",
                          length(trajectory_universe)),
       x = NULL, y = "Percent of class") +
  theme_biomodal() +
  theme(legend.position = "top")
save_multiformat_ggplot(p_trajectory, file.path(SEC92_DIR, "92d_k119ub_trajectory"),
                        width = 10, height = 7)

cat("\nSection 92 complete.\n\n")
