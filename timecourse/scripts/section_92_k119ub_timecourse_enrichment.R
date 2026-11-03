# timecourse/scripts/section_92_k119ub_timecourse_enrichment.R
# Section 92: Do the section 90 gene classes overlap P12 H2AK119ub changes?
#
# K119ub input: data/k119ub_p12_limma_gb.tsv, Mutant vs Control at P12.
# Universe: genes in the section 90 table with tested == TRUE in the K119ub table.
#
#   92a  observed vs expected overlap per Fisher test
#   92b  forest plot of odds ratios
#   92c  K119ub logFC by class, Wilcoxon rank-sum of each class vs all other tested genes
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
k119ub <- read_gene_table(K119UB_P12_LIMMA, c("gene", "tested", "logFC", "adj.P.Val", "k119ub_class"))
stopifnot(anyDuplicated(k119ub$gene) == 0, is.logical(k119ub$tested))

cross_k119ub <- cross %>%
  dplyr::left_join(k119ub %>% dplyr::select(gene, tested, logFC, adj.P.Val, k119ub_class), by = "gene")

cat(sprintf("Section 90 genes: %d\n", nrow(cross_k119ub)))
cat(sprintf("  absent from the K119ub table: %d\n", sum(is.na(cross_k119ub$tested))))
print(table(cross_k119ub$k119ub_class, useNA = "ifany"))

write.table(cross_k119ub, file.path(TABLES_DIR, "92_cross_genotype_genes_with_k119ub.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

tested_genes <- cross_k119ub %>% dplyr::filter(!is.na(tested), tested)
stopifnot(!anyNA(tested_genes$logFC))
universe <- tested_genes$gene
cat(sprintf("\nUniverse: %d section 90 genes with a tested K119ub value\n", length(universe)))

for (class_col in c("coord_class", "any_sig_class")) {
  cat(sprintf("\n%s, all section 90 genes vs tested genes:\n", class_col))
  print(table(all = cross_k119ub[[class_col]]))
  print(table(tested = tested_genes[[class_col]]))
}

# =============================================================================
# FISHER TESTS
# =============================================================================

k119ub_sets <- list(
  "K119ub Gained" = tested_genes$gene[tested_genes$k119ub_class == "Gained"],
  "K119ub Lost"   = tested_genes$gene[tested_genes$k119ub_class == "Lost"]
)

class_sets <- list(
  "Mutant-unique mC↓/hmC↑"   = tested_genes$gene[tested_genes$coord_class == "Mutant-unique"],
  "Control-unique mC↓/hmC↑"  = tested_genes$gene[tested_genes$coord_class == "Control-unique"],
  "Shared mC↓/hmC↑"          = tested_genes$gene[tested_genes$coord_class == "Shared"],
  "Mutant-unique any-sig"    = tested_genes$gene[tested_genes$any_sig_class == "Mutant-unique"],
  "Control-unique any-sig"   = tested_genes$gene[tested_genes$any_sig_class == "Control-unique"]
)

cat("\nFisher exact tests:\n")
fisher_results <- dplyr::bind_rows(lapply(names(k119ub_sets), function(mark_name) {
  dplyr::bind_rows(lapply(names(class_sets), function(class_name) {
    fisher_overlap(test = sprintf("%s x %s", class_name, mark_name),
                   group = mark_name,
                   set_a = class_sets[[class_name]],
                   set_b = k119ub_sets[[mark_name]],
                   universe = universe)
  }))
})) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))

write.table(fisher_results, file.path(TABLES_DIR, "92_k119ub_fisher_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

subtitle_text <- sprintf("K119ub: Mutant vs Control at P12 | universe: %d genes with a tested K119ub value",
                         length(universe))

save_multiformat_ggplot(
  plot_observed_vs_expected(fisher_results, "Cross-Genotype Classes x P12 H2AK119ub", subtitle_text, ncol = 5),
  file.path(SEC92_DIR, "92a_observed_vs_expected"), width = 17, height = 8)

save_multiformat_ggplot(
  plot_fisher_forest(fisher_results, "Cross-Genotype Classes x P12 H2AK119ub", subtitle_text),
  file.path(SEC92_DIR, "92b_forest"), width = 11, height = 7)

# =============================================================================
# 92c: K119ub logFC BY CLASS
# =============================================================================

cat("\nCreating Figure 92c: K119ub logFC by class...\n")

logfc_long <- dplyr::bind_rows(
  tested_genes %>% dplyr::transmute(gene, logFC, class = coord_class, definition = "mC↓/hmC↑ in both marks"),
  tested_genes %>% dplyr::transmute(gene, logFC, class = any_sig_class, definition = "Any significant DMR")
) %>%
  dplyr::mutate(class = factor(class, levels = names(COLORS$cross_class)))

logfc_tests <- logfc_long %>%
  dplyr::group_by(definition, class) %>%
  dplyr::group_modify(function(df, key) {
    other <- logfc_long$logFC[logfc_long$definition == key$definition &
                                logfc_long$class != key$class]
    data.frame(n = nrow(df), median_logFC = median(df$logFC), median_logFC_other = median(other),
               p_value = wilcox.test(df$logFC, other)$p.value)
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))
print(as.data.frame(logfc_tests), row.names = FALSE)
write.table(logfc_tests, file.path(TABLES_DIR, "92_k119ub_logfc_by_class.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_logfc <- ggplot(logfc_long, aes(x = class, y = logFC, fill = class)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_violin(alpha = 0.6, scale = "width", linewidth = 0.3) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  facet_wrap(~definition) +
  scale_fill_manual(values = COLORS$cross_class, guide = "none") +
  labs(title = "P12 K119ub logFC by Cross-Genotype Class",
       subtitle = "log2(Mutant - Control) | statistics in 92_k119ub_logfc_by_class.tsv",
       x = NULL, y = "K119ub logFC") +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_multiformat_ggplot(p_logfc, file.path(SEC92_DIR, "92c_k119ub_logfc_by_class"), width = 11, height = 6)

cat("\nSection 92 complete.\n\n")
