# timecourse/scripts/section_91_mutant_unique_enrichment.R
# Section 91: GO and KEGG enrichment of the section 90 gene classes
#
#   91a  GO BP, CC, MF per gene set
#   91b  KEGG per gene set
#   91c  compareCluster across Mutant-unique, Shared and Control-unique mC down / hmC up genes
#
# Universe: all genes in 90_cross_genotype_gene_table.tsv.
#
# Run from the repo root (needs section 90):
#   Rscript timecourse/scripts/section_91_mutant_unique_enrichment.R

GENOTYPE <- "cross"
source("timecourse/scripts/_timecourse_config.R")

SEC91_DIR <- file.path(OUTPUT_DIR, "91_mutant_unique_enrichment")
GO_Q_CUTOFF   <- 0.05
KEGG_Q_CUTOFF <- 0.1
SHOW_CATEGORY <- 15
N_TERMS_IN_LOG <- 10

cat("================================================================================\n")
cat("SECTION 91: GO/KEGG ENRICHMENT OF CROSS-GENOTYPE CLASSES\n")
cat("================================================================================\n\n")

cross <- load_cross_genotype_table()

GENE_SETS <- list(
  mut_unique_coord    = cross$gene[cross$coord_class == "Mutant-unique"],
  shared_coord        = cross$gene[cross$coord_class == "Shared"],
  ctrl_unique_coord   = cross$gene[cross$coord_class == "Control-unique"],
  mut_unique_any_sig  = cross$gene[cross$any_sig_class == "Mutant-unique"],
  ctrl_unique_any_sig = cross$gene[cross$any_sig_class == "Control-unique"]
)

SET_TITLES <- c(
  mut_unique_coord    = "Mutant-unique mC↓/hmC↑ genes",
  shared_coord        = "Shared mC↓/hmC↑ genes",
  ctrl_unique_coord   = "Control-unique mC↓/hmC↑ genes",
  mut_unique_any_sig  = "Mutant-unique genes, any significant DMR",
  ctrl_unique_any_sig = "Control-unique genes, any significant DMR"
)
stopifnot(setequal(names(GENE_SETS), names(SET_TITLES)))

symbols_to_entrez <- function(symbols, label) {
  ids <- suppressWarnings(bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
                               OrgDb = org.Mm.eg.db))
  cat(sprintf("  %s: %d / %d symbols converted to Entrez IDs (%.1f%%)\n", label,
              length(unique(ids$SYMBOL)), length(unique(symbols)),
              100 * length(unique(ids$SYMBOL)) / length(unique(symbols))))
  unique(ids$ENTREZID)
}

cat("Universe and gene sets:\n")
universe_entrez <- symbols_to_entrez(cross$gene, "universe")

save_enrichment <- function(res, set_name, analysis, panel) {
  write.table(res@result, file.path(TABLES_DIR, sprintf("91_enrichment_%s_%s.tsv", set_name, analysis)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  significant_terms <- as.data.frame(res)
  cat(sprintf("    %s: %d terms tested, %d pass cutoff\n", analysis, nrow(res@result),
              nrow(significant_terms)))
  if (nrow(significant_terms) == 0) return(invisible(NULL))

  cat(sprintf("      top terms: %s\n",
              paste(head(significant_terms$Description, N_TERMS_IN_LOG), collapse = "; ")))
  p <- dotplot(res, showCategory = SHOW_CATEGORY) +
    labs(title = sprintf("%s: %s", toupper(gsub("_", " ", analysis)), SET_TITLES[[set_name]]),
         subtitle = sprintf("n = %d genes | universe: %d genes in both timecourses",
                            length(GENE_SETS[[set_name]]), nrow(cross))) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))
  save_multiformat_ggplot(p, file.path(SEC91_DIR, sprintf("%s_%s_%s", panel, analysis, set_name)),
                          width = 10, height = 10)
}

run_set_enrichment <- function(set_name) {
  cat(sprintf("\n--- %s (%s) ---\n", set_name, SET_TITLES[[set_name]]))
  stopifnot(length(GENE_SETS[[set_name]]) > 0)
  gene_entrez <- symbols_to_entrez(GENE_SETS[[set_name]], set_name)

  for (ont in c("BP", "CC", "MF")) {
    res <- enrichGO(gene = gene_entrez, universe = universe_entrez,
                    OrgDb = org.Mm.eg.db, ont = ont, pAdjustMethod = "BH",
                    qvalueCutoff = GO_Q_CUTOFF, readable = TRUE)
    if (is.null(res)) stop(sprintf("enrichGO returned NULL for %s %s", set_name, ont))
    save_enrichment(res, set_name, paste0("go_", tolower(ont)), "91a")
  }

  kegg <- enrichKEGG(gene = gene_entrez, universe = universe_entrez,
                     organism = "mmu", pAdjustMethod = "BH", qvalueCutoff = KEGG_Q_CUTOFF)
  if (is.null(kegg)) stop(sprintf("enrichKEGG returned NULL for %s", set_name))
  save_enrichment(kegg, set_name, "kegg", "91b")

  gene_entrez
}

set_entrez <- lapply(names(GENE_SETS), run_set_enrichment)
names(set_entrez) <- names(GENE_SETS)

# =============================================================================
# 91c: COMPARECLUSTER ACROSS THE mC DOWN / hmC UP CLASSES
# =============================================================================

cat("\nRunning compareCluster across Mutant-unique, Shared and Control-unique genes...\n")

compare_sets <- list(
  "Mutant-unique"  = set_entrez$mut_unique_coord,
  "Shared"         = set_entrez$shared_coord,
  "Control-unique" = set_entrez$ctrl_unique_coord
)

cc_results <- list(
  go_bp = compareCluster(compare_sets, fun = "enrichGO", universe = universe_entrez,
                         OrgDb = org.Mm.eg.db, ont = "BP", pAdjustMethod = "BH",
                         qvalueCutoff = GO_Q_CUTOFF, readable = TRUE),
  kegg = compareCluster(compare_sets, fun = "enrichKEGG", universe = universe_entrez,
                        organism = "mmu", pAdjustMethod = "BH", qvalueCutoff = KEGG_Q_CUTOFF)
)

for (cc_name in names(cc_results)) {
  cc_res <- cc_results[[cc_name]]
  if (is.null(cc_res)) {
    cat(sprintf("  compareCluster %s: no terms pass cutoff in any class; no table or plot\n", cc_name))
    next
  }
  write.table(cc_res@compareClusterResult,
              file.path(TABLES_DIR, sprintf("91_enrichment_compare_classes_%s.tsv", cc_name)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  compareCluster %s: %d significant rows; per class: %s\n", cc_name,
              nrow(cc_res@compareClusterResult),
              paste(names(table(cc_res@compareClusterResult$Cluster)),
                    table(cc_res@compareClusterResult$Cluster), sep = " = ", collapse = ", ")))
  p_cc <- dotplot(cc_res, showCategory = 10) +
    labs(title = sprintf("%s: mC↓/hmC↑ Classes Compared",
                         if (cc_name == "go_bp") "GO Biological Process" else "KEGG"),
         subtitle = sprintf("Universe: %d genes in both timecourses", nrow(cross))) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))
  save_multiformat_ggplot(p_cc, file.path(SEC91_DIR, sprintf("91c_compare_classes_%s", cc_name)),
                          width = 12, height = 12)
}

cat("\nSection 91 complete.\n\n")
