# timecourse/scripts/section_93_mecp2_aging_timecourse.R
# Section 93: Do MeCP2 aging genes track the section 90 methylation timecourse classes?
#
# MeCP2 aging genes use the method of mariner_hi-c section 84, aging_up_genes():
# FDR < Q_THRESHOLD and adult > young, each peak assigned to its nearest gene.
#
# Rows in 93_mecp2_aging_fisher_results.tsv:
#   Section 84 reproduction  re-derives the stored section 84 result; stops on a mismatch
#   MeCP2 Mutant-unique      x Mutant-unique, Shared, Control-unique mC down / hmC up
#   MeCP2 Control-unique     x the same three classes
#   Section 84 direction     MeCP2 Mutant-unique x Mutant-unique mC up / hmC down
#   Late DMR set             section 84 late mC up / hmC down genes x the same three classes
#                            (that set and the classes share the eight P60 samples)
#
# Universe: section 90 genes whose symbol has a gene in TxDb.Mmusculus.UCSC.mm10.knownGene.
# The reproduction row uses the section 84 universe.
#
# Run from the repo root (needs section 90):
#   Rscript timecourse/scripts/section_93_mecp2_aging_timecourse.R

GENOTYPE <- "cross"
source("timecourse/scripts/_timecourse_config.R")

SEC93_DIR <- file.path(OUTPUT_DIR, "93_mecp2_aging_timecourse")

cat("================================================================================\n")
cat("SECTION 93: MeCP2 AGING x CROSS-GENOTYPE CLASSES\n")
cat("================================================================================\n\n")

aging_up_genes <- function(filepath, label) {
  df <- read_gene_table(filepath, c("seqnames", "start", "end", "Fold", "FDR"))
  df$Fold <- -df$Fold
  up <- df[df$FDR < Q_THRESHOLD & df$Fold > 0, , drop = FALSE]
  cat(sprintf("  %s: %d age-increased peaks (FDR < %.2f, adult > young)\n",
              label, nrow(up), Q_THRESHOLD))
  gr <- GenomicRanges::GRanges(seqnames = up$seqnames,
                               ranges = IRanges::IRanges(start = up$start, end = up$end))
  anno <- ChIPseeker::annotatePeak(gr, TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene,
                                   annoDb = "org.Mm.eg.db", level = "gene", verbose = FALSE)
  symbols <- as.data.frame(anno)$SYMBOL
  genes <- unique(symbols[!is.na(symbols) & symbols != ""])
  cat(sprintf("  %s: %d unique age-increased genes\n", label, length(genes)))
  genes
}

cat("Deriving MeCP2 aging genes...\n")
ctrl_aging <- aging_up_genes(MECP2_AGING_FILES$ctrl_aging, "Control aging")
mut_aging  <- aging_up_genes(MECP2_AGING_FILES$mut_aging, "Mutant aging")
mut_unique_aging  <- setdiff(mut_aging, ctrl_aging)
ctrl_unique_aging <- setdiff(ctrl_aging, mut_aging)
cat(sprintf("  Mutant-unique: %d | Control-unique: %d | Shared: %d\n",
            length(mut_unique_aging), length(ctrl_unique_aging),
            length(intersect(mut_aging, ctrl_aging))))

# =============================================================================
# SECTION 84 REPRODUCTION
# =============================================================================

cat("\nReproducing the stored section 84 result:\n")
reference <- read_gene_table(SECTION_84_TABLES$overlap, c("a", "b", "c", "d", "odds_ratio", "p_value"))
stopifnot(nrow(reference) == 1)

read_gene_symbols <- function(path) {
  symbols <- read_gene_table(path, "gene")$gene
  unique(symbols[!is.na(symbols) & symbols != ""])
}
late_coordinated <- read_gene_symbols(SECTION_84_TABLES$coordinated)
late_universe    <- read_gene_symbols(SECTION_84_TABLES$universe)

reproduction <- fisher_overlap(
  test = "Section 84 reproduction: MeCP2 Mutant-unique x late mC↑/hmC↓",
  group = "Section 84 reproduction",
  set_a = mut_unique_aging, set_b = late_coordinated, universe = late_universe)

if (!all(reproduction[, c("a", "b", "c", "d")] == reference[, c("a", "b", "c", "d")])) {
  stop(sprintf("Section 84 result not reproduced. Stored a=%d b=%d c=%d d=%d, derived a=%d b=%d c=%d d=%d",
               reference$a, reference$b, reference$c, reference$d,
               reproduction$a, reproduction$b, reproduction$c, reproduction$d))
}
cat(sprintf("  Matches the stored table: a=%d b=%d c=%d d=%d, OR=%.3f\n",
            reference$a, reference$b, reference$c, reference$d, reference$odds_ratio))

# =============================================================================
# TIMECOURSE TESTS
# =============================================================================

cross <- load_cross_genotype_table()

txdb_gene_ids <- AnnotationDbi::keys(TxDb.Mmusculus.UCSC.mm10.knownGene, keytype = "GENEID")
txdb_symbols <- AnnotationDbi::mapIds(org.Mm.eg.db, keys = txdb_gene_ids, column = "SYMBOL",
                                      keytype = "ENTREZID", multiVals = "first")
universe <- intersect(cross$gene, unique(txdb_symbols[!is.na(txdb_symbols)]))
cat(sprintf("\nUniverse: %d of %d section 90 genes have a TxDb gene\n", length(universe), nrow(cross)))

coord_classes <- list(
  "Mutant-unique"  = cross$gene[cross$coord_class == "Mutant-unique"],
  "Shared"         = cross$gene[cross$coord_class == "Shared"],
  "Control-unique" = cross$gene[cross$coord_class == "Control-unique"]
)

test_against_classes <- function(set_a, set_a_label, group) {
  dplyr::bind_rows(lapply(names(coord_classes), function(class_name) {
    fisher_overlap(test = sprintf("%s x timecourse %s mC↓/hmC↑", set_a_label, class_name),
                   group = group, set_a = set_a, set_b = coord_classes[[class_name]],
                   universe = universe)
  }))
}

cat("\nFisher exact tests:\n")
mut_unique_rows  <- test_against_classes(mut_unique_aging, "MeCP2 Mutant-unique", "MeCP2 Mutant-unique aging")
ctrl_unique_rows <- test_against_classes(ctrl_unique_aging, "MeCP2 Control-unique", "MeCP2 Control-unique aging")
direction_row <- fisher_overlap(
  test = "MeCP2 Mutant-unique x timecourse Mutant-unique mC↑/hmC↓",
  group = "Section 84 direction",
  set_a = mut_unique_aging,
  set_b = cross$gene[cross$opposite_class == "Mutant-unique"],
  universe = universe)
late_dmr_rows <- test_against_classes(late_coordinated, "Late mC↑/hmC↓", "Late DMR set")

timecourse_results <- dplyr::bind_rows(mut_unique_rows, ctrl_unique_rows, direction_row, late_dmr_rows) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH"))
all_results <- dplyr::bind_rows(reproduction %>% dplyr::mutate(p_adj = NA_real_), timecourse_results)

write.table(all_results, file.path(TABLES_DIR, "93_mecp2_aging_fisher_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

gene_classes <- cross %>%
  dplyr::transmute(
    gene, coord_class, any_sig_class, opposite_class,
    mecp2_aging_class = dplyr::case_when(
      gene %in% mut_unique_aging  ~ "Mutant-unique",
      gene %in% ctrl_unique_aging ~ "Control-unique",
      gene %in% mut_aging         ~ "Shared",
      TRUE                        ~ "Neither"
    ),
    in_late_coordinated = gene %in% late_coordinated,
    in_universe = gene %in% universe
  )
write.table(gene_classes, file.path(TABLES_DIR, "93_mecp2_x_timecourse_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nMeCP2 aging class x coord_class, section 90 genes:\n")
print(table(mecp2 = gene_classes$mecp2_aging_class, timecourse = gene_classes$coord_class))

# =============================================================================
# FIGURES
# =============================================================================

cat("\nCreating figures...\n")

p_bars <- plot_observed_vs_expected(
  mut_unique_rows,
  "MeCP2 Mutant-Unique Aging Genes x Methylation Timecourse Classes",
  sprintf("Stored section 84 result for comparison: OR = %.2f, p = %.1e (late mC↑/hmC↓ set, not a timecourse class)",
          reference$odds_ratio, reference$p_value),
  ncol = 3)
save_multiformat_ggplot(p_bars, file.path(SEC93_DIR, "93a_observed_vs_expected"), width = 13, height = 5.5)

p_forest <- plot_fisher_forest(
  all_results,
  "MeCP2 Aging Genes x Methylation Timecourse Classes",
  sprintf("Solid line: stored section 84 OR = %.2f | timecourse universe: %d genes",
          reference$odds_ratio, length(universe))
) +
  geom_vline(xintercept = reference$odds_ratio, color = "black", linewidth = 0.4)
save_multiformat_ggplot(p_forest, file.path(SEC93_DIR, "93b_forest"), width = 12, height = 8)

cat("\nSection 93 complete.\n\n")
