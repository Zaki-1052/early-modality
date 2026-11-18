# viz_sections/section_98_go_grouped_expression_heatmap.R
# Section 98: GO-Grouped Expression Heatmap (P12 vs Adult)
#
# Groups coord_dominant DM genes into six biological categories from
# Zhu et al. 2016 (Neuron, Figure 1E) and plots ctrl-vs-mut log2FC
# at P12 and adult as a faceted heatmap.
#
# Categories: Transcription factor, Adult cerebellum, Ion channel,
#   Ligand-gated ion channel, Synapse, Axon guidance.
# Adult cerebellum uses Allen Mouse Brain Atlas P56 differential search.
# Atoh1 (Math1) is force-included in Transcription factor.
#
# Data:
#   P12:   data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx
#   Adult: mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx
#   Allen: data/allen_cerebellum_enriched_genes.tsv
#
# Panels:
#   98a  Expression heatmap (geom_tile, diverging, log2FC KO vs ctrl)
#   98b  Summary bar (expression direction per category)
#   98c  Atoh1 detail strip
#
# Table:
#   98_go_category_gene_assignments.tsv
#
# Run from the repo root:
#   Rscript viz_sections/section_98_go_grouped_expression_heatmap.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(readxl)
  library(GO.db)
})

cat("\n================================================================================\n")
cat("SECTION 98: GO-GROUPED EXPRESSION HEATMAP (P12 vs ADULT)\n")
cat("================================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

P12_EXCEL   <- file.path(BASE_DIR, "data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx")
ADULT_EXCEL <- "/Users/zakiralibhai/Documents/GitHub/mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"
ALLEN_FILE  <- file.path(BASE_DIR, "data/allen_cerebellum_enriched_genes.tsv")

MAX_GENES_PER_CATEGORY <- 25

CATEGORY_ORDER <- c(
  "Transcription factor",
  "Adult cerebellum",
  "Ion channel",
  "Ligand-gated ion channel",
  "Synapse",
  "Axon guidance"
)

# GO regex patterns per category (searched across all ontologies)
GO_PATTERNS <- list(
  "Transcription factor"      = "transcription factor",
  "Ion channel"               = "ion channel",
  "Ligand-gated ion channel"  = "ligand.gated.*ion channel",
  "Synapse"                   = "synap",
  "Axon guidance"             = "axon guidance"
)

# Priority: genes in multiple categories get assigned to the first match
PRIORITY_ORDER <- c(
  "Ligand-gated ion channel",
  "Ion channel",
  "Synapse",
  "Axon guidance",
  "Transcription factor",
  "Adult cerebellum"
)

SEC98_DIR <- file.path(OUTPUT_DIR, "98_go_grouped_expression_heatmap")

# =============================================================================
# VALIDATE INPUTS
# =============================================================================

stopifnot(file.exists(P12_EXCEL))
stopifnot(file.exists(ADULT_EXCEL))
stopifnot(file.exists(ALLEN_FILE))
cat(sprintf("  P12 file:   %s\n", P12_EXCEL))
cat(sprintf("  Adult file: %s\n", ADULT_EXCEL))
cat(sprintf("  Allen file: %s\n", ALLEN_FILE))

# =============================================================================
# LOAD RNA-seq DATA
# =============================================================================

cat("\nLoading P12 RNA-seq...\n")
p12_rna <- read_excel(P12_EXCEL) %>%
  dplyr::select(gene = ensembl_gene_id, baseMean, log2FC = log2FoldChange, padj) %>%
  dplyr::filter(!is.na(gene) & gene != "")
cat(sprintf("  %d genes loaded\n", nrow(p12_rna)))

cat("Loading adult RNA-seq...\n")
adult_rna <- read_excel(ADULT_EXCEL) %>%
  dplyr::select(gene = ensembl_gene_id, baseMean, log2FC = log2FoldChange, padj) %>%
  dplyr::filter(!is.na(gene) & gene != "")
cat(sprintf("  %d genes loaded\n", nrow(adult_rna)))

# =============================================================================
# LOAD ALLEN CEREBELLUM GENE LIST
# =============================================================================

cat("\nLoading Allen cerebellum enriched genes...\n")
allen_raw <- read.table(ALLEN_FILE, header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE, comment.char = "#")
allen_genes <- unique(allen_raw$gene_symbol)
cat(sprintf("  %d unique Allen cerebellum-enriched genes (fold-change %.1f to %.1f)\n",
            length(allen_genes),
            max(allen_raw$fold_change), min(allen_raw$fold_change)))

# =============================================================================
# DERIVE GO CATEGORY GENE SETS
# =============================================================================

cat("\n--- Deriving GO category gene sets ---\n")

all_go_terms <- AnnotationDbi::select(GO.db,
  keys = AnnotationDbi::keys(GO.db, keytype = "GOID"),
  keytype = "GOID",
  columns = c("GOID", "TERM", "ONTOLOGY")
)
all_go_terms <- all_go_terms[!is.na(all_go_terms$TERM), ]
cat(sprintf("  GO.db: %d terms loaded\n", nrow(all_go_terms)))

coord_genes <- DIRECTION_GENE_SETS$coord_dominant
cat(sprintf("  coord_dominant universe: %d genes\n", length(coord_genes)))

go_category_genes <- list()

for (cat_name in names(GO_PATTERNS)) {
  pattern <- GO_PATTERNS[[cat_name]]

  matched_terms <- all_go_terms[grepl(pattern, all_go_terms$TERM, ignore.case = TRUE), ]
  cat(sprintf("\n  %s:\n", cat_name))
  cat(sprintf("    Pattern: '%s'\n", pattern))
  cat(sprintf("    GO terms matched: %d\n", nrow(matched_terms)))

  if (nrow(matched_terms) == 0) {
    go_category_genes[[cat_name]] <- character(0)
    cat("    WARNING: no GO terms matched\n")
    next
  }

  cat(sprintf("    Examples: %s\n",
              paste(head(matched_terms$TERM, 3), collapse = "; ")))

  annotated <- AnnotationDbi::select(org.Mm.eg.db,
    keys = unique(matched_terms$GOID),
    keytype = "GOALL",
    columns = c("ENTREZID", "SYMBOL")
  )
  annotated <- annotated[!is.na(annotated$SYMBOL) & annotated$SYMBOL != "", ]
  all_symbols <- unique(annotated$SYMBOL)
  in_universe <- intersect(all_symbols, coord_genes)

  cat(sprintf("    All annotated genes: %d\n", length(all_symbols)))
  cat(sprintf("    In coord_dominant: %d\n", length(in_universe)))

  go_category_genes[[cat_name]] <- in_universe
}

# Adult cerebellum: Allen-derived (primary) and GO-derived (comparison)
cat("\n  Adult cerebellum:\n")

allen_in_universe <- intersect(allen_genes, coord_genes)
cat(sprintf("    Allen genes in coord_dominant: %d / %d\n",
            length(allen_in_universe), length(allen_genes)))

cerebell_terms <- all_go_terms[grepl("cerebell", all_go_terms$TERM, ignore.case = TRUE) &
                               all_go_terms$ONTOLOGY == "BP", ]
cat(sprintf("    GO cerebellar BP terms: %d\n", nrow(cerebell_terms)))

if (nrow(cerebell_terms) > 0) {
  cerebell_annotated <- AnnotationDbi::select(org.Mm.eg.db,
    keys = unique(cerebell_terms$GOID),
    keytype = "GOALL",
    columns = c("ENTREZID", "SYMBOL")
  )
  cerebell_annotated <- cerebell_annotated[!is.na(cerebell_annotated$SYMBOL) &
                                           cerebell_annotated$SYMBOL != "", ]
  go_cerebell_genes <- intersect(unique(cerebell_annotated$SYMBOL), coord_genes)
} else {
  go_cerebell_genes <- character(0)
}
cat(sprintf("    GO cerebellar genes in coord_dominant: %d\n", length(go_cerebell_genes)))

go_category_genes[["Adult cerebellum"]] <- allen_in_universe

both_sources <- intersect(allen_in_universe, go_cerebell_genes)
cat(sprintf("    Overlap (Allen AND GO): %d\n", length(both_sources)))

# =============================================================================
# FORCE-INCLUDE Atoh1 IN TRANSCRIPTION FACTOR
# =============================================================================

if (!("Atoh1" %in% go_category_genes[["Transcription factor"]])) {
  go_category_genes[["Transcription factor"]] <- c(
    go_category_genes[["Transcription factor"]], "Atoh1"
  )
  cat("\n  Atoh1 force-added to Transcription factor\n")
} else {
  cat("\n  Atoh1 already in Transcription factor via GO\n")
}

# =============================================================================
# ASSIGN EACH GENE TO ONE CATEGORY (priority order)
# =============================================================================

cat("\n--- Assigning genes to categories (priority dedup) ---\n")

assigned <- character(0)
gene_assignments <- data.frame(
  gene = character(0),
  go_category = character(0),
  stringsAsFactors = FALSE
)

for (cat_name in PRIORITY_ORDER) {
  genes_in_cat <- go_category_genes[[cat_name]]
  available <- setdiff(genes_in_cat, assigned)
  if (length(available) > 0) {
    gene_assignments <- rbind(gene_assignments, data.frame(
      gene = available,
      go_category = cat_name,
      stringsAsFactors = FALSE
    ))
    assigned <- c(assigned, available)
  }
  removed <- length(genes_in_cat) - length(available)
  cat(sprintf("  %-28s: %d genes (%d removed as duplicates)\n",
              cat_name, length(available), removed))
}

cat(sprintf("\n  Total assigned: %d genes across %d categories\n",
            nrow(gene_assignments), length(unique(gene_assignments$go_category))))

# =============================================================================
# JOIN WITH COORDINATED CHANGES (for combined_effect ranking)
# =============================================================================

coord_table_path <- file.path(TABLES_DIR, "coordinated_changes.tsv")
if (file.exists(coord_table_path)) {
  coord_table <- read.table(coord_table_path, header = TRUE, sep = "\t",
                            stringsAsFactors = FALSE, quote = "")
  gene_assignments <- gene_assignments %>%
    dplyr::left_join(
      coord_table %>% dplyr::select(gene, mc_diff, hmc_diff, combined_effect),
      by = "gene"
    )
} else {
  gene_assignments$mc_diff <- NA_real_
  gene_assignments$hmc_diff <- NA_real_
  gene_assignments$combined_effect <- NA_real_
}

gene_assignments$in_coord_dominant <- gene_assignments$gene %in% coord_genes

# =============================================================================
# CAP AT MAX_GENES_PER_CATEGORY
# =============================================================================

cat(sprintf("\n--- Capping at %d genes per category ---\n", MAX_GENES_PER_CATEGORY))

capped <- gene_assignments %>%
  dplyr::group_by(go_category) %>%
  dplyr::arrange(dplyr::desc(combined_effect), .by_group = TRUE) %>%
  dplyr::mutate(
    rank = dplyr::row_number(),
    total_in_category = dplyr::n()
  ) %>%
  dplyr::filter(rank <= MAX_GENES_PER_CATEGORY | gene == "Atoh1") %>%
  dplyr::ungroup()

for (cat_name in CATEGORY_ORDER) {
  sub <- gene_assignments %>% dplyr::filter(go_category == cat_name)
  sub_capped <- capped %>% dplyr::filter(go_category == cat_name)
  if (nrow(sub) > nrow(sub_capped)) {
    cat(sprintf("  %-28s: %d → %d (capped)\n", cat_name, nrow(sub), nrow(sub_capped)))
  } else {
    cat(sprintf("  %-28s: %d (no cap needed)\n", cat_name, nrow(sub)))
  }
}

# =============================================================================
# JOIN WITH RNA-seq
# =============================================================================

cat("\n--- Joining with RNA-seq ---\n")

heatmap_df <- capped %>%
  dplyr::left_join(
    p12_rna %>% dplyr::select(gene, p12_log2FC = log2FC, p12_padj = padj, p12_baseMean = baseMean),
    by = "gene"
  ) %>%
  dplyr::left_join(
    adult_rna %>% dplyr::select(gene, adult_log2FC = log2FC, adult_padj = padj, adult_baseMean = baseMean),
    by = "gene"
  )

# Genes absent from a dataset get 0 (no expression, not missing data)
heatmap_df$p12_log2FC[is.na(heatmap_df$p12_log2FC)]       <- 0
heatmap_df$p12_padj[is.na(heatmap_df$p12_padj)]           <- 1
heatmap_df$p12_baseMean[is.na(heatmap_df$p12_baseMean)]   <- 0
heatmap_df$adult_log2FC[is.na(heatmap_df$adult_log2FC)]   <- 0
heatmap_df$adult_padj[is.na(heatmap_df$adult_padj)]       <- 1
heatmap_df$adult_baseMean[is.na(heatmap_df$adult_baseMean)] <- 0

n_p12_matched  <- sum(heatmap_df$p12_baseMean > 0)
n_adult_matched <- sum(heatmap_df$adult_baseMean > 0)
cat(sprintf("  %d / %d genes have P12 RNA-seq data\n", n_p12_matched, nrow(heatmap_df)))
cat(sprintf("  %d / %d genes have adult RNA-seq data\n", n_adult_matched, nrow(heatmap_df)))

# Atoh1 check
atoh1_row <- heatmap_df %>% dplyr::filter(gene == "Atoh1")
if (nrow(atoh1_row) == 1) {
  cat(sprintf("\n  Atoh1: P12 log2FC = %+.2f (padj = %.2f, baseMean = %.1f)\n",
              atoh1_row$p12_log2FC, atoh1_row$p12_padj, atoh1_row$p12_baseMean))
  cat(sprintf("         Adult log2FC = %+.2f (baseMean = %.1f)\n",
              atoh1_row$adult_log2FC, atoh1_row$adult_baseMean))
} else {
  stop("Atoh1 not found in heatmap data")
}

# =============================================================================
# ADD CEREBELLUM SOURCE COLUMN
# =============================================================================

heatmap_df$cerebellum_source <- NA_character_
cerebell_rows <- heatmap_df$go_category == "Adult cerebellum"
if (any(cerebell_rows)) {
  heatmap_df$cerebellum_source[cerebell_rows] <- ifelse(
    heatmap_df$gene[cerebell_rows] %in% both_sources, "both",
    ifelse(heatmap_df$gene[cerebell_rows] %in% go_cerebell_genes, "GO", "Allen")
  )
}

# =============================================================================
# PIVOT TO LONG FORMAT FOR HEATMAP
# =============================================================================

long_df <- heatmap_df %>%
  dplyr::select(gene, go_category, p12_log2FC, p12_padj, adult_log2FC, adult_padj) %>%
  tidyr::pivot_longer(
    cols = c(p12_log2FC, adult_log2FC),
    names_to = "timepoint_col",
    values_to = "log2FC"
  ) %>%
  dplyr::mutate(
    padj = ifelse(timepoint_col == "p12_log2FC", p12_padj, adult_padj),
    timepoint = ifelse(timepoint_col == "p12_log2FC", "P12", "Adult"),
    timepoint = factor(timepoint, levels = c("P12", "Adult")),
    go_category = factor(go_category, levels = CATEGORY_ORDER),
    sig_label = ifelse(padj < 0.05, "*", "")
  ) %>%
  dplyr::select(gene, go_category, timepoint, log2FC, padj, sig_label)

# Order genes within each category by P12 log2FC descending
gene_order <- heatmap_df %>%
  dplyr::arrange(
    factor(go_category, levels = CATEGORY_ORDER),
    dplyr::desc(p12_log2FC)
  ) %>%
  dplyr::pull(gene)

long_df$gene <- factor(long_df$gene, levels = rev(gene_order))

# Gene labels: Atoh1 gets "(Math1)" suffix
gene_labels <- levels(long_df$gene)
gene_labels[gene_labels == "Atoh1"] <- "Atoh1 (Math1)"
names(gene_labels) <- levels(long_df$gene)

# =============================================================================
# PANEL 98a: EXPRESSION HEATMAP
# =============================================================================

cat("\n--- Panel 98a: GO-grouped expression heatmap ---\n")

dir.create(SEC98_DIR, recursive = TRUE, showWarnings = FALSE)

max_abs <- max(abs(long_df$log2FC), na.rm = TRUE)

n_genes <- length(unique(long_df$gene))
plot_height <- max(8, 0.3 * n_genes + 3)

p_98a <- ggplot(long_df, aes(x = timepoint, y = gene, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = ifelse(log2FC == 0, "0", sprintf("%+.1f", log2FC))),
            size = 2.8, color = "grey20") +
  geom_text(aes(label = sig_label), size = 4, color = "black",
            vjust = -0.3, fontface = "bold") +
  facet_grid(go_category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#D73027",
    midpoint = 0, limits = c(-max_abs, max_abs),
    name = "log2FC\n(KO vs Ctrl)"
  ) +
  scale_y_discrete(labels = gene_labels) +
  labs(
    title    = "Expression of Coordinated DM Genes by GO Category",
    subtitle = sprintf(
      "P12 and adult log2FC (KO vs ctrl) | coord_dominant genes (n = %d) | * = padj < 0.05\nCategories after Zhu et al. 2016; Adult cerebellum from Allen Mouse Brain Atlas P56",
      length(coord_genes)
    ),
    x = NULL, y = NULL
  ) +
  theme_biomodal() +
  theme(
    panel.grid        = element_blank(),
    panel.spacing     = unit(0.3, "lines"),
    axis.text.x       = element_text(face = "bold", size = 11),
    axis.text.y       = element_text(face = "italic", size = 8),
    strip.placement   = "outside",
    strip.text.y.left = element_text(face = "bold", size = 8, angle = 0),
    plot.title        = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle     = element_text(hjust = 0.5, size = 8, color = "grey40"),
    legend.position   = "right"
  )

save_multiformat_ggplot(p_98a,
  file.path(SEC98_DIR, "98a_go_expression_heatmap"),
  width = 8, height = plot_height, dpi = 300)

# =============================================================================
# PANEL 98b: SUMMARY BAR (expression direction per category)
# =============================================================================

cat("\n--- Panel 98b: Expression direction summary ---\n")

summary_df <- heatmap_df %>%
  dplyr::mutate(
    p12_direction = dplyr::case_when(
      p12_padj < 0.05 & p12_log2FC > 0 ~ "Up",
      p12_padj < 0.05 & p12_log2FC < 0 ~ "Down",
      TRUE ~ "NS"
    ),
    go_category = factor(go_category, levels = CATEGORY_ORDER)
  ) %>%
  dplyr::count(go_category, p12_direction) %>%
  dplyr::mutate(p12_direction = factor(p12_direction, levels = c("Up", "Down", "NS")))

EXPR_COLORS <- c("Up" = "#D7191C", "Down" = "#2C7BB6", "NS" = "#999999")

p_98b <- ggplot(summary_df, aes(x = n, y = go_category, fill = p12_direction)) +
  geom_bar(stat = "identity", position = "stack") +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position = position_stack(vjust = 0.5), size = 3, color = "white") +
  scale_fill_manual(values = EXPR_COLORS, name = "P12 expression\n(KO vs Ctrl)") +
  scale_y_discrete(limits = rev(CATEGORY_ORDER)) +
  labs(
    title    = "Expression Direction at P12 by GO Category",
    subtitle = "padj < 0.05 for Up/Down classification",
    x = "Number of genes", y = NULL
  ) +
  theme_biomodal() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
    legend.position = "right"
  )

save_multiformat_ggplot(p_98b,
  file.path(SEC98_DIR, "98b_expression_direction_summary"),
  width = 9, height = 5, dpi = 300)

# =============================================================================
# PANEL 98c: ATOH1 DETAIL STRIP
# =============================================================================

cat("\n--- Panel 98c: Atoh1 detail ---\n")

atoh1_long <- long_df %>% dplyr::filter(gene == "Atoh1")

p_98c <- ggplot(atoh1_long, aes(x = timepoint, y = "Atoh1 (Math1)", fill = log2FC)) +
  geom_tile(color = "white", linewidth = 1.5, width = 0.8, height = 0.8) +
  geom_text(aes(label = sprintf("%+.2f", log2FC)), size = 5, color = "grey20") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#D73027",
    midpoint = 0, limits = c(-max_abs, max_abs),
    name = "log2FC"
  ) +
  labs(
    title    = "Atoh1 (Math1) Expression: P12 vs Adult",
    subtitle = sprintf(
      "P12: log2FC = %+.2f, padj = %.2f, baseMean = %.0f | Adult: no expression (gene absent from DESeq2 output)\nCole's prediction: Math1 still highly expressed in mut vs ctrl at P12, no transcription in adult",
      atoh1_row$p12_log2FC, atoh1_row$p12_padj, atoh1_row$p12_baseMean
    ),
    x = NULL, y = NULL
  ) +
  theme_biomodal() +
  theme(
    panel.grid    = element_blank(),
    axis.text.x   = element_text(face = "bold", size = 12),
    axis.text.y   = element_text(face = "bold.italic", size = 12),
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")
  )

save_multiformat_ggplot(p_98c,
  file.path(SEC98_DIR, "98c_atoh1_detail"),
  width = 10, height = 3, dpi = 300)

# =============================================================================
# TABLE 98d: GENE ASSIGNMENTS
# =============================================================================

cat("\n--- Writing gene assignment table ---\n")

out_table <- heatmap_df %>%
  dplyr::select(
    gene, go_category, in_coord_dominant, cerebellum_source,
    p12_log2FC, p12_padj, p12_baseMean,
    adult_log2FC, adult_padj, adult_baseMean,
    mc_diff, hmc_diff, combined_effect
  ) %>%
  dplyr::arrange(
    factor(go_category, levels = CATEGORY_ORDER),
    dplyr::desc(combined_effect)
  )

write.table(out_table,
  file.path(TABLES_DIR, "98_go_category_gene_assignments.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
cat(sprintf("  Saved: 98_go_category_gene_assignments.tsv (%d genes)\n", nrow(out_table)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 98 COMPLETE\n")
cat("================================================================================\n\n")
cat(sprintf("  Categories: %d\n", length(unique(out_table$go_category))))
cat(sprintf("  Total genes in heatmap: %d\n", nrow(out_table)))
for (cat_name in CATEGORY_ORDER) {
  n <- sum(out_table$go_category == cat_name)
  if (n > 0) cat(sprintf("    %-28s: %d\n", cat_name, n))
}
cat(sprintf("\n  Atoh1 in Transcription factor: %s\n",
            ifelse("Atoh1" %in% out_table$gene[out_table$go_category == "Transcription factor"],
                   "yes", "NO — check force-include logic")))
cat(sprintf("  Output: %s\n", SEC98_DIR))
