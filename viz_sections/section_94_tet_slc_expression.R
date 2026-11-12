# viz_sections/section_94_tet_slc_expression.R
# Section 94: Tet / SLC Vitamin-C Transporter Expression (P12 vs Adult)
#
# Compares baseMean expression of 7 genes across two developmental timepoints:
#   - TET enzymes: Tet1, Tet2, Tet3 (5mC → 5hmC oxidation)
#   - SLC transporters: Slc2a1/Slc2a3 (GLUT1/GLUT3, dehydroascorbic acid),
#                        Slc23a1/Slc23a2 (SVCT1/SVCT2, ascorbate)
#
# Data:
#   P12:   data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx  (DESeq2, 5 ctrl + 5 mut)
#   Adult: mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx
#
# Panels:
#   94a  Expression heatmap (geom_tile, sequential blue, log2 baseMean)
#   94b  Fold-change heatmap (geom_tile, diverging, adult-vs-P12 log2 ratio)
#   94c  Line plot (expression trajectory, all 7 genes, colored by family)
#   94d  Faceted line plot (one panel per gene family, free y-scale)
#
# Table:
#   94_tet_slc_expression_summary.tsv
#
# Run from the repo root:
#   Rscript viz_sections/section_94_tet_slc_expression.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readxl)
  library(ggrepel)
})

cat("\n================================================================================\n")
cat("SECTION 94: TET / SLC VITAMIN-C TRANSPORTER EXPRESSION (P12 vs ADULT)\n")
cat("================================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

P12_EXCEL   <- file.path(BASE_DIR, "data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx")
ADULT_EXCEL <- "/Users/zakiralibhai/Documents/GitHub/mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"

TARGET_GENES <- c("Tet1", "Tet2", "Tet3", "Slc2a1", "Slc2a3", "Slc23a1", "Slc23a2")

GENE_META <- data.frame(
  gene    = TARGET_GENES,
  family  = c("TET", "TET", "TET", "SLC (GLUT)", "SLC (GLUT)", "SLC (SVCT)", "SLC (SVCT)"),
  protein = c("TET1", "TET2", "TET3", "GLUT1", "GLUT3", "SVCT1", "SVCT2"),
  stringsAsFactors = FALSE
)

FAMILY_COLORS <- c("TET" = "#E41A1C", "SLC (GLUT)" = "#FF7F00", "SLC (SVCT)" = "#4DAF4A")

# =============================================================================
# VALIDATE INPUTS
# =============================================================================

stopifnot(file.exists(P12_EXCEL))
stopifnot(file.exists(ADULT_EXCEL))
cat(sprintf("  P12 file:   %s\n", P12_EXCEL))
cat(sprintf("  Adult file: %s\n", ADULT_EXCEL))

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
# EXTRACT TARGET GENES
# =============================================================================

cat("\nExtracting target genes...\n")

p12_targets <- p12_rna %>%
  dplyr::filter(gene %in% TARGET_GENES) %>%
  dplyr::mutate(timepoint = "P12")

adult_targets <- adult_rna %>%
  dplyr::filter(gene %in% TARGET_GENES) %>%
  dplyr::mutate(timepoint = "Adult")

# Validate all 7 found in each dataset
p12_missing   <- setdiff(TARGET_GENES, p12_targets$gene)
adult_missing <- setdiff(TARGET_GENES, adult_targets$gene)
if (length(p12_missing) > 0)   stop("P12 missing: ",   paste(p12_missing, collapse = ", "))
if (length(adult_missing) > 0) stop("Adult missing: ", paste(adult_missing, collapse = ", "))
cat(sprintf("  All 7 genes found in both datasets\n"))

# Long-form combined table with log2 expression
combined <- bind_rows(p12_targets, adult_targets) %>%
  dplyr::left_join(GENE_META, by = "gene") %>%
  dplyr::mutate(
    log2_expr  = log2(baseMean + 1),
    timepoint  = factor(timepoint, levels = c("P12", "Adult")),
    gene       = factor(gene, levels = TARGET_GENES),
    family     = factor(family, levels = c("TET", "SLC (GLUT)", "SLC (SVCT)"))
  )

# Wide-form fold-change table
fc_df <- p12_targets %>%
  dplyr::select(gene, p12_baseMean = baseMean, p12_log2FC = log2FC, p12_padj = padj) %>%
  dplyr::inner_join(
    adult_targets %>%
      dplyr::select(gene, adult_baseMean = baseMean, adult_log2FC = log2FC, adult_padj = padj),
    by = "gene"
  ) %>%
  dplyr::left_join(GENE_META, by = "gene") %>%
  dplyr::mutate(
    log2_expr_p12   = log2(p12_baseMean + 1),
    log2_expr_adult = log2(adult_baseMean + 1),
    log2_ratio      = log2_expr_adult - log2_expr_p12,
    direction       = ifelse(log2_ratio > 0, "Higher in Adult", "Higher in P12"),
    gene            = factor(gene, levels = TARGET_GENES),
    family          = factor(family, levels = c("TET", "SLC (GLUT)", "SLC (SVCT)"))
  )

cat("\n  Expression summary (baseMean):\n")
for (i in seq_len(nrow(fc_df))) {
  row <- fc_df[i, ]
  cat(sprintf("    %-8s  P12: %8.1f  Adult: %8.1f  log2 ratio: %+.2f  (%s)\n",
              row$gene, row$p12_baseMean, row$adult_baseMean, row$log2_ratio, row$direction))
}

# =============================================================================
# PANEL 94a: Expression Level Heatmap (geom_tile, sequential)
# =============================================================================

cat("\n--- Panel 94a: Expression heatmap ---\n")

p_94a <- ggplot(combined, aes(x = timepoint, y = gene, fill = log2_expr)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.0f", baseMean)), size = 3.5, color = "grey20") +
  facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient(low = "white", high = "#2166AC", name = "log2(baseMean + 1)") +
  labs(
    title    = "TET / SLC Expression Across Development",
    subtitle = "DESeq2 baseMean (all samples); text = raw baseMean",
    x = NULL, y = NULL
  ) +
  theme_biomodal() +
  theme(
    panel.grid       = element_blank(),
    panel.spacing    = unit(0.15, "lines"),
    axis.text.x      = element_text(face = "bold", size = 11),
    axis.text.y      = element_text(face = "italic", size = 10),
    strip.placement  = "outside",
    strip.text.y.left = element_text(face = "bold", size = 9, angle = 0),
    plot.title        = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle     = element_text(hjust = 0.5, size = 9, color = "grey40"),
    legend.position  = "right"
  )

save_multiformat_ggplot(p_94a,
  file.path(OUTPUT_DIR, "94a_tet_slc_expression_heatmap"),
  width = 7, height = 5, dpi = 300)

# =============================================================================
# PANEL 94b: Fold-Change Heatmap (geom_tile, diverging)
# =============================================================================

cat("\n--- Panel 94b: Fold-change heatmap ---\n")

# Diverging palette centered at 0
max_abs <- max(abs(fc_df$log2_ratio))

p_94b <- ggplot(fc_df, aes(x = "Adult vs P12", y = gene, fill = log2_ratio)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%+.2f", log2_ratio)), size = 3.5) +
  facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(
    low = "#4575B4", mid = "white", high = "#D73027",
    midpoint = 0, limits = c(-max_abs, max_abs),
    name = "log2(Adult / P12)"
  ) +
  labs(
    title    = "Developmental Expression Change",
    subtitle = "log2(adult baseMean / P12 baseMean)",
    x = NULL, y = NULL
  ) +
  theme_biomodal() +
  theme(
    panel.grid       = element_blank(),
    panel.spacing    = unit(0.15, "lines"),
    axis.text.x      = element_text(face = "bold", size = 11),
    axis.text.y      = element_text(face = "italic", size = 10),
    strip.placement  = "outside",
    strip.text.y.left = element_text(face = "bold", size = 9, angle = 0),
    plot.title        = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle     = element_text(hjust = 0.5, size = 9, color = "grey40"),
    legend.position  = "right"
  )

save_multiformat_ggplot(p_94b,
  file.path(OUTPUT_DIR, "94b_tet_slc_fold_change_heatmap"),
  width = 6, height = 5, dpi = 300)

# =============================================================================
# PANEL 94c: Line Plot (expression trajectories)
# =============================================================================

cat("\n--- Panel 94c: Expression trajectories ---\n")

p_94c <- ggplot(combined, aes(x = timepoint, y = log2_expr, group = gene, color = family)) +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 3) +
  geom_text_repel(
    data = combined %>% dplyr::filter(timepoint == "Adult"),
    aes(label = gene),
    nudge_x = 0.15, direction = "y", hjust = 0, size = 3.5,
    fontface = "italic", segment.color = "grey60", segment.size = 0.3,
    show.legend = FALSE
  ) +
  scale_color_manual(values = FAMILY_COLORS, name = "Gene family") +
  scale_x_discrete(expand = expansion(add = c(0.2, 0.6))) +
  labs(
    title    = "TET / SLC Expression Trajectories",
    subtitle = "DESeq2 baseMean across development (2 timepoints)",
    x = "Timepoint", y = "Expression (log2 baseMean + 1)"
  ) +
  theme_biomodal() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
    legend.position = "bottom"
  )

save_multiformat_ggplot(p_94c,
  file.path(OUTPUT_DIR, "94c_tet_slc_trajectory"),
  width = 7, height = 6, dpi = 300)

# =============================================================================
# PANEL 94d: Faceted Line Plot by Gene Family
# =============================================================================

cat("\n--- Panel 94d: Faceted trajectories ---\n")

# Gene-level colors within each family
gene_colors <- c(
  "Tet1" = "#E41A1C", "Tet2" = "#FB9A99", "Tet3" = "#A50F15",
  "Slc2a1" = "#FF7F00", "Slc2a3" = "#FDBF6F",
  "Slc23a1" = "#4DAF4A", "Slc23a2" = "#B2DF8A"
)

p_94d <- ggplot(combined, aes(x = timepoint, y = log2_expr, group = gene,
                              color = gene, linetype = gene)) +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~ family, scales = "free_y", nrow = 1) +
  scale_color_manual(values = gene_colors, name = "Gene") +
  scale_linetype_manual(values = rep("solid", 7),
                        breaks = TARGET_GENES, name = "Gene") +
  labs(
    title    = "Expression Trajectories by Gene Family",
    subtitle = "Free y-axis per family; DESeq2 baseMean",
    x = "Timepoint", y = "Expression (log2 baseMean + 1)"
  ) +
  theme_biomodal() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
    strip.text    = element_text(face = "bold", size = 11),
    legend.position = "bottom"
  )

save_multiformat_ggplot(p_94d,
  file.path(OUTPUT_DIR, "94d_tet_slc_trajectory_faceted"),
  width = 11, height = 5, dpi = 300)

# =============================================================================
# TABLE OUTPUT
# =============================================================================

cat("\n--- Saving summary table ---\n")

summary_out <- fc_df %>%
  dplyr::select(
    gene, family, protein,
    p12_baseMean, p12_log2FC, p12_padj,
    adult_baseMean, adult_log2FC, adult_padj,
    log2_expression_p12   = log2_expr_p12,
    log2_expression_adult = log2_expr_adult,
    log2_ratio_adult_vs_p12 = log2_ratio,
    developmental_direction = direction
  )

write.table(summary_out,
  file.path(TABLES_DIR, "94_tet_slc_expression_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved: %s\n", file.path(TABLES_DIR, "94_tet_slc_expression_summary.tsv")))

cat("\n================================================================================\n")
cat("SECTION 94 COMPLETE\n")
cat(sprintf("  Panels: 94a (heatmap), 94b (fold-change), 94c (trajectory), 94d (faceted)\n"))
cat(sprintf("  Table:  94_tet_slc_expression_summary.tsv\n"))
cat("================================================================================\n")
