# timecourse/scripts/section_95_ratio_heatmap_and_pca.R
# Section 95: 5hmC/(5mC+5hmC) ratio correlation heatmap and PCA of all 16 samples
#
# Loads Extract regional-frac files from both genotypes directly.
# Samples: 4 P12 + 4 P60 per genotype = 16 total.
#
#   95a  16x16 ratio correlation heatmap (replaces separate 02a/02b per genotype)
#   95b  PCA of per-gene 5mC fractions, all 16 samples
#   95c  PCA of per-gene 5hmC fractions, all 16 samples
#   95d  PCA of per-gene ratio = 5hmC/(5mC+5hmC), all 16 samples
#
# Run from the repo root (needs both ctrl and mut timecourse outputs):
#   Rscript timecourse/scripts/section_95_ratio_heatmap_and_pca.R

GENOTYPE <- "cross"
source("timecourse/scripts/_timecourse_config.R")

SEC95_DIR <- file.path(OUTPUT_DIR, "95_ratio_heatmap_and_pca")
MIN_TOTAL <- 0.005

cat("================================================================================\n")
cat("SECTION 95: RATIO CORRELATION HEATMAP AND PCA (ALL 16 SAMPLES)\n")
cat("================================================================================\n\n")

# =============================================================================
# LOAD EXTRACT FILES FROM BOTH GENOTYPES
# =============================================================================

load_extract <- function(genotype_code) {
  annot_dir <- file.path(TIMECOURSE_DIR,
    sprintf("outputs_CG_%s_timecourse/Results/gencode.vM25.mouse.genes.annotation", genotype_code))
  stopifnot(dir.exists(annot_dir))
  ext_dir <- discover_extract_dir(annot_dir, "regional-frac")

  mc_file  <- list.files(ext_dir, pattern = "^Extract_mc_regional-frac.*\\.tsv\\.gz$",
                         full.names = TRUE)[1]
  hmc_file <- list.files(ext_dir, pattern = "^Extract_hmc_regional-frac.*\\.tsv\\.gz$",
                         full.names = TRUE)[1]
  stopifnot(!is.na(mc_file), !is.na(hmc_file))

  mc  <- read.table(gzfile(mc_file), header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, na.strings = c("", "NA"), check.names = FALSE)
  hmc <- read.table(gzfile(hmc_file), header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, na.strings = c("", "NA"), check.names = FALSE)

  mc_frac_cols  <- grep("_num_mc_region_frac$",  colnames(mc),  value = TRUE)
  hmc_frac_cols <- grep("_num_hmc_region_frac$", colnames(hmc), value = TRUE)
  stopifnot(length(mc_frac_cols) == 8, length(hmc_frac_cols) == 8)

  mc_samples  <- sub("_num_mc_region_frac$",  "", mc_frac_cols)
  hmc_samples <- sub("_num_hmc_region_frac$", "", hmc_frac_cols)
  stopifnot(setequal(mc_samples, hmc_samples))

  mc_mat  <- as.matrix(mc[, mc_frac_cols])
  hmc_mat <- as.matrix(hmc[, hmc_frac_cols])
  colnames(mc_mat)  <- mc_samples
  colnames(hmc_mat) <- hmc_samples[match(mc_samples, hmc_samples)]

  stopifnot(identical(mc$Name, hmc$Name))
  list(mc = mc_mat, hmc = hmc_mat, gene = mc$Name, samples = mc_samples)
}

cat("Loading ctrl Extract files...\n")
ctrl_ext <- load_extract("ctrl")
cat(sprintf("  %d genes x %d samples\n", length(ctrl_ext$gene), length(ctrl_ext$samples)))

cat("Loading mut Extract files...\n")
mut_ext <- load_extract("mut")
cat(sprintf("  %d genes x %d samples\n", length(mut_ext$gene), length(mut_ext$samples)))

common_genes <- intersect(ctrl_ext$gene, mut_ext$gene)
cat(sprintf("Common genes: %d\n", length(common_genes)))

ctrl_idx <- match(common_genes, ctrl_ext$gene)
mut_idx  <- match(common_genes, mut_ext$gene)

mc_mat  <- cbind(ctrl_ext$mc[ctrl_idx, ],  mut_ext$mc[mut_idx, ])
hmc_mat <- cbind(ctrl_ext$hmc[ctrl_idx, ], mut_ext$hmc[mut_idx, ])
rownames(mc_mat) <- rownames(hmc_mat) <- common_genes

all_samples <- colnames(mc_mat)
stopifnot(length(all_samples) == 16)

sample_meta <- data.frame(
  sample_id = all_samples,
  genotype = ifelse(grepl("ctrl", all_samples), "Control", "Mutant"),
  timepoint = ifelse(grepl("P12", all_samples), "P12", "P60"),
  sex = ifelse(grepl("-F-|-F$", all_samples), "Female", "Male"),
  stringsAsFactors = FALSE
)
sample_meta$label <- sub("^evoC-Bap1-", "", sample_meta$sample_id)

cat("\nSample metadata:\n")
print(sample_meta[, c("label", "genotype", "timepoint", "sex")], row.names = FALSE)

# =============================================================================
# COMPUTE RATIO
# =============================================================================

total_mat <- mc_mat + hmc_mat
ratio_mat <- hmc_mat / total_mat
ratio_mat[total_mat < MIN_TOTAL | !is.finite(ratio_mat)] <- NA

n_before <- nrow(ratio_mat)
complete <- rowSums(is.na(ratio_mat)) == 0 & rowSums(is.na(mc_mat)) == 0 & rowSums(is.na(hmc_mat)) == 0
ratio_clean <- ratio_mat[complete, ]
mc_clean    <- mc_mat[complete, ]
hmc_clean   <- hmc_mat[complete, ]
cat(sprintf("Genes with complete data: %d / %d\n", nrow(ratio_clean), n_before))

# =============================================================================
# 95a: RATIO CORRELATION HEATMAP
# =============================================================================

cat("\nCreating Figure 95a: ratio correlation heatmap...\n")

ratio_cor <- cor(ratio_clean, use = "pairwise.complete.obs", method = "pearson")
colnames(ratio_cor) <- rownames(ratio_cor) <- sample_meta$label

annotation_df <- data.frame(
  Timepoint = sample_meta$timepoint,
  Genotype  = sample_meta$genotype,
  Sex       = sample_meta$sex,
  row.names = sample_meta$label
)
annotation_colors <- list(
  Timepoint = COLORS$timepoint,
  Genotype  = COLORS$genotype,
  Sex       = COLORS$sex
)

save_multiformat_pheatmap(
  quote(pheatmap(
    ratio_cor,
    main = "5hmC/(5mC+5hmC) Ratio: Sample Correlation (All 16 Samples)",
    display_numbers = TRUE,
    number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Purples"))(100),
    breaks = seq(min(ratio_cor, na.rm = TRUE) - 0.01, 1, length.out = 101),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    annotation_row = annotation_df,
    annotation_colors = annotation_colors,
    fontsize = 11,
    fontsize_number = 8
  )),
  file.path(SEC95_DIR, "95a_ratio_correlation_heatmap"),
  width = 10, height = 9
)

write.table(data.frame(sample = rownames(ratio_cor), ratio_cor, check.names = FALSE),
            file.path(TABLES_DIR, "95_ratio_correlation_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("  Ratio correlation range: [%.3f, %.3f] (off-diagonal)\n" |>
      sprintf(min(ratio_cor[row(ratio_cor) != col(ratio_cor)]),
              max(ratio_cor[row(ratio_cor) != col(ratio_cor)])))

# Also do mC and hmC correlation heatmaps for comparison
mc_cor  <- cor(mc_clean,  use = "pairwise.complete.obs", method = "pearson")
hmc_cor <- cor(hmc_clean, use = "pairwise.complete.obs", method = "pearson")
colnames(mc_cor)  <- rownames(mc_cor)  <- sample_meta$label
colnames(hmc_cor) <- rownames(hmc_cor) <- sample_meta$label

save_multiformat_pheatmap(
  quote(pheatmap(
    mc_cor,
    main = "5mC: Sample Correlation (All 16 Samples)",
    display_numbers = TRUE, number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Blues"))(100),
    breaks = seq(min(mc_cor, na.rm = TRUE) - 0.01, 1, length.out = 101),
    cluster_rows = TRUE, cluster_cols = TRUE,
    annotation_row = annotation_df, annotation_colors = annotation_colors,
    fontsize = 11, fontsize_number = 8
  )),
  file.path(SEC95_DIR, "95a_mc_correlation_heatmap"),
  width = 10, height = 9
)

save_multiformat_pheatmap(
  quote(pheatmap(
    hmc_cor,
    main = "5hmC: Sample Correlation (All 16 Samples)",
    display_numbers = TRUE, number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Greens"))(100),
    breaks = seq(min(hmc_cor, na.rm = TRUE) - 0.01, 1, length.out = 101),
    cluster_rows = TRUE, cluster_cols = TRUE,
    annotation_row = annotation_df, annotation_colors = annotation_colors,
    fontsize = 11, fontsize_number = 8
  )),
  file.path(SEC95_DIR, "95a_hmc_correlation_heatmap"),
  width = 10, height = 9
)

# =============================================================================
# PCA HELPER
# =============================================================================

run_pca_and_plot <- function(mat, mark_label, panel_prefix) {
  gene_var <- apply(mat, 1, var, na.rm = TRUE)
  mat <- mat[gene_var > 0 & is.finite(gene_var), ]
  pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
  var_explained <- summary(pca)$importance[2, ] * 100

  pca_df <- data.frame(
    PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC3 = pca$x[, 3],
    label    = sample_meta$label,
    genotype = factor(sample_meta$genotype, levels = c("Control", "Mutant")),
    timepoint = factor(sample_meta$timepoint, levels = c("P12", "P60")),
    sex = sample_meta$sex,
    stringsAsFactors = FALSE
  )

  cat(sprintf("  %s PCA: PC1 %.1f%%, PC2 %.1f%%, PC3 %.1f%%\n",
              mark_label, var_explained[1], var_explained[2], var_explained[3]))

  write.table(
    data.frame(sample = sample_meta$label, pca$x[, 1:min(5, ncol(pca$x))],
               genotype = sample_meta$genotype, timepoint = sample_meta$timepoint,
               sex = sample_meta$sex, check.names = FALSE),
    file.path(TABLES_DIR, sprintf("95_pca_%s_scores.tsv", tolower(gsub("[/() ]", "_", mark_label)))),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  make_pca_plot <- function(color_var, color_name, color_values, shape_var, shape_name,
                            pc_x, pc_y, var_x, var_y, suffix) {
    ggplot(pca_df, aes(x = .data[[pc_x]], y = .data[[pc_y]],
                       color = .data[[color_var]], shape = .data[[shape_var]])) +
      geom_point(size = 4, alpha = 0.9) +
      geom_text_repel(aes(label = label), size = 3, max.overlaps = 20, show.legend = FALSE) +
      scale_color_manual(values = color_values, name = color_name) +
      scale_shape_manual(values = c(16, 17), name = shape_name) +
      labs(
        title = sprintf("PCA: %s (All 16 Samples)", mark_label),
        subtitle = sprintf("Gene-body CpG regional fractions | %d genes", nrow(mat)),
        x = sprintf("%s (%.1f%%)", pc_x, var_x),
        y = sprintf("%s (%.1f%%)", pc_y, var_y)
      ) +
      theme_biomodal() +
      theme(legend.position = "right")
  }

  p1 <- make_pca_plot("timepoint", "Timepoint", COLORS$timepoint,
                       "genotype", "Genotype",
                       "PC1", "PC2", var_explained[1], var_explained[2], "timepoint")
  p2 <- make_pca_plot("genotype", "Genotype", COLORS$genotype,
                       "timepoint", "Timepoint",
                       "PC1", "PC2", var_explained[1], var_explained[2], "genotype")
  p3 <- make_pca_plot("timepoint", "Timepoint", COLORS$timepoint,
                       "genotype", "Genotype",
                       "PC1", "PC3", var_explained[1], var_explained[3], "pc1_pc3")

  save_multiformat_ggplot(p1 | p2,
    file.path(SEC95_DIR, sprintf("%s_pca_pc1_pc2", panel_prefix)), width = 16, height = 7)
  save_multiformat_ggplot(p3,
    file.path(SEC95_DIR, sprintf("%s_pca_pc1_pc3", panel_prefix)), width = 9, height = 7)

  invisible(pca)
}

# =============================================================================
# 95b, 95c, 95d: PCA
# =============================================================================

cat("\nCreating PCA plots...\n")
run_pca_and_plot(mc_clean,    "5mC",                  "95b")
run_pca_and_plot(hmc_clean,   "5hmC",                 "95c")
run_pca_and_plot(ratio_clean, "5hmC/(5mC+5hmC) Ratio", "95d")

cat("\nSection 95 complete.\n\n")
