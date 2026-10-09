# viz_sections/section_85b_bioqc_pca.R
# Section 85b: PCA from BioQC pre-computed results
#
# Plots PC1 vs PC2 from the PCA stored in the BioQC JSON report,
# for comparison with the de novo PCA in section 85.
#
# Data: bioqc$pca_data (loaded by _shared_config.R)
# Output: plots/visualizations/85b_bioqc_pca/
# =============================================================================

source("viz_sections/_shared_config.R")
source("viz_sections/_figure_config.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

SEC85B_DIR <- file.path(OUTPUT_DIR, "85b_bioqc_pca")
dir.create(SEC85B_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC85B_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

cat("\n=== Section 85b: BioQC Pre-computed PCA ===\n\n")

stopifnot("BioQC data not loaded" = !is.null(bioqc))
stopifnot("pca_data not found in BioQC JSON" = !is.null(bioqc$pca_data))

pca_data <- bioqc$pca_data

build_pca_plot <- function(idx, pca_data) {
  meth_type <- pca_data$methylation_type[idx]
  var_pct <- pca_data$explained_variance_ratio[[idx]] * 100

  df_raw <- pca_data$dataframe
  raw_mat <- df_raw$data[[idx]]
  col_names <- df_raw$columns[[idx]]

  pca_df <- as.data.frame(raw_mat, stringsAsFactors = FALSE)
  colnames(pca_df) <- col_names
  pca_df$PC1 <- as.numeric(pca_df$PC1)
  pca_df$PC2 <- as.numeric(pca_df$PC2)

  pca_df$condition <- ifelse(grepl("ctrl", pca_df$sample_id), "Control", "Mutant")
  pca_df$sex <- ifelse(grepl("-F-", pca_df$sample_id), "Female", "Male")
  pca_df$label <- gsub("evoC-Bap1-P12-", "", pca_df$sample_id)

  pca_df$condition <- factor(pca_df$condition, levels = c("Control", "Mutant"))
  pca_df$sex <- factor(pca_df$sex, levels = c("Female", "Male"))

  cat(sprintf("  %s BioQC PCA: PC1 = %.1f%% variance, PC2 = %.1f%% variance\n",
              meth_type, var_pct[1], var_pct[2]))

  ggplot(pca_df, aes(x = PC1, y = PC2, colour = condition, shape = sex)) +
    geom_point(size = 2.5, stroke = 0.8) +
    ggrepel::geom_text_repel(aes(label = label), size = 2.2,
                             show.legend = FALSE, max.overlaps = Inf,
                             segment.color = NA) +
    scale_colour_manual(values = COLORS$condition, name = "Condition") +
    scale_shape_manual(values = c("Female" = 16, "Male" = 17), name = "Sex") +
    labs(
      title = sprintf("%s PCA (BioQC pre-computed)", meth_type),
      x = sprintf("PC1 (%.1f%%)", var_pct[1]),
      y = sprintf("PC2 (%.1f%%)", var_pct[2])
    ) +
    theme_pub()
}

mc_idx  <- which(pca_data$methylation_type == "5mC")
hmc_idx <- which(pca_data$methylation_type == "5hmC")

stopifnot("5mC PCA not found in BioQC" = length(mc_idx) == 1)
stopifnot("5hmC PCA not found in BioQC" = length(hmc_idx) == 1)

pca_mc  <- build_pca_plot(mc_idx, pca_data)
pca_hmc <- build_pca_plot(hmc_idx, pca_data)

save_plot(pca_mc,  "85b_5mc_bioqc_pca",  w = 7, h = 6)
save_plot(pca_hmc, "85b_5hmc_bioqc_pca", w = 7, h = 6)

composite <- (pca_mc | pca_hmc) +
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "right")

composite <- composite +
  patchwork::plot_annotation(
    tag_levels = "A",
    title = "Section 85b: BioQC pre-computed PCA (condition + sex)",
    theme = theme(plot.title = element_text(face = "bold", size = 11))
  )

save_plot(composite, "85b_composite", w = 14, h = 6)

cat("\nSection 85b complete.\n")
