# timecourse/scripts/section_02_correlation.R
# Section 2: Sample Correlation Analysis (P12 vs P60 timecourse)
GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

cat("================================================================================\n")
cat("SECTION 2: SAMPLE CORRELATION ANALYSIS\n")
cat("================================================================================\n\n")

cat("Extracting correlation matrices...\n")
cat(sprintf("  BioQC context: %s, %d contexts\n",
            bioqc$zarr_summary$context, bioqc$zarr_summary$num_contexts))

corr_data <- bioqc$correlation_data

mc_idx <- which(corr_data$methylation_type == "5mC")
hmc_idx <- which(corr_data$methylation_type == "5hmC")
stopifnot("5mC correlation matrix not found in BioQC JSON" = length(mc_idx) == 1)
stopifnot("5hmC correlation matrix not found in BioQC JSON" = length(hmc_idx) == 1)

mc_corr_mat <- corr_data$correlation_matrix$data[[mc_idx]]
hmc_corr_mat <- corr_data$correlation_matrix$data[[hmc_idx]]

sample_names <- corr_data$correlation_matrix$index[[mc_idx]]

# Build short names via lookup against SAMPLES
sample_names_short <- SAMPLES$short_name[match(sample_names, SAMPLES$sample_id)]
if (anyNA(sample_names_short)) {
  stop("BioQC sample names not found in SAMPLES: ",
       paste(sample_names[is.na(sample_names_short)], collapse = ", "))
}

# Fill upper triangle by symmetry
n_samples <- length(sample_names)
for (i in 1:n_samples) {
  for (j in 1:n_samples) {
    if (is.na(mc_corr_mat[i, j]) && !is.na(mc_corr_mat[j, i])) {
      mc_corr_mat[i, j] <- mc_corr_mat[j, i]
    }
    if (is.na(hmc_corr_mat[i, j]) && !is.na(hmc_corr_mat[j, i])) {
      hmc_corr_mat[i, j] <- hmc_corr_mat[j, i]
    }
  }
}

rownames(mc_corr_mat) <- colnames(mc_corr_mat) <- sample_names_short
rownames(hmc_corr_mat) <- colnames(hmc_corr_mat) <- sample_names_short

# Annotation for heatmap: timepoint and sex
timepoint_lookup <- SAMPLES$timepoint[match(sample_names, SAMPLES$sample_id)]
sex_lookup <- SAMPLES$sex[match(sample_names, SAMPLES$sample_id)]

annotation_df <- data.frame(
  Timepoint = timepoint_lookup,
  Sex = sex_lookup,
  row.names = sample_names_short
)

annotation_colors <- list(
  Timepoint = COLORS$timepoint,
  Sex = COLORS$sex
)

cat("Creating 5mC correlation heatmap...\n")
save_multiformat_pheatmap(
  quote(pheatmap(
    mc_corr_mat,
    main = sprintf("5mC Sample Correlation (%s, all CpGs)", GENOTYPE_LABEL),
    display_numbers = TRUE,
    number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Blues"))(100),
    breaks = seq(0.5, 1, length.out = 101),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    annotation_row = annotation_df,
    annotation_colors = annotation_colors,
    fontsize = 12,
    fontsize_number = 10
  )),
  file.path(OUTPUT_DIR, "02a_mc_correlation_heatmap"),
  width = 8, height = 7
)

cat("Creating 5hmC correlation heatmap...\n")
save_multiformat_pheatmap(
  quote(pheatmap(
    hmc_corr_mat,
    main = sprintf("5hmC Sample Correlation (%s, all CpGs)", GENOTYPE_LABEL),
    display_numbers = TRUE,
    number_format = "%.2f",
    color = colorRampPalette(brewer.pal(9, "Greens"))(100),
    breaks = seq(0.3, 1, length.out = 101),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    annotation_row = annotation_df,
    annotation_colors = annotation_colors,
    fontsize = 12,
    fontsize_number = 10
  )),
  file.path(OUTPUT_DIR, "02b_hmc_correlation_heatmap"),
  width = 8, height = 7
)

# Pairwise correlation comparison
cat("Creating combined correlation comparison...\n")

p12_samples <- sample_names_short[timepoint_lookup == "P12"]
p60_samples <- sample_names_short[timepoint_lookup == "P60"]

corr_rows <- list()
for (mod_type in c("5mC", "5hmC")) {
  mat <- if (mod_type == "5mC") mc_corr_mat else hmc_corr_mat
  if (length(p12_samples) >= 2) {
    for (pair in combn(p12_samples, 2, simplify = FALSE)) {
      corr_rows[[length(corr_rows) + 1]] <- data.frame(
        Type = mod_type, Comparison = paste(pair[1], "vs", pair[2]),
        Correlation = mat[pair[1], pair[2]], Group = "Within-P12",
        stringsAsFactors = FALSE)
    }
  }
  if (length(p60_samples) >= 2) {
    for (pair in combn(p60_samples, 2, simplify = FALSE)) {
      corr_rows[[length(corr_rows) + 1]] <- data.frame(
        Type = mod_type, Comparison = paste(pair[1], "vs", pair[2]),
        Correlation = mat[pair[1], pair[2]], Group = "Within-P60",
        stringsAsFactors = FALSE)
    }
  }
  for (s_p12 in p12_samples) {
    for (s_p60 in p60_samples) {
      corr_rows[[length(corr_rows) + 1]] <- data.frame(
        Type = mod_type, Comparison = paste(s_p12, "vs", s_p60),
        Correlation = mat[s_p12, s_p60], Group = "Between",
        stringsAsFactors = FALSE)
    }
  }
}
corr_summary <- do.call(rbind, corr_rows)

p_corr <- ggplot(corr_summary, aes(x = Comparison, y = Correlation, fill = Type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = c(0.5, 0.75), linetype = "dashed", color = "grey50", alpha = 0.5) +
  scale_fill_manual(values = COLORS$methylation) +
  facet_wrap(~Group, scales = "free_x") +
  labs(
    title = sprintf("P12 vs P60 Sample Correlations (%s)", GENOTYPE_LABEL),
    subtitle = sprintf("%d samples — within-timepoint vs between-timepoint (all CpGs, BioQC)",
                       n_samples),
    x = "", y = "Pearson Correlation"
  ) +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

save_multiformat_ggplot(p_corr, file.path(OUTPUT_DIR, "02c_correlation_comparison"),
                        width = 16, height = 7)

cat("Section 2 complete.\n\n")
