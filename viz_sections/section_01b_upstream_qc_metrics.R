# viz_sections/section_01b_upstream_qc_metrics.R
# Section 1b: Upstream DUET pipeline QC metrics, per sample.
#
# Reads DATA_PATHS$upstream_csv (one row per sample) and
# DATA_PATHS$metrics_definitions_csv (columns id, name, definition).
# Thresholds come from definition text of the form "should be >= N%".
#
# Panels:
#   01b_a: spike-in control sensitivity/specificity (dqs_*)
#   01b_b: genetic accuracy, lambda control (gen_acc_long_ctrl_*_accuracy)
#   01b_c: coverage (mean coverage, % genome at >= Nx, CpG and TSS bias ratios)
#   01b_d: read funnel, each step as a fraction of total input read pairs
#   01b_e: context rates (CG/CHG/CHH autosome modC, mitochondrial C rates)
#   01b_f: allele-specific methylation site counts (asm_*_count)
#
# Tables:
#   tables/01b_upstream_qc_long.tsv      all numeric metrics, long format
#   tables/01b_upstream_qc_failures.tsv  rows below a stated threshold
#
# Run from the repo root:
#   Rscript viz_sections/section_01b_upstream_qc_metrics.R

source("viz_sections/_shared_config.R")

cat("================================================================================\n")
cat("SECTION 1b: UPSTREAM QC METRICS\n")
cat("================================================================================\n\n")

SEC01B_DIR <- file.path(OUTPUT_DIR, "01b_upstream_qc_metrics")

# =============================================================================
# Load metric definitions and parse thresholds
# =============================================================================

stopifnot(file.exists(DATA_PATHS$metrics_definitions_csv))
metric_defs <- read.csv(DATA_PATHS$metrics_definitions_csv, stringsAsFactors = FALSE)
stopifnot(all(c("id", "name", "definition") %in% colnames(metric_defs)))
metric_defs$name <- trimws(metric_defs$name)

#' Threshold (as a fraction) from "should be >= N%" in a definition; NA if none stated
parse_threshold <- function(definition) {
  has_threshold <- grepl("should be >=", definition, fixed = TRUE)
  match <- regmatches(definition, regexpr("should be >= [0-9.]+%", definition))
  if (!has_threshold) return(NA_real_)
  if (length(match) != 1) {
    stop("Definition states a threshold that could not be parsed: ", definition)
  }
  as.numeric(sub("should be >= ([0-9.]+)%", "\\1", match)) / 100
}

metric_defs$threshold <- vapply(metric_defs$definition, parse_threshold, numeric(1))
cat("Thresholds parsed from definitions:\n")
for (i in which(!is.na(metric_defs$threshold))) {
  cat(sprintf("  %-40s >= %.3f\n", metric_defs$id[i], metric_defs$threshold[i]))
}

# =============================================================================
# Long-format metric table
# =============================================================================

numeric_cols <- names(upstream)[vapply(upstream, is.numeric, logical(1))]
numeric_cols <- setdiff(numeric_cols, "batch")

qc_long <- upstream %>%
  dplyr::select(sample_id, dplyr::all_of(numeric_cols)) %>%
  tidyr::pivot_longer(-sample_id, names_to = "id", values_to = "value") %>%
  dplyr::left_join(metric_defs %>% dplyr::select(id, name, definition, threshold), by = "id") %>%
  dplyr::left_join(SAMPLES %>% dplyr::select(sample_id, condition, sex, short_name), by = "sample_id") %>%
  dplyr::mutate(
    name = ifelse(is.na(name), id, name),
    passes = ifelse(is.na(threshold), NA, value >= threshold),
    short_name = factor(short_name, levels = SAMPLES$short_name)
  )

stopifnot(!anyNA(qc_long$condition))

# Thresholded metrics must be fractions to compare against threshold / 100
thresholded <- qc_long %>% dplyr::filter(!is.na(threshold))
if (any(thresholded$value > 1, na.rm = TRUE)) {
  stop("A thresholded metric has a value > 1, so it is not a fraction: ",
       paste(unique(thresholded$id[thresholded$value > 1]), collapse = ", "))
}

write.table(qc_long %>% dplyr::select(-definition),
            file.path(TABLES_DIR, "01b_upstream_qc_long.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\n  Saved: 01b_upstream_qc_long.tsv (%d rows, %d metrics)\n",
            nrow(qc_long), length(unique(qc_long$id))))

failures <- qc_long %>% dplyr::filter(!is.na(passes) & !passes)
write.table(failures %>% dplyr::select(sample_id, id, name, value, threshold),
            file.path(TABLES_DIR, "01b_upstream_qc_failures.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved: 01b_upstream_qc_failures.tsv (%d rows below threshold)\n", nrow(failures)))
if (nrow(failures) > 0) {
  cat("  Metrics below threshold:\n")
  for (i in seq_len(nrow(failures))) {
    cat(sprintf("    %-24s %-40s value = %.5f, threshold = %.3f\n",
                failures$sample_id[i], failures$id[i], failures$value[i], failures$threshold[i]))
  }
}

# =============================================================================
# Plot helper: one facet per metric, one point per sample
# =============================================================================

#' Dot plot of selected metrics per sample, with threshold or reference lines
#' @param metric_ids metric ids (columns of the upstream CSV) to plot
#' @param reference_lines named numeric vector id -> y value for reference lines
plot_metric_facets <- function(metric_ids, title, value_format = "%.4f",
                               reference_lines = NULL, ncol = 3) {
  missing <- setdiff(metric_ids, qc_long$id)
  if (length(missing) > 0) stop("Metrics not in upstream CSV: ", paste(missing, collapse = ", "))

  df <- qc_long %>%
    dplyr::filter(id %in% metric_ids) %>%
    dplyr::mutate(facet = factor(name, levels = unique(name[match(metric_ids, id)])))

  lines_df <- df %>%
    dplyr::distinct(id, facet, threshold) %>%
    dplyr::filter(!is.na(threshold)) %>%
    dplyr::transmute(facet, y = threshold, kind = "threshold")
  if (!is.null(reference_lines)) {
    ref_df <- df %>%
      dplyr::distinct(id, facet) %>%
      dplyr::filter(id %in% names(reference_lines)) %>%
      dplyr::transmute(facet, y = reference_lines[as.character(id)], kind = "reference")
    lines_df <- dplyr::bind_rows(lines_df, ref_df)
  }

  p <- ggplot(df, aes(x = short_name, y = value, color = condition))
  if (nrow(lines_df) > 0) {
    p <- p +
      geom_hline(data = lines_df, aes(yintercept = y, linetype = kind),
                 color = "grey30", inherit.aes = FALSE) +
      scale_linetype_manual(values = c(threshold = "dashed", reference = "dotted"),
                            name = "Line", drop = TRUE)
  }
  p +
    geom_point(size = 3) +
    geom_text(aes(label = sprintf(value_format, value)), vjust = -1, size = 2.5,
              color = "black", show.legend = FALSE) +
    facet_wrap(~facet, scales = "free_y", ncol = ncol,
               labeller = label_wrap_gen(width = 40)) +
    scale_color_manual(values = COLORS$condition, name = "Condition") +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.25))) +
    labs(title = title, x = "", y = "Value (as reported)") +
    theme_biomodal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
}

# =============================================================================
# 01b_a: spike-in controls
# =============================================================================

cat("\nCreating 01b_a: spike-in controls...\n")
control_ids <- c("dqs_lambda_modc_sensitivity", "dqs_lambda_mc_sensitivity",
                 "dqs_lambda_hmc_specificity", "dqs_puc19_modc_specificity",
                 "dqs_puc19_mc_specificity", "dqs_puc19_hmc_specificity",
                 "dqs_ss_sq2hmc_percent_hmc_at_hmc", "dqs_lambda_other_perc",
                 "dqs_puc19_other_perc")
p_01b_a <- plot_metric_facets(control_ids,
                              "Spike-in Controls (dashed = threshold from metric definitions)")
save_multiformat_ggplot(p_01b_a, file.path(SEC01B_DIR, "01b_a_spikein_controls"),
                        width = 15, height = 12)

# =============================================================================
# 01b_b: genetic accuracy
# =============================================================================

cat("Creating 01b_b: genetic accuracy...\n")
accuracy_ids <- c("gen_acc_long_ctrl_overall_accuracy", "gen_acc_long_ctrl_a_accuracy",
                  "gen_acc_long_ctrl_c_accuracy", "gen_acc_long_ctrl_g_accuracy",
                  "gen_acc_long_ctrl_t_accuracy", "gen_acc_long_ctrl_overall_qscore")
p_01b_b <- plot_metric_facets(accuracy_ids, "Genetic Accuracy, Lambda Control",
                              value_format = "%.5f")
save_multiformat_ggplot(p_01b_b, file.path(SEC01B_DIR, "01b_b_genetic_accuracy"),
                        width = 15, height = 9)

# =============================================================================
# 01b_c: coverage
# =============================================================================

cat("Creating 01b_c: coverage...\n")
coverage_ids <- c("qlmap_mean_cov_excl_ns", "cpg_cov_to_gw_cov_incl_ns", "tss_coverage_bias_ratio")
p_01b_c1 <- plot_metric_facets(coverage_ids,
                               "Coverage (dotted = reference: CpG ratio 0.5, TSS ratio 1.0)",
                               value_format = "%.3f",
                               reference_lines = c(cpg_cov_to_gw_cov_incl_ns = 0.5,
                                                   tss_coverage_bias_ratio = 1.0))

depth_ids <- c("qlmap_perc_cov_0001", "qlmap_perc_cov_0002", "qlmap_perc_cov_0005",
               "qlmap_perc_cov_0010", "qlmap_perc_cov_0025", "qlmap_perc_cov_0030")
depth_df <- qc_long %>%
  dplyr::filter(id %in% depth_ids) %>%
  dplyr::mutate(depth = as.integer(sub("qlmap_perc_cov_", "", id)))
stopifnot(length(unique(depth_df$id)) == length(depth_ids))

p_01b_c2 <- ggplot(depth_df, aes(x = depth, y = value, group = sample_id, color = condition)) +
  geom_line() +
  geom_point(aes(shape = sex), size = 2) +
  scale_x_continuous(breaks = unique(depth_df$depth)) +
  scale_color_manual(values = COLORS$condition, name = "Condition") +
  labs(title = "Genome Percentage at >= N x Coverage",
       x = "Coverage depth (x)", y = "Genome (%)") +
  theme_biomodal(base_size = 10)

p_01b_c <- p_01b_c1 / p_01b_c2 + plot_layout(heights = c(1, 1))
save_multiformat_ggplot(p_01b_c, file.path(SEC01B_DIR, "01b_c_coverage"),
                        width = 15, height = 11)

# =============================================================================
# 01b_d: read funnel
# =============================================================================

cat("Creating 01b_d: read funnel...\n")
funnel_steps <- c(
  prelude_general_stats_total_reads_processed   = "1. Input read pairs",
  prelude_naive_resolve_attempted_resolve_reads = "2. After trimming + quality filter",
  prelude_general_stats_total_reads_retained    = "3. Resolved reads",
  bamlet_inc_duplicates_reads_genome            = "4. Genome-mapped (incl. duplicates)",
  bamlet_mapped_reads_genome                    = "5. Genome-mapped, deduplicated"
)

funnel_df <- qc_long %>%
  dplyr::filter(id %in% names(funnel_steps)) %>%
  dplyr::mutate(step = factor(funnel_steps[id], levels = funnel_steps)) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(fraction_of_input = value / value[id == "prelude_general_stats_total_reads_processed"]) %>%
  dplyr::ungroup()
stopifnot(length(unique(funnel_df$id)) == length(funnel_steps))

p_01b_d <- ggplot(funnel_df, aes(x = step, y = fraction_of_input, group = sample_id,
                                 color = condition)) +
  geom_line() +
  geom_point(aes(shape = sex), size = 2) +
  scale_color_manual(values = COLORS$condition, name = "Condition") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Read Funnel per Sample",
       subtitle = "Each step divided by prelude_general_stats_total_reads_processed (counts as reported per metric)",
       x = "", y = "Fraction of input") +
  theme_biomodal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_multiformat_ggplot(p_01b_d, file.path(SEC01B_DIR, "01b_d_read_funnel"),
                        width = 12, height = 7)

# =============================================================================
# 01b_e: context rates
# =============================================================================

cat("Creating 01b_e: context rates...\n")
context_ids <- c("modality_summary_cg_autosomes_modc", "modality_summary_chg_autosomes_modc",
                 "modality_summary_chh_autosomes_modc", "modality_summary_cg_MT_c",
                 "modality_summary_chg_MT_c", "modality_summary_chh_MT_c")
p_01b_e <- plot_metric_facets(context_ids, "Context Rates (% of C calls, as reported)",
                              value_format = "%.3f")
save_multiformat_ggplot(p_01b_e, file.path(SEC01B_DIR, "01b_e_context_rates"),
                        width = 15, height = 9)

# =============================================================================
# 01b_f: allele-specific methylation site counts
# =============================================================================

cat("Creating 01b_f: ASM site counts...\n")
asm_ids <- numeric_cols[grepl("^asm_.*_count$", numeric_cols)]
cat(sprintf("  %d asm_*_count metrics\n", length(asm_ids)))
p_01b_f <- plot_metric_facets(asm_ids, "Allele-Specific Methylation Site Counts",
                              value_format = "%.0f", ncol = 4)
save_multiformat_ggplot(p_01b_f, file.path(SEC01B_DIR, "01b_f_asm_counts"),
                        width = 18, height = 12)

cat("\nSection 1b complete.\n\n")
