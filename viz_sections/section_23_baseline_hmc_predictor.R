# viz_sections/section_23_baseline_hmc_predictor.R
# Section 23: Baseline 5hmC as a Predictor of hmC DMR Status (Model A)
# Standalone script - sources shared config for all dependencies and data
#
# Fits significant ~ wt_hmc (logistic regression), where wt_hmc is the mean
# gene-body 5hmC regional fraction of the control samples and significant is
# the hmC DMR status (q < Q_THRESHOLD, either direction). Also reports the
# Spearman correlation of wt_hmc with hmC mod_difference.
#
# Data sources:
#   1. hmC feature extraction (EXTRACT_PATHS$hmc_regional_frac): per-sample
#      columns matched to SAMPLES$sample_id by name
#   2. hmc_dmr (from _shared_config.R): DMR status and effect sizes
#   3. Early ChIP peaks (CHIP_PEAK_FILES): two-window chromatin state for 23e
#
# Figures:
#   23a: ROC curve (Model A)
#   23b: Predicted probability curve (Model A)
#   23d: Baseline 5hmC vs hmC mod_difference scatter
#   23e: Same scatter faceted by chromatin state
#
# Run from the repo root:
#   Rscript viz_sections/section_23_baseline_hmc_predictor.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(pROC)
})

# =============================================================================
# SECTION 23 CONFIGURATION
# =============================================================================

# Feature extraction file path (per-sample hmC regional fractions, from _shared_config.R)
HMC_EXTRACT_FILE <- EXTRACT_PATHS$hmc_regional_frac

# Model color
MODEL_A_COLOR <- "#377EB8"

# Section output subdirectory
SECTION_DIR <- file.path(OUTPUT_DIR, "23_baseline_hmc_predictor")
dir.create(SECTION_DIR, recursive = TRUE, showWarnings = FALSE)

# Helper: format p-value
fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

# =============================================================================
# VALIDATE INPUTS
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 23: BASELINE 5hmC AS PREDICTOR OF hmC DMR STATUS (MODEL A)\n")
cat("========================================================================\n\n")

cat("Validating inputs...\n")
stopifnot("hmc_dmr not loaded from shared config" = exists("hmc_dmr") && !is.null(hmc_dmr))
stopifnot("hmC extract file not found" = file.exists(HMC_EXTRACT_FILE))
cat("  All inputs validated.\n\n")

# =============================================================================
# STEP 1: LOAD & COMPUTE BASELINE WT 5hmC
# =============================================================================

cat("--- Step 1: Loading baseline WT 5hmC from feature extraction ---\n")

hmc_extract <- read.table(gzfile(HMC_EXTRACT_FILE), header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE, na.strings = c("", "NA"),
                          check.names = FALSE)
cat(sprintf("  hmC extract: %d genes x %d columns\n", nrow(hmc_extract), ncol(hmc_extract)))

# Control sample columns, matched by name: <sample_id>_num_hmc_region_frac
CTRL_SAMPLES <- SAMPLES %>% dplyr::filter(condition == "Control")
ctrl_cols <- paste0(CTRL_SAMPLES$sample_id, "_num_hmc_region_frac")
missing_cols <- setdiff(ctrl_cols, colnames(hmc_extract))
if (length(missing_cols) > 0) {
  stop("hmC extract is missing control columns: ", paste(missing_cols, collapse = ", "))
}
ctrl_hmc_names <- paste0("hmc_", gsub("-", "_", CTRL_SAMPLES$short_name))
cat(sprintf("  Control columns: %s\n", paste(ctrl_cols, collapse = ", ")))

# wt_hmc = mean of the control samples; genes with NA in any control are dropped
hmc_baseline <- hmc_extract %>%
  dplyr::select(gene = Name, dplyr::all_of(setNames(ctrl_cols, ctrl_hmc_names))) %>%
  dplyr::distinct(gene, .keep_all = TRUE)
hmc_baseline$wt_hmc <- rowMeans(hmc_baseline[, ctrl_hmc_names])
hmc_baseline <- hmc_baseline %>% dplyr::filter(!is.na(wt_hmc))

cat(sprintf("  Baseline WT 5hmC computed for %d genes (mean of %d controls)\n",
            nrow(hmc_baseline), length(ctrl_cols)))
cat(sprintf("  Median WT 5hmC: %.4f, Mean: %.4f, Range: [%.4f, %.4f]\n",
            median(hmc_baseline$wt_hmc), mean(hmc_baseline$wt_hmc),
            min(hmc_baseline$wt_hmc), max(hmc_baseline$wt_hmc)))

# =============================================================================
# STEP 2: MERGE WITH DMR STATUS
# =============================================================================

cat("\n--- Step 2: Merging with hmC DMR status ---\n")

hmc_dmr_for_join <- hmc_dmr %>%
  dplyr::select(gene, chr, start, end,
                dmr_qvalue, mod_difference, significant) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

merged <- dplyr::inner_join(hmc_baseline, hmc_dmr_for_join, by = "gene")
cat(sprintf("  Merged: %d genes with both WT 5hmC and DMR status\n", nrow(merged)))
cat(sprintf("  DMR+ (q<0.05): %d genes (%.1f%%)\n",
            sum(merged$significant), 100 * mean(merged$significant)))
cat(sprintf("  DMR-: %d genes\n", sum(!merged$significant)))

# =============================================================================
# STEP 3: FIT LOGISTIC REGRESSION (MODEL A)
# =============================================================================

cat("\n--- Step 3: Fitting logistic regression (Model A) ---\n")

model_data <- merged

cat("  Model A: significant ~ wt_hmc\n")
model_a <- glm(significant ~ wt_hmc, data = model_data, family = binomial)

# Standardized version (z-scored predictor): coefficient per SD of wt_hmc
model_data_z <- model_data %>%
  dplyr::mutate(wt_hmc_z = as.numeric(scale(wt_hmc)))
model_a_z <- glm(significant ~ wt_hmc_z, data = model_data_z, family = binomial)

# McFadden pseudo-R²
null_ll <- logLik(glm(significant ~ 1, data = model_data, family = binomial))
mcfadden <- function(model) {
  1 - as.numeric(logLik(model)) / as.numeric(null_ll)
}
r2_a <- mcfadden(model_a)

# ROC/AUC
roc_a <- roc(model_data$significant, predict(model_a, type = "response"), quiet = TRUE)
ci_a <- ci.auc(roc_a, quiet = TRUE)

# Extract odds ratios with 95% CI
extract_or <- function(model) {
  cc <- confint.default(model)
  coefs <- coef(model)
  data.frame(
    term = names(coefs),
    estimate = coefs,
    or = exp(coefs),
    or_lower = exp(cc[, 1]),
    or_upper = exp(cc[, 2]),
    p_value = summary(model)$coefficients[, 4],
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

or_a <- extract_or(model_a)
or_a_z <- extract_or(model_a_z)

# Print summary
cat(sprintf("\n  Model A (Baseline 5hmC):\n"))
cat(sprintf("    OR per unit wt_hmc = %.2f [%.2f, %.2f], %s\n",
            or_a$or[2], or_a$or_lower[2], or_a$or_upper[2], fmt_p(or_a$p_value[2])))
cat(sprintf("    OR per SD wt_hmc   = %.2f [%.2f, %.2f] (beta = %.3f)\n",
            or_a_z$or[2], or_a_z$or_lower[2], or_a_z$or_upper[2], or_a_z$estimate[2]))
cat(sprintf("    AIC = %.1f, McFadden R² = %.4f\n", AIC(model_a), r2_a))
cat(sprintf("    AUC = %.3f [%.3f, %.3f]\n", auc(roc_a), ci_a[1], ci_a[3]))

# =============================================================================
# STEP 4: CHROMATIN STATE ANNOTATION (for 23e)
# =============================================================================

cat("\n--- Step 4: Annotating chromatin states ---\n")

chip_peaks <- list(
  ctcf     = load_chip_peaks(CHIP_PEAK_FILES$ctcf, "CTCF"),
  h3k27ac  = load_chip_peaks(CHIP_PEAK_FILES$h3k27ac, "H3K27ac"),
  h3k27me3 = load_chip_peaks(CHIP_PEAK_FILES$h3k27me3, "H3K27me3"),
  h3k4me1  = load_chip_peaks(CHIP_PEAK_FILES$h3k4me1, "H3K4me1"),
  h3k4me3  = load_chip_peaks(CHIP_PEAK_FILES$h3k4me3, "H3K4me3"),
  bivalent = load_chip_peaks(CHIP_PEAK_FILES$bivalent, "Bivalent")
)
# Two-window classification (annotate_gene_body_chromatin in _shared_config.R):
# promoter states from the gene's own TSS +/- TSS_THRESHOLD, distal states from
# the rest of the gene body. Row order is preserved.
merged_windows <- annotate_gene_body_chromatin(
  merged %>% dplyr::select(gene, chr, start, end), chip_peaks)
stopifnot(identical(merged_windows$gene, merged$gene))
merged$chromatin_state <- merged_windows$chromatin_state

cat("  Chromatin state breakdown:\n")
state_counts <- table(merged$chromatin_state)
for (s in CHROMATIN_STATE_ORDER) {
  if (s %in% names(state_counts)) {
    cat(sprintf("    %s: %d genes\n", s, state_counts[s]))
  }
}

# =============================================================================
# FIGURE 23a: ROC CURVE (MODEL A)
# =============================================================================

cat("\n--- Figure 23a: ROC curve ---\n")

roc_df <- data.frame(
  specificity = roc_a$specificities,
  sensitivity = roc_a$sensitivities
)

annot_text <- sprintf(
  "AUC = %.3f [%.3f, %.3f]\nAIC = %.0f, McFadden R\u00B2 = %.4f\nN = %s genes (%d DMR+)",
  auc(roc_a), ci_a[1], ci_a[3], AIC(model_a), r2_a,
  format(nrow(model_data), big.mark = ","), sum(model_data$significant)
)

p_23a <- ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
  geom_line(linewidth = 1.0, color = MODEL_A_COLOR) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  annotate("text", x = 0.05, y = 0.95, hjust = 0, vjust = 1, size = 3.2,
           label = annot_text) +
  labs(
    title = "ROC Curve: Predicting hmC DMR Status from Baseline 5hmC",
    subtitle = "Logistic regression: significant ~ wt_hmc (hmC DMR, either direction)",
    x = "1 \u2212 Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  theme_biomodal() +
  coord_equal()

save_multiformat_ggplot(p_23a, file.path(OUTPUT_DIR, "23a_roc_curves"), 9, 9)

# =============================================================================
# FIGURE 23b: PREDICTED PROBABILITY CURVE (MODEL A)
# =============================================================================

cat("--- Figure 23b: Predicted probability curve ---\n")

# Add predicted probabilities
model_data$pred_prob_a <- predict(model_a, type = "response")

# OR and CI annotation for Model A predictor
or_a_pred <- or_a[2, ]
or_label <- sprintf("OR = %.2f [%.2f, %.2f]\n%s\nAUC = %.3f",
                    or_a_pred$or, or_a_pred$or_lower, or_a_pred$or_upper,
                    fmt_p(or_a_pred$p_value), auc(roc_a))

p_23b <- ggplot(model_data, aes(x = wt_hmc, y = as.numeric(significant))) +
  geom_point(aes(color = significant), alpha = 0.08, size = 0.8) +
  geom_smooth(method = "glm", method.args = list(family = binomial),
              color = MODEL_A_COLOR,
              linewidth = 1.2, se = TRUE, fill = "#377EB844") +
  geom_rug(sides = "b", alpha = 0.02) +
  scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey70"),
                     labels = c("TRUE" = "DMR", "FALSE" = "Not DMR"),
                     name = "hmC DMR Status") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0),
                     labels = scales::percent) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5, size = 3.5,
           label = or_label) +
  labs(
    title = "Predicted Probability of hmC DMR by Baseline WT 5hmC",
    subtitle = "Logistic regression: significant ~ wt_hmc (hmC DMR, either direction)",
    x = sprintf("Baseline WT 5hmC (regional fraction, mean of %d controls)", length(ctrl_cols)),
    y = "P(hmC DMR)"
  ) +
  theme_biomodal()

save_multiformat_ggplot(p_23b, file.path(OUTPUT_DIR, "23b_predicted_probability"), 10, 7)

# =============================================================================
# FIGURE 23d: DOSE-RESPONSE SCATTER (BASELINE 5hmC vs mod_difference)
# =============================================================================

cat("--- Figure 23d: Dose-response scatter ---\n")

# Spearman correlation (all genes)
rho_dose <- cor.test(merged$wt_hmc, merged$mod_difference, method = "spearman")
cat(sprintf("  Spearman rho (wt_hmc vs mod_difference): %.3f (%s)\n",
            rho_dose$estimate, fmt_p(rho_dose$p.value)))

# Genes to label: the 10 DMRs with the largest change in the dominant hmC
# direction (COORD_HMC_SIGN), the 5 largest in the other direction, and
# KEY_GENES_P12
merged <- merged %>%
  dplyr::mutate(is_key_gene = gene %in% KEY_GENES_P12)

top_label <- merged %>%
  dplyr::filter(significant) %>%
  dplyr::arrange(dplyr::desc(COORD_HMC_SIGN * mod_difference)) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::bind_rows(
    merged %>%
      dplyr::filter(significant) %>%
      dplyr::arrange(COORD_HMC_SIGN * mod_difference) %>%
      dplyr::slice_head(n = 5)
  ) %>%
  dplyr::bind_rows(
    merged %>% dplyr::filter(is_key_gene)
  ) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

p_23d <- ggplot(merged, aes(x = wt_hmc, y = mod_difference)) +
  geom_point(aes(color = significant), alpha = 0.15, size = 0.6) +
  geom_smooth(method = "lm", color = "black", linewidth = 0.8, se = TRUE,
              fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
  scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey70"),
                     labels = c("TRUE" = "Significant DMR", "FALSE" = "Not significant"),
                     name = "hmC DMR (q<0.05)") +
  geom_text_repel(data = top_label, aes(label = gene), size = 2.8,
                  max.overlaps = 25, segment.alpha = 0.5,
                  color = "black", fontface = "bold") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.8,
           label = sprintf("Spearman rho = %.3f\n%s\nN = %s genes",
                           rho_dose$estimate, fmt_p(rho_dose$p.value),
                           format(nrow(merged), big.mark = ","))) +
  labs(
    title = "Baseline WT 5hmC vs hmC Change in BAP1-KO",
    subtitle = sprintf("All genes, linear fit | labels: 10 largest hmC %s, 5 largest in the other direction, KEY_GENES_P12",
                       if (COORD_HMC_SIGN > 0) "increases" else "decreases"),
    x = "Baseline WT 5hmC (regional fraction)",
    y = "hmC mod_difference (KO \u2212 WT)"
  ) +
  theme_biomodal()

save_multiformat_ggplot(p_23d, file.path(OUTPUT_DIR, "23d_dose_response_scatter"), 10, 8)

# =============================================================================
# FIGURE 23e: DOSE-RESPONSE BY CHROMATIN STATE (FACETED)
# =============================================================================

cat("--- Figure 23e: Dose-response by chromatin state ---\n")

# Per-state Spearman correlations
state_rhos <- merged %>%
  dplyr::group_by(chromatin_state) %>%
  dplyr::summarise(
    n = dplyr::n(),
    rho = cor.test(wt_hmc, mod_difference, method = "spearman")$estimate,
    p_value = cor.test(wt_hmc, mod_difference, method = "spearman")$p.value,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    label = sprintf("rho=%.3f\nn=%s", rho, format(n, big.mark = ","))
  )

cat("  Per-chromatin-state Spearman rho:\n")
for (i in 1:nrow(state_rhos)) {
  cat(sprintf("    %s: rho=%.3f (n=%d, %s)\n",
              state_rhos$chromatin_state[i], state_rhos$rho[i],
              state_rhos$n[i], fmt_p(state_rhos$p_value[i])))
}

p_23e <- ggplot(merged, aes(x = wt_hmc, y = mod_difference)) +
  geom_point(aes(color = significant), alpha = 0.15, size = 0.5) +
  geom_smooth(method = "lm", color = "black", linewidth = 0.7, se = TRUE,
              fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, alpha = 0.5) +
  scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey70"),
                     labels = c("TRUE" = "DMR", "FALSE" = "Not sig."),
                     name = "hmC DMR") +
  geom_text(data = state_rhos,
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.3, size = 2.8, inherit.aes = FALSE) +
  facet_wrap(~chromatin_state, scales = "free_y", ncol = 4) +
  labs(
    title = "Baseline WT 5hmC vs hmC Change by Chromatin State",
    subtitle = "Two-window gene-body chromatin state (early peaks) | per-state Spearman rho",
    x = "Baseline WT 5hmC (regional fraction)",
    y = "hmC mod_difference (KO \u2212 WT)"
  ) +
  theme_biomodal() +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 9))

save_multiformat_ggplot(p_23e, file.path(OUTPUT_DIR, "23e_dose_response_by_chromatin"), 14, 10)

# =============================================================================
# EXPORT TABLES
# =============================================================================

cat("\n--- Exporting tables ---\n")

# Table 1: Full merged data with Model A predictions
export_all <- merged %>%
  dplyr::mutate(pred_prob_a = predict(model_a, type = "response")) %>%
  dplyr::select(gene, chr, start, end,
                wt_hmc, dplyr::all_of(ctrl_hmc_names),
                dmr_qvalue, mod_difference, significant,
                chromatin_state, pred_prob_a) %>%
  dplyr::arrange(dplyr::desc(wt_hmc))

write.table(export_all,
            file.path(TABLES_DIR, "baseline_hmc_predictor_all_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved baseline_hmc_predictor_all_genes.tsv (%d rows)\n", nrow(export_all)))

# Table 2: Model A summary
model_summary <- data.frame(
  model = "A: Baseline 5hmC",
  n_genes = nrow(model_data),
  n_dmr = sum(model_data$significant),
  aic = AIC(model_a),
  auc = as.numeric(auc(roc_a)),
  auc_ci_lower = ci_a[1],
  auc_ci_upper = ci_a[3],
  mcfadden_r2 = r2_a,
  stringsAsFactors = FALSE
)

write.table(model_summary,
            file.path(TABLES_DIR, "baseline_hmc_model_comparison.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved baseline_hmc_model_comparison.tsv (%d row)\n", nrow(model_summary)))

# Table 3: Coefficients, raw (per unit wt_hmc) and standardized (per SD)
coef_table <- extract_or(model_a)
coef_table$model <- "A: Baseline 5hmC"
stopifnot(identical(coef_table$term, c("(Intercept)", "wt_hmc")))
coef_table$standardized_beta <- unname(coef(model_a_z)[c("(Intercept)", "wt_hmc_z")])
coef_table$standardized_se <- unname(summary(model_a_z)$coefficients[c("(Intercept)", "wt_hmc_z"), 2])

write.table(coef_table,
            file.path(TABLES_DIR, "baseline_hmc_model_coefficients.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("  Saved baseline_hmc_model_coefficients.tsv (%d rows)\n", nrow(coef_table)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 23 SUMMARY: BASELINE 5hmC AS PREDICTOR OF hmC DMR STATUS (MODEL A)\n")
cat("========================================================================\n\n")

cat(sprintf("Total genes with baseline WT 5hmC: %d\n", nrow(hmc_baseline)))
cat(sprintf("Merged with hmC DMR status: %d genes\n", nrow(merged)))
cat(sprintf("DMR+ (q<0.05): %d genes (%.1f%%): %d increased, %d decreased\n",
            sum(merged$significant), 100 * mean(merged$significant),
            sum(merged$significant & merged$mod_difference > 0),
            sum(merged$significant & merged$mod_difference < 0)))

cat(sprintf("\nModel A (significant ~ wt_hmc):\n"))
cat(sprintf("  AIC=%.0f AUC=%.3f [%.3f, %.3f] McFadden R\u00B2=%.4f\n",
            AIC(model_a), auc(roc_a), ci_a[1], ci_a[3], r2_a))
cat(sprintf("  OR per SD wt_hmc = %.2f (beta = %.3f), %s\n",
            or_a_z$or[2], or_a_z$estimate[2], fmt_p(or_a_z$p_value[2])))

cat(sprintf("\nBaseline 5hmC vs hmC mod_difference (all genes):\n"))
cat(sprintf("  Spearman rho: %.3f (%s)\n",
            rho_dose$estimate, fmt_p(rho_dose$p.value)))

cat("\n--- Output files ---\n")
cat(sprintf("  Figures: %s/23{a,b,d,e}_*/\n", OUTPUT_DIR))
cat(sprintf("  Tables:  %s/baseline_hmc_*.tsv (3 files)\n", TABLES_DIR))

cat("\n=== Section 23 complete ===\n")
