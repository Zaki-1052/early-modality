# viz_sections/section_100_h3k4me3_quartile_promoter.R
# Section 100: H3K4me3 Quartiles vs Methylation at Active Promoters (PI Item 8)
#
# Reads deeptools computeMatrix output for active promoter centers,
# assigns H3K4me3 quartiles (control signal), and plots metagene
# profiles of 5mCG and 5hmCG stratified by H3K4me3 level. The
# biological prediction: H3K4me3 blocks DNMT3A, so high-H3K4me3
# promoters should be hypomethylated.
#
# Input:
#   hpc/outputs/computematrix/item8_k4me3_promoter_values.tab
#   hpc/outputs/computematrix/item8_k4me3_promoter_regions.bed
#
# Panels:
#   100a  H3K4me3 signal by quartile (validation)
#   100b  5mCG by H3K4me3 quartile (ctrl | mut)
#   100c  5hmCG by H3K4me3 quartile (ctrl | mut)
#   100d  Delta (mut - ctrl) by quartile (5mC | 5hmC)
#   100e  Summary boxplots with Spearman rho
#
# Tables:
#   100_h3k4me3_quartile_promoter_summary.tsv
#   100_h3k4me3_quartile_promoter_profiles.tsv.gz
#
# Run from the repo root:
#   Rscript viz_sections/section_100_h3k4me3_quartile_promoter.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages(library(data.table))

# =============================================================================
# CONFIGURATION
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 100: H3K4me3 QUARTILES vs METHYLATION AT ACTIVE PROMOTERS\n")
cat("========================================================================\n\n")

SEC100_DIR <- file.path(OUTPUT_DIR, "100_h3k4me3_quartile_promoter")
dir.create(SEC100_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_VALUES <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item8_k4me3_promoter_values.tab")
MATRIX_REGIONS <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item8_k4me3_promoter_regions.bed")
stopifnot(file.exists(MATRIX_VALUES), file.exists(MATRIX_REGIONS))

N_BINS       <- 400L
BIN_SIZE     <- 25L
FLANK        <- 5000L
SAMPLE_ORDER <- c("H3K4me3_ctrl", "mC_ctrl", "mC_mut", "hmC_ctrl", "hmC_mut")
N_SAMPLES    <- length(SAMPLE_ORDER)
Q_LABELS     <- c("Q1 (lowest)", "Q2 (low)", "Q3 (high)", "Q4 (highest)")

# Central window for summary boxplots: bins covering approx +/- 1 kb
CENTER_BINS <- 161L:240L

# =============================================================================
# STEP 1: PARSE COMPUTEMATRIX OUTPUT
# =============================================================================

cat("--- Step 1: Parsing computeMatrix output ---\n")

regions <- fread(MATRIX_REGIONS, skip = 1, header = FALSE,
  col.names = c("chrom", "start", "end", "name", "score",
                "strand", "thickStart", "thickEnd", "itemRGB",
                "blockCount", "blockSizes", "blockStart",
                "deeptools_group"))
regions[, row_idx := .I]

cat(sprintf("  %s active promoter regions\n",
            format(nrow(regions), big.mark = ",")))

cat("  Reading values matrix...\n")
mat <- fread(MATRIX_VALUES, skip = 3, header = FALSE)
stopifnot(nrow(mat) == nrow(regions))
stopifnot(ncol(mat) == N_BINS * N_SAMPLES)
cat(sprintf("  %s rows x %d cols (%d samples x %d bins)\n",
            format(nrow(mat), big.mark = ","), ncol(mat), N_SAMPLES, N_BINS))

sample_cols <- setNames(
  lapply(seq_along(SAMPLE_ORDER), function(i) {
    paste0("V", ((i - 1L) * N_BINS + 1L):(i * N_BINS))
  }),
  SAMPLE_ORDER)

# =============================================================================
# STEP 2: H3K4me3 QUARTILES
# =============================================================================

cat("\n--- Step 2: H3K4me3 quartiles ---\n")

cols_k4me3 <- sample_cols[["H3K4me3_ctrl"]]
regions[, promoter_mean_k4me3 := rowMeans(as.matrix(mat[, ..cols_k4me3]),
                                           na.rm = TRUE)]
regions[, has_data := !is.nan(promoter_mean_k4me3)]

cat(sprintf("  Promoters with H3K4me3 data: %s  |  All-NaN excluded: %s\n",
            format(sum(regions$has_data), big.mark = ","),
            format(sum(!regions$has_data), big.mark = ",")))

regions[has_data == TRUE, quartile := dplyr::ntile(promoter_mean_k4me3, 4L)]

q_bounds <- regions[has_data == TRUE, .(
  n = .N,
  k4me3_range = sprintf("%.3f - %.3f", min(promoter_mean_k4me3),
                         max(promoter_mean_k4me3))
), by = quartile][order(quartile)]
cat("  Quartile ranges (H3K4me3 signal):\n")
print(q_bounds)

regions[, quartile_label := factor(Q_LABELS[quartile], levels = Q_LABELS)]

# =============================================================================
# STEP 3: AGGREGATE PROFILES
# =============================================================================

cat("\n--- Step 3: Aggregating profiles ---\n")

bin_to_bp <- function(b) (b - 1L) * BIN_SIZE - FLANK + BIN_SIZE / 2L

profile_by_group <- function(sample_mat, group_vec) {
  groups <- sort(unique(group_vec[!is.na(group_vec)]))
  rbindlist(lapply(groups, function(g) {
    idx <- which(group_vec == g)
    sub <- sample_mat[idx, , drop = FALSE]
    n_ok <- colSums(!is.na(sub))
    data.table(
      group       = g,
      bin         = seq_len(ncol(sub)),
      position_bp = bin_to_bp(seq_len(ncol(sub))),
      mean_signal = colMeans(sub, na.rm = TRUE),
      se_signal   = apply(sub, 2, sd, na.rm = TRUE) / sqrt(pmax(n_ok, 1L)),
      n           = n_ok
    )
  }))
}

keep <- which(regions$has_data & !is.na(regions$quartile))
q_vec <- regions$quartile[keep]

profiles_list <- list()

for (s in SAMPLE_ORDER) {
  cat(sprintf("  %s\n", s))
  cols <- sample_cols[[s]]
  s_mat <- as.matrix(mat[keep, ..cols])
  s_mat[is.nan(s_mat)] <- NA_real_
  profiles_list[[s]] <- profile_by_group(s_mat, q_vec)[, sample := s]
}
rm(s_mat); gc(verbose = FALSE)

profiles <- rbindlist(profiles_list)
profiles[, modification := fifelse(
  sample == "H3K4me3_ctrl", "H3K4me3",
  fifelse(grepl("^mC_", sample), "5mC", "5hmC"))]
profiles[, condition := fifelse(
  sample == "H3K4me3_ctrl", "Control",
  fifelse(grepl("_ctrl$", sample), "Control", "Mutant"))]
profiles[, quartile_label := factor(Q_LABELS[group], levels = Q_LABELS)]

# Delta (mut - ctrl) for methylation marks
meth_ctrl <- profiles[modification != "H3K4me3" & condition == "Control",
  .(quartile_label, position_bp, modification,
    ctrl_mean = mean_signal, ctrl_se = se_signal, ctrl_n = n)]
meth_mut <- profiles[modification != "H3K4me3" & condition == "Mutant",
  .(quartile_label, position_bp, modification,
    mut_mean = mean_signal, mut_se = se_signal, mut_n = n)]
delta <- merge(meth_ctrl, meth_mut,
               by = c("quartile_label", "position_bp", "modification"))
delta[, delta_signal := mut_mean - ctrl_mean]
delta[, se_delta := sqrt(ctrl_se^2 + mut_se^2)]

cat(sprintf("  Profiles: %s rows  |  Delta: %s rows\n",
            format(nrow(profiles), big.mark = ","),
            format(nrow(delta), big.mark = ",")))

# =============================================================================
# STEP 4: PLOT
# =============================================================================

cat("\n--- Step 4: Plotting ---\n")

q_colors <- setNames(RColorBrewer::brewer.pal(4, "YlOrRd"), Q_LABELS)

x_brks <- c(-5000, -2500, 0, 2500, 5000)
x_labs <- c("-5 kb", "-2.5 kb", "Promoter\ncenter", "+2.5 kb", "+5 kb")
sub_text <- sprintf("%s active promoters (H3K4me3 + H3K27ac within 2 kb of TSS)",
                    format(length(keep), big.mark = ","))

# --- 100a: H3K4me3 signal by quartile (validation) ---
cat("  100a: H3K4me3 signal by quartile\n")

p_100a <- ggplot(profiles[modification == "H3K4me3" & !is.na(mean_signal)],
                aes(x = position_bp, y = mean_signal,
                    color = quartile_label, fill = quartile_label)) +
  geom_ribbon(aes(ymin = mean_signal - se_signal,
                  ymax = mean_signal + se_signal),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "H3K4me3 Signal at Active Promoters by Quartile",
       subtitle = sub_text,
       x = "Position relative to promoter center",
       y = "Mean H3K4me3 signal",
       color = "H3K4me3 quartile", fill = "H3K4me3 quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_100a,
  file.path(SEC100_DIR, "100a_k4me3_quartile_validation"),
  width = 10, height = 6)

# --- 100b: 5mCG by H3K4me3 quartile (ctrl | mut) ---
cat("  100b: 5mCG by H3K4me3 quartile\n")

p_100b <- ggplot(profiles[modification == "5mC" & !is.na(mean_signal)],
                aes(x = position_bp, y = mean_signal * 100,
                    color = quartile_label, fill = quartile_label)) +
  geom_ribbon(aes(ymin = (mean_signal - se_signal) * 100,
                  ymax = (mean_signal + se_signal) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "5mCG at Active Promoters by H3K4me3 Quartile",
       subtitle = sub_text,
       x = "Position relative to promoter center",
       y = "Mean 5mCG (%)",
       color = "H3K4me3 quartile", fill = "H3K4me3 quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_100b,
  file.path(SEC100_DIR, "100b_mc_by_k4me3_quartile"),
  width = 12, height = 6)

# --- 100c: 5hmCG by H3K4me3 quartile (ctrl | mut) ---
cat("  100c: 5hmCG by H3K4me3 quartile\n")

p_100c <- ggplot(profiles[modification == "5hmC" & !is.na(mean_signal)],
                aes(x = position_bp, y = mean_signal * 100,
                    color = quartile_label, fill = quartile_label)) +
  geom_ribbon(aes(ymin = (mean_signal - se_signal) * 100,
                  ymax = (mean_signal + se_signal) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "5hmCG at Active Promoters by H3K4me3 Quartile",
       subtitle = sub_text,
       x = "Position relative to promoter center",
       y = "Mean 5hmCG (%)",
       color = "H3K4me3 quartile", fill = "H3K4me3 quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_100c,
  file.path(SEC100_DIR, "100c_hmc_by_k4me3_quartile"),
  width = 12, height = 6)

# --- 100d: Delta (mut - ctrl) by H3K4me3 quartile ---
cat("  100d: Delta by H3K4me3 quartile\n")

p_100d <- ggplot(delta[!is.na(delta_signal)],
                aes(x = position_bp, y = delta_signal * 100,
                    color = quartile_label, fill = quartile_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = (delta_signal - se_delta) * 100,
                  ymax = (delta_signal + se_delta) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~modification) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "Methylation Change (Mut − Ctrl) at Active Promoters",
       subtitle = sprintf("Per H3K4me3 quartile; %s", sub_text),
       x = "Position relative to promoter center",
       y = expression(Delta * " Methylation (%)"),
       color = "H3K4me3 quartile", fill = "H3K4me3 quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_100d,
  file.path(SEC100_DIR, "100d_delta_by_k4me3_quartile"),
  width = 12, height = 6)

# --- 100e: Summary boxplots with Spearman rho ---
cat("  100e: Summary boxplots\n")

center_cols_mc_ctrl  <- sample_cols[["mC_ctrl"]][CENTER_BINS]
center_cols_mc_mut   <- sample_cols[["mC_mut"]][CENTER_BINS]
center_cols_hmc_ctrl <- sample_cols[["hmC_ctrl"]][CENTER_BINS]
center_cols_hmc_mut  <- sample_cols[["hmC_mut"]][CENTER_BINS]

regions[, center_mc_ctrl  := rowMeans(as.matrix(mat[, ..center_cols_mc_ctrl]),
                                       na.rm = TRUE)]
regions[, center_mc_mut   := rowMeans(as.matrix(mat[, ..center_cols_mc_mut]),
                                       na.rm = TRUE)]
regions[, center_hmc_ctrl := rowMeans(as.matrix(mat[, ..center_cols_hmc_ctrl]),
                                       na.rm = TRUE)]
regions[, center_hmc_mut  := rowMeans(as.matrix(mat[, ..center_cols_hmc_mut]),
                                       na.rm = TRUE)]

box_dt <- regions[has_data == TRUE & !is.na(quartile)]
box_long <- melt(box_dt,
  id.vars = c("row_idx", "quartile", "quartile_label", "promoter_mean_k4me3"),
  measure.vars = c("center_mc_ctrl", "center_mc_mut",
                    "center_hmc_ctrl", "center_hmc_mut"),
  variable.name = "mark_cond", value.name = "center_meth")

box_long[, modification := fifelse(grepl("^center_mc_", mark_cond), "5mCG", "5hmCG")]
box_long[, condition := fifelse(grepl("_ctrl$", mark_cond), "Control", "Mutant")]
box_long <- box_long[!is.nan(center_meth)]

rho_dt <- box_long[, .(
  rho = cor(promoter_mean_k4me3, center_meth,
            method = "spearman", use = "complete.obs"),
  n = sum(!is.na(center_meth) & !is.na(promoter_mean_k4me3))
), by = .(modification, condition)]

rho_labels <- rho_dt[, .(
  label = paste(sprintf("%s: ρ = %.3f", condition, rho), collapse = "\n")
), by = modification]

cond_colors <- c("Control" = "#4393C3", "Mutant" = "#D6604D")

p_100e <- ggplot(box_long,
                aes(x = quartile_label, y = center_meth * 100, fill = condition)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.4,
               position = position_dodge(width = 0.75)) +
  facet_wrap(~modification, scales = "free_y") +
  geom_text(data = rho_labels,
            aes(x = Q_LABELS[1], y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.3, hjust = -0.05, size = 3.0) +
  scale_fill_manual(values = cond_colors) +
  labs(title = "Promoter-Center Methylation by H3K4me3 Quartile",
       subtitle = sprintf(
         "Mean methylation within ±1 kb of center; %s", sub_text),
       x = "H3K4me3 quartile",
       y = "Mean methylation (%)",
       fill = "Condition") +
  theme_biomodal() +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 30, hjust = 1))

save_multiformat_ggplot(p_100e,
  file.path(SEC100_DIR, "100e_boxplot_spearman"),
  width = 10, height = 6)

# =============================================================================
# STEP 5: SUMMARY TABLES
# =============================================================================

cat("\n--- Step 5: Tables ---\n")

summary_tbl <- regions[has_data == TRUE & !is.na(quartile),
  .(n_promoters   = .N,
    mean_k4me3    = round(mean(promoter_mean_k4me3, na.rm = TRUE), 4),
    mean_mc_ctrl  = round(mean(center_mc_ctrl, na.rm = TRUE), 4),
    mean_hmc_ctrl = round(mean(center_hmc_ctrl, na.rm = TRUE), 4),
    mean_mc_mut   = round(mean(center_mc_mut, na.rm = TRUE), 4),
    mean_hmc_mut  = round(mean(center_hmc_mut, na.rm = TRUE), 4)),
  by = .(quartile, quartile_label)][order(quartile)]

summary_path <- file.path(TABLES_DIR,
  "100_h3k4me3_quartile_promoter_summary.tsv")
fwrite(summary_tbl, summary_path, sep = "\t")
cat(sprintf("  Summary: %s\n", summary_path))
print(summary_tbl)

overall_rho <- regions[has_data == TRUE & !is.na(quartile), .(
  rho_mc_ctrl  = cor(promoter_mean_k4me3, center_mc_ctrl,
                     method = "spearman", use = "complete.obs"),
  rho_hmc_ctrl = cor(promoter_mean_k4me3, center_hmc_ctrl,
                     method = "spearman", use = "complete.obs"),
  rho_mc_mut   = cor(promoter_mean_k4me3, center_mc_mut,
                     method = "spearman", use = "complete.obs"),
  rho_hmc_mut  = cor(promoter_mean_k4me3, center_hmc_mut,
                     method = "spearman", use = "complete.obs")
)]
cat("\n  Spearman rho (H3K4me3 vs promoter-center methylation):\n")
print(overall_rho)

profiles_path <- file.path(TABLES_DIR,
  "100_h3k4me3_quartile_promoter_profiles.tsv.gz")
fwrite(profiles, profiles_path, sep = "\t")
cat(sprintf("  Profiles: %s (%s rows)\n",
            profiles_path, format(nrow(profiles), big.mark = ",")))

rm(mat); gc(verbose = FALSE)

cat("\n========================================================================\n")
cat("SECTION 100 COMPLETE\n")
cat(sprintf("  Figures: %s\n", SEC100_DIR))
cat(sprintf("  Tables:  %s\n", TABLES_DIR))
cat("========================================================================\n")
