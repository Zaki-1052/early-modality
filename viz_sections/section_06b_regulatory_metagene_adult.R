# viz_sections/section_06b_regulatory_metagene_adult.R
# Section 06b: 5mCG/5hmCG Metagene Profiles at Adult Regulatory Elements
#
# Adult version of section_06. Reads deeptools computeMatrix output for three
# adult regulatory element classes (active promoters, active enhancers, primed
# enhancers) and plots metagene profiles of CG methylation and RNA-seq signal
# centered on element cores.
#
# Active enhancer definition differs from P12: K27ac only (no K4me1 requirement).
#
# Input:
#   hpc/outputs/computematrix/item6_meth_regulatory_adult_values.tab
#   hpc/outputs/computematrix/item6_meth_regulatory_adult_regions.bed
#
# Panels:
#   06b-a  5mCG profiles by regulatory class (ctrl | mut)
#   06b-b  5hmCG profiles by regulatory class (ctrl | mut)
#   06b-c  Delta (mut - ctrl) by regulatory class (5mCG | 5hmCG)
#   06b-d  RNA-seq signal by regulatory class (ctrl | mut)
#
# Tables:
#   06b_regulatory_metagene_adult_summary.tsv
#   06b_regulatory_metagene_adult_profiles.tsv.gz
#
# Run from the repo root:
#   Rscript viz_sections/section_06b_regulatory_metagene_adult.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages(library(data.table))

# =============================================================================
# CONFIGURATION
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 06b: 5mCG/5hmCG METAGENE PROFILES AT ADULT REGULATORY ELEMENTS\n")
cat("========================================================================\n\n")

SEC06B_DIR <- file.path(OUTPUT_DIR, "06b_regulatory_metagene_adult")
dir.create(SEC06B_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_VALUES <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item6_meth_regulatory_adult_values.tab")
MATRIX_REGIONS <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item6_meth_regulatory_adult_regions.bed")
stopifnot(file.exists(MATRIX_VALUES), file.exists(MATRIX_REGIONS))

N_BINS       <- 400L
BIN_SIZE     <- 50L    # bp per bin
FLANK        <- 10000L # bp flanking each side of reference point
SAMPLE_ORDER <- c("mC_ctrl", "mC_mut", "hmC_ctrl", "hmC_mut",
                   "RNA_ctrl", "RNA_mut")
N_SAMPLES    <- length(SAMPLE_ORDER)

REG_LABELS <- c(
  "active_promoters.bed" = "Active promoters",
  "active_enhancers.bed" = "Active enhancers",
  "primed_enhancers.bed" = "Primed enhancers"
)
REG_LEVELS <- c("Active promoters", "Active enhancers", "Primed enhancers")

REG_COLORS <- c(
  "Active promoters" = "black",
  "Active enhancers" = "#2CA02C",
  "Primed enhancers" = "#FF7F0E"
)

# =============================================================================
# STEP 1: PARSE COMPUTEMATRIX OUTPUT
# =============================================================================

cat("--- Step 1: Parsing computeMatrix output ---\n")

regions <- fread(MATRIX_REGIONS, skip = 1, header = FALSE,
  col.names = c("chrom", "start", "end", "name", "score",
                "strand", "thickStart", "thickEnd", "itemRGB",
                "blockCount", "blockSizes", "blockStart",
                "deeptools_group"))
regions[, reg_class := factor(REG_LABELS[deeptools_group], levels = REG_LEVELS)]
regions[, row_idx := .I]

cat(sprintf("  %s regions total\n",
            format(nrow(regions), big.mark = ",")))
cat("  Per class:\n")
print(regions[, .N, by = reg_class][order(reg_class)])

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
# STEP 2: AGGREGATE PROFILES BY REGULATORY CLASS
# =============================================================================

cat("\n--- Step 2: Aggregating profiles ---\n")

bin_to_bp <- function(b) (b - 1L) * BIN_SIZE - FLANK + BIN_SIZE / 2L

profile_by_group <- function(sample_mat, group_vec) {
  groups <- sort(unique(group_vec[!is.na(group_vec)]))
  rbindlist(lapply(groups, function(g) {
    idx <- which(group_vec == g)
    sub <- sample_mat[idx, , drop = FALSE]
    n_ok <- colSums(!is.na(sub))
    data.table(
      group    = g,
      bin      = seq_len(ncol(sub)),
      position_bp = bin_to_bp(seq_len(ncol(sub))),
      mean_val = colMeans(sub, na.rm = TRUE),
      se_val   = apply(sub, 2, sd, na.rm = TRUE) / sqrt(pmax(n_ok, 1L)),
      n        = n_ok
    )
  }))
}

class_vec <- as.character(regions$reg_class)

profiles_list <- list()
for (s in SAMPLE_ORDER) {
  cat(sprintf("  %s\n", s))
  cols <- sample_cols[[s]]
  s_mat <- as.matrix(mat[, ..cols])
  s_mat[is.nan(s_mat)] <- NA_real_
  profiles_list[[s]] <- profile_by_group(s_mat, class_vec)[, sample := s]
}
rm(s_mat); gc(verbose = FALSE)

profiles <- rbindlist(profiles_list)
profiles[, reg_class := factor(group, levels = REG_LEVELS)]

meth_profiles <- profiles[sample %in% c("mC_ctrl", "mC_mut", "hmC_ctrl", "hmC_mut")]
meth_profiles[, modification := fifelse(grepl("^mC_", sample), "5mCG", "5hmCG")]
meth_profiles[, condition := fifelse(grepl("_ctrl$", sample), "Control", "Mutant")]

rna_profiles <- profiles[sample %in% c("RNA_ctrl", "RNA_mut")]
rna_profiles[, condition := fifelse(grepl("_ctrl$", sample), "Control", "Mutant")]

# Delta (mut - ctrl) for methylation
ctrl_m <- meth_profiles[condition == "Control",
  .(reg_class, position_bp, modification,
    ctrl_mean = mean_val, ctrl_se = se_val, ctrl_n = n)]
mut_m <- meth_profiles[condition == "Mutant",
  .(reg_class, position_bp, modification,
    mut_mean = mean_val, mut_se = se_val, mut_n = n)]
delta <- merge(ctrl_m, mut_m,
               by = c("reg_class", "position_bp", "modification"))
delta[, delta_val := mut_mean - ctrl_mean]
delta[, se_delta := sqrt(ctrl_se^2 + mut_se^2)]

cat(sprintf("  Methylation profiles: %s rows  |  RNA: %s  |  Delta: %s\n",
            format(nrow(meth_profiles), big.mark = ","),
            format(nrow(rna_profiles), big.mark = ","),
            format(nrow(delta), big.mark = ",")))

# =============================================================================
# STEP 3: PLOT
# =============================================================================

cat("\n--- Step 3: Plotting ---\n")

x_brks <- c(-10000, -5000, 0, 5000, 10000)
x_labs <- c("-10 kb", "-5 kb", "Center", "+5 kb", "+10 kb")
sub_text <- sprintf("Adult; %s active promoters, %s active enhancers, %s primed enhancers",
  format(sum(regions$reg_class == "Active promoters"), big.mark = ","),
  format(sum(regions$reg_class == "Active enhancers"), big.mark = ","),
  format(sum(regions$reg_class == "Primed enhancers"), big.mark = ","))

# --- 06b-a: 5mCG by regulatory class (ctrl | mut) ---
cat("  06b-a: 5mCG by regulatory class\n")

p_06ba <- ggplot(meth_profiles[modification == "5mCG" & !is.na(mean_val)],
                aes(x = position_bp, y = mean_val * 100,
                    color = reg_class, fill = reg_class)) +
  geom_ribbon(aes(ymin = (mean_val - se_val) * 100,
                  ymax = (mean_val + se_val) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = REG_COLORS) +
  scale_fill_manual(values = REG_COLORS) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "5mCG at Adult Regulatory Elements",
       subtitle = sub_text,
       x = "Position relative to element center",
       y = "Mean 5mCG (%)",
       color = "Element class", fill = "Element class") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_06ba,
  file.path(SEC06B_DIR, "06b_a_mc_regulatory_profiles_adult"),
  width = 12, height = 6)

# --- 06b-b: 5hmCG by regulatory class (ctrl | mut) ---
cat("  06b-b: 5hmCG by regulatory class\n")

p_06bb <- ggplot(meth_profiles[modification == "5hmCG" & !is.na(mean_val)],
                aes(x = position_bp, y = mean_val * 100,
                    color = reg_class, fill = reg_class)) +
  geom_ribbon(aes(ymin = (mean_val - se_val) * 100,
                  ymax = (mean_val + se_val) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = REG_COLORS) +
  scale_fill_manual(values = REG_COLORS) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "5hmCG at Adult Regulatory Elements",
       subtitle = sub_text,
       x = "Position relative to element center",
       y = "Mean 5hmCG (%)",
       color = "Element class", fill = "Element class") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_06bb,
  file.path(SEC06B_DIR, "06b_b_hmc_regulatory_profiles_adult"),
  width = 12, height = 6)

# --- 06b-c: Delta (mut - ctrl) by regulatory class ---
cat("  06b-c: Delta by regulatory class\n")

p_06bc <- ggplot(delta[!is.na(delta_val)],
                aes(x = position_bp, y = delta_val * 100,
                    color = reg_class, fill = reg_class)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = (delta_val - se_delta) * 100,
                  ymax = (delta_val + se_delta) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~modification) +
  scale_color_manual(values = REG_COLORS) +
  scale_fill_manual(values = REG_COLORS) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "Methylation Change (Mut - Ctrl) at Adult Regulatory Elements",
       subtitle = sub_text,
       x = "Position relative to element center",
       y = expression(Delta * " Methylation (%)"),
       color = "Element class", fill = "Element class") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_06bc,
  file.path(SEC06B_DIR, "06b_c_delta_regulatory_profiles_adult"),
  width = 12, height = 6)

# --- 06b-d: RNA-seq signal by regulatory class (ctrl | mut) ---
cat("  06b-d: RNA-seq by regulatory class\n")

p_06bd <- ggplot(rna_profiles[!is.na(mean_val)],
                aes(x = position_bp, y = mean_val,
                    color = reg_class, fill = reg_class)) +
  geom_ribbon(aes(ymin = mean_val - se_val,
                  ymax = mean_val + se_val),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = REG_COLORS) +
  scale_fill_manual(values = REG_COLORS) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "RNA-seq Signal at Adult Regulatory Elements",
       subtitle = sub_text,
       x = "Position relative to element center",
       y = "Mean RNA-seq signal",
       color = "Element class", fill = "Element class") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_06bd,
  file.path(SEC06B_DIR, "06b_d_rna_regulatory_profiles_adult"),
  width = 12, height = 6)

# =============================================================================
# STEP 4: SUMMARY TABLES
# =============================================================================

cat("\n--- Step 4: Tables ---\n")

summary_rows <- list()
for (s in SAMPLE_ORDER) {
  cols <- sample_cols[[s]]
  s_mat <- as.matrix(mat[, ..cols])
  s_mat[is.nan(s_mat)] <- NA_real_
  for (cls in REG_LEVELS) {
    idx <- which(class_vec == cls)
    vals <- s_mat[idx, ]
    summary_rows[[paste0(cls, "_", s)]] <- data.table(
      reg_class = cls,
      sample    = s,
      n_regions = length(idx),
      mean_val  = mean(vals, na.rm = TRUE),
      sd_val    = sd(vals, na.rm = TRUE),
      n_values  = sum(!is.na(vals))
    )
  }
}
summary_tbl <- rbindlist(summary_rows)

summary_path <- file.path(TABLES_DIR, "06b_regulatory_metagene_adult_summary.tsv")
fwrite(summary_tbl, summary_path, sep = "\t")
cat(sprintf("  Summary: %s\n", summary_path))
print(summary_tbl)

profiles_out <- rbind(
  meth_profiles[, .(source = "methylation",
                     reg_class, modification, condition, position_bp,
                     mean_val, se_val, n)],
  rna_profiles[, .(source = "rna",
                    reg_class, modification = "RNA", condition, position_bp,
                    mean_val, se_val, n)]
)
profiles_path <- file.path(TABLES_DIR, "06b_regulatory_metagene_adult_profiles.tsv.gz")
fwrite(profiles_out, profiles_path, sep = "\t")
cat(sprintf("  Profiles: %s (%s rows)\n",
            profiles_path, format(nrow(profiles_out), big.mark = ",")))

rm(mat); gc(verbose = FALSE)

cat("\n========================================================================\n")
cat("SECTION 06b COMPLETE\n")
cat(sprintf("  Figures: %s\n", SEC06B_DIR))
cat(sprintf("  Tables:  %s\n", TABLES_DIR))
cat("========================================================================\n")
