# viz_sections/section_100_methylation_quartile_metagene.R
# Section 100: Methylation Quartile Metagene Profiles (PI Item 7)
#
# Reads deeptools computeMatrix output for active enhancers and protein-coding
# TSSes, assigns methylation quartiles, and plots RNA-seq metagene profiles
# stratified by those quartiles.
#
# Quartile assignment:
#   TSS — gene-body methylation from the DMR BEDs (ctrl mean).
#   Enhancers — local methylation from the computeMatrix bins (ctrl mean).
#   Two independent stratifications: by 5mCG and by 5hmCG.
#
# Input:
#   hpc/outputs/computematrix/item7_rna_enhancer_tss_values.tab (274 MB)
#   hpc/outputs/computematrix/item7_rna_enhancer_tss_regions.bed
#
# Panels:
#   100a  eRNA at enhancers by mC quartile (ctrl | mut)
#   100b  TSS RNA by mC quartile (ctrl | mut)
#   100c  eRNA at enhancers by hmC quartile (ctrl | mut)
#   100d  TSS RNA by hmC quartile (ctrl | mut)
#   100e  Delta eRNA by mC quartile
#   100f  Delta TSS RNA by mC quartile
#   100g  Delta eRNA by hmC quartile
#   100h  Delta TSS RNA by hmC quartile
#
# Tables:
#   100_methylation_quartile_summary.tsv
#   100_spearman_correlations.tsv
#   100_metagene_profiles.tsv.gz
#
# Run from the repo root:
#   Rscript viz_sections/section_100_methylation_quartile_metagene.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages(library(data.table))

# =============================================================================
# CONFIGURATION
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 100: METHYLATION QUARTILE METAGENE PROFILES (PI ITEM 7)\n")
cat("========================================================================\n\n")

SEC100_DIR <- file.path(OUTPUT_DIR, "100_methylation_quartile_metagene")
dir.create(SEC100_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_VALUES <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item7_rna_enhancer_tss_values.tab")
MATRIX_REGIONS <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item7_rna_enhancer_tss_regions.bed")
stopifnot(file.exists(MATRIX_VALUES), file.exists(MATRIX_REGIONS))

N_BINS       <- 400L
BIN_SIZE     <- 10L     # bp per bin
FLANK        <- 2000L   # bp flanking each side of reference point
SAMPLE_ORDER <- c("RNA_ctrl", "RNA_mut",
                  "mC_ctrl", "mC_mut",
                  "hmC_ctrl", "hmC_mut")
N_SAMPLES    <- length(SAMPLE_ORDER)
Q_LABELS     <- c("Q1 (lowest)", "Q2 (low)", "Q3 (high)", "Q4 (highest)")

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
regions[, region_type := fifelse(
  grepl("active_enhancers", deeptools_group), "enhancer", "tss")]

n_enh <- sum(regions$region_type == "enhancer")
n_tss <- sum(regions$region_type == "tss")
cat(sprintf("  Enhancer rows: %s\n", format(n_enh, big.mark = ",")))
cat(sprintf("  TSS rows:      %s\n", format(n_tss, big.mark = ",")))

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

# Row indices for each region type
enh_idx <- regions[region_type == "enhancer", row_idx]
tss_idx <- regions[region_type == "tss", row_idx]

# =============================================================================
# STEP 2: QUARTILE ASSIGNMENT
# =============================================================================

cat("\n--- Step 2: Quartile assignment ---\n")

# --- TSS: gene-body methylation from DMR BEDs ---

# mc_dmr and hmc_dmr are loaded by _shared_config.R (one row per gene)
tss_dt <- regions[region_type == "tss"]
tss_dt[, gene_name := name]

mc_lookup  <- setDT(mc_dmr[, c("gene", "mean_mod_group1")])
setnames(mc_lookup, c("gene_name", "mc_gene_level"))
hmc_lookup <- setDT(hmc_dmr[, c("gene", "mean_mod_group1")])
setnames(hmc_lookup, c("gene_name", "hmc_gene_level"))

tss_dt[mc_lookup,  on = "gene_name", mc_gene_level  := i.mc_gene_level]
tss_dt[hmc_lookup, on = "gene_name", hmc_gene_level := i.hmc_gene_level]

tss_mc_matched  <- sum(!is.na(tss_dt$mc_gene_level))
tss_hmc_matched <- sum(!is.na(tss_dt$hmc_gene_level))
cat(sprintf("  TSS matched to mc DMR:  %s / %s (%.1f%%)\n",
            format(tss_mc_matched, big.mark = ","),
            format(n_tss, big.mark = ","),
            100 * tss_mc_matched / n_tss))
cat(sprintf("  TSS matched to hmc DMR: %s / %s (%.1f%%)\n",
            format(tss_hmc_matched, big.mark = ","),
            format(n_tss, big.mark = ","),
            100 * tss_hmc_matched / n_tss))

tss_dt[!is.na(mc_gene_level),  mc_quartile  := dplyr::ntile(mc_gene_level, 4L)]
tss_dt[!is.na(hmc_gene_level), hmc_quartile := dplyr::ntile(hmc_gene_level, 4L)]

cat("  TSS mC quartile distribution:\n")
print(tss_dt[!is.na(mc_quartile), .N, by = mc_quartile][order(mc_quartile)])
cat("  TSS hmC quartile distribution:\n")
print(tss_dt[!is.na(hmc_quartile), .N, by = hmc_quartile][order(hmc_quartile)])

# --- Enhancers: local methylation from the computeMatrix bins ---

enh_dt <- regions[region_type == "enhancer"]

cols_mc_ctrl  <- sample_cols[["mC_ctrl"]]
cols_hmc_ctrl <- sample_cols[["hmC_ctrl"]]

enh_mc_mat  <- as.matrix(mat[enh_idx, ..cols_mc_ctrl])
enh_hmc_mat <- as.matrix(mat[enh_idx, ..cols_hmc_ctrl])

enh_dt[, enh_mean_mc  := rowMeans(enh_mc_mat, na.rm = TRUE)]
enh_dt[, enh_mean_hmc := rowMeans(enh_hmc_mat, na.rm = TRUE)]
enh_dt[, mc_has_data  := !is.nan(enh_mean_mc)]
enh_dt[, hmc_has_data := !is.nan(enh_mean_hmc)]

cat(sprintf("  Enhancers with mC data:  %s / %s\n",
            format(sum(enh_dt$mc_has_data), big.mark = ","),
            format(n_enh, big.mark = ",")))
cat(sprintf("  Enhancers with hmC data: %s / %s\n",
            format(sum(enh_dt$hmc_has_data), big.mark = ","),
            format(n_enh, big.mark = ",")))

enh_dt[mc_has_data == TRUE,  mc_quartile  := dplyr::ntile(enh_mean_mc, 4L)]
enh_dt[hmc_has_data == TRUE, hmc_quartile := dplyr::ntile(enh_mean_hmc, 4L)]

cat("  Enhancer mC quartile distribution:\n")
print(enh_dt[!is.na(mc_quartile), .N, by = mc_quartile][order(mc_quartile)])
cat("  Enhancer hmC quartile distribution:\n")
print(enh_dt[!is.na(hmc_quartile), .N, by = hmc_quartile][order(hmc_quartile)])

rm(enh_mc_mat, enh_hmc_mat); gc(verbose = FALSE)

# =============================================================================
# STEP 3: AGGREGATE METAGENE PROFILES
# =============================================================================

cat("\n--- Step 3: Aggregating metagene profiles ---\n")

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

# Build profiles for each combination of:
#   region_type (enhancer, tss) x quartile_basis (mC, hmC) x rna_sample (ctrl, mut)

profile_one <- function(region_rows, quartile_vec, rna_sample) {
  cols <- sample_cols[[rna_sample]]
  rna_mat <- as.matrix(mat[region_rows, ..cols])
  rna_mat[is.nan(rna_mat)] <- NA_real_
  profile_by_group(rna_mat, quartile_vec)
}

all_profiles <- list()

for (q_basis in c("mC", "hmC")) {
  q_col <- paste0(tolower(q_basis), "_quartile")

  for (rtype in c("enhancer", "tss")) {
    if (rtype == "enhancer") {
      rows <- enh_idx
      qvec <- enh_dt[[q_col]]
    } else {
      rows <- tss_idx
      qvec <- tss_dt[[q_col]]
    }

    for (rna_samp in c("RNA_ctrl", "RNA_mut")) {
      condition <- fifelse(grepl("ctrl", rna_samp), "Control", "Mutant")
      cat(sprintf("  %s | %s quartiles | %s\n", rtype, q_basis, condition))

      prof <- profile_one(rows, qvec, rna_samp)
      prof[, `:=`(region_type = rtype, quartile_basis = q_basis,
                  condition = condition)]
      all_profiles[[length(all_profiles) + 1L]] <- prof
    }
  }
}

profiles <- rbindlist(all_profiles)
profiles[, quartile_label := factor(Q_LABELS[group], levels = Q_LABELS)]

# Delta (mut - ctrl) per quartile
ctrl_p <- profiles[condition == "Control",
  .(quartile_label, position_bp, region_type, quartile_basis,
    ctrl_mean = mean_signal, ctrl_se = se_signal, ctrl_n = n)]
mut_p <- profiles[condition == "Mutant",
  .(quartile_label, position_bp, region_type, quartile_basis,
    mut_mean = mean_signal, mut_se = se_signal, mut_n = n)]
delta <- merge(ctrl_p, mut_p,
               by = c("quartile_label", "position_bp", "region_type", "quartile_basis"))
delta[, delta_signal := mut_mean - ctrl_mean]
delta[, se_delta := sqrt(ctrl_se^2 + mut_se^2)]

cat(sprintf("  Profiles: %s rows  |  Delta: %s rows\n",
            format(nrow(profiles), big.mark = ","),
            format(nrow(delta), big.mark = ",")))

# =============================================================================
# STEP 4: SPEARMAN RHO
# =============================================================================

cat("\n--- Step 4: Spearman correlations ---\n")

compute_spearman <- function(region_rows, rna_cols, meth_cols) {
  rna_means  <- rowMeans(as.matrix(mat[region_rows, ..rna_cols]), na.rm = TRUE)
  meth_means <- rowMeans(as.matrix(mat[region_rows, ..meth_cols]), na.rm = TRUE)
  ok <- !is.nan(rna_means) & !is.nan(meth_means)
  if (sum(ok) < 10L) {
    return(data.table(rho = NA_real_, pvalue = NA_real_, n = sum(ok)))
  }
  ct <- cor.test(rna_means[ok], meth_means[ok], method = "spearman")
  data.table(rho = ct$estimate, pvalue = ct$p.value, n = sum(ok))
}

combos <- expand.grid(
  region_type  = c("enhancer", "tss"),
  condition    = c("ctrl", "mut"),
  modification = c("mC", "hmC"),
  stringsAsFactors = FALSE
)

spearman_results <- rbindlist(lapply(seq_len(nrow(combos)), function(i) {
  rtype <- combos$region_type[i]
  cond  <- combos$condition[i]
  mod   <- combos$modification[i]

  rows <- if (rtype == "enhancer") enh_idx else tss_idx
  rna_cols  <- sample_cols[[paste0("RNA_", cond)]]
  meth_cols <- sample_cols[[paste0(mod, "_", cond)]]

  res <- compute_spearman(rows, rna_cols, meth_cols)
  res[, `:=`(region_type = rtype,
             condition = fifelse(cond == "ctrl", "Control", "Mutant"),
             modification = mod)]
  res
}))

cat("  Spearman rho (RNA vs methylation, per feature):\n")
print(spearman_results[, .(region_type, condition, modification,
                           rho = round(rho, 3),
                           p = formatC(pvalue, format = "e", digits = 2),
                           n)])

# Build a lookup for plot annotation
spearman_results[, label := sprintf("rho = %.2f, p %s, n = %s",
  rho,
  fifelse(pvalue < 2.2e-16, "< 2.2e-16", formatC(pvalue, format = "e", digits = 1)),
  format(n, big.mark = ","))]

# =============================================================================
# STEP 5: PLOT
# =============================================================================

cat("\n--- Step 5: Plotting ---\n")

q_colors <- setNames(RColorBrewer::brewer.pal(4, "YlOrRd"), Q_LABELS)

x_brks <- c(-2000, -1000, 0, 1000, 2000)
x_labs <- c("-2 kb", "-1 kb", "Center", "+1 kb", "+2 kb")

get_spearman_subtitle <- function(rtype, mod) {
  rows <- spearman_results[region_type == rtype & modification == mod]
  ctrl_lab <- rows[condition == "Control", label]
  mut_lab  <- rows[condition == "Mutant", label]
  sprintf("Ctrl: %s  |  Mut: %s", ctrl_lab, mut_lab)
}

region_label <- function(rtype) {
  fifelse(rtype == "enhancer", "Active Enhancers", "Protein-Coding TSSes")
}

plot_rna_quartile <- function(prof_subset, rtype, mod, panel_id) {
  n_features <- prof_subset[, uniqueN(n), by = .(condition, quartile_label)]
  n_total <- prof_subset[condition == "Control" & quartile_label == Q_LABELS[1],
                         max(n, na.rm = TRUE)]

  rtype_label <- region_label(rtype)
  signal_label <- fifelse(rtype == "enhancer", "eRNA", "TSS RNA")
  quartile_source <- fifelse(
    rtype == "enhancer",
    sprintf("local %s", mod),
    sprintf("gene-body %s", mod))
  spearman_sub <- get_spearman_subtitle(rtype, mod)

  p <- ggplot(prof_subset[!is.na(mean_signal)],
              aes(x = position_bp, y = mean_signal,
                  color = quartile_label, fill = quartile_label)) +
    geom_ribbon(aes(ymin = mean_signal - se_signal,
                    ymax = mean_signal + se_signal),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
               linewidth = 0.3) +
    facet_wrap(~condition) +
    scale_color_manual(values = q_colors) +
    scale_fill_manual(values = q_colors) +
    scale_x_continuous(breaks = x_brks, labels = x_labs) +
    labs(title = sprintf("%s Signal at %s by %s Quartile",
                         signal_label, rtype_label, mod),
         subtitle = spearman_sub,
         x = sprintf("Position relative to %s center",
                      fifelse(rtype == "enhancer", "enhancer", "TSS")),
         y = sprintf("Mean %s signal", signal_label),
         color = sprintf("%s quartile", quartile_source),
         fill = sprintf("%s quartile", quartile_source)) +
    theme_biomodal() +
    theme(legend.position = "right")

  save_multiformat_ggplot(p,
    file.path(SEC100_DIR, panel_id),
    width = 12, height = 6)
  p
}

plot_delta_quartile <- function(delta_subset, rtype, mod, panel_id) {
  rtype_label <- region_label(rtype)
  signal_label <- fifelse(rtype == "enhancer", "eRNA", "TSS RNA")
  quartile_source <- fifelse(
    rtype == "enhancer",
    sprintf("local %s", mod),
    sprintf("gene-body %s", mod))

  p <- ggplot(delta_subset[!is.na(delta_signal)],
              aes(x = position_bp, y = delta_signal,
                  color = quartile_label, fill = quartile_label)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = delta_signal - se_delta,
                    ymax = delta_signal + se_delta),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
               linewidth = 0.3) +
    scale_color_manual(values = q_colors) +
    scale_fill_manual(values = q_colors) +
    scale_x_continuous(breaks = x_brks, labels = x_labs) +
    labs(title = sprintf("Delta %s (Mut - Ctrl) at %s by %s Quartile",
                         signal_label, rtype_label, mod),
         x = sprintf("Position relative to %s center",
                      fifelse(rtype == "enhancer", "enhancer", "TSS")),
         y = sprintf("Delta %s signal (Mut - Ctrl)", signal_label),
         color = sprintf("%s quartile", quartile_source),
         fill = sprintf("%s quartile", quartile_source)) +
    theme_biomodal() +
    theme(legend.position = "right")

  save_multiformat_ggplot(p,
    file.path(SEC100_DIR, panel_id),
    width = 10, height = 6)
  p
}

# --- 100a: eRNA at enhancers by mC quartile ---
cat("  100a: eRNA at enhancers by mC quartile\n")
plot_rna_quartile(
  profiles[region_type == "enhancer" & quartile_basis == "mC"],
  "enhancer", "mC", "100a_enh_rna_by_mc_quartile")

# --- 100b: TSS RNA by mC quartile ---
cat("  100b: TSS RNA by mC quartile\n")
plot_rna_quartile(
  profiles[region_type == "tss" & quartile_basis == "mC"],
  "tss", "mC", "100b_tss_rna_by_mc_quartile")

# --- 100c: eRNA at enhancers by hmC quartile ---
cat("  100c: eRNA at enhancers by hmC quartile\n")
plot_rna_quartile(
  profiles[region_type == "enhancer" & quartile_basis == "hmC"],
  "enhancer", "hmC", "100c_enh_rna_by_hmc_quartile")

# --- 100d: TSS RNA by hmC quartile ---
cat("  100d: TSS RNA by hmC quartile\n")
plot_rna_quartile(
  profiles[region_type == "tss" & quartile_basis == "hmC"],
  "tss", "hmC", "100d_tss_rna_by_hmc_quartile")

# --- 100e: Delta eRNA by mC quartile ---
cat("  100e: Delta eRNA by mC quartile\n")
plot_delta_quartile(
  delta[region_type == "enhancer" & quartile_basis == "mC"],
  "enhancer", "mC", "100e_enh_delta_rna_by_mc_quartile")

# --- 100f: Delta TSS RNA by mC quartile ---
cat("  100f: Delta TSS RNA by mC quartile\n")
plot_delta_quartile(
  delta[region_type == "tss" & quartile_basis == "mC"],
  "tss", "mC", "100f_tss_delta_rna_by_mc_quartile")

# --- 100g: Delta eRNA by hmC quartile ---
cat("  100g: Delta eRNA by hmC quartile\n")
plot_delta_quartile(
  delta[region_type == "enhancer" & quartile_basis == "hmC"],
  "enhancer", "hmC", "100g_enh_delta_rna_by_hmc_quartile")

# --- 100h: Delta TSS RNA by hmC quartile ---
cat("  100h: Delta TSS RNA by hmC quartile\n")
plot_delta_quartile(
  delta[region_type == "tss" & quartile_basis == "hmC"],
  "tss", "hmC", "100h_tss_delta_rna_by_hmc_quartile")

# =============================================================================
# STEP 6: SUMMARY TABLES
# =============================================================================

cat("\n--- Step 6: Tables ---\n")

# --- Summary table: per region/modification/quartile ---

build_summary <- function(dt, rtype, q_col, mod, mean_col) {
  dt_ok <- dt[!is.na(get(q_col))]

  rna_ctrl_cols <- sample_cols[["RNA_ctrl"]]
  rna_mut_cols  <- sample_cols[["RNA_mut"]]
  rna_ctrl_means <- rowMeans(as.matrix(mat[dt_ok$row_idx, ..rna_ctrl_cols]),
                             na.rm = TRUE)
  rna_mut_means  <- rowMeans(as.matrix(mat[dt_ok$row_idx, ..rna_mut_cols]),
                             na.rm = TRUE)

  dt_ok[, rna_ctrl_mean := rna_ctrl_means]
  dt_ok[, rna_mut_mean  := rna_mut_means]

  dt_ok[, .(
    n_features    = .N,
    meth_min_pct  = round(min(get(mean_col), na.rm = TRUE) * 100, 2),
    meth_max_pct  = round(max(get(mean_col), na.rm = TRUE) * 100, 2),
    mean_rna_ctrl = round(mean(rna_ctrl_mean, na.rm = TRUE), 4),
    mean_rna_mut  = round(mean(rna_mut_mean, na.rm = TRUE), 4)
  ), by = .(quartile = get(q_col))][order(quartile)][
    , `:=`(region_type = rtype, modification = mod)]
}

summary_parts <- list(
  build_summary(tss_dt, "tss", "mc_quartile", "mC", "mc_gene_level"),
  build_summary(tss_dt, "tss", "hmc_quartile", "hmC", "hmc_gene_level"),
  build_summary(enh_dt, "enhancer", "mc_quartile", "mC", "enh_mean_mc"),
  build_summary(enh_dt, "enhancer", "hmc_quartile", "hmC", "enh_mean_hmc")
)
summary_tbl <- rbindlist(summary_parts, use.names = TRUE)
setcolorder(summary_tbl, c("region_type", "modification", "quartile"))

summary_path <- file.path(TABLES_DIR, "100_methylation_quartile_summary.tsv")
fwrite(summary_tbl, summary_path, sep = "\t")
cat(sprintf("  Summary: %s\n", summary_path))
print(summary_tbl)

# --- Spearman table ---

spearman_path <- file.path(TABLES_DIR, "100_spearman_correlations.tsv")
fwrite(spearman_results[, .(region_type, condition, modification,
                            rho = round(rho, 4), pvalue, n)],
       spearman_path, sep = "\t")
cat(sprintf("  Spearman: %s\n", spearman_path))

# --- Full profile data ---

profiles_out <- rbind(
  profiles[, .(source = "quartile_profile",
               region_type, quartile_basis, quartile = group, quartile_label,
               condition, position_bp, mean_signal, se_signal, n)],
  delta[, .(source = "delta_profile",
            region_type, quartile_basis,
            quartile = as.integer(factor(quartile_label, levels = Q_LABELS)),
            quartile_label,
            condition = "Delta (Mut - Ctrl)",
            position_bp, mean_signal = delta_signal,
            se_signal = se_delta, n = ctrl_n)]
)
profiles_path <- file.path(TABLES_DIR, "100_metagene_profiles.tsv.gz")
fwrite(profiles_out, profiles_path, sep = "\t")
cat(sprintf("  Profiles: %s (%s rows)\n",
            profiles_path, format(nrow(profiles_out), big.mark = ",")))

rm(mat); gc(verbose = FALSE)

cat("\n========================================================================\n")
cat("SECTION 100 COMPLETE\n")
cat(sprintf("  Figures: %s\n", SEC100_DIR))
cat(sprintf("  Tables:  %s\n", TABLES_DIR))
cat("========================================================================\n")
