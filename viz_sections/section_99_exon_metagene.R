# viz_sections/section_99_exon_metagene.R
# Section 99: 5mC/5hmC Metagene Profiles at Exon Boundaries (PI Item 12)
#
# Reads deeptools computeMatrix output for protein-coding exon start sites,
# assigns gene-level 5mC quartiles (ctrl condition), and plots metagene
# profiles. Bins are strand-corrected by computeMatrix (minus-strand features
# auto-flipped), so no reversal is needed here.
#
# Input:
#   hpc/outputs/computematrix/item12_meth_exon_values.tab (2.1 GB, ~4 GB RAM)
#   hpc/outputs/computematrix/item12_meth_exon_regions.bed
#
# Panels:
#   99a  5mC profiles by gene-level methylation quartile (ctrl | mut)
#   99b  5hmC profiles by gene-level methylation quartile (ctrl | mut)
#   99c  Delta (mut - ctrl) by quartile (5mC | 5hmC)
#   99d  First exon vs internal exon comparison (ctrl, 5mC | 5hmC)
#
# Tables:
#   99_exon_metagene_summary.tsv
#   99_exon_metagene_profiles.tsv.gz
#
# Run from the repo root:
#   Rscript viz_sections/section_99_exon_metagene.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages(library(data.table))

# =============================================================================
# CONFIGURATION
# =============================================================================

cat("\n")
cat("========================================================================\n")
cat("SECTION 99: 5mC/5hmC METAGENE PROFILES AT EXON BOUNDARIES\n")
cat("========================================================================\n\n")

SEC99_DIR <- file.path(OUTPUT_DIR, "99_exon_metagene")
dir.create(SEC99_DIR, recursive = TRUE, showWarnings = FALSE)

MATRIX_VALUES <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item12_meth_exon_values.tab")
MATRIX_REGIONS <- file.path(BASE_DIR,
  "hpc/outputs/computematrix/item12_meth_exon_regions.bed")
stopifnot(file.exists(MATRIX_VALUES), file.exists(MATRIX_REGIONS))

N_BINS       <- 400L
BIN_SIZE     <- 20L    # bp per bin
FLANK        <- 4000L  # bp flanking each side of reference point
SAMPLE_ORDER <- c("mC_ctrl", "mC_mut", "hmC_ctrl", "hmC_mut")
N_SAMPLES    <- length(SAMPLE_ORDER)
Q_LABELS     <- c("Q1 (lowest)", "Q2 (low)", "Q3 (high)", "Q4 (highest)")

# =============================================================================
# STEP 1: PARSE COMPUTEMATRIX OUTPUT
# =============================================================================

cat("--- Step 1: Parsing computeMatrix output ---\n")

# Region metadata (BED12 + deeptools_group, 1 header line starting with #)
regions <- fread(MATRIX_REGIONS, skip = 1, header = FALSE,
  col.names = c("chrom", "start", "end", "name", "exon_number",
                "strand", "thickStart", "thickEnd", "itemRGB",
                "blockCount", "blockSizes", "blockStart",
                "deeptools_group"))
regions[, exon_number := as.integer(exon_number)]
regions[, gene := sub("_r[0-9]+$", "", name)]
regions[, row_idx := .I]

cat(sprintf("  %s exon starts from %s genes\n",
            format(nrow(regions), big.mark = ","),
            format(uniqueN(regions$gene), big.mark = ",")))
cat(sprintf("  First exons (exon_number == 1): %s\n",
            format(sum(regions$exon_number == 1L), big.mark = ",")))
cat(sprintf("  Internal exons (exon_number > 1): %s\n",
            format(sum(regions$exon_number > 1L), big.mark = ",")))

# Values matrix (3 header lines, then 298k rows x 1600 cols)
cat("  Reading values matrix...\n")
mat <- fread(MATRIX_VALUES, skip = 3, header = FALSE)
stopifnot(nrow(mat) == nrow(regions))
stopifnot(ncol(mat) == N_BINS * N_SAMPLES)
cat(sprintf("  %s rows x %d cols (%d samples x %d bins)\n",
            format(nrow(mat), big.mark = ","), ncol(mat), N_SAMPLES, N_BINS))

# Column-name ranges per sample (V1-V400 = mC_ctrl, V401-V800 = mC_mut, ...)
sample_cols <- setNames(
  lapply(seq_along(SAMPLE_ORDER), function(i) {
    paste0("V", ((i - 1L) * N_BINS + 1L):(i * N_BINS))
  }),
  SAMPLE_ORDER)

# =============================================================================
# STEP 2: GENE-LEVEL 5mC QUARTILES
# =============================================================================

cat("\n--- Step 2: Gene-level 5mC quartiles ---\n")

# Per-exon mean mC in ctrl (NaN when all 400 bins are NaN)
cols_mc_ctrl <- sample_cols[["mC_ctrl"]]
regions[, exon_mean_mc := rowMeans(as.matrix(mat[, ..cols_mc_ctrl]), na.rm = TRUE)]
regions[, has_data := !is.nan(exon_mean_mc)]

cat(sprintf("  Exons with CpG data: %s  |  All-NaN excluded: %s\n",
            format(sum(regions$has_data), big.mark = ","),
            format(sum(!regions$has_data), big.mark = ",")))

# Gene-level mean, then quartile
gene_stats <- regions[has_data == TRUE,
  .(gene_mean_mc = mean(exon_mean_mc), n_exons = .N),
  by = gene]
gene_stats[, quartile := dplyr::ntile(gene_mean_mc, 4L)]

cat(sprintf("  Genes with data: %s\n", format(nrow(gene_stats), big.mark = ",")))
q_bounds <- gene_stats[, .(
  genes = .N,
  exons = sum(n_exons),
  mc_pct = sprintf("%.1f - %.1f%%", min(gene_mean_mc) * 100, max(gene_mean_mc) * 100)
), by = quartile][order(quartile)]
cat("  Quartile ranges (gene-level 5mC):\n")
print(q_bounds)

# Update-join: each exon inherits its gene's quartile (preserves row order)
regions[gene_stats, on = "gene", quartile := i.quartile]
regions[, quartile_label := factor(Q_LABELS[quartile], levels = Q_LABELS)]

# =============================================================================
# STEP 3: AGGREGATE PROFILES
# =============================================================================

cat("\n--- Step 3: Aggregating profiles ---\n")

bin_to_bp <- function(b) (b - 1L) * BIN_SIZE - FLANK + BIN_SIZE / 2L

# Column-wise mean +/- SE across rows, grouped by an arbitrary vector.
# Returns a data.table with group, bin, position_bp, mean_meth, se_meth, n.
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
      mean_meth = colMeans(sub, na.rm = TRUE),
      se_meth   = apply(sub, 2, sd, na.rm = TRUE) / sqrt(pmax(n_ok, 1L)),
      n         = n_ok
    )
  }))
}

# Rows included in profiles: have CpG data and an assigned quartile
keep <- which(regions$has_data & !is.na(regions$quartile))
q_vec    <- regions$quartile[keep]
type_vec <- fifelse(regions$exon_number[keep] == 1L, "First exon", "Internal exon")

profiles_list <- list()
type_list     <- list()

for (s in SAMPLE_ORDER) {
  cat(sprintf("  %s\n", s))
  cols <- sample_cols[[s]]
  s_mat <- as.matrix(mat[keep, ..cols])
  s_mat[is.nan(s_mat)] <- NA_real_

  profiles_list[[s]] <- profile_by_group(s_mat, q_vec)[, sample := s]
  type_list[[s]]     <- profile_by_group(s_mat, type_vec)[, sample := s]
}
rm(s_mat); gc(verbose = FALSE)

# Combine and annotate
profiles <- rbindlist(profiles_list)
profiles[, modification := fifelse(grepl("^mC_", sample), "5mC", "5hmC")]
profiles[, condition := fifelse(grepl("_ctrl$", sample), "Control", "Mutant")]
profiles[, quartile_label := factor(Q_LABELS[group], levels = Q_LABELS)]

type_prof <- rbindlist(type_list)
type_prof[, modification := fifelse(grepl("^mC_", sample), "5mC", "5hmC")]
type_prof[, condition := fifelse(grepl("_ctrl$", sample), "Control", "Mutant")]
type_prof[, exon_type := as.character(group)]

# Delta (mut - ctrl) per quartile
ctrl <- profiles[condition == "Control",
  .(quartile_label, position_bp, modification,
    ctrl_mean = mean_meth, ctrl_se = se_meth, ctrl_n = n)]
mut <- profiles[condition == "Mutant",
  .(quartile_label, position_bp, modification,
    mut_mean = mean_meth, mut_se = se_meth, mut_n = n)]
delta <- merge(ctrl, mut,
               by = c("quartile_label", "position_bp", "modification"))
delta[, delta_meth := mut_mean - ctrl_mean]
delta[, se_delta := sqrt(ctrl_se^2 + mut_se^2)]

cat(sprintf("  Quartile profiles: %s rows  |  Exon-type: %s  |  Delta: %s\n",
            format(nrow(profiles), big.mark = ","),
            format(nrow(type_prof), big.mark = ","),
            format(nrow(delta), big.mark = ",")))

# =============================================================================
# STEP 4: PLOT
# =============================================================================

cat("\n--- Step 4: Plotting ---\n")

q_colors  <- setNames(RColorBrewer::brewer.pal(4, "YlOrRd"), Q_LABELS)
et_colors <- c("First exon" = "#66C2A5", "Internal exon" = "#FC8D62")

x_brks <- c(-4000, -2000, 0, 2000, 4000)
x_labs <- c("-4 kb", "-2 kb", "Exon start", "+2 kb", "+4 kb")
sub_text <- sprintf("%s exon starts, %s genes",
                    format(length(keep), big.mark = ","),
                    format(nrow(gene_stats), big.mark = ","))

# --- 99a: 5mC by quartile (ctrl | mut) ---
cat("  99a: 5mC by quartile\n")

p_99a <- ggplot(profiles[modification == "5mC" & !is.na(mean_meth)],
                aes(x = position_bp, y = mean_meth * 100,
                    color = quartile_label, fill = quartile_label)) +
  geom_ribbon(aes(ymin = (mean_meth - se_meth) * 100,
                  ymax = (mean_meth + se_meth) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "5mC at Exon Boundaries by Gene-Level Methylation Quartile",
       subtitle = sub_text,
       x = "Position relative to exon start",
       y = "Mean 5mC (%)",
       color = "Gene 5mC quartile", fill = "Gene 5mC quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_99a,
  file.path(SEC99_DIR, "99a_mc_quartile_profiles"),
  width = 12, height = 6)

# --- 99b: 5hmC by quartile (ctrl | mut) ---
cat("  99b: 5hmC by quartile\n")

p_99b <- ggplot(profiles[modification == "5hmC" & !is.na(mean_meth)],
                aes(x = position_bp, y = mean_meth * 100,
                    color = quartile_label, fill = quartile_label)) +
  geom_ribbon(aes(ymin = (mean_meth - se_meth) * 100,
                  ymax = (mean_meth + se_meth) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~condition) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "5hmC at Exon Boundaries by Gene-Level Methylation Quartile",
       subtitle = sub_text,
       x = "Position relative to exon start",
       y = "Mean 5hmC (%)",
       color = "Gene 5mC quartile", fill = "Gene 5mC quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_99b,
  file.path(SEC99_DIR, "99b_hmc_quartile_profiles"),
  width = 12, height = 6)

# --- 99c: Delta (mut - ctrl) by quartile ---
cat("  99c: Delta by quartile\n")

p_99c <- ggplot(delta[!is.na(delta_meth)],
                aes(x = position_bp, y = delta_meth * 100,
                    color = quartile_label, fill = quartile_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = (delta_meth - se_delta) * 100,
                  ymax = (delta_meth + se_delta) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~modification) +
  scale_color_manual(values = q_colors) +
  scale_fill_manual(values = q_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "Methylation Change (Mut - Ctrl) at Exon Boundaries",
       subtitle = sprintf("Per gene-level 5mC quartile; %s", sub_text),
       x = "Position relative to exon start",
       y = expression(Delta * " Methylation (%)"),
       color = "Gene 5mC quartile", fill = "Gene 5mC quartile") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_99c,
  file.path(SEC99_DIR, "99c_delta_quartile_profiles"),
  width = 12, height = 6)

# --- 99d: First exon vs internal exon (ctrl) ---
cat("  99d: First vs internal exon\n")

p_99d <- ggplot(type_prof[condition == "Control" & !is.na(mean_meth)],
                aes(x = position_bp, y = mean_meth * 100,
                    color = exon_type, fill = exon_type)) +
  geom_ribbon(aes(ymin = (mean_meth - se_meth) * 100,
                  ymax = (mean_meth + se_meth) * 100),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40",
             linewidth = 0.3) +
  facet_wrap(~modification) +
  scale_color_manual(values = et_colors) +
  scale_fill_manual(values = et_colors) +
  scale_x_continuous(breaks = x_brks, labels = x_labs) +
  labs(title = "Methylation at Exon Boundaries: First vs Internal Exons",
       subtitle = sprintf("Control; %s", sub_text),
       x = "Position relative to exon start",
       y = "Mean methylation (%)",
       color = "Exon type", fill = "Exon type") +
  theme_biomodal() +
  theme(legend.position = "right")

save_multiformat_ggplot(p_99d,
  file.path(SEC99_DIR, "99d_first_vs_internal"),
  width = 12, height = 6)

# =============================================================================
# STEP 5: SUMMARY TABLES
# =============================================================================

cat("\n--- Step 5: Tables ---\n")

# Per-exon means for the other three samples (mC_ctrl already computed)
cols_hmc_ctrl <- sample_cols[["hmC_ctrl"]]
cols_mc_mut   <- sample_cols[["mC_mut"]]
cols_hmc_mut  <- sample_cols[["hmC_mut"]]

regions[, exon_mean_hmc     := rowMeans(as.matrix(mat[, ..cols_hmc_ctrl]), na.rm = TRUE)]
regions[, exon_mean_mc_mut  := rowMeans(as.matrix(mat[, ..cols_mc_mut]),   na.rm = TRUE)]
regions[, exon_mean_hmc_mut := rowMeans(as.matrix(mat[, ..cols_hmc_mut]),  na.rm = TRUE)]

summary_tbl <- regions[has_data == TRUE & !is.na(quartile),
  .(n_genes       = uniqueN(gene),
    n_exons       = .N,
    n_first       = sum(exon_number == 1L),
    n_internal    = sum(exon_number > 1L),
    mean_mc_ctrl  = round(mean(exon_mean_mc, na.rm = TRUE), 4),
    mean_hmc_ctrl = round(mean(exon_mean_hmc, na.rm = TRUE), 4),
    mean_mc_mut   = round(mean(exon_mean_mc_mut, na.rm = TRUE), 4),
    mean_hmc_mut  = round(mean(exon_mean_hmc_mut, na.rm = TRUE), 4)),
  by = .(quartile, quartile_label)][order(quartile)]

summary_path <- file.path(TABLES_DIR, "99_exon_metagene_summary.tsv")
fwrite(summary_tbl, summary_path, sep = "\t")
cat(sprintf("  Summary: %s\n", summary_path))
print(summary_tbl)

# Full profile data (quartile + exon-type profiles, all samples)
profiles_out <- rbind(
  profiles[, .(source = "quartile",
               quartile = group, quartile_label,
               exon_type = NA_character_,
               modification, condition, position_bp,
               mean_meth, se_meth, n)],
  type_prof[, .(source = "exon_type",
                quartile = NA_integer_, quartile_label = NA_character_,
                exon_type,
                modification, condition, position_bp,
                mean_meth, se_meth, n)]
)
profiles_path <- file.path(TABLES_DIR, "99_exon_metagene_profiles.tsv.gz")
fwrite(profiles_out, profiles_path, sep = "\t")
cat(sprintf("  Profiles: %s (%s rows)\n",
            profiles_path, format(nrow(profiles_out), big.mark = ",")))

rm(mat); gc(verbose = FALSE)

cat("\n========================================================================\n")
cat("SECTION 99 COMPLETE\n")
cat(sprintf("  Figures: %s\n", SEC99_DIR))
cat(sprintf("  Tables:  %s\n", TABLES_DIR))
cat("========================================================================\n")
