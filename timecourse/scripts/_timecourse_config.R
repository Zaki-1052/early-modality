# timecourse/scripts/_timecourse_config.R
# Shared configuration for P12-vs-P60 timecourse visualization
# Parameterized by genotype (ctrl or mut), or "cross" for sections 90-94
#
# Source from each per-genotype section script:
#   GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
#   source("timecourse/scripts/_timecourse_config.R")
#
# Source from each cross-genotype section script:
#   GENOTYPE <- "cross"
#   source("timecourse/scripts/_timecourse_config.R")
#
# With GENOTYPE == "cross", this file loads packages and defines helpers and
# paths. It skips directory discovery, DMR loading and SAMPLES. Those sections
# read the ctrl and mut output tables with load_genotype_summary().

# =============================================================================
# GENOTYPE PARAMETER
# =============================================================================

if (!exists("GENOTYPE")) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1) {
    GENOTYPE <- args[1]
  } else {
    stop("GENOTYPE must be set before sourcing, or passed as first command-line arg (ctrl, mut or cross)")
  }
}
stopifnot(GENOTYPE %in% c("ctrl", "mut", "cross"))

GENOTYPE_LABEL <- switch(GENOTYPE, ctrl = "Control", mut = "Mutant", cross = "Control and Mutant")

# Group labels for the timecourse comparison
GROUP_LABELS <- list(group1 = "P12", group2 = "P60")

# =============================================================================
# PATHS
# =============================================================================

BASE_DIR <- getwd()
REPO_ROOT <- "/Users/zakiralibhai/Documents/GitHub/mariner_hi-c"
TIMECOURSE_DIR <- file.path(BASE_DIR, "timecourse")

if (GENOTYPE != "cross") {
  OUTPUT_BASE <- file.path(TIMECOURSE_DIR, sprintf("outputs_CG_%s_timecourse", GENOTYPE))

  if (!dir.exists(OUTPUT_BASE)) {
    stop(sprintf("Output directory not found: %s\nIs the %s timecourse run complete?",
                 OUTPUT_BASE, GENOTYPE))
  }

  RESULTS_DIR <- file.path(OUTPUT_BASE, "Results")
}

OUTPUT_DIR <- file.path(TIMECOURSE_DIR, "plots", GENOTYPE, "visualizations")
TABLES_DIR <- file.path(OUTPUT_DIR, "tables")

# Thresholds
Q_THRESHOLD <- 0.05
TOP_N_LABEL <- 10
TSS_THRESHOLD <- 2000

# =============================================================================
# DIRECTORY DISCOVERY
# =============================================================================

#' Find the latest directory in parent whose basename matches a regex
discover_latest_dir <- function(parent, pattern) {
  all_dirs <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
  matched <- all_dirs[grepl(pattern, basename(all_dirs))]
  if (length(matched) == 0) {
    stop(sprintf("No directories matching '%s' in %s", pattern, parent))
  }
  sort(matched, decreasing = TRUE)[1]
}

#' Find the latest Extract directory containing files that match a pattern
discover_extract_dir <- function(parent, file_pattern) {
  all_dirs <- sort(list.dirs(parent, recursive = FALSE, full.names = TRUE), decreasing = TRUE)
  for (d in all_dirs) {
    if (length(list.files(d, pattern = file_pattern)) > 0) return(d)
  }
  stop(sprintf("No Extract directory with files matching '%s' in %s", file_pattern, parent))
}

#' Find a DMR BED file for a given mark inside a DMR directory
find_dmr_bed <- function(dmr_dir, mark) {
  pattern <- sprintf("^DMR_%s_.*\\.bed$", mark)
  files <- list.files(dmr_dir, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop(sprintf("No %s BED in %s", mark, dmr_dir))
  files[1]
}

# Start of per-genotype directory discovery. Skipped when GENOTYPE == "cross".
if (GENOTYPE != "cross") {

# Annotation directories
ANNOT_DIRS <- list(
  genes      = file.path(RESULTS_DIR, "gencode.vM25.mouse.genes.annotation"),
  cpg_islands = file.path(RESULTS_DIR, "gencode.vM25.mouse.cpg_islands.annotation"),
  cpg_shores = file.path(RESULTS_DIR, "gencode.vM25.mouse.cpg_shores.annotation"),
  cpg_shelves = file.path(RESULTS_DIR, "gencode.vM25.mouse.cpg_shelves.annotation"),
  promoters  = file.path(RESULTS_DIR, "gencode.vM25.mouse.promoters.annotation"),
  tss_region = file.path(RESULTS_DIR, "gencode.vM25.mouse.tss_region.annotation")
)
for (nm in names(ANNOT_DIRS)) {
  if (!dir.exists(ANNOT_DIRS[[nm]])) {
    stop(sprintf("Annotation directory not found: %s", ANNOT_DIRS[[nm]]))
  }
}

# DMR directories (latest timestamp per annotation)
dmr_pattern <- "^DMR_\\d{8}_\\d{6}$"
DMR_DIRS <- lapply(ANNOT_DIRS, function(d) discover_latest_dir(d, dmr_pattern))

# Data file paths
DATA_PATHS <- list(
  mc_dmr          = find_dmr_bed(DMR_DIRS$genes, "mc"),
  hmc_dmr         = find_dmr_bed(DMR_DIRS$genes, "hmc"),
  cpg_islands_mc  = find_dmr_bed(DMR_DIRS$cpg_islands, "mc"),
  cpg_islands_hmc = find_dmr_bed(DMR_DIRS$cpg_islands, "hmc"),
  cpg_shores_mc   = find_dmr_bed(DMR_DIRS$cpg_shores, "mc"),
  cpg_shores_hmc  = find_dmr_bed(DMR_DIRS$cpg_shores, "hmc"),
  cpg_shelves_mc  = find_dmr_bed(DMR_DIRS$cpg_shelves, "mc"),
  cpg_shelves_hmc = find_dmr_bed(DMR_DIRS$cpg_shelves, "hmc"),
  promoters_mc    = find_dmr_bed(DMR_DIRS$promoters, "mc"),
  promoters_hmc   = find_dmr_bed(DMR_DIRS$promoters, "hmc"),
  tss_mc          = find_dmr_bed(DMR_DIRS$tss_region, "mc"),
  tss_hmc         = find_dmr_bed(DMR_DIRS$tss_region, "hmc")
)

# BioQC JSON (latest)
bioqc_dir <- discover_latest_dir(RESULTS_DIR, "^BioQC_\\d{8}_\\d{6}$")
bioqc_json_files <- list.files(bioqc_dir, pattern = "^biological_qc_report.*\\.json$",
                               full.names = TRUE)
stopifnot(length(bioqc_json_files) > 0)
DATA_PATHS$bioqc_json <- bioqc_json_files[1]

# Extract paths (per-sample regional fractions, for section 22)
genes_extract_dir <- discover_extract_dir(ANNOT_DIRS$genes, "regional-frac")
EXTRACT_PATHS <- list(
  extract_dir = genes_extract_dir,
  mc_regional_frac = list.files(genes_extract_dir,
    pattern = "^Extract_mc_regional-frac.*\\.tsv\\.gz$", full.names = TRUE)[1],
  hmc_regional_frac = list.files(genes_extract_dir,
    pattern = "^Extract_hmc_regional-frac.*\\.tsv\\.gz$", full.names = TRUE)[1]
)
stopifnot(!is.na(EXTRACT_PATHS$mc_regional_frac), !is.na(EXTRACT_PATHS$hmc_regional_frac))

}
# End of per-genotype directory discovery.

# ChIP peak files (early timepoint, shared across genotypes)
CHIP_PEAK_FILES <- list(
  ctcf     = file.path(REPO_ROOT, "peaks/CTCF.bed"),
  h3k27ac  = file.path(REPO_ROOT, "peaks/beds/H3K27acCerebellumEarly2.bed"),
  h3k27me3 = file.path(REPO_ROOT, "peaks/beds/H3K27me3CerebellumEarly1.bed"),
  h3k4me1  = file.path(REPO_ROOT, "peaks/beds/H3K4me1CerebellumEarly1.bed"),
  h3k4me3  = file.path(REPO_ROOT, "peaks/beds/H3K4me3CerebellumEarly2.bed"),
  bivalent = file.path(REPO_ROOT, "peaks/beds/Bivalent_Cerebellum_Early.bed")
)

GENE_ANNOTATION_FILES <- list(
  tss_region = file.path(REPO_ROOT, "biomodal/downstream/modality/mm10/gencode.vM25.mouse.tss_region.annotation.bed.gz")
)

# =============================================================================
# LOAD PACKAGES
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat(sprintf("P12 vs P60 TIMECOURSE VISUALIZATION (%s genotype)\n", toupper(GENOTYPE)))
cat("================================================================================\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Base directory:", BASE_DIR, "\n")
if (GENOTYPE != "cross") cat("Timecourse output:", OUTPUT_BASE, "\n")
cat("Output directory:", OUTPUT_DIR, "\n\n")

cat("Loading required packages...\n")
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
  library(scales)
  library(ggrepel)
  library(jsonlite)
  library(pheatmap)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Mm.eg.db)
  library(ggVennDiagram)
  library(GenomicRanges)
  library(rtracklayer)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})

util_path <- file.path(BASE_DIR, "utils/multi_format_output.R")
source(util_path)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)

cat("Packages loaded successfully.\n\n")

# =============================================================================
# COLOR SCHEME
# =============================================================================

COLORS <- list(
  timepoint = c("P12" = "#2166AC", "P60" = "#B2182B"),
  sex = c("Female" = "#E377C2", "Male" = "#17BECF"),
  direction = c("Hypermethylated" = "#D7191C", "Hypomethylated" = "#2C7BB6"),
  methylation = c("5mC" = "#E41A1C", "5hmC" = "#377EB8"),
  significant = c("Significant" = "#E41A1C", "Not Significant" = "grey70"),
  genotype = c("Control" = "#2166AC", "Mutant" = "#B2182B"),
  cross_class = c("Mutant-unique" = "#B2182B", "Control-unique" = "#2166AC",
                  "Shared" = "#7F7F7F", "Neither" = "grey88")
)

CHROMATIN_STATE_ORDER <- c("Active_Promoter", "Repressed_Promoter", "Bivalent_Promoter",
                           "Polycomb", "Active_Enhancer", "Poised_Enhancer", "Unmarked")

CHROMATIN_STATE_COLORS <- c(
  "Active_Promoter" = "#e41a1c",
  "Repressed_Promoter" = "#756bb1",
  "Bivalent_Promoter" = "#984ea3",
  "Polycomb" = "#4daf4a",
  "Active_Enhancer" = "#377eb8",
  "Poised_Enhancer" = "#ff7f00",
  "Unmarked" = "#999999"
)

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

load_dmr_bed <- function(filepath) {
  if (!file.exists(filepath)) stop("DMR BED file not found: ", filepath)
  df <- read.table(filepath, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   fill = TRUE, quote = "")
  base_cols <- c("chr", "start", "end", "num_contexts", "mean_coverage",
                 "mean_mod_group1", "mean_mod_group2", "mod_fold_change",
                 "mod_difference", "test_statistic", "dmr_pvalue", "dmr_qvalue",
                 "annotation")
  if (ncol(df) == 14) {
    colnames(df) <- c(base_cols, "gene")
  } else if (ncol(df) == 13) {
    colnames(df) <- base_cols
    df$gene <- df$annotation
  } else {
    stop("Unexpected number of columns (", ncol(df), ") in DMR BED file: ", filepath)
  }
  if (nrow(df) > 0 && !grepl("^chr", df$chr[1])) {
    df$chr <- paste0("chr", df$chr)
  }
  numeric_cols <- c("start", "end", "num_contexts", "mean_coverage",
                    "mean_mod_group1", "mean_mod_group2", "mod_fold_change",
                    "mod_difference", "test_statistic", "dmr_pvalue", "dmr_qvalue")
  for (col in numeric_cols) df[[col]] <- as.numeric(df[[col]])
  df$significant <- df$dmr_qvalue < Q_THRESHOLD
  df$direction <- ifelse(df$mod_difference > 0, "Hypermethylated", "Hypomethylated")
  df$neg_log10_q <- -log10(pmax(df$dmr_qvalue, 1e-300, na.rm = TRUE))
  df$neg_log10_q[is.infinite(df$neg_log10_q)] <- 300
  return(df)
}

theme_biomodal <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 2),
      plot.subtitle = element_text(hjust = 0.5, size = base_size),
      axis.title = element_text(face = "bold"),
      legend.position = "right",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold")
    )
}

dedup_by_gene <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(df)
  df %>%
    dplyr::group_by(gene) %>%
    dplyr::slice_min(dmr_qvalue, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
}

dedup_by_coordinates <- function(df, label) {
  stat_cols <- c("num_contexts", "mean_coverage", "mean_mod_group1", "mean_mod_group2",
                 "mod_difference", "dmr_pvalue", "dmr_qvalue")
  n_coords <- nrow(dplyr::distinct(df, chr, start, end))
  n_coords_stats <- nrow(dplyr::distinct(df, chr, start, end,
                                         dplyr::across(dplyr::all_of(stat_cols))))
  if (n_coords_stats != n_coords) {
    stop(sprintf("%s: %d coordinate sets have rows with different DMR statistics",
                 label, n_coords_stats - n_coords))
  }
  out <- dplyr::distinct(df, chr, start, end, .keep_all = TRUE)
  cat(sprintf("  %s: %d rows, %d after removing %d duplicate-coordinate rows\n",
              label, nrow(df), nrow(out), nrow(df) - nrow(out)))
  out
}

join_significant_mc_hmc <- function(mc_df, hmc_df) {
  mc_sig  <- mc_df %>% dplyr::filter(significant) %>%
    dplyr::select(gene, mc_diff = mod_difference, mc_q = dmr_qvalue)
  hmc_sig <- hmc_df %>% dplyr::filter(significant) %>%
    dplyr::select(gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue)
  dplyr::inner_join(mc_sig, hmc_sig, by = "gene") %>%
    dplyr::mutate(combined_effect = abs(mc_diff) + abs(hmc_diff),
                  combined_neg_log10_q = -log10(mc_q) - log10(hmc_q))
}

build_direction_gene_sets <- function(mc_df, hmc_df) {
  both <- join_significant_mc_hmc(mc_df, hmc_df)
  list(
    mc_hypo   = unique(mc_df$gene[mc_df$significant & mc_df$mod_difference < 0]),
    mc_hyper  = unique(mc_df$gene[mc_df$significant & mc_df$mod_difference > 0]),
    hmc_hyper = unique(hmc_df$gene[hmc_df$significant & hmc_df$mod_difference > 0]),
    hmc_hypo  = unique(hmc_df$gene[hmc_df$significant & hmc_df$mod_difference < 0]),
    coord_dominant = both$gene[sign(both$mc_diff) == COORD_MC_SIGN &
                                 sign(both$hmc_diff) == COORD_HMC_SIGN],
    coord_opposite = both$gene[sign(both$mc_diff) == -COORD_MC_SIGN &
                                 sign(both$hmc_diff) == -COORD_HMC_SIGN]
  )
}

# =============================================================================
# HISTONE MARK / CHROMATIN STATE HELPERS (for section 22)
# =============================================================================

load_chip_peaks <- function(bed_path, mark_name = "ChIP") {
  if (!file.exists(bed_path)) stop(sprintf("%s BED file not found: %s", mark_name, bed_path))
  df <- read.table(bed_path, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
  gr <- GRanges(seqnames = df$V1, ranges = IRanges(start = df$V2, end = df$V3))
  cat(sprintf("  %s: %d peaks\n", mark_name, length(gr)))
  return(gr)
}

dmr_to_granges <- function(dmr_df) {
  GRanges(seqnames = dmr_df$chr,
          ranges = IRanges(start = dmr_df$start, end = dmr_df$end),
          gene = dmr_df$gene, mod_difference = dmr_df$mod_difference,
          dmr_qvalue = dmr_df$dmr_qvalue, significant = dmr_df$significant,
          direction = dmr_df$direction)
}

compute_chip_overlaps <- function(dmr_gr, chip_peaks) {
  data.frame(
    CTCF_overlap    = countOverlaps(dmr_gr, chip_peaks$ctcf) > 0,
    H3K27ac_overlap = countOverlaps(dmr_gr, chip_peaks$h3k27ac) > 0,
    H3K27me3_overlap = countOverlaps(dmr_gr, chip_peaks$h3k27me3) > 0,
    H3K4me1_overlap = countOverlaps(dmr_gr, chip_peaks$h3k4me1) > 0,
    H3K4me3_overlap = countOverlaps(dmr_gr, chip_peaks$h3k4me3) > 0,
    Bivalent_overlap = countOverlaps(dmr_gr, chip_peaks$bivalent) > 0
  )
}

classify_chromatin_state <- function(overlaps, distance_to_tss, tss_threshold = 2000) {
  n <- nrow(overlaps)
  chromatin_state <- rep("Unmarked", n)
  h3k27ac <- overlaps$H3K27ac_overlap
  h3k27me3 <- overlaps$H3K27me3_overlap
  h3k4me1 <- overlaps$H3K4me1_overlap
  h3k4me3 <- overlaps$H3K4me3_overlap
  bivalent <- overlaps$Bivalent_overlap
  is_active_promoter <- h3k4me3 & !h3k27me3 &
    !is.na(distance_to_tss) & distance_to_tss <= tss_threshold
  chromatin_state[is_active_promoter] <- "Active_Promoter"
  is_repressed_promoter <- !is_active_promoter &
    h3k27me3 & !h3k27ac &
    !is.na(distance_to_tss) & distance_to_tss <= tss_threshold
  chromatin_state[is_repressed_promoter] <- "Repressed_Promoter"
  is_bivalent <- !is_active_promoter & !is_repressed_promoter & bivalent
  chromatin_state[is_bivalent] <- "Bivalent_Promoter"
  is_polycomb <- !is_active_promoter & !is_repressed_promoter & !is_bivalent &
    h3k27me3 & (is.na(distance_to_tss) | distance_to_tss > tss_threshold)
  chromatin_state[is_polycomb] <- "Polycomb"
  is_active_enhancer <- !is_active_promoter & !is_repressed_promoter &
    !is_bivalent & !is_polycomb &
    h3k27ac & (is.na(distance_to_tss) | distance_to_tss > tss_threshold)
  chromatin_state[is_active_enhancer] <- "Active_Enhancer"
  is_poised_enhancer <- !is_active_promoter & !is_repressed_promoter &
    !is_bivalent & !is_polycomb & !is_active_enhancer &
    h3k4me1 & !h3k27ac & !h3k27me3 &
    (is.na(distance_to_tss) | distance_to_tss > tss_threshold)
  chromatin_state[is_poised_enhancer] <- "Poised_Enhancer"
  return(factor(chromatin_state, levels = CHROMATIN_STATE_ORDER))
}

build_gene_body_windows <- function(dmr_df) {
  stopifnot(file.exists(GENE_ANNOTATION_FILES$tss_region))
  tss <- read.table(gzfile(GENE_ANNOTATION_FILES$tss_region), header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, quote = "")
  tss <- data.frame(gene = tss$Name,
                    chr = ifelse(grepl("^chr", tss$Chromosome), tss$Chromosome,
                                 paste0("chr", tss$Chromosome)),
                    tss = (tss$Start + tss$End) / 2,
                    stringsAsFactors = FALSE) %>%
    dplyr::distinct(gene, chr, tss)
  matched <- dmr_df %>%
    dplyr::transmute(row_id = dplyr::row_number(), gene, chr, start, end) %>%
    dplyr::inner_join(tss, by = c("gene", "chr"), relationship = "many-to-many") %>%
    dplyr::filter(tss == start | tss == end)
  per_row <- table(factor(matched$row_id, levels = seq_len(nrow(dmr_df))))
  if (any(per_row != 1)) {
    bad <- dmr_df$gene[per_row != 1]
    stop(sprintf("%d DMR rows do not match exactly one gene TSS (first: %s)",
                 length(bad), paste(head(bad, 5), collapse = ", ")))
  }
  matched %>%
    dplyr::arrange(row_id) %>%
    dplyr::mutate(
      strand = ifelse(tss == start, "+", "-"),
      promoter_start = tss - TSS_THRESHOLD,
      promoter_end   = tss + TSS_THRESHOLD,
      body_start = ifelse(strand == "+", tss + TSS_THRESHOLD + 1, start),
      body_end   = ifelse(strand == "+", end, tss - TSS_THRESHOLD - 1),
      has_body   = body_end > body_start
    )
}

window_chip_overlaps <- function(chr, win_start, win_end, has_window, chip_peaks) {
  overlaps <- data.frame(
    CTCF_overlap = rep(FALSE, length(chr)), H3K27ac_overlap = FALSE,
    H3K27me3_overlap = FALSE, H3K4me1_overlap = FALSE,
    H3K4me3_overlap = FALSE, Bivalent_overlap = FALSE
  )
  if (!any(has_window)) return(overlaps)
  gr <- GRanges(seqnames = chr[has_window],
                ranges = IRanges(start = win_start[has_window], end = win_end[has_window]))
  overlaps[has_window, ] <- compute_chip_overlaps(gr, chip_peaks)
  overlaps
}

classify_chromatin_state_gene_windows <- function(promoter_overlaps, body_overlaps) {
  p <- promoter_overlaps
  b <- body_overlaps
  state <- rep("Unmarked", nrow(p))
  is_active_promoter <- p$H3K4me3_overlap & !p$H3K27me3_overlap
  is_repressed_promoter <- !is_active_promoter & p$H3K27me3_overlap & !p$H3K27ac_overlap
  is_bivalent <- !is_active_promoter & !is_repressed_promoter & p$Bivalent_overlap
  promoter_assigned <- is_active_promoter | is_repressed_promoter | is_bivalent
  is_polycomb <- !promoter_assigned & b$H3K27me3_overlap
  is_active_enhancer <- !promoter_assigned & !is_polycomb & b$H3K27ac_overlap
  is_poised_enhancer <- !promoter_assigned & !is_polycomb & !is_active_enhancer &
    b$H3K4me1_overlap & !b$H3K27ac_overlap & !b$H3K27me3_overlap
  state[is_active_promoter] <- "Active_Promoter"
  state[is_repressed_promoter] <- "Repressed_Promoter"
  state[is_bivalent] <- "Bivalent_Promoter"
  state[is_polycomb] <- "Polycomb"
  state[is_active_enhancer] <- "Active_Enhancer"
  state[is_poised_enhancer] <- "Poised_Enhancer"
  factor(state, levels = CHROMATIN_STATE_ORDER)
}

annotate_gene_body_chromatin <- function(dmr_df, chip_peaks) {
  win <- build_gene_body_windows(dmr_df)
  promoter_ov <- window_chip_overlaps(win$chr, win$promoter_start, win$promoter_end,
                                      rep(TRUE, nrow(win)), chip_peaks)
  body_ov <- window_chip_overlaps(win$chr, win$body_start, win$body_end,
                                  win$has_body, chip_peaks)
  dmr_df$tss <- win$tss
  dmr_df$strand <- win$strand
  dmr_df$has_body_window <- win$has_body
  dmr_df <- dplyr::bind_cols(dmr_df,
                             stats::setNames(promoter_ov, paste0("promoter_", names(promoter_ov))),
                             stats::setNames(body_ov, paste0("body_", names(body_ov))))
  dmr_df$chromatin_state <- classify_chromatin_state_gene_windows(promoter_ov, body_ov)
  dmr_df
}

# =============================================================================
# CROSS-GENOTYPE INPUTS AND HELPERS (sections 90-94)
# =============================================================================

# PI DiffBind H2AK119ub peak BEDs. Up = gained in mutant.
PI_K119UB_FILES <- list(
  p12_up        = file.path(BASE_DIR, "data/PI/p12/P12_H2AK119ub_up.bed"),
  p12_down      = file.path(BASE_DIR, "data/PI/p12/P12_H2AK119ub_down.bed"),
  p12_invariant = file.path(BASE_DIR, "data/PI/p12/P12_H2AK119ub_invariant.bed"),
  adult_up        = file.path(BASE_DIR, "data/PI/adult/K119ub_fullpeak_up.bed"),
  adult_down      = file.path(BASE_DIR, "data/PI/adult/K119ub_fullpeak_down.bed"),
  adult_invariant = file.path(BASE_DIR, "data/PI/adult/K119ub_fullpeak_invariant.bed"),
  dev_all  = file.path(BASE_DIR, "data/PI/dev/H2AubDevAll261012.bed"),
  dev_up   = file.path(BASE_DIR, "data/PI/dev/H2AubDevSigUp261012.bed"),
  dev_down = file.path(BASE_DIR, "data/PI/dev/H2AubDevSigDown261012.bed")
)

diffbind_peaks_to_genes <- function(bed_path, label) {
  if (!file.exists(bed_path)) stop("BED not found: ", bed_path)
  df <- read.table(bed_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                   fill = TRUE, blank.lines.skip = TRUE)
  df <- df[!is.na(df$V1) & !is.na(df$V2) & !is.na(df$V3), ]
  gr <- GenomicRanges::GRanges(seqnames = df$V1,
                               ranges = IRanges::IRanges(start = df$V2, end = df$V3))
  anno <- ChIPseeker::annotatePeak(gr, TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene,
                                   annoDb = "org.Mm.eg.db", level = "gene", verbose = FALSE)
  symbols <- as.data.frame(anno)$SYMBOL
  genes <- unique(symbols[!is.na(symbols) & symbols != ""])
  cat(sprintf("  %s: %d peaks -> %d unique genes\n", label, length(gr), length(genes)))
  genes
}

MECP2_AGING_FILES <- list(
  ctrl_aging = file.path(REPO_ROOT, "biomodal/downstream/peaks/MeCP2_ctrl_adultvsyoung_diffbind_results.txt"),
  mut_aging  = file.path(REPO_ROOT, "biomodal/downstream/peaks/MeCP2_mut_adultvsyoung_diffbind_results.txt")
)

# Inputs and result of mariner_hi-c section 84 (late-timepoint Control vs Mutant pipeline)
SECTION_84_TABLES_DIR <- file.path(REPO_ROOT, "biomodal/downstream/plots/visualizations/tables")
SECTION_84_TABLES <- list(
  overlap     = file.path(SECTION_84_TABLES_DIR, "84_aging_methylation_overlap.tsv"),
  coordinated = file.path(SECTION_84_TABLES_DIR, "mecp2_coordinated_genes.tsv"),
  universe    = file.path(SECTION_84_TABLES_DIR, "demethylation_ratio_all_genes.tsv")
)

read_gene_table <- function(path, required_cols) {
  if (!file.exists(path)) stop("Table not found: ", path)
  df <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   quote = "", check.names = FALSE, comment.char = "")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(sprintf("%s is missing columns: %s", path, paste(missing_cols, collapse = ", ")))
  }
  df
}

#' Read one genotype's section 22 and section 05 tables and build its gene sets
load_genotype_summary <- function(genotype) {
  stopifnot(genotype %in% c("ctrl", "mut"))
  tables_dir <- file.path(TIMECOURSE_DIR, "plots", genotype, "visualizations", "tables")
  all_genes <- read_gene_table(
    file.path(tables_dir, "demethylation_ratio_all_genes.tsv"),
    c("gene", "chr", "start", "end", "mc_diff", "mc_q", "mc_sig",
      "hmc_diff", "hmc_q", "hmc_sig", "dmr_status", "chromatin_state"))
  coordinated <- read_gene_table(
    file.path(tables_dir, "coordinated_changes.tsv"),
    c("gene", "mc_diff", "hmc_diff", "coordinated_pattern"))

  stopifnot(anyDuplicated(all_genes$gene) == 0, anyDuplicated(coordinated$gene) == 0)
  stopifnot(is.logical(all_genes$mc_sig), is.logical(all_genes$hmc_sig),
            is.logical(coordinated$coordinated_pattern))
  stopifnot(!anyNA(all_genes$mc_sig), !anyNA(all_genes$hmc_sig))

  dominant <- coordinated[coordinated$coordinated_pattern, ]
  if (!all(dominant$mc_diff < 0 & dominant$hmc_diff > 0)) {
    stop(sprintf("%s: coordinated_pattern is not mC down / hmC up. Sections 90-93 label it that way.",
                 genotype))
  }

  dominant_from_all_genes <- all_genes$gene[all_genes$mc_sig & all_genes$hmc_sig &
                                              all_genes$mc_diff < 0 & all_genes$hmc_diff > 0]
  if (!setequal(dominant_from_all_genes, intersect(dominant$gene, all_genes$gene))) {
    stop(sprintf("%s: coordinated_changes.tsv and demethylation_ratio_all_genes.tsv disagree on mC down / hmC up genes",
                 genotype))
  }

  cat(sprintf("  %s: %d genes in demethylation_ratio_all_genes.tsv, %d in coordinated_changes.tsv, %d of those absent from the first table\n",
              genotype, nrow(all_genes), nrow(coordinated),
              length(setdiff(coordinated$gene, all_genes$gene))))

  list(
    all_genes = all_genes,
    coordinated = coordinated,
    coord_dominant_genes = dominant$gene,
    coord_opposite_genes = coordinated$gene[coordinated$mc_diff > 0 & coordinated$hmc_diff < 0]
  )
}

load_cross_genotype_table <- function() {
  path <- file.path(TABLES_DIR, "90_cross_genotype_gene_table.tsv")
  if (!file.exists(path)) stop("Run section 90 first. Table not found: ", path)
  read_gene_table(path, c("gene", "coord_class", "any_sig_class", "opposite_class"))
}

#' One Fisher exact test of set_a x set_b inside universe. Returns one row.
fisher_overlap <- function(test, group, set_a, set_b, universe) {
  stopifnot(anyDuplicated(universe) == 0)
  is_a <- universe %in% set_a
  is_b <- universe %in% set_b
  a <- sum(is_a & is_b)
  b <- sum(is_a & !is_b)
  c <- sum(!is_a & is_b)
  d <- sum(!is_a & !is_b)
  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
  row <- data.frame(
    test = test, group = group,
    universe_n = length(universe), set_a_n = sum(is_a), set_b_n = sum(is_b),
    overlap_observed = a,
    overlap_expected = sum(is_a) * sum(is_b) / length(universe),
    a = a, b = b, c = c, d = d,
    odds_ratio = unname(ft$estimate),
    ci_lower = ft$conf.int[1], ci_upper = ft$conf.int[2],
    p_value = ft$p.value,
    stringsAsFactors = FALSE
  )
  cat(sprintf("  %s\n    a=%d b=%d c=%d d=%d | observed %d vs expected %.1f | OR=%.3f [%.3f, %.3f] p=%.3e\n",
              test, a, b, c, d, a, row$overlap_expected,
              row$odds_ratio, row$ci_lower, row$ci_upper, row$p_value))
  row
}

plot_observed_vs_expected <- function(results, title, subtitle, ncol) {
  plot_data <- results %>%
    dplyr::mutate(panel = sprintf("%s\nOR = %.2f, p = %.1e", test, odds_ratio, p_value),
                  panel = factor(panel, levels = panel)) %>%
    dplyr::select(panel, Observed = overlap_observed, Expected = overlap_expected) %>%
    tidyr::pivot_longer(c(Observed, Expected), names_to = "kind", values_to = "count") %>%
    dplyr::mutate(kind = factor(kind, levels = c("Expected", "Observed")))

  ggplot(plot_data, aes(x = kind, y = count, fill = kind)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = ifelse(kind == "Observed", sprintf("%.0f", count), sprintf("%.1f", count))),
              vjust = -0.3, size = 3) +
    facet_wrap(~panel, scales = "free_y", ncol = ncol) +
    scale_fill_manual(values = c("Expected" = "grey70", "Observed" = COLORS$genotype[["Mutant"]]),
                      guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(title = title, subtitle = subtitle, x = NULL, y = "Genes in overlap") +
    theme_biomodal(base_size = 10)
}

plot_fisher_forest <- function(results, title, subtitle) {
  drawable <- results %>% dplyr::filter(odds_ratio > 0, is.finite(odds_ratio))
  not_drawn <- setdiff(results$test, drawable$test)
  if (length(not_drawn) > 0) {
    cat(sprintf("  Not drawn on the log axis (OR is 0 or infinite): %s\n",
                paste(not_drawn, collapse = "; ")))
  }
  drawable <- drawable %>%
    dplyr::mutate(test = factor(test, levels = rev(test)),
                  label = sprintf("OR %.2f, overlap %d / %.1f expected",
                                  odds_ratio, overlap_observed, overlap_expected))

  ggplot(drawable, aes(x = odds_ratio, y = test, xmin = ci_lower, xmax = ci_upper, color = group)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
    geom_pointrange(size = 0.4) +
    geom_text(aes(label = label), vjust = -0.9, size = 2.8, show.legend = FALSE) +
    scale_x_log10() +
    labs(title = title, subtitle = subtitle, x = "Odds ratio with 95% CI (log10 axis)", y = NULL,
         color = NULL) +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "top")
}

# Start of per-genotype data loading. Skipped when GENOTYPE == "cross".
if (GENOTYPE != "cross") {

# =============================================================================
# LOAD DATA
# =============================================================================

cat("================================================================================\n")
cat("LOADING DATA\n")
cat("================================================================================\n\n")

cat("Loading gene body mC DMRs...\n")
mc_dmr_raw <- load_dmr_bed(DATA_PATHS$mc_dmr)
mc_dmr <- dedup_by_gene(mc_dmr_raw)
cat(sprintf("  Loaded %d rows, deduplicated to %d unique genes\n",
            nrow(mc_dmr_raw), nrow(mc_dmr)))

cat("Loading gene body hmC DMRs...\n")
hmc_dmr_raw <- load_dmr_bed(DATA_PATHS$hmc_dmr)
hmc_dmr <- dedup_by_gene(hmc_dmr_raw)
cat(sprintf("  Loaded %d rows, deduplicated to %d unique genes\n",
            nrow(hmc_dmr_raw), nrow(hmc_dmr)))

cat("Loading Biological QC data...\n")
bioqc <- fromJSON(DATA_PATHS$bioqc_json)
cat("  Loaded QC data successfully\n")

cat("\nLoading regional DMR data for comparison...\n")
region_dmrs <- list(
  "Gene bodies" = mc_dmr,
  "CpG islands" = dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_islands_mc), "CpG islands"),
  "CpG shores"  = dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_shores_mc), "CpG shores"),
  "CpG shelves" = dedup_by_coordinates(load_dmr_bed(DATA_PATHS$cpg_shelves_mc), "CpG shelves"),
  "Promoters"   = dedup_by_coordinates(load_dmr_bed(DATA_PATHS$promoters_mc), "Promoters"),
  "TSS regions" = dedup_by_coordinates(load_dmr_bed(DATA_PATHS$tss_mc), "TSS regions")
)

for (region in names(region_dmrs)) {
  n_sig <- sum(region_dmrs[[region]]$significant)
  n_total <- nrow(region_dmrs[[region]])
  cat(sprintf("  %s: %d significant / %d total (%.1f%%)\n",
              region, n_sig, n_total, 100 * n_sig / n_total))
}

# =============================================================================
# SAMPLE METADATA (from BioQC JSON)
# =============================================================================

cat("\nBuilding sample metadata from BioQC JSON...\n")

sample_covs <- bioqc$sample_coverages
SAMPLES <- data.frame(
  sample_id = sample_covs$sample_id,
  timepoint = sample_covs$group,
  stringsAsFactors = FALSE
)
SAMPLES$genotype <- GENOTYPE_LABEL

# Parse sex from sample name
SAMPLES$sex <- ifelse(
  grepl("-F-|-F$", SAMPLES$sample_id), "Female",
  ifelse(grepl("-M-|-M$", SAMPLES$sample_id), "Male", NA_character_)
)
if (anyNA(SAMPLES$sex)) {
  warning("Could not parse sex for samples: ",
          paste(SAMPLES$sample_id[is.na(SAMPLES$sex)], collapse = ", "))
}

# Short names: strip longest common prefix
lcp <- function(strings) {
  if (length(strings) <= 1) return("")
  chars <- strsplit(strings, "")
  min_len <- min(sapply(chars, length))
  prefix_len <- 0
  for (i in seq_len(min_len)) {
    if (length(unique(sapply(chars, `[`, i))) == 1) {
      prefix_len <- i
    } else {
      break
    }
  }
  substr(strings[1], 1, prefix_len)
}

common_prefix <- lcp(SAMPLES$sample_id)
SAMPLES$short_name <- substring(SAMPLES$sample_id, nchar(common_prefix) + 1)

cat(sprintf("  %d samples, common prefix: '%s'\n", nrow(SAMPLES), common_prefix))
for (i in seq_len(nrow(SAMPLES))) {
  cat(sprintf("    %s -> %s (%s, %s)\n",
              SAMPLES$sample_id[i], SAMPLES$short_name[i],
              SAMPLES$timepoint[i], SAMPLES$sex[i]))
}

cat("\nData loading complete.\n\n")

# =============================================================================
# DOMINANT DIRECTION DETECTION
# =============================================================================

MC_N_HYPER  <- sum(mc_dmr$significant & mc_dmr$direction == "Hypermethylated")
MC_N_HYPO   <- sum(mc_dmr$significant & mc_dmr$direction == "Hypomethylated")
HMC_N_HYPER <- sum(hmc_dmr$significant & hmc_dmr$direction == "Hypermethylated")
HMC_N_HYPO  <- sum(hmc_dmr$significant & hmc_dmr$direction == "Hypomethylated")

MC_INCREASES  <- MC_N_HYPER > MC_N_HYPO
HMC_INCREASES <- HMC_N_HYPER > HMC_N_HYPO

COORD_MC_SIGN  <- if (MC_INCREASES) 1L else -1L
COORD_HMC_SIGN <- if (HMC_INCREASES) 1L else -1L

MC_DIR_WORD  <- if (MC_INCREASES) "increases" else "decreases"
HMC_DIR_WORD <- if (HMC_INCREASES) "increases" else "decreases"
MC_DIR_ARROW  <- if (MC_INCREASES) "↑" else "↓"
HMC_DIR_ARROW <- if (HMC_INCREASES) "↑" else "↓"

COORD_ARROW_LABEL <- sprintf("mC%s/hmC%s", MC_DIR_ARROW, HMC_DIR_ARROW)
COORD_TEXT_LABEL  <- sprintf("mC %s + hmC %s", MC_DIR_WORD, HMC_DIR_WORD)

MC_VS_HMC_COMPARISON <- if (sum(mc_dmr$significant) > sum(hmc_dmr$significant)) {
  "5mC shows more differential genes than 5hmC"
} else {
  "5hmC shows more differential genes than 5mC"
}

cat(sprintf("Dominant pattern (P60 vs P12, %s): mC %s (%d vs %d), hmC %s (%d vs %d)\n",
            GENOTYPE, MC_DIR_WORD, MC_N_HYPO, MC_N_HYPER,
            HMC_DIR_WORD, HMC_N_HYPO, HMC_N_HYPER))
cat(sprintf("Coordinated pattern: %s\n", COORD_TEXT_LABEL))
cat("(Positive mod_difference = higher at P60)\n\n")

# =============================================================================
# DIRECTION GENE SETS AND TIMECOURSE KEY GENES
# =============================================================================

DIRECTION_GENE_SETS <- build_direction_gene_sets(mc_dmr, hmc_dmr)
cat("Direction gene sets:\n")
for (set_name in names(DIRECTION_GENE_SETS)) {
  cat(sprintf("  %-15s %d genes\n", set_name, length(DIRECTION_GENE_SETS[[set_name]])))
}

N_KEY_GENES <- 10
key_gene_ranking <- join_significant_mc_hmc(mc_dmr, hmc_dmr) %>%
  dplyr::filter(gene %in% DIRECTION_GENE_SETS$coord_dominant)
if (nrow(key_gene_ranking) == 0) {
  cat("WARNING: No coordinated-dominant genes found. KEY_GENES_TIMECOURSE will be empty.\n")
  KEY_GENES_TIMECOURSE <- character(0)
} else {
  stopifnot(all(is.finite(key_gene_ranking$combined_neg_log10_q)))
  KEY_GENES_TIMECOURSE <- key_gene_ranking %>%
    dplyr::arrange(dplyr::desc(combined_neg_log10_q)) %>%
    head(min(N_KEY_GENES, nrow(key_gene_ranking))) %>%
    dplyr::pull(gene)
}
cat(sprintf("KEY_GENES_TIMECOURSE (top %d %s): %s\n\n",
            length(KEY_GENES_TIMECOURSE), COORD_ARROW_LABEL,
            paste(KEY_GENES_TIMECOURSE, collapse = ", ")))

}
# End of per-genotype data loading.
