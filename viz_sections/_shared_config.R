# biomodal/downstream/scripts/viz_sections/_shared_config.R
# Shared configuration, packages, helper functions, and data loading
# Sourced by each individual section script

# =============================================================================
# CONFIGURATION
# =============================================================================

# Base paths - run from downstream/ directory
BASE_DIR <- getwd()
REPO_ROOT <- "/Users/zakiralibhai/Documents/GitHub/mariner_hi-c"

# Data file paths
DATA_PATHS <- list(
  # Gene body DMRs (P12, 8 samples with sex covariate)
  mc_dmr = file.path(BASE_DIR, "Results/gencode.vM25.mouse.genes.annotation/DMR_20261008_101358/DMR_mc_control__mutant_20261008_101358.bed"),
  hmc_dmr = file.path(BASE_DIR, "Results/gencode.vM25.mouse.genes.annotation/DMR_20261008_101358/DMR_hmc_control__mutant_20261008_101358.bed"),
  bioqc_json = file.path(BASE_DIR, "Results/BioQC_20261008_095131/biological_qc_report_8_samples_20261008_095131.json"),
  upstream_csv = file.path(BASE_DIR, "upstream/reports/evoC_Bap1_run_duet-evoC_Summary.csv"),
  metrics_definitions_csv = file.path(BASE_DIR, "upstream/reports/evoC_Bap1_run_duet-evoC_Metrics_Definitions.csv"),
  # Regional mC DMR files
  cpg_islands_mc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.cpg_islands.annotation/DMR_20261008_100703/DMR_mc_control__mutant_20261008_100703.bed"),
  cpg_shores_mc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.cpg_shores.annotation/DMR_20261008_101136/DMR_mc_control__mutant_20261008_101136.bed"),
  cpg_shelves_mc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.cpg_shelves.annotation/DMR_20261008_100903/DMR_mc_control__mutant_20261008_100903.bed"),
  promoters_mc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.promoters.annotation/DMR_20261008_101604/DMR_mc_control__mutant_20261008_101604.bed"),
  tss_mc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.tss_region.annotation/DMR_20261008_101802/DMR_mc_control__mutant_20261008_101802.bed"),
  # Regional hmC DMR files
  cpg_islands_hmc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.cpg_islands.annotation/DMR_20261008_100703/DMR_hmc_control__mutant_20261008_100703.bed"),
  cpg_shores_hmc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.cpg_shores.annotation/DMR_20261008_101136/DMR_hmc_control__mutant_20261008_101136.bed"),
  cpg_shelves_hmc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.cpg_shelves.annotation/DMR_20261008_100903/DMR_hmc_control__mutant_20261008_100903.bed"),
  promoters_hmc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.promoters.annotation/DMR_20261008_101604/DMR_hmc_control__mutant_20261008_101604.bed"),
  tss_hmc = file.path(BASE_DIR, "Results/gencode.vM25.mouse.tss_region.annotation/DMR_20261008_101802/DMR_hmc_control__mutant_20261008_101802.bed")
)

# CG feature extraction paths (per-sample regional fractions)
EXTRACT_PATHS <- list(
  extract_dir = file.path(BASE_DIR, "Results/gencode.vM25.mouse.genes.annotation/Extract_20261008_100042"),
  mc_regional_frac = file.path(BASE_DIR, "Results/gencode.vM25.mouse.genes.annotation/Extract_20261008_100042/Extract_mc_regional-frac_20261008_100042.tsv.gz"),
  hmc_regional_frac = file.path(BASE_DIR, "Results/gencode.vM25.mouse.genes.annotation/Extract_20261008_100042/Extract_hmc_regional-frac_20261008_100042.tsv.gz")
)

# CHG context DMR paths (gene body only — minimal signal expected)
# CHG/CHH context paths — not available in early-modality dataset
CHG_DATA_PATHS <- list(
  mc_dmr = file.path(BASE_DIR, "Results/CHG_not_available.bed"),
  hmc_dmr = file.path(BASE_DIR, "Results/CHG_not_available.bed")
)
CHH_DATA_PATHS <- list(
  mc_dmr = file.path(BASE_DIR, "Results/CHH_not_available.bed"),
  hmc_dmr = file.path(BASE_DIR, "Results/CHH_not_available.bed")
)
CHG_EXTRACT_PATHS <- list(
  mc_regional_frac = file.path(BASE_DIR, "Results/CHG_extract_not_available.tsv.gz")
)
CHH_EXTRACT_PATHS <- list(
  mc_regional_frac = file.path(BASE_DIR, "Results/CHH_extract_not_available.tsv.gz")
)

# Histone mark peak file paths (from peaks/beds/)
# Use Early timepoint peaks for the P12 early-modality analysis
CHIP_PEAK_FILES <- list(
  ctcf     = file.path(REPO_ROOT, "peaks/CTCF.bed"),
  h3k27ac  = file.path(REPO_ROOT, "peaks/beds/H3K27acCerebellumEarly2.bed"),
  h3k27me3 = file.path(REPO_ROOT, "peaks/beds/H3K27me3CerebellumEarly1.bed"),
  h3k4me1  = file.path(REPO_ROOT, "peaks/beds/H3K4me1CerebellumEarly1.bed"),
  h3k4me3  = file.path(REPO_ROOT, "peaks/beds/H3K4me3CerebellumEarly2.bed"),
  bivalent = file.path(REPO_ROOT, "peaks/beds/Bivalent_Cerebellum_Early.bed")
)

# MeCP2 differential binding files (from peaks/mecp2/)
MECP2_FILES <- list(
  annotated = file.path(REPO_ROOT, "peaks/mecp2/MeCP2_annotated.txt"),
  up      = file.path(REPO_ROOT, "peaks/mecp2/MeCP2_up.bed"),
  down    = file.path(REPO_ROOT, "peaks/mecp2/MeCP2_down.bed"),
  ctrl_bw = "/Users/zakiralibhai/bigwigs/MeCP2Ctrl.bw",
  mut_bw  = "/Users/zakiralibhai/bigwigs/MeCP2Mut.bw",
  ctrl_aging = file.path(BASE_DIR, "peaks/MeCP2_ctrl_adultvsyoung_diffbind_results.txt"),
  mut_aging  = file.path(BASE_DIR, "peaks/MeCP2_mut_adultvsyoung_diffbind_results.txt")
)

# Merged methylation BigWigs (group-averaged, from sdsc/bigwigs/methylation/merged/)
METHYLATION_BIGWIGS <- list(
  cg_mc_ctrl  = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CG_mc_ctrl.bw",
  cg_mc_mut   = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CG_mc_mut.bw",
  cg_hmc_ctrl = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CG_hmc_ctrl.bw",
  cg_hmc_mut  = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CG_hmc_mut.bw",
  chg_mc_ctrl = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CHG_mc_ctrl.bw",
  chg_mc_mut  = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CHG_mc_mut.bw",
  chh_mc_ctrl = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CHH_mc_ctrl.bw",
  chh_mc_mut  = "/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CHH_mc_mut.bw"
)

# Ecker adult mouse cerebellum WGBS BigWigs (wildtype reference for non-CG validation)
ECKER_BIGWIGS <- list(
  cg = "/Users/zakiralibhai/sdsc/bigwigs/noncg/250314_ecker_CG.bw",
  ch = "/Users/zakiralibhai/sdsc/bigwigs/noncg/250314_ecker_CH.bw"
)

# Histone/chromatin mark BigWigs (merged, from sdsc/bigwigs/)
HISTONE_BIGWIGS <- list(
  k27me3_ctrl = "/Users/zakiralibhai/bigwigs/H3K27me3Ctrl.bw",
  k27me3_mut  = "/Users/zakiralibhai/bigwigs/H3K27me3Mut.bw",
  k27ac_ctrl  = "/Users/zakiralibhai/bigwigs/H3K27acCtrl.bw",
  k27ac_mut   = "/Users/zakiralibhai/bigwigs/H3K27acMut.bw",
  k119ub_ctrl = "/Users/zakiralibhai/bigwigs/H2AK119ubCtrl.bw",
  k119ub_mut  = "/Users/zakiralibhai/bigwigs/H2AK119ubMut.bw",
  atac_ctrl   = "/Users/zakiralibhai/bigwigs/ATACctrl.bw",
  atac_mut    = "/Users/zakiralibhai/bigwigs/ATACmut.bw",
  k4me3_ctrl  = "/Users/zakiralibhai/bigwigs/H3K4me3Ctrl.bw",
  k4me3_mut   = "/Users/zakiralibhai/bigwigs/H3K4me3Mut.bw",
  k36me3_ctrl = "/Users/zakiralibhai/bigwigs/H3K36me3Ctrl.bw",
  k36me3_mut  = "/Users/zakiralibhai/bigwigs/H3K36me3Mut.bw",
  k27me1_ctrl = "/Users/zakiralibhai/bigwigs/H3K27me1Ctrl.bw",
  k27me1_mut  = "/Users/zakiralibhai/bigwigs/H3K27me1Mut.bw",
  rna_ctrl    = "/Users/zakiralibhai/bigwigs/RNActrl.bw",
  rna_mut     = "/Users/zakiralibhai/bigwigs/RNAmut.bw"
)

# P12 merged BigWigs (from HPC merge pipeline, jobs 01 and 06)
P12_BIGWIGS <- list(
  k27ac_ctrl  = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27ac_P12_ctrl.bw"),
  k27ac_mut   = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27ac_P12_mut.bw"),
  k27me3_ctrl = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27me3_P12_ctrl.bw"),
  k27me3_mut  = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27me3_P12_mut.bw"),
  k119ub_ctrl = file.path(BASE_DIR, "hpc/outputs/k119ub/H2AK119ub_P12_ctrl.bw"),
  k119ub_mut  = file.path(BASE_DIR, "hpc/outputs/k119ub/H2AK119ub_P12_mut.bw"),
  k4me3_ctrl  = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K4me3_P12_ctrl.bw"),
  rna_ctrl    = file.path(BASE_DIR, "hpc/outputs/p12_merged/RNA_P12_ctrl.bw"),
  rna_mut     = file.path(BASE_DIR, "hpc/outputs/p12_merged/RNA_P12_mut.bw")
)

# P12 merged CG methylation BigWigs (from DUET evoC pipeline)
P12_METHYLATION_BIGWIGS <- list(
  cg_mc_ctrl  = file.path(BASE_DIR, "bw/merged_percpg/CG_mc_ctrl.bw"),
  cg_mc_mut   = file.path(BASE_DIR, "bw/merged_percpg/CG_mc_mut.bw"),
  cg_hmc_ctrl = file.path(BASE_DIR, "bw/merged_percpg/CG_hmc_ctrl.bw"),
  cg_hmc_mut  = file.path(BASE_DIR, "bw/merged_percpg/CG_hmc_mut.bw")
)

# ATAC-seq differential and consensus peak files (from peaks/atac_seq/)
ATAC_FILES <- list(
  up   = file.path(REPO_ROOT, "peaks/atac_seq/ATAC_up.bed"),
  down = file.path(REPO_ROOT, "peaks/atac_seq/ATAC_down.bed"),
  consensus_ctrl = file.path(REPO_ROOT, "peaks/atac_seq/consensus_control.bed"),
  consensus_mut  = file.path(REPO_ROOT, "peaks/atac_seq/consensus_mutant.bed")
)

# H2AK119ub condition-specific peak files (from peaks/intersect/)
K119UB_FILES <- list(
  ctrl = file.path(REPO_ROOT, "peaks/intersect/P51_K119ub_ctrl_intersect.bed"),
  mut  = file.path(REPO_ROOT, "peaks/intersect/P51_K119ub_mut_intersect.bed")
)

# H3K27ac condition-specific peak files (from peaks/intersect/)
H3K27AC_FILES <- list(
  ctrl = file.path(REPO_ROOT, "peaks/intersect/P60_K27ac_ctrl_intersect.bed"),
  mut  = file.path(REPO_ROOT, "peaks/intersect/P60_K27ac_mut_intersect.bed")
)

# Full-width DiffBind peak BEDs (variable-width, from data/fullpeak/)
# Replace 400bp summit-centered peaks for overlap analysis
FULLPEAK_P12 <- list(
  k27ac_up        = file.path(BASE_DIR, "data/fullpeak/P12_H3K27ac_fullpeak_up.bed"),
  k27ac_down      = file.path(BASE_DIR, "data/fullpeak/P12_H3K27ac_fullpeak_down.bed"),
  k27ac_invariant = file.path(BASE_DIR, "data/fullpeak/P12_H3K27ac_fullpeak_invariant.bed"),
  k27me3_up        = file.path(BASE_DIR, "data/fullpeak/P12_H3K27me3_fullpeak_up.bed"),
  k27me3_down      = file.path(BASE_DIR, "data/fullpeak/P12_H3K27me3_fullpeak_down.bed"),
  k27me3_invariant = file.path(BASE_DIR, "data/fullpeak/P12_H3K27me3_fullpeak_invariant.bed")
)

FULLPEAK_ADULT <- list(
  k27ac_up        = file.path(BASE_DIR, "data/fullpeak/K27ac_fullpeak_up.bed"),
  k27ac_down      = file.path(BASE_DIR, "data/fullpeak/K27ac_fullpeak_down.bed"),
  k27ac_invariant = file.path(BASE_DIR, "data/fullpeak/K27ac_fullpeak_invariant.bed"),
  k27me3_up        = file.path(BASE_DIR, "data/fullpeak/K27me3_fullpeak_up.bed"),
  k27me3_down      = file.path(BASE_DIR, "data/fullpeak/K27me3_fullpeak_down.bed"),
  k27me3_invariant = file.path(BASE_DIR, "data/fullpeak/K27me3_fullpeak_invariant.bed")
)

# DiffBind quantitative differential binding results (4 marks)
DIFFBIND_FILES <- list(
  atac   = file.path(REPO_ROOT, "peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"),
  k27ac  = file.path(REPO_ROOT, "peaks/diffbind/K27ac_diffbind_results_summit_appended_ap.txt"),
  k27me3 = file.path(REPO_ROOT, "peaks/diffbind/K27me3_diffbind_results_summit_appended_ap.txt"),
  k119ub = file.path(REPO_ROOT, "peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
)

# H3K36me2 DiffBind results (MACS2 narrow peaks, 12 samples: 6 ctrl + 6 mut, late timepoint)
DOWNSTREAM_DIR <- file.path(REPO_ROOT, "biomodal/downstream")
H3K36ME2_FILES <- list(
  master = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me2 files/260221_H3K36me2_macs2_narrow_diffbind_withsummits_results copy.txt"),
  up     = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me2 files/diffbind  - using macs2 narrow/allreps_H3K36me2_up.bed"),
  down   = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me2 files/diffbind  - using macs2 narrow/allreps_H3K36me2_down.bed")
)

# H3K36me3 DiffBind results (SEACR stringent peaks, 12 samples: 6 ctrl + 6 mut, late timepoint)
H3K36ME3_FILES <- list(
  master_annotated = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me3 files/260221_seacr_stringent_summits_diffbind_results.txt"),
  sig_all          = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me3 files/All Regions - DiffBind with summits/diffbind_H3K36me3_all_results.txt"),
  sig_pc           = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me3 files/Protein Coding Regions ONLY DiffBind/diffbind_H3K36me3_PC_results.txt"),
  up               = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me3 files/All Regions - DiffBind no summits/all regions H3K36me3 figures/allreps_H3K36me3_up.bed"),
  down             = file.path(DOWNSTREAM_DIR, "peaks/03_2026_H3K36me3 files/All Regions - DiffBind no summits/all regions H3K36me3 figures/allreps_H3K36me3_down.bed")
)

# Hi-C loop annotation files (from mariner pipeline)
LOOP_FILES <- list(
  early = file.path(REPO_ROOT, "peaks/loop_annotation_extended/early/extended_characterized_loops.tsv"),
  # Same 165 early differential loops, with anchor nearest-gene Entrez IDs,
  # loop_distance, logFC and anchor{1,2}_type (columns the extended file lacks)
  early_characterized = file.path(REPO_ROOT, "loops/outputs/250831-early_outputs/merged_loops/characterized_loops.tsv")
)

# Output directory
OUTPUT_DIR <- file.path(BASE_DIR, "plots/visualizations")
TABLES_DIR <- file.path(OUTPUT_DIR, "tables")

# Adult-timepoint key genes (KEY_GENES_P12 is computed from the data after loading)
KEY_GENES <- c("Syt1", "Zbtb20", "Trpm3", "Epha3", "Mcu", "Cntnap2", "Lpp", "Dlgap1", "Arhgap26", "Cdh8")

# Number of top significant genes to label per direction in volcano plots
TOP_N_LABEL <- 10

# Statistical thresholds
Q_THRESHOLD <- 0.05

# Sample metadata (8 samples; -1/-2 suffix = replicate number; all samples batch 3,
# checked against the upstream CSV after loading)
SAMPLES <- data.frame(
  sample_id = c("evoC-Bap1-P12-ctrl-F-1", "evoC-Bap1-P12-ctrl-M-1",
                "evoC-Bap1-P12-mut-F-1",  "evoC-Bap1-P12-mut-M-1",
                "evoC-Bap1-P12-ctrl-F-2", "evoC-Bap1-P12-ctrl-M-2",
                "evoC-Bap1-P12-mut-F-2",  "evoC-Bap1-P12-mut-M-2"),
  condition = c("Control", "Control", "Mutant", "Mutant",
                "Control", "Control", "Mutant", "Mutant"),
  sex = c("Female", "Male", "Female", "Male",
          "Female", "Male", "Female", "Male"),
  batch = rep(3, 8),
  short_name = c("ctrl-F-1", "ctrl-M-1", "mut-F-1", "mut-M-1",
                 "ctrl-F-2", "ctrl-M-2", "mut-F-2", "mut-M-2"),
  stringsAsFactors = FALSE
)

# Color schemes
COLORS <- list(
  condition = c("Control" = "#2166AC", "Mutant" = "#B2182B"),
  sex = c("Female" = "#E377C2", "Male" = "#17BECF"),
  direction = c("Hypermethylated" = "#D7191C", "Hypomethylated" = "#2C7BB6"),
  methylation = c("5mC" = "#E41A1C", "5hmC" = "#377EB8"),
  significant = c("Significant" = "#E41A1C", "Not Significant" = "grey70"),
  mecp2 = c("MeCP2 Up" = "#D95F02", "MeCP2 Down" = "#7570B3", "Not Significant" = "grey70"),
  atac = c("ATAC Up" = "#E6AB02", "ATAC Down" = "#66A61E", "Not Significant" = "grey70"),
  k119ub = c("K119ub Gained" = "#756BB1", "K119ub Lost" = "#74C476",
             "Shared" = "grey70", "Not Significant" = "grey70"),
  h3k27ac = c("H3K27ac Gained" = "#FF7F00", "H3K27ac Lost" = "#1F78B4",
              "Shared" = "grey70", "Not Significant" = "grey70"),
  h3k36me2 = c("H3K36me2 Gained" = "#E6AB02", "H3K36me2 Lost" = "#66A61E",
               "Shared" = "grey70", "Not Significant" = "grey70"),
  h3k36me3 = c("H3K36me3 Gained" = "#D95F02", "H3K36me3 Lost" = "#1B9E77",
               "Shared" = "grey70", "Not Significant" = "grey70"),
  h3k36_combined = c("H3K36me2" = "#E6AB02", "H3K36me3" = "#D95F02", "Both" = "#984EA3")
)

# Chromatin state classification (consistent with annotate_loops_extended.R)
CHROMATIN_STATE_ORDER <- c("Active_Promoter", "Repressed_Promoter", "Bivalent_Promoter",
                           "Polycomb", "Active_Enhancer", "Poised_Enhancer", "Unmarked")

CHROMATIN_STATE_COLORS <- c(
  "Active_Promoter" = "#e41a1c",     # Red - active transcription
  "Repressed_Promoter" = "#756bb1",  # Purple - Polycomb-silenced promoter
  "Bivalent_Promoter" = "#984ea3",   # Magenta - developmental poised
  "Polycomb" = "#4daf4a",            # Green - distal repressive
  "Active_Enhancer" = "#377eb8",     # Blue - active enhancer
  "Poised_Enhancer" = "#ff7f00",     # Orange - primed enhancer
  "Unmarked" = "#999999"              # Gray - no histone mark overlap
)

# TSS threshold for promoter classification
TSS_THRESHOLD <- 2000  # 2kb

# Gencode vM25 annotation used by the modality runs. The TSS-region BED has one
# 400 bp region per gene; its center is the gene's own TSS (gene Start for + strand,
# gene End for - strand).
GENE_ANNOTATION_FILES <- list(
  tss_region = file.path(REPO_ROOT, "biomodal/downstream/modality/mm10/gencode.vM25.mouse.tss_region.annotation.bed.gz")
)

# =============================================================================
# LOAD PACKAGES
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("BIOMODAL DUET evoC DIFFERENTIAL METHYLATION VISUALIZATION\n")
cat("================================================================================\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Base directory:", BASE_DIR, "\n")
cat("Output directory:", OUTPUT_DIR, "\n")
cat("\n")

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
  # Histone mark analysis packages (Section 10)
  library(GenomicRanges)
  library(rtracklayer)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})

# Source multi-format output utility
util_path <- file.path(BASE_DIR, "utils/multi_format_output.R")
source(util_path)

# Create output directories
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)

cat("Packages loaded successfully.\n\n")

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Load DMR BED file with proper column names
load_dmr_bed <- function(filepath) {
  if (!file.exists(filepath)) {
    stop("DMR BED file not found: ", filepath)
  }

  # Read with header (file has header row)
  df <- read.table(filepath, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   fill = TRUE, quote = "")

  # Standardize column names based on number of columns
  base_cols <- c("chr", "start", "end", "num_contexts", "mean_coverage",
                 "mean_mod_group1", "mean_mod_group2", "mod_fold_change",
                 "mod_difference", "test_statistic", "dmr_pvalue", "dmr_qvalue",
                 "annotation")

  if (ncol(df) == 14) {
    colnames(df) <- c(base_cols, "gene")
  } else if (ncol(df) == 13) {
    colnames(df) <- base_cols
    df$gene <- df$annotation  # Use annotation as gene placeholder
  } else {
    stop("Unexpected number of columns (", ncol(df), ") in DMR BED file: ", filepath)
  }

  # Add chr prefix if missing
  if (nrow(df) > 0 && !grepl("^chr", df$chr[1])) {
    df$chr <- paste0("chr", df$chr)
  }

  # Ensure numeric columns are properly typed
  numeric_cols <- c("start", "end", "num_contexts", "mean_coverage",
                    "mean_mod_group1", "mean_mod_group2", "mod_fold_change",
                    "mod_difference", "test_statistic", "dmr_pvalue", "dmr_qvalue")
  for (col in numeric_cols) {
    df[[col]] <- as.numeric(df[[col]])
  }

  # Add significance column
  df$significant <- df$dmr_qvalue < Q_THRESHOLD
  df$direction <- ifelse(df$mod_difference > 0, "Hypermethylated", "Hypomethylated")

  # Handle very small q-values for plotting (cap at 1e-300)
  df$neg_log10_q <- -log10(pmax(df$dmr_qvalue, 1e-300, na.rm = TRUE))
  df$neg_log10_q[is.infinite(df$neg_log10_q)] <- 300

  return(df)
}

#' Create common ggplot theme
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

#' One row per (chr, start, end) for regional DMR BEDs. Rows with the same
#' coordinates must carry the same DMR statistics, or the run stops. The first
#' row of each coordinate set is kept.
dedup_by_coordinates <- function(df, label) {
  stat_cols <- c("num_contexts", "mean_coverage", "mean_mod_group1", "mean_mod_group2",
                 "mod_difference", "dmr_pvalue", "dmr_qvalue")
  n_coords <- nrow(dplyr::distinct(df, chr, start, end))
  n_coords_stats <- nrow(dplyr::distinct(df, chr, start, end, dplyr::across(dplyr::all_of(stat_cols))))
  if (n_coords_stats != n_coords) {
    stop(sprintf("%s: %d coordinate sets have rows with different DMR statistics",
                 label, n_coords_stats - n_coords))
  }
  out <- dplyr::distinct(df, chr, start, end, .keep_all = TRUE)
  cat(sprintf("  %s: %d rows, %d after removing %d duplicate-coordinate rows\n",
              label, nrow(df), nrow(out), nrow(df) - nrow(out)))
  out
}

# =============================================================================
# HISTONE MARK HELPER FUNCTIONS (Section 10)
# =============================================================================

#' Load histone mark peaks from BED file as GRanges
#' @param bed_path Path to BED file
#' @param mark_name Name of the mark (for logging)
#' @return GRanges object
load_chip_peaks <- function(bed_path, mark_name = "ChIP") {
  if (!file.exists(bed_path)) {
    stop(sprintf("%s BED file not found: %s", mark_name, bed_path))
  }

  df <- read.table(bed_path, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
  gr <- GRanges(
    seqnames = df$V1,
    ranges = IRanges(start = df$V2, end = df$V3)
  )

  cat(sprintf("  %s: %d peaks\n", mark_name, length(gr)))
  return(gr)
}

#' Create GRanges from DMR data frame
#' @param dmr_df Data frame with chr, start, end columns
#' @return GRanges object
dmr_to_granges <- function(dmr_df) {
  GRanges(
    seqnames = dmr_df$chr,
    ranges = IRanges(start = dmr_df$start, end = dmr_df$end),
    gene = dmr_df$gene,
    mod_difference = dmr_df$mod_difference,
    dmr_qvalue = dmr_df$dmr_qvalue,
    significant = dmr_df$significant,
    direction = dmr_df$direction
  )
}

#' Compute histone mark overlaps for DMR GRanges
#' @param dmr_gr GRanges with DMR coordinates
#' @param chip_peaks List of GRanges for each histone mark
#' @return data.frame with overlap columns
compute_chip_overlaps <- function(dmr_gr, chip_peaks) {
  overlaps <- data.frame(
    CTCF_overlap = countOverlaps(dmr_gr, chip_peaks$ctcf) > 0,
    H3K27ac_overlap = countOverlaps(dmr_gr, chip_peaks$h3k27ac) > 0,
    H3K27me3_overlap = countOverlaps(dmr_gr, chip_peaks$h3k27me3) > 0,
    H3K4me1_overlap = countOverlaps(dmr_gr, chip_peaks$h3k4me1) > 0,
    H3K4me3_overlap = countOverlaps(dmr_gr, chip_peaks$h3k4me3) > 0,
    Bivalent_overlap = countOverlaps(dmr_gr, chip_peaks$bivalent) > 0
  )
  return(overlaps)
}

#' Load DiffBind results with flexible column schema
#' Handles both summit-appended format (Summit_Chr/Summit_Start/Summit_End)
#' and raw DiffBind format (seqnames/start/end) as used by H3K36me2/me3 files.
#' @param filepath Path to DiffBind TSV
#' @param mark_name Display name for logging
#' @param fdr_threshold FDR threshold for significance counts
#' @return data.frame with standardized columns: Chr, Start, End, Fold, FDR, p.value
load_diffbind_flex <- function(filepath, mark_name = "Mark", fdr_threshold = 0.05) {
  stopifnot(file.exists(filepath))
  df <- read.table(filepath, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   quote = "", fill = TRUE)

  # Detect schema and standardize coordinate columns
  if ("Summit_Chr" %in% colnames(df)) {
    df$Chr <- df$Summit_Chr
    df$Start <- df$Summit_Start
    df$End <- df$Summit_End
  } else if ("seqnames" %in% colnames(df)) {
    df$Chr <- df$seqnames
    df$Start <- df$start
    df$End <- df$end
  } else if ("Chr" %in% colnames(df)) {
    # Already standard
  } else {
    stop(sprintf("Unrecognized DiffBind column schema in %s. Expected Summit_Chr, seqnames, or Chr.", filepath))
  }

  # Normalize p-value column name (some files use p-value with hyphen)
  if ("p.value" %in% colnames(df)) {
    # already correct
  } else if ("p-value" %in% colnames(df)) {
    df$p.value <- df[["p-value"]]
  }

  # Validate required columns
  required <- c("Chr", "Start", "End", "Fold", "FDR")
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    stop(sprintf("Missing required columns in %s: %s", filepath, paste(missing, collapse = ", ")))
  }

  n_up   <- sum(df$FDR < fdr_threshold & df$Fold > 0, na.rm = TRUE)
  n_down <- sum(df$FDR < fdr_threshold & df$Fold < 0, na.rm = TRUE)
  cat(sprintf("  %s: %d peaks (%d sig up, %d sig down at FDR<%.2f)\n",
              mark_name, nrow(df), n_up, n_down, fdr_threshold))
  df
}

#' Classify chromatin state using 7-category priority system
#'
#' Priority order (consistent with annotate_loops_extended.R):
#'   1. Active_Promoter:    H3K4me3+ AND NOT H3K27me3 AND <=2kb from TSS
#'   2. Repressed_Promoter: H3K27me3+ AND NOT H3K27ac AND <=2kb from TSS
#'   3. Bivalent_Promoter:  K4me3+K27me3 overlap (pre-computed)
#'   4. Polycomb:           H3K27me3+ AND >2kb from TSS
#'   5. Active_Enhancer:    H3K27ac+ AND >2kb from TSS
#'   6. Poised_Enhancer:    H3K4me1+ AND NOT H3K27ac AND NOT H3K27me3 AND >2kb
#'   7. Other:              Default (no marks)
#'
#' @param overlaps data.frame with overlap columns
#' @param distance_to_tss Numeric vector of distances to nearest TSS
#' @param tss_threshold Distance threshold for promoter (default 2000bp)
#' @return Character vector with chromatin state classifications
classify_chromatin_state <- function(overlaps, distance_to_tss, tss_threshold = 2000) {
  n <- nrow(overlaps)
  chromatin_state <- rep("Unmarked", n)

  # Extract overlap columns
  h3k27ac <- overlaps$H3K27ac_overlap
  h3k27me3 <- overlaps$H3K27me3_overlap
  h3k4me1 <- overlaps$H3K4me1_overlap
  h3k4me3 <- overlaps$H3K4me3_overlap
  bivalent <- overlaps$Bivalent_overlap

  # 1. Active_Promoter: H3K4me3+ AND NOT H3K27me3 AND <=2kb from TSS
  is_active_promoter <- h3k4me3 & !h3k27me3 &
    !is.na(distance_to_tss) & distance_to_tss <= tss_threshold
  chromatin_state[is_active_promoter] <- "Active_Promoter"

  # 2. Repressed_Promoter: H3K27me3+ AND NOT H3K27ac AND <=2kb from TSS
  is_repressed_promoter <- !is_active_promoter &
    h3k27me3 & !h3k27ac &
    !is.na(distance_to_tss) & distance_to_tss <= tss_threshold
  chromatin_state[is_repressed_promoter] <- "Repressed_Promoter"

  # 3. Bivalent_Promoter: K4me3+K27me3 overlap (pre-computed)
  is_bivalent <- !is_active_promoter & !is_repressed_promoter & bivalent
  chromatin_state[is_bivalent] <- "Bivalent_Promoter"

  # 4. Polycomb: H3K27me3+ AND >2kb from TSS
  is_polycomb <- !is_active_promoter & !is_repressed_promoter & !is_bivalent &
    h3k27me3 & (is.na(distance_to_tss) | distance_to_tss > tss_threshold)
  chromatin_state[is_polycomb] <- "Polycomb"

  # 5. Active_Enhancer: H3K27ac+ AND >2kb from TSS
  is_active_enhancer <- !is_active_promoter & !is_repressed_promoter &
    !is_bivalent & !is_polycomb &
    h3k27ac & (is.na(distance_to_tss) | distance_to_tss > tss_threshold)
  chromatin_state[is_active_enhancer] <- "Active_Enhancer"

  # 6. Poised_Enhancer: H3K4me1+ AND NOT H3K27ac AND NOT H3K27me3 AND >2kb
  is_poised_enhancer <- !is_active_promoter & !is_repressed_promoter &
    !is_bivalent & !is_polycomb & !is_active_enhancer &
    h3k4me1 & !h3k27ac & !h3k27me3 &
    (is.na(distance_to_tss) | distance_to_tss > tss_threshold)
  chromatin_state[is_poised_enhancer] <- "Poised_Enhancer"

  # 7. Unmarked: Default (no histone marks)
  return(factor(chromatin_state, levels = CHROMATIN_STATE_ORDER))
}

#' Promoter and gene-body windows for gene-body DMR rows.
#' Promoter window = the gene's own TSS +/- TSS_THRESHOLD.
#' Body window = the rest of the gene interval beyond TSS + TSS_THRESHOLD
#' (NA when the gene is shorter than that).
#' Each DMR row (gene, chr, start, end) must match exactly one TSS-region row
#' with the same Name and chromosome whose center equals start or end.
#' @return data.frame with one row per input row: tss, strand, promoter/body coords
build_gene_body_windows <- function(dmr_df) {
  stopifnot(file.exists(GENE_ANNOTATION_FILES$tss_region))
  tss <- read.table(gzfile(GENE_ANNOTATION_FILES$tss_region), header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, quote = "")
  # Gencode has same-name entries that share one TSS (e.g. Gm28040, Zfp91);
  # identical (gene, chr, tss) rows are collapsed to one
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

#' Overlap flags (same columns as compute_chip_overlaps) for a set of windows;
#' rows with has_window == FALSE get FALSE for every mark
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

#' 7-state chromatin classification for gene-body DMRs using two windows:
#' promoter states from marks in the gene's own TSS +/- TSS_THRESHOLD window,
#' distal states from marks in the remaining gene body. Same priority order and
#' mark rules as classify_chromatin_state().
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

#' Add promoter_/body_ overlap columns, window coordinates and chromatin_state
#' to gene-body DMR rows (two-window classification)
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
# regioneReloaded BUG FIX: chooseHclustMet crashes with <=2 rows
# =============================================================================

#' Patch regioneReloaded::chooseHclustMet for small matrices
#'
#' chooseHclustMet computes cophenetic correlation to pick the best hclust method.
#' With <=2 rows, dist() returns a single value, cor() returns NA (undefined for
#' n=1), and which(NA == max(NA)) yields integer(0), crashing the [[ indexer.
#' This patch short-circuits to use the first specified method when nrow <= 2.
#'
#' Call this AFTER library(regioneReloaded) in permutation sections (34-36).
patch_chooseHclustMet <- function() {
  safe_fn <- function(GM, scale = TRUE, vecMet = NULL, distHC = "euclidean") {
    if (scale == TRUE) GM <- scale(GM)
    if (is.null(vecMet)) {
      vecMet <- c("complete", "average", "single", "ward.D2",
                   "median", "centroid", "mcquitty")
    }
    mat_dist <- stats::dist(x = GM, method = distHC)

    # With <=2 rows, cophenetic correlation is undefined (single distance value).
    # Just use the first specified method directly.
    if (nrow(GM) <= 2) {
      model <- stats::hclust(d = mat_dist, method = vecMet[1])
      methods::show(paste0("method for hclustering (<=2 elements, skipping cophenetic): ", vecMet[1]))
      return(model)
    }

    # Original logic for >2 rows
    resMetList <- lapply(seq_along(vecMet), FUN = function(i, mat_dist, vecMet) {
      stats::hclust(d = mat_dist, method = vecMet[[i]])
    }, mat_dist, vecMet)
    names(resMetList) <- vecMet
    resMetVec <- unlist(lapply(seq_along(resMetList), FUN = function(i, mat_dist, resMetList) {
      stats::cor(x = mat_dist, stats::cophenetic(resMetList[[i]]))
    }, mat_dist, resMetList))
    names(resMetVec) <- vecMet
    name_model <- vecMet[which(resMetVec == max(resMetVec))]
    if (length(name_model) > 1) name_model <- name_model[1]
    model <- resMetList[[name_model]]
    methods::show(paste0("method selected for hclustering: ", name_model))
    methods::show(resMetVec)
    return(model)
  }
  assignInNamespace("chooseHclustMet", safe_fn, ns = "regioneReloaded")
  cat("  Patched regioneReloaded::chooseHclustMet for small-matrix safety.\n")
}

# =============================================================================
# LOAD DATA
# =============================================================================

cat("================================================================================\n")
cat("LOADING DATA\n")
cat("================================================================================\n\n")

# Load gene body DMR data (deduplicate: one row per gene, lowest q-value wins)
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

# Load BioQC JSON
cat("Loading Biological QC data...\n")
bioqc <- fromJSON(DATA_PATHS$bioqc_json)
cat("  Loaded QC data successfully\n")

# Load upstream summary
cat("Loading upstream sequencing metrics...\n")
if (!file.exists(DATA_PATHS$upstream_csv)) {
  stop("Upstream summary CSV not found: ", DATA_PATHS$upstream_csv)
}
upstream <- read.csv(DATA_PATHS$upstream_csv, stringsAsFactors = FALSE)
if (!setequal(upstream$sample_id, SAMPLES$sample_id)) {
  stop("Upstream CSV sample_id values do not match SAMPLES$sample_id: ",
       paste(setdiff(union(upstream$sample_id, SAMPLES$sample_id),
                     intersect(upstream$sample_id, SAMPLES$sample_id)), collapse = ", "))
}
upstream_batch <- upstream$batch[match(SAMPLES$sample_id, upstream$sample_id)]
if (!all(upstream_batch == SAMPLES$batch)) {
  stop("SAMPLES$batch does not match the upstream CSV batch column")
}
cat(sprintf("  Loaded %d samples\n", nrow(upstream)))

# Load other region DMRs for comparison
cat("\nLoading regional DMR data for comparison...\n")
# Gene bodies: mc_dmr (one row per gene). Other regions: one row per coordinate set.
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

cat("\nData loading complete.\n\n")

# =============================================================================
# DOMINANT DIRECTION DETECTION (data-driven)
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

cat(sprintf("Dominant pattern: mC %s (%d vs %d), hmC %s (%d vs %d)\n",
            MC_DIR_WORD, MC_N_HYPO, MC_N_HYPER, HMC_DIR_WORD, HMC_N_HYPO, HMC_N_HYPER))
cat(sprintf("Coordinated pattern: %s\n\n", COORD_TEXT_LABEL))

# =============================================================================
# DIRECTION GENE SETS AND P12 KEY GENES (data-driven)
# =============================================================================

#' Join significant mC and hmC gene-body DMRs on gene (genes significant in both)
#' @return data.frame with gene, mc_diff, mc_q, hmc_diff, hmc_q, combined_effect,
#'   combined_neg_log10_q (-log10(mc_q) + -log10(hmc_q))
join_significant_mc_hmc <- function(mc_df, hmc_df) {
  mc_sig  <- mc_df %>% dplyr::filter(significant) %>%
    dplyr::select(gene, mc_diff = mod_difference, mc_q = dmr_qvalue)
  hmc_sig <- hmc_df %>% dplyr::filter(significant) %>%
    dplyr::select(gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue)
  dplyr::inner_join(mc_sig, hmc_sig, by = "gene") %>%
    dplyr::mutate(combined_effect = abs(mc_diff) + abs(hmc_diff),
                  combined_neg_log10_q = -log10(mc_q) - log10(hmc_q))
}

#' Six gene sets by DMR direction (q < Q_THRESHOLD). Names describe the data:
#'   mc_hypo, mc_hyper, hmc_hyper, hmc_hypo,
#'   coord_dominant = sig in both with signs COORD_MC_SIGN / COORD_HMC_SIGN,
#'   coord_opposite = sig in both with the reverse of both signs.
#' @return named list of character vectors of gene symbols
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

DIRECTION_GENE_SETS <- build_direction_gene_sets(mc_dmr, hmc_dmr)
cat("Direction gene sets:\n")
for (set_name in names(DIRECTION_GENE_SETS)) {
  cat(sprintf("  %-15s %d genes\n", set_name, length(DIRECTION_GENE_SETS[[set_name]])))
}

# P12 key genes: top N coord_dominant genes by combined_neg_log10_q
# (-log10(mC q) + -log10(hmC q))
N_KEY_GENES_P12 <- 10
key_gene_ranking <- join_significant_mc_hmc(mc_dmr, hmc_dmr) %>%
  dplyr::filter(gene %in% DIRECTION_GENE_SETS$coord_dominant)
stopifnot(all(is.finite(key_gene_ranking$combined_neg_log10_q)))
KEY_GENES_P12 <- key_gene_ranking %>%
  dplyr::arrange(dplyr::desc(combined_neg_log10_q)) %>%
  head(N_KEY_GENES_P12) %>%
  dplyr::pull(gene)
stopifnot(length(KEY_GENES_P12) == N_KEY_GENES_P12)
cat(sprintf("KEY_GENES_P12 (top %d %s by -log10(mC q) + -log10(hmC q)): %s\n\n",
            N_KEY_GENES_P12, COORD_ARROW_LABEL, paste(KEY_GENES_P12, collapse = ", ")))
