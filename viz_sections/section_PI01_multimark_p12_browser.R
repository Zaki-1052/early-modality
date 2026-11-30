# viz_sections/section_PI01_multimark_p12_browser.R
# PI analysis request #1: multi-mark genome browser plots at P12
#
# 7 marks (5mC, 5hmC, RNA-seq, H3K27ac, H3K27me3, H3K4me3, H2AK119ub)
# at 3 loci (Syt1, Tenm4, Pawr). H3K36me3 omitted (no P12 data).
# H3K4me3 is ctrl only (no P12 mutant).
#
# Run from the repo root:
#   Rscript viz_sections/section_PI01_multimark_p12_browser.R

source("viz_sections/_shared_config.R")

cat("================================================================================\n")
cat("PI ITEM 1: MULTI-MARK P12 GENOME BROWSER LOCUS VIEWS\n")
cat("================================================================================\n\n")

suppressPackageStartupMessages({
  library(Gviz)
  library(AnnotationDbi)
  library(grid)
})

# =============================================================================
# CONFIGURATION
# =============================================================================

SECTION_OUTPUT_DIR <- file.path(BASE_DIR, "plots/visualizations/PI01_multimark_p12")
dir.create(SECTION_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

PI01_GENES <- c("Syt1", "Tenm4", "Pawr")
EXTEND_BP <- 50000

# --- Methylation BigWig paths (per-CpG merged, sparse) ----------------------
MC_BW  <- list(ctrl = file.path(BASE_DIR, "bw/merged_percpg/CG_mc_ctrl.bw"),
               mut  = file.path(BASE_DIR, "bw/merged_percpg/CG_mc_mut.bw"))
HMC_BW <- list(ctrl = file.path(BASE_DIR, "bw/merged_percpg/CG_hmc_ctrl.bw"),
               mut  = file.path(BASE_DIR, "bw/merged_percpg/CG_hmc_mut.bw"))

# --- ChIP/RNA BigWig paths (merged, continuous coverage) ---------------------
H3K27AC_BW   <- list(ctrl = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27ac_P12_ctrl.bw"),
                     mut  = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27ac_P12_mut.bw"))
H3K27ME3_BW  <- list(ctrl = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27me3_P12_ctrl.bw"),
                     mut  = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K27me3_P12_mut.bw"))
H3K4ME3_BW   <- list(ctrl = file.path(BASE_DIR, "hpc/outputs/p12_merged/H3K4me3_P12_ctrl.bw"))
H2AK119UB_BW <- list(ctrl = file.path(BASE_DIR, "hpc/outputs/k119ub/H2AK119ub_P12_ctrl.bw"),
                     mut  = file.path(BASE_DIR, "hpc/outputs/k119ub/H2AK119ub_P12_mut.bw"))
RNASEQ_BW    <- list(ctrl = file.path(BASE_DIR, "hpc/outputs/p12_merged/RNA_P12_ctrl.bw"),
                     mut  = file.path(BASE_DIR, "hpc/outputs/p12_merged/RNA_P12_mut.bw"))

# --- Track colors ------------------------------------------------------------
COL_CTRL <- "#2166AC"
COL_MUT  <- "#B2182B"
COL_GENE <- "#08306B"

MARK_BG <- list(
  mc        = "#8C510A",
  hmc       = "#01665E",
  rnaseq    = "#984EA3",
  h3k27ac   = "#FF7F00",
  h3k27me3  = "#4DAF4A",
  h3k4me3   = "#E41A1C",
  h2ak119ub = "#756BB1"
)


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

get_gene_region <- function(gene_symbol, extend_bp = EXTEND_BP) {
  txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
  entrez <- AnnotationDbi::mapIds(
    org.Mm.eg.db, keys = gene_symbol,
    column = "ENTREZID", keytype = "SYMBOL")
  stopifnot(!is.na(entrez))

  all_genes <- suppressMessages(genes(txdb))
  gene_gr <- all_genes[names(all_genes) == entrez]
  stopifnot(length(gene_gr) == 1)

  extended <- gene_gr
  start(extended) <- max(1, start(gene_gr) - extend_bp)
  end(extended)   <- end(gene_gr) + extend_bp

  mcols(extended)$symbol     <- gene_symbol
  mcols(extended)$gene_start <- start(gene_gr)
  mcols(extended)$gene_end   <- end(gene_gr)
  return(extended)
}


#' CpG-site-weighted bin average for sparse per-CpG methylation bigwigs.
#' viewSums(weighted) / viewSums(count) gives the mean fraction across CpG sites
#' in each bin, which is the correct average for data stored at CpG positions only.
average_bigwigs_in_region <- function(bw_paths, region_gr, bin_size = NULL) {
  chr <- as.character(seqnames(region_gr)[1])
  region_start <- start(region_gr)
  region_end   <- end(region_gr)
  region_width <- width(region_gr)

  if (is.null(bin_size)) bin_size <- max(50, round(region_width / 1000))

  bin_starts <- seq(region_start, region_end - bin_size, by = bin_size)
  bins_gr <- GRanges(seqnames = chr,
                     ranges = IRanges(start = bin_starts, width = bin_size))

  valid_paths <- bw_paths[file.exists(bw_paths)]
  if (length(valid_paths) == 0) {
    stop("No BigWig files found. Paths checked:\n",
         paste(" ", bw_paths, collapse = "\n"))
  }

  score_matrix <- sapply(valid_paths, function(path) {
    bw <- rtracklayer::import.bw(path, which = region_gr)
    if (length(bw) == 0) return(rep(NA_real_, length(bins_gr)))

    weighted_cov <- coverage(bw, weight = "score")
    count_cov    <- coverage(bw)
    if (!chr %in% names(weighted_cov)) return(rep(NA_real_, length(bins_gr)))

    v_weighted <- Views(weighted_cov[[chr]], ranges(bins_gr))
    v_count    <- Views(count_cov[[chr]], ranges(bins_gr))

    sum_scores <- as.numeric(viewSums(v_weighted))
    num_cpgs   <- as.numeric(viewSums(v_count))

    ifelse(num_cpgs > 0, sum_scores / num_cpgs, NA_real_)
  })

  if (is.matrix(score_matrix)) {
    bins_gr$score <- rowMeans(score_matrix, na.rm = TRUE)
  } else {
    bins_gr$score <- score_matrix
  }
  bins_gr$score[is.na(bins_gr$score)] <- 0
  return(bins_gr)
}


#' Import a merged BigWig with continuous coverage (ChIP, RNA-seq).
#' viewMeans is the correct summary for dense signal tracks.
import_chip_bigwig <- function(bw_path, region_gr, bin_size = NULL) {
  chr <- as.character(seqnames(region_gr)[1])
  region_width <- width(region_gr)
  if (is.null(bin_size)) bin_size <- max(50, round(region_width / 1000))

  bin_starts <- seq(start(region_gr), end(region_gr) - bin_size, by = bin_size)
  bins_gr <- GRanges(seqnames = chr,
                     ranges = IRanges(start = bin_starts, width = bin_size))

  bw <- rtracklayer::import.bw(bw_path, which = region_gr)
  if (length(bw) == 0) { bins_gr$score <- 0; return(bins_gr) }

  cov <- coverage(bw, weight = "score")
  if (!chr %in% names(cov)) { bins_gr$score <- 0; return(bins_gr) }

  bins_gr$score <- as.numeric(viewMeans(Views(cov[[chr]], ranges(bins_gr))))
  bins_gr$score[is.na(bins_gr$score)] <- 0
  return(bins_gr)
}


# =============================================================================
# VERIFY BIGWIG FILES
# =============================================================================

cat("Verifying BigWig files...\n")

all_bw_paths <- c(
  MC_BW$ctrl, MC_BW$mut, HMC_BW$ctrl, HMC_BW$mut,
  H3K27AC_BW$ctrl, H3K27AC_BW$mut,
  H3K27ME3_BW$ctrl, H3K27ME3_BW$mut,
  H3K4ME3_BW$ctrl,
  H2AK119UB_BW$ctrl, H2AK119UB_BW$mut,
  RNASEQ_BW$ctrl, RNASEQ_BW$mut
)

missing <- all_bw_paths[!file.exists(all_bw_paths)]
if (length(missing) > 0) {
  stop("Missing BigWig files:\n", paste(" ", missing, collapse = "\n"))
}
cat(sprintf("  All %d BigWig files verified\n", length(all_bw_paths)))


# =============================================================================
# PLOTTING
# =============================================================================

plot_p12_multimark <- function(gene_symbol) {
  cat(sprintf("\n--- %s ---\n", gene_symbol))

  region_gr <- get_gene_region(gene_symbol)
  chr <- as.character(seqnames(region_gr)[1])
  view_start <- start(region_gr)
  view_end   <- end(region_gr)
  cat(sprintf("  Region: %s:%s-%s (%s kb)\n",
              chr, format(view_start, big.mark = ","),
              format(view_end, big.mark = ","),
              round(width(region_gr) / 1000)))

  # --- Import methylation bigwigs (CpG-weighted) ---
  cat("  Importing methylation...\n")
  mc_ctrl  <- average_bigwigs_in_region(MC_BW$ctrl, region_gr)
  mc_mut   <- average_bigwigs_in_region(MC_BW$mut, region_gr)
  hmc_ctrl <- average_bigwigs_in_region(HMC_BW$ctrl, region_gr)
  hmc_mut  <- average_bigwigs_in_region(HMC_BW$mut, region_gr)

  mc_ctrl$score  <- mc_ctrl$score * 100
  mc_mut$score   <- mc_mut$score * 100
  hmc_ctrl$score <- hmc_ctrl$score * 100
  hmc_mut$score  <- hmc_mut$score * 100

  # --- Import ChIP/RNA bigwigs (continuous coverage) ---
  cat("  Importing ChIP/RNA...\n")
  rna_ctrl    <- import_chip_bigwig(RNASEQ_BW$ctrl, region_gr)
  rna_mut     <- import_chip_bigwig(RNASEQ_BW$mut, region_gr)
  k27ac_ctrl  <- import_chip_bigwig(H3K27AC_BW$ctrl, region_gr)
  k27ac_mut   <- import_chip_bigwig(H3K27AC_BW$mut, region_gr)
  k27me3_ctrl <- import_chip_bigwig(H3K27ME3_BW$ctrl, region_gr)
  k27me3_mut  <- import_chip_bigwig(H3K27ME3_BW$mut, region_gr)
  k4me3_ctrl  <- import_chip_bigwig(H3K4ME3_BW$ctrl, region_gr)
  k119ub_ctrl <- import_chip_bigwig(H2AK119UB_BW$ctrl, region_gr)
  k119ub_mut  <- import_chip_bigwig(H2AK119UB_BW$mut, region_gr)

  # --- Shared y-axis limits per mark ---
  mc_ylim  <- c(0, max(100, max(c(mc_ctrl$score, mc_mut$score), na.rm = TRUE)))
  hmc_ylim <- c(0, max(50, max(c(hmc_ctrl$score, hmc_mut$score), na.rm = TRUE)))

  chip_ylim <- function(...) {
    vals <- c(...)
    ymax <- max(vals, na.rm = TRUE) * 1.05
    if (ymax == 0) ymax <- 1
    c(0, ymax)
  }

  rna_ylim    <- chip_ylim(rna_ctrl$score, rna_mut$score)
  k27ac_ylim  <- chip_ylim(k27ac_ctrl$score, k27ac_mut$score)
  k27me3_ylim <- chip_ylim(k27me3_ctrl$score, k27me3_mut$score)
  k4me3_ylim  <- chip_ylim(k4me3_ctrl$score)
  k119ub_ylim <- chip_ylim(k119ub_ctrl$score, k119ub_mut$score)

  # --- Build tracks ---
  cat("  Building tracks...\n")
  track_list <- list()
  sizes <- c()

  make_track <- function(gr, name, fill_col, bg_col, ylim) {
    DataTrack(
      range = gr, genome = "mm10", type = "histogram",
      name = name,
      fill.histogram = fill_col, col.histogram = fill_col,
      ylim = ylim,
      background.title = bg_col,
      col.title = "white", cex.title = 0.7
    )
  }

  # Genome axis
  track_list$axis <- GenomeAxisTrack(name = "Position")
  sizes <- c(sizes, 0.5)

  # Gene model
  txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
  track_list$gene <- GeneRegionTrack(
    txdb, genome = "mm10", chromosome = chr,
    name = gene_symbol,
    transcriptAnnotation = "symbol", stacking = "dense",
    col = COL_GENE, fill = COL_GENE,
    fontcolor.group = COL_GENE,
    background.title = COL_GENE,
    col.title = "white", cex.title = 0.8
  )
  sizes <- c(sizes, 1.2)

  # 5mC
  track_list$mc_ctrl <- make_track(mc_ctrl, "5mC\nControl", COL_CTRL, MARK_BG$mc, mc_ylim)
  track_list$mc_mut  <- make_track(mc_mut,  "5mC\nMutant",  COL_MUT,  MARK_BG$mc, mc_ylim)
  sizes <- c(sizes, 1.2, 1.2)

  # 5hmC
  track_list$hmc_ctrl <- make_track(hmc_ctrl, "5hmC\nControl", COL_CTRL, MARK_BG$hmc, hmc_ylim)
  track_list$hmc_mut  <- make_track(hmc_mut,  "5hmC\nMutant",  COL_MUT,  MARK_BG$hmc, hmc_ylim)
  sizes <- c(sizes, 1.2, 1.2)

  # RNA-seq
  track_list$rna_ctrl <- make_track(rna_ctrl, "RNA-seq\nControl", COL_CTRL, MARK_BG$rnaseq, rna_ylim)
  track_list$rna_mut  <- make_track(rna_mut,  "RNA-seq\nMutant",  COL_MUT,  MARK_BG$rnaseq, rna_ylim)
  sizes <- c(sizes, 1.0, 1.0)

  # H3K27ac
  track_list$k27ac_ctrl <- make_track(k27ac_ctrl, "H3K27ac\nControl", COL_CTRL, MARK_BG$h3k27ac, k27ac_ylim)
  track_list$k27ac_mut  <- make_track(k27ac_mut,  "H3K27ac\nMutant",  COL_MUT,  MARK_BG$h3k27ac, k27ac_ylim)
  sizes <- c(sizes, 1.0, 1.0)

  # H3K27me3
  track_list$k27me3_ctrl <- make_track(k27me3_ctrl, "H3K27me3\nControl", COL_CTRL, MARK_BG$h3k27me3, k27me3_ylim)
  track_list$k27me3_mut  <- make_track(k27me3_mut,  "H3K27me3\nMutant",  COL_MUT,  MARK_BG$h3k27me3, k27me3_ylim)
  sizes <- c(sizes, 1.0, 1.0)

  # H3K4me3 (ctrl only)
  track_list$k4me3_ctrl <- make_track(k4me3_ctrl, "H3K4me3\nControl", COL_CTRL, MARK_BG$h3k4me3, k4me3_ylim)
  sizes <- c(sizes, 1.0)

  # H2AK119ub
  track_list$k119ub_ctrl <- make_track(k119ub_ctrl, "H2AK119ub\nControl", COL_CTRL, MARK_BG$h2ak119ub, k119ub_ylim)
  track_list$k119ub_mut  <- make_track(k119ub_mut,  "H2AK119ub\nMutant",  COL_MUT,  MARK_BG$h2ak119ub, k119ub_ylim)
  sizes <- c(sizes, 1.0, 1.0)

  # --- Render ---
  cat("  Rendering...\n")
  fig_height <- sum(sizes) * 0.7 + 1
  fig_width  <- 14
  file_base <- file.path(SECTION_OUTPUT_DIR,
                         sprintf("%s_p12_multimark", gene_symbol))

  render_plot <- function() {
    plotTracks(
      track_list,
      chromosome = chr,
      from = view_start,
      to = view_end,
      sizes = sizes,
      main = sprintf("%s — P12 Multi-Mark Profile", gene_symbol),
      cex.main = 1.0,
      title.width = 1.6,
      col.axis = "black",
      fontsize = 12
    )
  }

  pdf(NULL, width = fig_width, height = fig_height)
  tryCatch({
    render_plot()
    plot_grob <- grid.grab()
  }, finally = dev.off())

  pdf(paste0(file_base, ".pdf"), width = fig_width, height = fig_height)
  tryCatch({ grid.newpage(); grid.draw(plot_grob) }, finally = dev.off())

  svglite::svglite(paste0(file_base, ".svg"), width = fig_width, height = fig_height)
  tryCatch({ grid.newpage(); grid.draw(plot_grob) }, finally = dev.off())

  jpeg(paste0(file_base, ".jpg"),
       width = fig_width * 300, height = fig_height * 300,
       res = 300, quality = 95)
  tryCatch({ grid.newpage(); grid.draw(plot_grob) }, finally = dev.off())

  cat(sprintf("  Saved: %s.{pdf,svg,jpg}\n", basename(file_base)))
}


# =============================================================================
# MAIN
# =============================================================================

for (gene in PI01_GENES) {
  plot_p12_multimark(gene)
}

cat("\n================================================================================\n")
cat("PI ITEM 1: COMPLETE\n")
cat(sprintf("Output: %s/\n", SECTION_OUTPUT_DIR))
cat("================================================================================\n")
