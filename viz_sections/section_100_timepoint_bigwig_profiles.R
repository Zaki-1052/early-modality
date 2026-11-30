# viz_sections/section_100_timepoint_bigwig_profiles.R
# Section 100: Pairwise Timepoint Comparisons (Multi-Mark BigWig Profiles)
#
# PI analysis request #2. Compares P12 vs Adult signal for each chromatin/
# expression mark in both control and mutant genotypes.
#
# Part A: genome-wide quantitative signal extraction at gene bodies or
#         promoters, with scatter, violin, delta-delta, and developmental
#         change plots per mark, plus cross-mark summary panels.
# Part B: Gviz locus browser views at key genes, showing P12 and Adult
#         tracks per mark (compact: 4 core marks; full: all 7 marks).
#
# Input: merged bigwigs at both timepoints (P12_BIGWIGS, P12_METHYLATION_BIGWIGS,
#        HISTONE_BIGWIGS, METHYLATION_BIGWIGS from _shared_config.R),
#        mc_dmr gene coordinates, H2AK119ub DiffBind peaks from data/PI/dev/.
# Output: plots/visualizations/100_timepoint_profiles/, tables/100_*.tsv
#
# Usage:
#   Rscript viz_sections/section_100_timepoint_bigwig_profiles.R
#   Rscript viz_sections/section_100_timepoint_bigwig_profiles.R H3K27ac

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(Gviz)
  library(grid)
})

select    <- dplyr::select
filter    <- dplyr::filter
slice_min <- dplyr::slice_min

cat("================================================================================\n")
cat("SECTION 100: PAIRWISE TIMEPOINT COMPARISONS (P12 vs ADULT)\n")
cat("================================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

SEC100_DIR <- file.path(OUTPUT_DIR, "100_timepoint_profiles")
LOCUS_DIR  <- file.path(SEC100_DIR, "locus_views")
CACHE_DIR  <- file.path(SEC100_DIR, ".cache")
dir.create(SEC100_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOCUS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

# CLI argument: optional single mark to run
cli_args <- commandArgs(trailingOnly = TRUE)
SINGLE_MARK <- if (length(cli_args) > 0) cli_args[1] else NULL

# Mark configuration table
MARK_CONFIG <- list(
  H3K27ac = list(
    display_name = "H3K27ac",
    p12  = list(ctrl = P12_BIGWIGS$k27ac_ctrl,  mut = P12_BIGWIGS$k27ac_mut),
    adult = list(ctrl = HISTONE_BIGWIGS$k27ac_ctrl, mut = HISTONE_BIGWIGS$k27ac_mut),
    signal_type = "chip",
    color = "#FF7F00",
    feature_set = "promoter",
    ctrl_only = FALSE
  ),
  H3K27me3 = list(
    display_name = "H3K27me3",
    p12  = list(ctrl = P12_BIGWIGS$k27me3_ctrl, mut = P12_BIGWIGS$k27me3_mut),
    adult = list(ctrl = HISTONE_BIGWIGS$k27me3_ctrl, mut = HISTONE_BIGWIGS$k27me3_mut),
    signal_type = "chip",
    color = "#4DAF4A",
    feature_set = "gene_body",
    ctrl_only = FALSE
  ),
  H2AK119ub = list(
    display_name = "H2AK119ub",
    p12  = list(ctrl = P12_BIGWIGS$k119ub_ctrl, mut = P12_BIGWIGS$k119ub_mut),
    adult = list(ctrl = HISTONE_BIGWIGS$k119ub_ctrl, mut = HISTONE_BIGWIGS$k119ub_mut),
    signal_type = "chip",
    color = "#756BB1",
    feature_set = "gene_body",
    ctrl_only = FALSE
  ),
  RNA = list(
    display_name = "RNA-seq",
    p12  = list(ctrl = P12_BIGWIGS$rna_ctrl, mut = P12_BIGWIGS$rna_mut),
    adult = list(ctrl = HISTONE_BIGWIGS$rna_ctrl, mut = HISTONE_BIGWIGS$rna_mut),
    signal_type = "chip",
    color = "#984EA3",
    feature_set = "gene_body",
    ctrl_only = FALSE
  ),
  CG_5mC = list(
    display_name = "CG 5mC",
    p12  = list(ctrl = P12_METHYLATION_BIGWIGS$cg_mc_ctrl,
                mut = P12_METHYLATION_BIGWIGS$cg_mc_mut),
    adult = list(ctrl = METHYLATION_BIGWIGS$cg_mc_ctrl,
                 mut = METHYLATION_BIGWIGS$cg_mc_mut),
    signal_type = "methylation",
    color = "#E41A1C",
    feature_set = "gene_body",
    ctrl_only = FALSE
  ),
  CG_5hmC = list(
    display_name = "CG 5hmC",
    p12  = list(ctrl = P12_METHYLATION_BIGWIGS$cg_hmc_ctrl,
                mut = P12_METHYLATION_BIGWIGS$cg_hmc_mut),
    adult = list(ctrl = METHYLATION_BIGWIGS$cg_hmc_ctrl,
                 mut = METHYLATION_BIGWIGS$cg_hmc_mut),
    signal_type = "methylation",
    color = "#377EB8",
    feature_set = "gene_body",
    ctrl_only = FALSE
  ),
  H3K4me3 = list(
    display_name = "H3K4me3",
    p12  = list(ctrl = P12_BIGWIGS$k4me3_ctrl),
    adult = list(ctrl = HISTONE_BIGWIGS$k4me3_ctrl, mut = HISTONE_BIGWIGS$k4me3_mut),
    signal_type = "chip",
    color = "#E41A1C",
    feature_set = "promoter",
    ctrl_only = TRUE
  )
)

# Filter to single mark if requested
if (!is.null(SINGLE_MARK)) {
  stopifnot(SINGLE_MARK %in% names(MARK_CONFIG))
  MARK_CONFIG <- MARK_CONFIG[SINGLE_MARK]
  cat(sprintf("  Running single mark: %s\n\n", SINGLE_MARK))
}

# Timepoint + genotype color scheme
TP_COLORS <- list(
  p12_ctrl   = "#2166AC",
  p12_mut    = "#B2182B",
  adult_ctrl = "#67A9CF",
  adult_mut  = "#EF8A62"
)

TP_LABELS <- c(
  p12_ctrl   = "P12 Control",
  p12_mut    = "P12 Mutant",
  adult_ctrl = "Adult Control",
  adult_mut  = "Adult Mutant"
)

EXTEND_BP <- 50000

# Locus gene lists
LOCUS_GENES_COMPACT <- c("Syt1", "Tenm4", "Pawr")
LOCUS_GENES_FULL    <- unique(c(LOCUS_GENES_COMPACT, KEY_GENES_P12, KEY_GENES))

# Core marks for compact locus views
COMPACT_MARKS <- c("H2AK119ub", "CG_5mC", "CG_5hmC", "RNA")

# =============================================================================
# VALIDATE BIGWIG PATHS
# =============================================================================

cat("--- Validating bigwig paths ---\n")
for (mark_name in names(MARK_CONFIG)) {
  mc <- MARK_CONFIG[[mark_name]]
  for (tp in c("p12", "adult")) {
    for (cond in names(mc[[tp]])) {
      path <- mc[[tp]][[cond]]
      exists <- file.exists(path)
      status <- if (exists) "OK" else "MISSING"
      cat(sprintf("  %s %s %s: %s [%s]\n", mark_name, tp, cond, basename(path), status))
      if (!exists) stop(sprintf("Required bigwig not found: %s", path))
    }
  }
}
cat("\n")

# =============================================================================
# FEATURE SETS
# =============================================================================

cat("--- Building feature sets ---\n")

# Gene bodies from mc_dmr (~21k genes, loaded by _shared_config.R)
gene_body_gr <- GRanges(
  seqnames = mc_dmr$chr,
  ranges   = IRanges(start = mc_dmr$start, end = mc_dmr$end),
  gene     = mc_dmr$gene
)
names(gene_body_gr) <- mc_dmr$gene
cat(sprintf("  Gene bodies: %d genes\n", length(gene_body_gr)))

# Promoters: TSS +/- 2 kb from TxDb
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
all_genes_txdb <- suppressMessages(genes(txdb))

gene_symbols <- AnnotationDbi::mapIds(
  org.Mm.eg.db,
  keys = names(all_genes_txdb),
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)

# Keep genes that appear in mc_dmr
shared_entrez <- names(gene_symbols)[gene_symbols %in% mc_dmr$gene & !is.na(gene_symbols)]
promoter_genes <- all_genes_txdb[shared_entrez]

# TSS is start for + strand, end for - strand
tss_pos <- ifelse(as.character(strand(promoter_genes)) == "-",
                  end(promoter_genes), start(promoter_genes))
promoter_gr <- GRanges(
  seqnames = seqnames(promoter_genes),
  ranges   = IRanges(start = pmax(1, tss_pos - 2000), end = tss_pos + 2000),
  gene     = gene_symbols[shared_entrez]
)
names(promoter_gr) <- gene_symbols[shared_entrez]
cat(sprintf("  Promoters (TSS +/- 2 kb): %d genes\n\n", length(promoter_gr)))

# =============================================================================
# SIGNAL EXTRACTION FUNCTIONS
# =============================================================================

#' Extract mean ChIP/ATAC/RNA-seq signal from a BigWig at genomic regions.
#' Uses coverage(weight="score") -> viewMeans, the standard pattern for
#' continuous-coverage bigwigs (section_96:84-106).
extract_chip_signal <- function(bw_path, query_gr, label = "") {
  if (!file.exists(bw_path)) {
    cat(sprintf("  SKIP %s — not found: %s\n", label, bw_path))
    return(rep(NA_real_, length(query_gr)))
  }
  cat(sprintf("  %s (%d regions)...", label, length(query_gr)))
  bw <- rtracklayer::import.bw(bw_path, which = query_gr)
  cov <- coverage(bw, weight = "score")
  ranges_by_chr <- split(ranges(query_gr), seqnames(query_gr))
  shared_chrs <- intersect(names(cov), names(ranges_by_chr))
  v <- Views(cov[shared_chrs], ranges_by_chr[shared_chrs])
  means <- viewMeans(v)
  result <- rep(NA_real_, length(query_gr))
  chr_names <- as.character(seqnames(query_gr))
  for (chr in names(means)) {
    idx <- which(chr_names == chr)
    result[idx] <- as.numeric(means[[chr]])
  }
  n_valid <- sum(!is.na(result) & is.finite(result))
  cat(sprintf(" median=%.4f, valid=%d/%d\n",
              median(result, na.rm = TRUE), n_valid, length(result)))
  result
}

#' Extract weighted mean methylation signal from a per-CpG BigWig at genomic regions.
#' Uses viewSums(weighted)/viewSums(count) for CpG-site-level averaging
#' (section_46:148-192, adapted for region-level instead of binned).
extract_meth_signal <- function(bw_path, query_gr, label = "") {
  if (!file.exists(bw_path)) {
    cat(sprintf("  SKIP %s — not found: %s\n", label, bw_path))
    return(rep(NA_real_, length(query_gr)))
  }
  cat(sprintf("  %s (%d regions)...", label, length(query_gr)))
  bw <- rtracklayer::import.bw(bw_path, which = query_gr)
  if (length(bw) == 0) {
    cat(" no signal\n")
    return(rep(NA_real_, length(query_gr)))
  }

  weighted_cov <- coverage(bw, weight = "score")
  count_cov    <- coverage(bw)

  result <- rep(NA_real_, length(query_gr))
  chr_names <- as.character(seqnames(query_gr))

  for (chr in unique(chr_names)) {
    idx <- which(chr_names == chr)
    if (!chr %in% names(weighted_cov)) next

    rgn <- ranges(query_gr[idx])
    v_weighted <- Views(weighted_cov[[chr]], rgn)
    v_count    <- Views(count_cov[[chr]], rgn)

    sum_scores <- as.numeric(viewSums(v_weighted))
    num_cpgs   <- as.numeric(viewSums(v_count))

    result[idx] <- ifelse(num_cpgs > 0, sum_scores / num_cpgs, NA_real_)
  }
  n_valid <- sum(!is.na(result) & is.finite(result))
  cat(sprintf(" median=%.4f, valid=%d/%d\n",
              median(result, na.rm = TRUE), n_valid, length(result)))
  result
}

extract_signal <- function(bw_path, query_gr, signal_type, label = "") {
  if (signal_type == "methylation") {
    extract_meth_signal(bw_path, query_gr, label)
  } else {
    extract_chip_signal(bw_path, query_gr, label)
  }
}

# =============================================================================
# HELPER: save ggplot
# =============================================================================

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC100_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# PART A: GENOME-WIDE QUANTITATIVE COMPARISONS
# =============================================================================

cat("================================================================================\n")
cat("PART A: GENOME-WIDE SIGNAL EXTRACTION AND COMPARISON\n")
cat("================================================================================\n\n")

# Process each mark
all_signal_tables <- list()

for (mark_name in names(MARK_CONFIG)) {
  mc <- MARK_CONFIG[[mark_name]]
  cache_file <- file.path(TABLES_DIR, sprintf("100_signal_per_gene_%s.tsv", mark_name))

  if (file.exists(cache_file)) {
    cat(sprintf("--- %s: loading cached signal from %s ---\n", mark_name, basename(cache_file)))
    signal_df <- read.table(cache_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    cat(sprintf("  %d genes loaded\n\n", nrow(signal_df)))
  } else {
    cat(sprintf("--- %s: extracting signal ---\n", mark_name))

    # Choose feature set
    if (mc$feature_set == "promoter") {
      query_gr <- promoter_gr
      cat(sprintf("  Feature set: promoters (TSS +/- 2 kb), %d regions\n", length(query_gr)))
    } else {
      query_gr <- gene_body_gr
      cat(sprintf("  Feature set: gene bodies, %d regions\n", length(query_gr)))
    }

    signal_df <- data.frame(
      gene = mcols(query_gr)$gene,
      stringsAsFactors = FALSE
    )

    # P12
    signal_df$p12_ctrl <- extract_signal(
      mc$p12$ctrl, query_gr, mc$signal_type,
      sprintf("%s P12 ctrl", mark_name))

    if (!mc$ctrl_only) {
      signal_df$p12_mut <- extract_signal(
        mc$p12$mut, query_gr, mc$signal_type,
        sprintf("%s P12 mut", mark_name))
    }

    # Adult
    signal_df$adult_ctrl <- extract_signal(
      mc$adult$ctrl, query_gr, mc$signal_type,
      sprintf("%s Adult ctrl", mark_name))

    signal_df$adult_mut <- extract_signal(
      mc$adult$mut, query_gr, mc$signal_type,
      sprintf("%s Adult mut", mark_name))

    # Log global means as sanity check
    cat(sprintf("\n  Global means: P12-ctrl=%.4f", mean(signal_df$p12_ctrl, na.rm = TRUE)))
    if (!mc$ctrl_only) {
      cat(sprintf(", P12-mut=%.4f", mean(signal_df$p12_mut, na.rm = TRUE)))
    }
    cat(sprintf(", Adult-ctrl=%.4f, Adult-mut=%.4f\n",
                mean(signal_df$adult_ctrl, na.rm = TRUE),
                mean(signal_df$adult_mut, na.rm = TRUE)))

    write.table(signal_df, cache_file, sep = "\t", row.names = FALSE, quote = FALSE)
    cat(sprintf("  Saved: %s\n\n", cache_file))
  }

  all_signal_tables[[mark_name]] <- signal_df

  # --- Per-mark panels ---

  cat(sprintf("--- %s: generating plots ---\n", mark_name))

  # Remove rows with NAs for plotting
  plot_df <- signal_df %>% filter(!is.na(p12_ctrl) & !is.na(adult_ctrl))

  # 100a: Scatter P12 ctrl vs Adult ctrl
  rho_ctrl <- cor(plot_df$p12_ctrl, plot_df$adult_ctrl,
                  method = "spearman", use = "complete.obs")
  p_a <- ggplot(plot_df, aes(x = p12_ctrl, y = adult_ctrl)) +
    geom_point(alpha = 0.15, size = 0.5, color = TP_COLORS$p12_ctrl) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    labs(
      title = sprintf("%s: P12 vs Adult (Control)", mc$display_name),
      subtitle = sprintf("Spearman rho = %.3f, n = %d genes", rho_ctrl, nrow(plot_df)),
      x = "P12 Control signal",
      y = "Adult Control signal"
    ) +
    theme_biomodal()
  save_plot(p_a, sprintf("100a_%s_p12_vs_adult_ctrl", mark_name), w = 8, h = 8)

  # 100b: Scatter P12 mut vs Adult mut (skip for ctrl_only)
  if (!mc$ctrl_only) {
    plot_df_mut <- plot_df %>% filter(!is.na(p12_mut) & !is.na(adult_mut))
    rho_mut <- cor(plot_df_mut$p12_mut, plot_df_mut$adult_mut,
                   method = "spearman", use = "complete.obs")
    p_b <- ggplot(plot_df_mut, aes(x = p12_mut, y = adult_mut)) +
      geom_point(alpha = 0.15, size = 0.5, color = TP_COLORS$p12_mut) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
      labs(
        title = sprintf("%s: P12 vs Adult (Mutant)", mc$display_name),
        subtitle = sprintf("Spearman rho = %.3f, n = %d genes", rho_mut, nrow(plot_df_mut)),
        x = "P12 Mutant signal",
        y = "Adult Mutant signal"
      ) +
      theme_biomodal()
    save_plot(p_b, sprintf("100b_%s_p12_vs_adult_mut", mark_name), w = 8, h = 8)
  }

  # 100c: Violin/boxplot of signal distributions across conditions
  if (mc$ctrl_only) {
    long_df <- plot_df %>%
      pivot_longer(cols = c(p12_ctrl, adult_ctrl, adult_mut),
                   names_to = "condition", values_to = "signal") %>%
      filter(!is.na(signal))
  } else {
    long_df <- plot_df %>%
      pivot_longer(cols = c(p12_ctrl, p12_mut, adult_ctrl, adult_mut),
                   names_to = "condition", values_to = "signal") %>%
      filter(!is.na(signal))
  }
  long_df$condition <- factor(long_df$condition,
                              levels = names(TP_LABELS),
                              labels = TP_LABELS)
  long_df <- long_df %>% filter(!is.na(condition))

  p_c <- ggplot(long_df, aes(x = condition, y = signal, fill = condition)) +
    geom_violin(alpha = 0.6, scale = "width") +
    geom_boxplot(width = 0.15, outlier.size = 0.3, alpha = 0.8) +
    scale_fill_manual(values = setNames(unlist(TP_COLORS), TP_LABELS)) +
    labs(
      title = sprintf("%s: Signal Distribution by Timepoint and Genotype", mc$display_name),
      x = NULL, y = "Signal"
    ) +
    theme_biomodal() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot(p_c, sprintf("100c_%s_signal_distributions", mark_name), w = 8, h = 7)

  # 100d: Delta-delta scatter (skip for ctrl_only)
  if (!mc$ctrl_only) {
    dd_df <- plot_df %>%
      filter(!is.na(p12_mut) & !is.na(adult_mut)) %>%
      mutate(
        p12_delta   = p12_mut - p12_ctrl,
        adult_delta = adult_mut - adult_ctrl
      )
    rho_dd <- cor(dd_df$adult_delta, dd_df$p12_delta,
                  method = "spearman", use = "complete.obs")
    p_d <- ggplot(dd_df, aes(x = adult_delta, y = p12_delta)) +
      geom_point(alpha = 0.15, size = 0.5, color = "grey30") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
      geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
      geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
      labs(
        title = sprintf("%s: Genotype Effect at P12 vs Adult", mc$display_name),
        subtitle = sprintf("Spearman rho = %.3f (diagonal = same effect at both timepoints)",
                           rho_dd),
        x = "Adult genotype effect (Mut - Ctrl)",
        y = "P12 genotype effect (Mut - Ctrl)"
      ) +
      theme_biomodal()
    save_plot(p_d, sprintf("100d_%s_delta_delta", mark_name), w = 8, h = 8)
  }

  # 100e: Developmental change scatter
  pseudocount <- 0.01
  dev_df <- plot_df %>%
    mutate(
      ctrl_dev = log2((adult_ctrl + pseudocount) / (p12_ctrl + pseudocount))
    )
  if (!mc$ctrl_only) {
    dev_df <- dev_df %>%
      filter(!is.na(p12_mut) & !is.na(adult_mut)) %>%
      mutate(
        mut_dev = log2((adult_mut + pseudocount) / (p12_mut + pseudocount))
      )
    rho_dev <- cor(dev_df$ctrl_dev, dev_df$mut_dev,
                   method = "spearman", use = "complete.obs")
    p_e <- ggplot(dev_df, aes(x = ctrl_dev, y = mut_dev)) +
      geom_point(alpha = 0.15, size = 0.5, color = "grey30") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
      geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
      geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
      labs(
        title = sprintf("%s: Developmental Change (log2 Adult/P12)", mc$display_name),
        subtitle = sprintf("Spearman rho = %.3f (diagonal = same developmental trajectory)",
                           rho_dev),
        x = "Control developmental change (log2 Adult/P12)",
        y = "Mutant developmental change (log2 Adult/P12)"
      ) +
      theme_biomodal()
    save_plot(p_e, sprintf("100e_%s_developmental_change", mark_name), w = 8, h = 8)
  } else {
    p_e <- ggplot(dev_df, aes(x = ctrl_dev)) +
      geom_histogram(bins = 80, fill = TP_COLORS$p12_ctrl, alpha = 0.7) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      labs(
        title = sprintf("%s: Control Developmental Change (log2 Adult/P12)", mc$display_name),
        subtitle = "P12 mutant data not available",
        x = "log2(Adult / P12) in Control",
        y = "Gene count"
      ) +
      theme_biomodal()
    save_plot(p_e, sprintf("100e_%s_developmental_change_ctrl_only", mark_name), w = 8, h = 6)
  }

  cat(sprintf("  %s plots done\n\n", mark_name))
}

# =============================================================================
# CROSS-MARK SUMMARY PANELS
# =============================================================================

cat("================================================================================\n")
cat("CROSS-MARK SUMMARY PANELS\n")
cat("================================================================================\n\n")

if (is.null(SINGLE_MARK)) {

  # 100f: Cross-mark correlation matrix
  cat("--- 100f: Cross-mark correlation matrix ---\n")
  cor_data <- data.frame(
    mark = character(),
    rho_ctrl = numeric(),
    rho_mut  = numeric(),
    stringsAsFactors = FALSE
  )
  for (mark_name in names(all_signal_tables)) {
    df <- all_signal_tables[[mark_name]]
    mc <- MARK_CONFIG[[mark_name]]
    rho_ctrl <- cor(df$p12_ctrl, df$adult_ctrl, method = "spearman", use = "complete.obs")
    rho_mut <- if (!mc$ctrl_only && "p12_mut" %in% names(df)) {
      cor(df$p12_mut, df$adult_mut, method = "spearman", use = "complete.obs")
    } else { NA_real_ }
    cor_data <- rbind(cor_data, data.frame(
      mark = mc$display_name, rho_ctrl = rho_ctrl, rho_mut = rho_mut,
      stringsAsFactors = FALSE
    ))
  }

  cor_long <- cor_data %>%
    pivot_longer(cols = c(rho_ctrl, rho_mut),
                 names_to = "genotype", values_to = "rho") %>%
    mutate(genotype = recode(genotype,
                             rho_ctrl = "Control",
                             rho_mut  = "Mutant")) %>%
    filter(!is.na(rho))

  cor_long$mark <- factor(cor_long$mark,
                          levels = cor_data$mark[order(cor_data$rho_ctrl)])

  p_f <- ggplot(cor_long, aes(x = mark, y = rho, fill = genotype)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    scale_fill_manual(values = c("Control" = TP_COLORS$p12_ctrl,
                                 "Mutant" = TP_COLORS$p12_mut)) +
    geom_hline(yintercept = 0, color = "grey40") +
    coord_flip() +
    labs(
      title = "P12-Adult Signal Correlation by Mark",
      subtitle = "Spearman rho of gene-level signal (P12 vs Adult)",
      x = NULL, y = "Spearman rho",
      fill = "Genotype"
    ) +
    theme_biomodal()
  save_plot(p_f, "100f_cross_mark_correlation", w = 9, h = 6)

  # Save correlation table
  write.table(cor_data,
    file.path(TABLES_DIR, "100_cross_mark_correlation.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )

  # 100g: Developmental change gene counts
  cat("--- 100g: Developmental change gene counts ---\n")
  pseudocount <- 0.01
  change_counts <- data.frame(
    mark = character(), genotype = character(), n_changed = integer(),
    stringsAsFactors = FALSE
  )
  for (mark_name in names(all_signal_tables)) {
    df <- all_signal_tables[[mark_name]]
    mc <- MARK_CONFIG[[mark_name]]

    ctrl_lfc <- log2((df$adult_ctrl + pseudocount) / (df$p12_ctrl + pseudocount))
    n_ctrl <- sum(abs(ctrl_lfc) > 1, na.rm = TRUE)
    change_counts <- rbind(change_counts, data.frame(
      mark = mc$display_name, genotype = "Control", n_changed = n_ctrl,
      stringsAsFactors = FALSE
    ))

    if (!mc$ctrl_only && "p12_mut" %in% names(df)) {
      mut_lfc <- log2((df$adult_mut + pseudocount) / (df$p12_mut + pseudocount))
      n_mut <- sum(abs(mut_lfc) > 1, na.rm = TRUE)
      change_counts <- rbind(change_counts, data.frame(
        mark = mc$display_name, genotype = "Mutant", n_changed = n_mut,
        stringsAsFactors = FALSE
      ))
    }
  }

  change_counts$mark <- factor(change_counts$mark,
                               levels = rev(unique(change_counts$mark)))

  p_g <- ggplot(change_counts, aes(x = mark, y = n_changed, fill = genotype)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    scale_fill_manual(values = c("Control" = TP_COLORS$p12_ctrl,
                                 "Mutant" = TP_COLORS$p12_mut)) +
    coord_flip() +
    labs(
      title = "Genes with Large Developmental Changes per Mark",
      subtitle = "|log2(Adult/P12)| > 1",
      x = NULL, y = "Number of genes",
      fill = "Genotype"
    ) +
    theme_biomodal()
  save_plot(p_g, "100g_developmental_change_counts", w = 9, h = 6)

  # 100h: H2AK119ub developmental DiffBind integration
  cat("--- 100h: H2AK119ub developmental DiffBind integration ---\n")
  dev_up_bed   <- file.path(BASE_DIR, "data/PI/dev/H2AubDevSigUp261012.bed")
  dev_down_bed <- file.path(BASE_DIR, "data/PI/dev/H2AubDevSigDown261012.bed")

  if (file.exists(dev_up_bed) && file.exists(dev_down_bed)) {
    dev_up   <- read.table(dev_up_bed, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
    dev_down <- read.table(dev_down_bed, sep = "\t", header = FALSE, stringsAsFactors = FALSE)

    dev_up_gr <- GRanges(seqnames = dev_up$V1,
                         ranges = IRanges(start = dev_up$V2, end = dev_up$V3))
    dev_down_gr <- GRanges(seqnames = dev_down$V1,
                           ranges = IRanges(start = dev_down$V2, end = dev_down$V3))

    # Test overlap of K119ub developmental peaks with genes changing in each mark
    overlap_results <- data.frame(
      mark = character(), direction = character(),
      n_overlap = integer(), n_total = integer(),
      pct = numeric(), fisher_p = numeric(),
      stringsAsFactors = FALSE
    )

    for (mark_name in names(all_signal_tables)) {
      df <- all_signal_tables[[mark_name]]
      mc <- MARK_CONFIG[[mark_name]]
      if (mc$feature_set == "promoter") {
        feature_gr <- promoter_gr
      } else {
        feature_gr <- gene_body_gr
      }

      ctrl_lfc <- log2((df$adult_ctrl + pseudocount) / (df$p12_ctrl + pseudocount))
      up_genes   <- df$gene[which(ctrl_lfc > 1)]
      down_genes <- df$gene[which(ctrl_lfc < -1)]

      for (dir_label in c("K119ub Dev Up", "K119ub Dev Down")) {
        dev_gr <- if (dir_label == "K119ub Dev Up") dev_up_gr else dev_down_gr
        for (change_dir in c("Mark Up", "Mark Down")) {
          genes <- if (change_dir == "Mark Up") up_genes else down_genes
          genes_gr <- feature_gr[mcols(feature_gr)$gene %in% genes]
          if (length(genes_gr) == 0) next

          n_overlap <- sum(countOverlaps(genes_gr, dev_gr) > 0)
          n_bg_overlap <- sum(countOverlaps(feature_gr, dev_gr) > 0)

          ft <- fisher.test(matrix(c(
            n_overlap,
            length(genes_gr) - n_overlap,
            n_bg_overlap - n_overlap,
            length(feature_gr) - length(genes_gr) - n_bg_overlap + n_overlap
          ), nrow = 2))

          overlap_results <- rbind(overlap_results, data.frame(
            mark = mc$display_name,
            direction = paste(dir_label, "/", change_dir),
            n_overlap = n_overlap,
            n_total = length(genes_gr),
            pct = 100 * n_overlap / length(genes_gr),
            fisher_p = ft$p.value,
            stringsAsFactors = FALSE
          ))
        }
      }
    }

    write.table(overlap_results,
      file.path(TABLES_DIR, "100_k119ub_dev_overlap.tsv"),
      sep = "\t", row.names = FALSE, quote = FALSE
    )

    # Heatmap of overlap enrichment
    if (nrow(overlap_results) > 0) {
      overlap_results$neg_log10_p <- -log10(pmax(overlap_results$fisher_p, 1e-300))
      p_h <- ggplot(overlap_results,
                    aes(x = direction, y = mark, fill = neg_log10_p)) +
        geom_tile(color = "white") +
        geom_text(aes(label = sprintf("%.0f%%\n(%d)", pct, n_overlap)), size = 3) +
        scale_fill_gradient(low = "white", high = "#756BB1",
                            name = "-log10(Fisher p)") +
        labs(
          title = "H2AK119ub Developmental Peaks vs Mark-Level Developmental Changes",
          subtitle = "Genes with |log2(Adult/P12)| > 1 overlapping K119ub Dev DiffBind peaks",
          x = NULL, y = NULL
        ) +
        theme_biomodal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      save_plot(p_h, "100h_k119ub_dev_overlap", w = 12, h = 7)
    }
  } else {
    cat("  SKIP: H2AK119ub developmental BED files not found\n")
  }

  # Developmental change summary table
  # Marks use different feature sets (promoter vs gene body), so row counts
  # differ. Join on gene name to build one table with NAs where a mark used
  # a different feature set.
  cat("--- Writing developmental change summary table ---\n")
  all_genes <- unique(unlist(lapply(all_signal_tables, function(df) df$gene)))
  dev_summary <- data.frame(gene = all_genes, stringsAsFactors = FALSE)
  for (mark_name in names(all_signal_tables)) {
    df <- all_signal_tables[[mark_name]]
    mc <- MARK_CONFIG[[mark_name]]
    mark_lfc <- data.frame(
      gene = df$gene,
      ctrl_lfc = log2((df$adult_ctrl + pseudocount) / (df$p12_ctrl + pseudocount)),
      stringsAsFactors = FALSE
    )
    names(mark_lfc)[2] <- paste0(mark_name, "_ctrl_log2fc")
    if (!mc$ctrl_only && "p12_mut" %in% names(df)) {
      mark_lfc[[paste0(mark_name, "_mut_log2fc")]] <-
        log2((df$adult_mut + pseudocount) / (df$p12_mut + pseudocount))
    }
    dev_summary <- merge(dev_summary, mark_lfc, by = "gene", all.x = TRUE)
  }
  write.table(dev_summary,
    file.path(TABLES_DIR, "100_developmental_change_summary.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  cat(sprintf("  %d genes × %d columns\n\n", nrow(dev_summary), ncol(dev_summary)))

} else {
  cat("  Skipping cross-mark panels (single-mark mode)\n\n")
}

# =============================================================================
# PART B: LOCUS-LEVEL GVIZ BROWSER VIEWS
# =============================================================================

cat("================================================================================\n")
cat("PART B: LOCUS-LEVEL GVIZ BROWSER VIEWS\n")
cat("================================================================================\n\n")

#' Look up gene coordinates from TxDb and extend by flanking region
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

#' Import a single BigWig as binned GRanges using viewMeans (ChIP/RNA)
import_chip_bigwig <- function(bw_path, region_gr, bin_size = NULL) {
  chr <- as.character(seqnames(region_gr)[1])
  region_width <- width(region_gr)
  if (is.null(bin_size)) bin_size <- max(50, round(region_width / 1000))

  bin_starts <- seq(start(region_gr), end(region_gr) - bin_size, by = bin_size)
  bins_gr <- GRanges(seqnames = chr,
                     ranges = IRanges(start = bin_starts, width = bin_size))

  if (!file.exists(bw_path)) { bins_gr$score <- 0; return(bins_gr) }
  bw <- rtracklayer::import.bw(bw_path, which = region_gr)
  if (length(bw) == 0) { bins_gr$score <- 0; return(bins_gr) }

  cov <- coverage(bw, weight = "score")
  if (!chr %in% names(cov)) { bins_gr$score <- 0; return(bins_gr) }

  bins_gr$score <- as.numeric(viewMeans(Views(cov[[chr]], ranges(bins_gr))))
  bins_gr$score[is.na(bins_gr$score)] <- 0
  return(bins_gr)
}

#' Import a single methylation BigWig as binned GRanges using
#' viewSums(weighted)/viewSums(count) for CpG-weighted means.
import_meth_bigwig <- function(bw_path, region_gr, bin_size = NULL) {
  chr <- as.character(seqnames(region_gr)[1])
  region_width <- width(region_gr)
  if (is.null(bin_size)) bin_size <- max(50, round(region_width / 1000))

  bin_starts <- seq(start(region_gr), end(region_gr) - bin_size, by = bin_size)
  bins_gr <- GRanges(seqnames = chr,
                     ranges = IRanges(start = bin_starts, width = bin_size))

  if (!file.exists(bw_path)) { bins_gr$score <- 0; return(bins_gr) }
  bw <- rtracklayer::import.bw(bw_path, which = region_gr)
  if (length(bw) == 0) { bins_gr$score <- 0; return(bins_gr) }

  weighted_cov <- coverage(bw, weight = "score")
  count_cov    <- coverage(bw)
  if (!chr %in% names(weighted_cov)) { bins_gr$score <- 0; return(bins_gr) }

  v_weighted <- Views(weighted_cov[[chr]], ranges(bins_gr))
  v_count    <- Views(count_cov[[chr]], ranges(bins_gr))

  sum_scores <- as.numeric(viewSums(v_weighted))
  num_cpgs   <- as.numeric(viewSums(v_count))

  bins_gr$score <- ifelse(num_cpgs > 0, sum_scores / num_cpgs, NA_real_)
  bins_gr$score[is.na(bins_gr$score)] <- 0
  return(bins_gr)
}

import_bigwig_binned <- function(bw_path, region_gr, signal_type, bin_size = NULL) {
  if (signal_type == "methylation") {
    import_meth_bigwig(bw_path, region_gr, bin_size)
  } else {
    import_chip_bigwig(bw_path, region_gr, bin_size)
  }
}

#' Build Gviz tracks for one mark at one locus, showing all 4 conditions
#' (or 3 for ctrl_only marks). Returns a list with track_list and sizes.
build_mark_tracks <- function(mark_name, mc, region_gr,
                              p12_ctrl_gr, p12_mut_gr,
                              adult_ctrl_gr, adult_mut_gr) {
  tracks <- list()
  sizes  <- numeric()

  # Shared y-axis across all conditions for this mark
  all_scores <- c(p12_ctrl_gr$score)
  if (!is.null(p12_mut_gr)) all_scores <- c(all_scores, p12_mut_gr$score)
  all_scores <- c(all_scores, adult_ctrl_gr$score, adult_mut_gr$score)
  ylim <- c(0, max(all_scores, na.rm = TRUE) * 1.05)
  if (ylim[2] == 0) ylim[2] <- 1

  mark_color <- mc$color

  # P12 ctrl
  tracks[["p12_ctrl"]] <- DataTrack(
    range = p12_ctrl_gr, genome = "mm10", type = "histogram",
    name = sprintf("%s\nP12 Ctrl", mc$display_name),
    fill.histogram = TP_COLORS$p12_ctrl, col.histogram = TP_COLORS$p12_ctrl,
    ylim = ylim, background.title = mark_color,
    col.title = "white", cex.title = 0.6
  )
  sizes <- c(sizes, 1.0)

  # P12 mut
  if (!is.null(p12_mut_gr)) {
    tracks[["p12_mut"]] <- DataTrack(
      range = p12_mut_gr, genome = "mm10", type = "histogram",
      name = sprintf("%s\nP12 Mut", mc$display_name),
      fill.histogram = TP_COLORS$p12_mut, col.histogram = TP_COLORS$p12_mut,
      ylim = ylim, background.title = mark_color,
      col.title = "white", cex.title = 0.6
    )
    sizes <- c(sizes, 1.0)
  }

  # Adult ctrl
  tracks[["adult_ctrl"]] <- DataTrack(
    range = adult_ctrl_gr, genome = "mm10", type = "histogram",
    name = sprintf("%s\nAdult Ctrl", mc$display_name),
    fill.histogram = TP_COLORS$adult_ctrl, col.histogram = TP_COLORS$adult_ctrl,
    ylim = ylim, background.title = mark_color,
    col.title = "white", cex.title = 0.6
  )
  sizes <- c(sizes, 1.0)

  # Adult mut
  tracks[["adult_mut"]] <- DataTrack(
    range = adult_mut_gr, genome = "mm10", type = "histogram",
    name = sprintf("%s\nAdult Mut", mc$display_name),
    fill.histogram = TP_COLORS$adult_mut, col.histogram = TP_COLORS$adult_mut,
    ylim = ylim, background.title = mark_color,
    col.title = "white", cex.title = 0.6
  )
  sizes <- c(sizes, 1.0)

  list(tracks = tracks, sizes = sizes)
}


#' Plot a multi-mark timepoint comparison locus view
plot_timepoint_locus <- function(gene_symbol, marks = names(MARK_CONFIG),
                                 extend_bp = EXTEND_BP, variant = "compact") {
  cat(sprintf("  Locus: %s (%s variant)...\n", gene_symbol, variant))

  region_gr <- tryCatch(
    get_gene_region(gene_symbol, extend_bp),
    error = function(e) {
      cat(sprintf("    SKIP %s: %s\n", gene_symbol, e$message))
      return(NULL)
    }
  )
  if (is.null(region_gr)) return(invisible(NULL))

  chr <- as.character(seqnames(region_gr)[1])

  # Cache key
  cache_key <- sprintf("%s_%s_%s", gene_symbol, variant,
                       paste(marks, collapse = "_"))
  cache_file <- file.path(CACHE_DIR, sprintf("locus_%s.rds", cache_key))

  # Genome axis and gene model
  axis_track <- GenomeAxisTrack(genome = "mm10")
  gene_track <- GeneRegionTrack(
    TxDb.Mmusculus.UCSC.mm10.knownGene,
    genome = "mm10", chromosome = chr,
    start = start(region_gr), end = end(region_gr),
    name = "Genes", showId = TRUE,
    fill = "#08306B", col = NA,
    background.title = "#08306B",
    col.title = "white", cex.title = 0.6,
    transcriptAnnotation = "symbol",
    collapseTranscripts = "meta",
    stacking = "squish"
  )

  all_tracks <- list(axis_track, gene_track)
  all_sizes  <- c(0.5, 1.5)

  # Build tracks per mark
  for (mark_name in marks) {
    if (!mark_name %in% names(MARK_CONFIG)) next
    mc <- MARK_CONFIG[[mark_name]]

    p12_ctrl_gr <- import_bigwig_binned(mc$p12$ctrl, region_gr, mc$signal_type)

    p12_mut_gr <- if (!mc$ctrl_only && !is.null(mc$p12$mut)) {
      import_bigwig_binned(mc$p12$mut, region_gr, mc$signal_type)
    } else { NULL }

    adult_ctrl_gr <- import_bigwig_binned(mc$adult$ctrl, region_gr, mc$signal_type)
    adult_mut_gr  <- import_bigwig_binned(mc$adult$mut, region_gr, mc$signal_type)

    mark_result <- build_mark_tracks(
      mark_name, mc, region_gr,
      p12_ctrl_gr, p12_mut_gr,
      adult_ctrl_gr, adult_mut_gr
    )

    all_tracks <- c(all_tracks, mark_result$tracks)
    all_sizes  <- c(all_sizes, mark_result$sizes)
  }

  # Render
  n_tracks <- length(all_tracks)
  fig_height <- 1.5 + sum(all_sizes) * 0.8

  out_dir <- file.path(LOCUS_DIR, sprintf("%s_%s", gene_symbol, variant))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  for (fmt in c("pdf", "svg", "jpg")) {
    out_file <- file.path(out_dir, sprintf("%s_%s.%s", gene_symbol, variant, fmt))
    if (fmt == "pdf") {
      pdf(out_file, width = 12, height = fig_height)
    } else if (fmt == "svg") {
      svg(out_file, width = 12, height = fig_height)
    } else {
      jpeg(out_file, width = 12, height = fig_height, units = "in", res = 300)
    }

    plotTracks(
      all_tracks,
      from = start(region_gr), to = end(region_gr),
      chromosome = chr,
      sizes = all_sizes,
      title.width = 1.2,
      main = sprintf("%s — P12 vs Adult Comparison (%s)", gene_symbol, variant),
      cex.main = 1.0
    )
    dev.off()
  }
  cat(sprintf("    Saved to %s/\n", out_dir))
}


# --- Run locus views ---
if (is.null(SINGLE_MARK)) {

  cat("--- Compact locus views (4 core marks) ---\n")
  for (gene in LOCUS_GENES_COMPACT) {
    plot_timepoint_locus(gene, marks = COMPACT_MARKS, variant = "compact")
  }

  cat("\n--- Full locus views (all marks) ---\n")
  for (gene in LOCUS_GENES_FULL) {
    plot_timepoint_locus(gene, marks = names(MARK_CONFIG), variant = "full")
  }

} else {
  cat("--- Locus views for single mark ---\n")
  for (gene in LOCUS_GENES_COMPACT) {
    plot_timepoint_locus(gene, marks = SINGLE_MARK, variant = "single")
  }
}

cat("\n================================================================================\n")
cat("SECTION 100 COMPLETE\n")
cat("================================================================================\n")
cat(sprintf("Output: %s\n", SEC100_DIR))
cat(sprintf("Tables: %s/100_*.tsv\n", TABLES_DIR))
cat(sprintf("Locus views: %s\n", LOCUS_DIR))
