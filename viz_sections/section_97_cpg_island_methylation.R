# viz_sections/section_97_cpg_island_methylation.R
# Section 97: CpG Island Methylation — PCA and Expression Correlation
#
# PCA on per-sample CpG island mC/hmC (both timepoints) to check for batch
# effects, then CpG island DMR annotation with nearest TSS gene and
# correlation with RNA-seq expression. Compares CpG island methylation
# correlation strength to gene-body results from section 95.
#
# Figures:
#   97a: PCA plots (2×2: Adult/P12 × mC/hmC)
#   97b: CpG island methylation vs RNA scatter
#   97c: Comparison bar (gene body vs CpG island correlation with RNA)
#   97d: Composite
#
# Input:  CpG island Extract + DMR files (P12, adult), RNA-seq Excel files,
#         section 95 DMR lookup (for gene-body comparison)
# Output: plots/visualizations/97_cpg_island_methylation/, tables/97_*.tsv

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages(library(readxl))

select    <- dplyr::select
filter    <- dplyr::filter
slice_min <- dplyr::slice_min

# =============================================================================
# SECTION 97 CONFIGURATION
# =============================================================================

cat("================================================================================\n")
cat("SECTION 97: CpG ISLAND METHYLATION — PCA AND EXPRESSION CORRELATION\n")
cat("  Does promoter/island methylation predict expression better than gene body?\n")
cat("================================================================================\n\n")

SEC97_DIR <- file.path(OUTPUT_DIR, "97_cpg_island_methylation")
dir.create(SEC97_DIR, recursive = TRUE, showWarnings = FALSE)

# CpG island per-sample Extracts (regional fractions, 8 samples each)
ADULT_EXTRACT_DIR <- file.path(
  REPO_ROOT, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
  "gencode.vM25.mouse.cpg_islands.annotation/Extract_20260402_185402"
)
P12_EXTRACT_DIR <- file.path(
  BASE_DIR, "Results/gencode.vM25.mouse.cpg_islands.annotation",
  "Extract_20261008_095319"
)

EXTRACT_FILES <- list(
  adult_mc  = file.path(ADULT_EXTRACT_DIR, "Extract_mc_regional-frac_20260402_185402.tsv.gz"),
  adult_hmc = file.path(ADULT_EXTRACT_DIR, "Extract_hmc_regional-frac_20260402_185402.tsv.gz"),
  p12_mc    = file.path(P12_EXTRACT_DIR,   "Extract_mc_regional-frac_20261008_095319.tsv.gz"),
  p12_hmc   = file.path(P12_EXTRACT_DIR,   "Extract_hmc_regional-frac_20261008_095319.tsv.gz")
)

# CpG island DMRs
ADULT_CPGI_DMR_DIR <- file.path(
  REPO_ROOT, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
  "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_190821"
)
ADULT_CPGI_PATHS <- list(
  mc  = file.path(ADULT_CPGI_DMR_DIR, "DMR_mc_control__mutant_20260402_190821.bed"),
  hmc = file.path(ADULT_CPGI_DMR_DIR, "DMR_hmc_control__mutant_20260402_190821.bed")
)
P12_CPGI_PATHS <- list(
  mc  = DATA_PATHS$cpg_islands_mc,
  hmc = DATA_PATHS$cpg_islands_hmc
)

# RNA-seq DESeq2 results
P12_RNA_FILE   <- file.path(BASE_DIR, "data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx")
ADULT_RNA_FILE <- "/Users/zakiralibhai/Documents/GitHub/mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"

SEC95_DMR_FILE <- file.path(TABLES_DIR, "95_escaper_methylation_dmr_lookup.tsv")

fmt_p <- function(p) {
  if (is.na(p) || !is.finite(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC97_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# STEP 1: PCA ON PER-SAMPLE CpG ISLAND METHYLATION
# =============================================================================

cat("--- PCA on per-sample CpG island methylation ---\n\n")

run_cpgi_pca <- function(extract_path, timepoint, mod_type) {
  label <- paste(timepoint, mod_type)
  cat(sprintf("  %s: %s\n", label, basename(extract_path)))

  if (!file.exists(extract_path)) {
    cat(sprintf("    SKIP — file not found\n"))
    return(NULL)
  }

  df <- read.table(gzfile(extract_path), header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE)

  coord_cols <- c("Chromosome", "Start", "End")
  sample_cols <- setdiff(colnames(df), c(coord_cols, "Annotation"))
  cat(sprintf("    %d islands, %d samples\n", nrow(df), length(sample_cols)))

  mat <- as.matrix(df[, sample_cols])
  storage.mode(mat) <- "double"

  # Filter to islands with data in all samples
  complete <- complete.cases(mat)
  mat <- mat[complete, ]
  cat(sprintf("    %d islands with complete data\n", nrow(mat)))

  if (nrow(mat) < 100) {
    cat("    Too few complete islands for PCA\n")
    return(NULL)
  }

  # Remove zero-variance features
  var_ok <- apply(mat, 1, var, na.rm = TRUE) > 0
  mat <- mat[var_ok, ]

  pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
  pct_var <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

  # Build sample metadata from column names
  short_names <- sample_cols
  pca_df <- data.frame(
    sample = short_names,
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    stringsAsFactors = FALSE
  )

  pca_df$condition <- ifelse(grepl("-ctrl-|ctrl-", pca_df$sample, ignore.case = TRUE),
                             "Control", "Mutant")
  pca_df$sex <- ifelse(grepl("-F[-_]|-F$|_F_|_F$", pca_df$sample),
                       "Female", "Male")
  pca_df$batch <- ifelse(grepl("B2", pca_df$sample), "Batch 2", "Batch 1")

  cat(sprintf("    PC1: %.1f%%, PC2: %.1f%%\n", pct_var[1], pct_var[2]))

  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, shape = sex)) +
    geom_point(size = 4, alpha = 0.8) +
    ggrepel::geom_text_repel(aes(label = gsub("_num.*", "", sample)),
                             size = 2.2, max.overlaps = 10, segment.alpha = 0.3) +
    scale_color_manual(values = c("Control" = "#2166AC", "Mutant" = "#B2182B")) +
    labs(
      title = label,
      x = sprintf("PC1 (%.1f%%)", pct_var[1]),
      y = sprintf("PC2 (%.1f%%)", pct_var[2])
    ) +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")

  list(plot = p, pca = pca, pct_var = pct_var, df = pca_df)
}

pca_results <- list(
  adult_mc  = run_cpgi_pca(EXTRACT_FILES$adult_mc,  "Adult", "5mC"),
  adult_hmc = run_cpgi_pca(EXTRACT_FILES$adult_hmc, "Adult", "5hmC"),
  p12_mc    = run_cpgi_pca(EXTRACT_FILES$p12_mc,    "P12",   "5mC"),
  p12_hmc   = run_cpgi_pca(EXTRACT_FILES$p12_hmc,   "P12",   "5hmC")
)

cat("\n--- Panel 97a: PCA plots ---\n")

pca_plots <- Filter(Negate(is.null), lapply(pca_results, `[[`, "plot"))

if (length(pca_plots) >= 4) {
  p97a <- (pca_plots[[1]] | pca_plots[[2]]) /
          (pca_plots[[3]] | pca_plots[[4]]) +
    plot_annotation(
      title = "PCA of Per-Sample CpG Island Methylation",
      subtitle = "Check for batch effects before differential analysis"
    )
} else {
  p97a <- wrap_plots(pca_plots) +
    plot_annotation(title = "PCA of CpG Island Methylation")
}

save_plot(p97a, "97a_cpg_island_pca", w = 12, h = 10)

# =============================================================================
# STEP 2: LOAD CpG ISLAND DMRs AND ANNOTATE WITH NEAREST GENE
# =============================================================================

cat("\n--- Loading CpG island DMRs ---\n")

load_cpgi_dmr <- function(filepath, label) {
  if (!file.exists(filepath)) {
    cat(sprintf("  %s: NOT FOUND\n", label))
    return(NULL)
  }
  df <- read.table(filepath, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, fill = TRUE, quote = "")
  # CpG island DMRs have 13 columns (no gene name)
  if (ncol(df) == 13) {
    colnames(df) <- c("chr", "start", "end", "num_contexts", "mean_coverage",
                      "mean_mod_group1", "mean_mod_group2", "mod_fold_change",
                      "mod_difference", "test_statistic", "dmr_pvalue",
                      "dmr_qvalue", "annotation")
  }
  if (!grepl("^chr", df$chr[1])) df$chr <- paste0("chr", df$chr)
  df$significant <- df$dmr_qvalue < Q_THRESHOLD
  cat(sprintf("  %s: %d islands, %d significant (%.1f%%)\n",
              label, nrow(df), sum(df$significant),
              100 * sum(df$significant) / nrow(df)))
  df
}

adult_cpgi_mc  <- load_cpgi_dmr(ADULT_CPGI_PATHS$mc,  "Adult CpG island mC")
adult_cpgi_hmc <- load_cpgi_dmr(ADULT_CPGI_PATHS$hmc, "Adult CpG island hmC")
p12_cpgi_mc    <- load_cpgi_dmr(P12_CPGI_PATHS$mc,    "P12 CpG island mC")
p12_cpgi_hmc   <- load_cpgi_dmr(P12_CPGI_PATHS$hmc,   "P12 CpG island hmC")

# Annotate with nearest TSS gene
cat("\n--- Annotating CpG islands with nearest TSS ---\n")

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
all_tss <- GenomicFeatures::genes(txdb)

# Map Entrez IDs to gene symbols
entrez_to_symbol <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = names(all_tss),
  columns = "SYMBOL",
  keytype = "ENTREZID"
)
tss_symbols <- setNames(entrez_to_symbol$SYMBOL, entrez_to_symbol$ENTREZID)

annotate_nearest_gene <- function(cpgi_df) {
  if (is.null(cpgi_df)) return(NULL)
  cpgi_gr <- GRanges(seqnames = cpgi_df$chr,
                     ranges = IRanges(start = cpgi_df$start, end = cpgi_df$end))
  nearest_idx <- GenomicRanges::nearest(cpgi_gr, all_tss)
  cpgi_df$nearest_entrez <- names(all_tss)[nearest_idx]
  cpgi_df$nearest_gene <- tss_symbols[cpgi_df$nearest_entrez]
  dist_to_tss <- GenomicRanges::distance(cpgi_gr, all_tss[nearest_idx])
  cpgi_df$dist_to_tss <- dist_to_tss

  # Filter to promoter CpG islands (within 2kb of TSS)
  promoter <- cpgi_df$dist_to_tss <= 2000 & !is.na(cpgi_df$nearest_gene)
  cat(sprintf("    %d / %d islands within 2kb of a TSS (%.1f%%)\n",
              sum(promoter), nrow(cpgi_df), 100 * sum(promoter) / nrow(cpgi_df)))
  cpgi_df$is_promoter <- promoter
  cpgi_df
}

adult_cpgi_mc  <- annotate_nearest_gene(adult_cpgi_mc)
adult_cpgi_hmc <- annotate_nearest_gene(adult_cpgi_hmc)
p12_cpgi_mc    <- annotate_nearest_gene(p12_cpgi_mc)
p12_cpgi_hmc   <- annotate_nearest_gene(p12_cpgi_hmc)

# =============================================================================
# STEP 3: LOAD RNA-seq AND MATCH TO CpG ISLANDS
# =============================================================================

cat("\n--- Loading RNA-seq data ---\n")

load_rna <- function(filepath, label) {
  if (!file.exists(filepath)) {
    cat(sprintf("  %s: NOT FOUND\n", label))
    return(NULL)
  }
  rna <- read_excel(filepath) %>%
    select(gene = ensembl_gene_id, log2FC = log2FoldChange, padj, baseMean) %>%
    filter(!is.na(gene) & gene != "")
  cat(sprintf("  %s: %d genes, %d significant\n",
              label, nrow(rna), sum(rna$padj < 0.05, na.rm = TRUE)))
  rna
}

adult_rna <- load_rna(ADULT_RNA_FILE, "Adult RNA-seq")
p12_rna   <- load_rna(P12_RNA_FILE,   "P12 RNA-seq")

# Join CpG island DMRs (promoter subset) with RNA by nearest gene
join_cpgi_rna <- function(cpgi_df, rna_df, label) {
  if (is.null(cpgi_df) || is.null(rna_df)) return(NULL)
  promoter <- cpgi_df %>% filter(is_promoter)
  # Deduplicate to best island per gene (lowest q-value)
  promoter <- promoter %>%
    group_by(nearest_gene) %>%
    slice_min(dmr_qvalue, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  joined <- promoter %>%
    inner_join(rna_df, by = c("nearest_gene" = "gene"))
  cat(sprintf("  %s: %d promoter islands → %d matched to RNA\n",
              label, nrow(promoter), nrow(joined)))
  joined
}

adult_mc_rna  <- join_cpgi_rna(adult_cpgi_mc,  adult_rna, "Adult mC")
adult_hmc_rna <- join_cpgi_rna(adult_cpgi_hmc, adult_rna, "Adult hmC")
p12_mc_rna    <- join_cpgi_rna(p12_cpgi_mc,    p12_rna,   "P12 mC")
p12_hmc_rna   <- join_cpgi_rna(p12_cpgi_hmc,   p12_rna,   "P12 hmC")

# =============================================================================
# STEP 4: CORRELATION ANALYSIS
# =============================================================================

cat("\n--- CpG island methylation vs RNA correlations ---\n")

cpgi_corrs <- list()
cpgi_datasets <- list(
  "Adult CpG island mC"  = adult_mc_rna,
  "Adult CpG island hmC" = adult_hmc_rna,
  "P12 CpG island mC"    = p12_mc_rna,
  "P12 CpG island hmC"   = p12_hmc_rna
)

for (nm in names(cpgi_datasets)) {
  d <- cpgi_datasets[[nm]]
  if (is.null(d) || nrow(d) < 10) {
    cat(sprintf("  %s: too few data points\n", nm))
    next
  }
  ok <- !is.na(d$mod_difference) & !is.na(d$log2FC)
  ct <- cor.test(d$mod_difference[ok], d$log2FC[ok], method = "spearman")
  cpgi_corrs[[nm]] <- list(rho = as.numeric(ct$estimate), p = ct$p.value,
                            n = sum(ok))
  cat(sprintf("  %s: rho=%.3f (%s, n=%d)\n",
              nm, ct$estimate, fmt_p(ct$p.value), sum(ok)))
}

# =============================================================================
# STEP 4b: CpG ISLAND METHYLATION AT ESCAPER GENES SPECIFICALLY
# =============================================================================

cat("\n--- CpG island methylation at escaper genes ---\n")

escapers <- read.csv(file.path(BASE_DIR, "escapers_FINAL.csv"),
                     stringsAsFactors = FALSE)
escaper_genes <- unique(escapers$gene_symbol[escapers$gene_symbol != "" &
                                              !is.na(escapers$gene_symbol)])
cat(sprintf("  %d unique escaper genes\n", length(escaper_genes)))

cpgi_esc_corrs <- list()
cpgi_esc_datasets <- list()

for (nm_pair in list(
  list(full = "Adult CpG island mC",  esc = "Adult CpG island mC (escapers)", df = adult_mc_rna),
  list(full = "Adult CpG island hmC", esc = "Adult CpG island hmC (escapers)", df = adult_hmc_rna),
  list(full = "P12 CpG island mC",    esc = "P12 CpG island mC (escapers)",    df = p12_mc_rna),
  list(full = "P12 CpG island hmC",   esc = "P12 CpG island hmC (escapers)",   df = p12_hmc_rna)
)) {
  d <- nm_pair$df
  if (is.null(d)) next
  esc_sub <- d %>% filter(nearest_gene %in% escaper_genes)
  cpgi_esc_datasets[[nm_pair$esc]] <- esc_sub
  ok <- !is.na(esc_sub$mod_difference) & !is.na(esc_sub$log2FC)
  if (sum(ok) < 5) {
    cat(sprintf("  %s: only %d genes, skipping\n", nm_pair$esc, sum(ok)))
    next
  }
  ct <- cor.test(esc_sub$mod_difference[ok], esc_sub$log2FC[ok],
                 method = "spearman")
  cpgi_esc_corrs[[nm_pair$esc]] <- list(
    rho = as.numeric(ct$estimate), p = ct$p.value, n = sum(ok))
  cat(sprintf("  %s: rho=%.3f (%s, n=%d)\n",
              nm_pair$esc, ct$estimate, fmt_p(ct$p.value), sum(ok)))
}

# =============================================================================
# PANEL 97b: CpG ISLAND METHYLATION vs RNA SCATTER
# =============================================================================

cat("\n--- Panel 97b: CpG island methylation vs RNA scatter ---\n")

build_scatter <- function(joined_df, corr_info, title_label) {
  if (is.null(joined_df) || nrow(joined_df) < 10) return(NULL)

  p <- ggplot(joined_df, aes(x = mod_difference, y = log2FC)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(alpha = 0.3, size = 1, color = "#D95F02") +
    geom_smooth(method = "lm", se = TRUE, color = "grey30",
                linewidth = 0.7, alpha = 0.2) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5,
             size = 3.5, lineheight = 0.9,
             label = sprintf("ρ = %.3f\n%s\nn = %d",
                             corr_info$rho, fmt_p(corr_info$p), corr_info$n)) +
    labs(title = title_label,
         x = "CpG island Δ methylation (Mut − Ctrl)",
         y = "RNA log2FC (KO/WT)") +
    theme_biomodal(base_size = 10)
  p
}

scatter_plots <- list()
for (nm in names(cpgi_datasets)) {
  if (!nm %in% names(cpgi_corrs)) next
  scatter_plots[[nm]] <- build_scatter(cpgi_datasets[[nm]], cpgi_corrs[[nm]], nm)
}

scatter_plots <- Filter(Negate(is.null), scatter_plots)

if (length(scatter_plots) >= 2) {
  p97b <- wrap_plots(scatter_plots, nrow = 1) +
    plot_annotation(
      title = "CpG Island Methylation vs Expression (Genome-wide)",
      subtitle = "Promoter CpG islands (within 2kb of TSS), one per gene"
    )
} else if (length(scatter_plots) == 1) {
  p97b <- scatter_plots[[1]]
} else {
  cat("  No scatter plots generated\n")
  p97b <- NULL
}

if (!is.null(p97b)) {
  save_plot(p97b, "97b_cpg_island_vs_rna", w = 16, h = 5)
}

# =============================================================================
# PANEL 97c: COMPARISON — GENE BODY vs CpG ISLAND CORRELATION WITH RNA
# =============================================================================

cat("\n--- Panel 97c: Gene body vs CpG island correlation comparison ---\n")

# Gene-body correlations (from section 95 data)
gb_corrs <- list()
if (file.exists(SEC95_DMR_FILE)) {
  sec95 <- read.table(SEC95_DMR_FILE, header = TRUE, sep = "\t",
                      stringsAsFactors = FALSE)
  for (col_pair in list(
    c("adult_mC_diff", "Adult gene body mC"),
    c("adult_hmC_diff", "Adult gene body hmC"),
    c("p12_mC_diff", "P12 gene body mC"),
    c("p12_hmC_diff", "P12 gene body hmC")
  )) {
    ok <- !is.na(sec95$RNA_log2FC_KOvWT) & !is.na(sec95[[col_pair[1]]])
    if (sum(ok) < 5) next
    ct <- cor.test(sec95$RNA_log2FC_KOvWT[ok], sec95[[col_pair[1]]][ok],
                   method = "spearman")
    gb_corrs[[col_pair[2]]] <- list(rho = as.numeric(ct$estimate),
                                     p = ct$p.value, n = sum(ok))
  }
  cat("  Gene-body correlations loaded from section 95\n")
}

# Combine all correlations for comparison
all_corrs <- data.frame(
  region = character(), mark = character(),
  rho = numeric(), p = numeric(), n = integer(),
  stringsAsFactors = FALSE
)

for (nm in names(gb_corrs)) {
  all_corrs <- rbind(all_corrs, data.frame(
    region = "Gene body (escapers)",
    mark = nm, rho = gb_corrs[[nm]]$rho,
    p = gb_corrs[[nm]]$p, n = gb_corrs[[nm]]$n,
    stringsAsFactors = FALSE
  ))
}

for (nm in names(cpgi_corrs)) {
  all_corrs <- rbind(all_corrs, data.frame(
    region = "CpG island (genome-wide)",
    mark = nm, rho = cpgi_corrs[[nm]]$rho,
    p = cpgi_corrs[[nm]]$p, n = cpgi_corrs[[nm]]$n,
    stringsAsFactors = FALSE
  ))
}

for (nm in names(cpgi_esc_corrs)) {
  all_corrs <- rbind(all_corrs, data.frame(
    region = "CpG island (escapers)",
    mark = nm, rho = cpgi_esc_corrs[[nm]]$rho,
    p = cpgi_esc_corrs[[nm]]$p, n = cpgi_esc_corrs[[nm]]$n,
    stringsAsFactors = FALSE
  ))
}

all_corrs$sig <- ifelse(all_corrs$p < 0.05, "p < 0.05", "n.s.")

if (nrow(all_corrs) > 0) {
  p97c <- ggplot(all_corrs,
                 aes(x = reorder(mark, abs(rho)), y = rho, fill = region)) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_col(position = position_dodge(0.8), width = 0.7, alpha = 0.85) +
    geom_text(aes(label = sprintf("%+.3f", rho),
                  hjust = ifelse(rho >= 0, -0.1, 1.1)),
              position = position_dodge(0.8), size = 3, fontface = "bold") +
    scale_fill_manual(values = c("Gene body (escapers)" = "#984EA3",
                                 "CpG island (escapers)" = "#E7298A",
                                 "CpG island (genome-wide)" = "#FF7F00"),
                      name = NULL) +
    coord_flip() +
    labs(
      title = "Methylation-Expression Correlation: Gene Body vs CpG Island",
      subtitle = "Spearman ρ of methylation Δ vs RNA log2FC",
      x = NULL, y = "Spearman ρ with RNA log2FC"
    ) +
    theme_biomodal()

  save_plot(p97c, "97c_genebody_vs_island_comparison", w = 12, h = 7)
}

# =============================================================================
# PANEL 97d: COMPOSITE
# =============================================================================

cat("\n--- Panel 97d: Composite ---\n")

plots_available <- list()
if (exists("p97a")) plots_available$a <- p97a
if (!is.null(p97b)) plots_available$b <- p97b
if (exists("p97c") && nrow(all_corrs) > 0) plots_available$c <- p97c

if (length(plots_available) >= 3) {
  p97d <- plots_available$a / plots_available$b / plots_available$c +
    plot_annotation(
      title = "Section 97: CpG Island Methylation Analysis",
      tag_levels = "A"
    ) &
    theme(plot.tag = element_text(face = "bold", size = 14))
  save_plot(p97d, "97d_composite", w = 16, h = 20)
}

# =============================================================================
# OUTPUT TABLES
# =============================================================================

cat("\n--- Writing output tables ---\n")

# CpG island DMR + RNA merged table (adult, promoter islands)
if (!is.null(adult_mc_rna)) {
  adult_out <- adult_mc_rna %>%
    select(chr, start, end, nearest_gene, dist_to_tss,
           mean_mod_group1, mean_mod_group2, mod_difference,
           dmr_qvalue, significant, log2FC, padj)
  write.table(adult_out,
              file.path(TABLES_DIR, "97_adult_cpg_island_mc_rna.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  Adult mC CpG island table: %d rows\n", nrow(adult_out)))
}

# Correlation comparison table
if (nrow(all_corrs) > 0) {
  write.table(all_corrs,
              file.path(TABLES_DIR, "97_methylation_rna_correlation_comparison.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  Correlation comparison table: %d rows\n", nrow(all_corrs)))
}

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 97 COMPLETE\n")
cat("================================================================================\n")
cat("\n  PCA completed for:\n")
for (nm in names(pca_results)) {
  if (!is.null(pca_results[[nm]])) {
    cat(sprintf("    %s: PC1=%.1f%%, PC2=%.1f%%\n", nm,
                pca_results[[nm]]$pct_var[1], pca_results[[nm]]$pct_var[2]))
  }
}
cat("\n  CpG island methylation vs RNA (Spearman):\n")
cat("  Genome-wide:\n")
for (nm in names(cpgi_corrs)) {
  cat(sprintf("    %s: rho=%.3f (%s)\n",
              nm, cpgi_corrs[[nm]]$rho, fmt_p(cpgi_corrs[[nm]]$p)))
}
cat("  At escaper genes:\n")
for (nm in names(cpgi_esc_corrs)) {
  cat(sprintf("    %s: rho=%.3f (%s, n=%d)\n",
              nm, cpgi_esc_corrs[[nm]]$rho,
              fmt_p(cpgi_esc_corrs[[nm]]$p),
              cpgi_esc_corrs[[nm]]$n))
}
if (nrow(all_corrs) > 0) {
  cat("\n  Gene body vs CpG island comparison:\n")
  for (i in seq_len(nrow(all_corrs))) {
    cat(sprintf("    %-35s rho=%+.3f\n", all_corrs$mark[i], all_corrs$rho[i]))
  }
}
cat(sprintf("\n  Output: %s\n", SEC97_DIR))
cat("================================================================================\n")
