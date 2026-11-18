# viz_sections/section_96_escaper_histone_vs_rna.R
# Section 96: Histone Modification Changes vs Expression at B-Compartment Escapers
#
# Extracts adult histone/chromatin bigwig signal at the 113 escaper peaks,
# computes delta (mut − ctrl) per mark, and correlates each mark with
# RNA log2FC. Compares correlation strength across all epigenetic marks
# (histone + methylation) to show which changes track with expression.
#
# Figures:
#   96a: Multi-panel scatter — histone deltas vs RNA_log2FC
#   96b: Correlation comparison bar — all marks ranked by |rho| with RNA
#   96c: Composite
#
# Input:  escapers_FINAL.csv, HISTONE_BIGWIGS from _shared_config,
#         section 95 DMR lookup (for methylation comparison)
# Output: plots/visualizations/96_escaper_histone_vs_rna/, tables/96_*.tsv

source("viz_sections/_shared_config.R")

select    <- dplyr::select
filter    <- dplyr::filter
slice_min <- dplyr::slice_min

# =============================================================================
# SECTION 96 CONFIGURATION
# =============================================================================

cat("================================================================================\n")
cat("SECTION 96: HISTONE MODIFICATION CHANGES vs EXPRESSION AT ESCAPERS\n")
cat("  Which epigenetic marks track most closely with expression change?\n")
cat("================================================================================\n\n")

SEC96_DIR <- file.path(OUTPUT_DIR, "96_escaper_histone_vs_rna")
dir.create(SEC96_DIR, recursive = TRUE, showWarnings = FALSE)

ESCAPER_FILE   <- file.path(BASE_DIR, "escapers_FINAL.csv")
SIGNAL_CACHE   <- file.path(TABLES_DIR, "96_escaper_histone_signal.tsv")
SEC95_DMR_FILE <- file.path(TABLES_DIR, "95_escaper_methylation_dmr_lookup.tsv")

# Histone bigwig pairs to extract (name, ctrl_path, mut_path)
HISTONE_MARKS <- list(
  list(name = "H3K27ac",    ctrl = HISTONE_BIGWIGS$k27ac_ctrl,  mut = HISTONE_BIGWIGS$k27ac_mut),
  list(name = "H3K27me3",   ctrl = HISTONE_BIGWIGS$k27me3_ctrl, mut = HISTONE_BIGWIGS$k27me3_mut),
  list(name = "H2AK119ub",  ctrl = HISTONE_BIGWIGS$k119ub_ctrl, mut = HISTONE_BIGWIGS$k119ub_mut),
  list(name = "ATAC",        ctrl = HISTONE_BIGWIGS$atac_ctrl,   mut = HISTONE_BIGWIGS$atac_mut),
  list(name = "H3K4me3",    ctrl = HISTONE_BIGWIGS$k4me3_ctrl,  mut = HISTONE_BIGWIGS$k4me3_mut),
  list(name = "H3K36me3",   ctrl = HISTONE_BIGWIGS$k36me3_ctrl, mut = HISTONE_BIGWIGS$k36me3_mut),
  list(name = "H3K27me1",   ctrl = HISTONE_BIGWIGS$k27me1_ctrl, mut = HISTONE_BIGWIGS$k27me1_mut),
  list(name = "MeCP2",      ctrl = MECP2_FILES$ctrl_bw,         mut = MECP2_FILES$mut_bw)
)

fmt_p <- function(p) {
  if (is.na(p) || !is.finite(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC96_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# STEP 1: LOAD ESCAPER LOCI AND RNA DATA
# =============================================================================

cat("--- Loading escaper loci ---\n")
escapers <- read.csv(ESCAPER_FILE, stringsAsFactors = FALSE)
has_gene <- escapers$gene_symbol != "" & !is.na(escapers$gene_symbol)
cat(sprintf("  %d peaks (%d annotated)\n", nrow(escapers), sum(has_gene)))

peak_gr <- GRanges(
  seqnames = escapers$peak_chrom,
  ranges   = IRanges(start = escapers$peak_start, end = escapers$peak_end)
)

# =============================================================================
# STEP 2: EXTRACT HISTONE BIGWIG SIGNAL AT ESCAPER PEAKS
# =============================================================================

extract_bw_signal <- function(bw_path, query_gr, label) {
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
  n_valid <- sum(!is.na(result) & result > 0)
  cat(sprintf(" median=%.3f, valid=%d/%d\n",
              median(result, na.rm = TRUE), n_valid, length(result)))
  result
}

if (file.exists(SIGNAL_CACHE)) {
  cat("\n--- Loading cached histone signal ---\n")
  histone_signal <- read.table(SIGNAL_CACHE, header = TRUE, sep = "\t",
                               stringsAsFactors = FALSE)
  cat(sprintf("  Loaded %d peaks × %d columns\n",
              nrow(histone_signal), ncol(histone_signal)))
} else {
  cat("\n--- Extracting histone BigWig signal at escaper peaks ---\n\n")
  histone_signal <- data.frame(
    peak_chrom  = escapers$peak_chrom,
    peak_start  = escapers$peak_start,
    peak_end    = escapers$peak_end,
    gene_symbol = escapers$gene_symbol,
    stringsAsFactors = FALSE
  )

  for (m in HISTONE_MARKS) {
    cat(sprintf("  --- %s ---\n", m$name))
    ctrl_col <- paste0(m$name, "_ctrl")
    mut_col  <- paste0(m$name, "_mut")
    histone_signal[[ctrl_col]] <- extract_bw_signal(m$ctrl, peak_gr, paste(m$name, "ctrl"))
    histone_signal[[mut_col]]  <- extract_bw_signal(m$mut,  peak_gr, paste(m$name, "mut"))
    histone_signal[[paste0(m$name, "_delta")]] <-
      histone_signal[[mut_col]] - histone_signal[[ctrl_col]]
  }

  write.table(histone_signal, SIGNAL_CACHE, sep = "\t",
              row.names = FALSE, quote = FALSE)
  cat(sprintf("\n  Cached to %s\n", SIGNAL_CACHE))
}

# =============================================================================
# STEP 3: MERGE WITH RNA AND METHYLATION, DEDUPLICATE PER GENE
# =============================================================================

cat("\n--- Merging with RNA and methylation data ---\n")

# Add escaper metadata
merged <- histone_signal %>%
  left_join(
    escapers %>% select(peak_chrom, peak_start, peak_end, gene_symbol,
                        gene_length_kb, peak_dist_to_TSS,
                        RNA_log2FC_KOvWT, RNA_padj,
                        K27ac_log2FC_KOvWT, adult_PC1_WT),
    by = c("peak_chrom", "peak_start", "peak_end", "gene_symbol")
  )

# Add methylation deltas from section 95
if (file.exists(SEC95_DMR_FILE)) {
  meth_data <- read.table(SEC95_DMR_FILE, header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE)
  meth_cols <- meth_data %>%
    select(gene, adult_mC_diff, adult_hmC_diff)
  merged <- merged %>%
    left_join(meth_cols, by = c("gene_symbol" = "gene"))
  cat("  Added methylation deltas from section 95\n")
} else {
  cat("  WARNING: section 95 DMR lookup not found, no methylation comparison\n")
  merged$adult_mC_diff  <- NA_real_
  merged$adult_hmC_diff <- NA_real_
}

# Deduplicate to one row per gene (take peak nearest TSS)
gene_df <- merged %>%
  filter(gene_symbol != "" & !is.na(gene_symbol) &
         !is.na(RNA_log2FC_KOvWT)) %>%
  group_by(gene_symbol) %>%
  dplyr::slice_min(abs(peak_dist_to_TSS), n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

cat(sprintf("  %d genes with RNA + histone data\n", nrow(gene_df)))

# =============================================================================
# STEP 4: CORRELATION ANALYSIS
# =============================================================================

cat("\n--- Spearman correlations: mark delta vs RNA_log2FC ---\n")

# Collect all delta columns (histone + methylation)
mark_names <- c(sapply(HISTONE_MARKS, `[[`, "name"), "adult_mC", "adult_hmC")
delta_cols <- c(paste0(sapply(HISTONE_MARKS, `[[`, "name"), "_delta"),
                "adult_mC_diff", "adult_hmC_diff")

corr_results <- data.frame(
  mark = character(), delta_col = character(),
  rho = numeric(), p = numeric(), n = integer(),
  stringsAsFactors = FALSE
)

for (i in seq_along(mark_names)) {
  col <- delta_cols[i]
  if (!col %in% colnames(gene_df)) next
  ok <- !is.na(gene_df$RNA_log2FC_KOvWT) & !is.na(gene_df[[col]])
  if (sum(ok) < 5) next
  ct <- cor.test(gene_df$RNA_log2FC_KOvWT[ok], gene_df[[col]][ok],
                 method = "spearman")
  corr_results <- rbind(corr_results, data.frame(
    mark = mark_names[i], delta_col = col,
    rho = as.numeric(ct$estimate), p = ct$p.value, n = sum(ok),
    stringsAsFactors = FALSE
  ))
}

corr_results <- corr_results[order(-abs(corr_results$rho)), ]

cat("  Ranked by |rho|:\n")
for (i in seq_len(nrow(corr_results))) {
  cat(sprintf("    %-12s rho=%+.3f (%s, n=%d)\n",
              corr_results$mark[i], corr_results$rho[i],
              fmt_p(corr_results$p[i]), corr_results$n[i]))
}

# =============================================================================
# PANEL 96a: MULTI-PANEL SCATTER — HISTONE DELTAS vs RNA
# =============================================================================

cat("\n--- Panel 96a: Histone delta vs RNA scatter ---\n")

# Select marks to plot (top 6 histone + 2 methylation)
marks_to_plot <- c("H3K27ac", "H3K27me3", "H2AK119ub", "ATAC",
                   "H3K4me3", "H3K36me3")

scatter_long <- gene_df %>%
  select(gene_symbol, RNA_log2FC_KOvWT, gene_length_kb,
         all_of(paste0(marks_to_plot, "_delta"))) %>%
  tidyr::pivot_longer(
    cols = ends_with("_delta"),
    names_to = "mark",
    values_to = "delta"
  ) %>%
  mutate(mark = gsub("_delta$", "", mark)) %>%
  filter(!is.na(delta) & !is.na(RNA_log2FC_KOvWT))

# Add correlation annotations
corr_labels <- corr_results %>%
  filter(mark %in% marks_to_plot) %>%
  mutate(label = sprintf("ρ = %+.3f\n%s", rho, sapply(p, fmt_p)))

scatter_long <- scatter_long %>%
  left_join(corr_labels %>% select(mark, label), by = "mark")

# Order facets by |rho|
mark_order <- corr_results$mark[corr_results$mark %in% marks_to_plot]
scatter_long$mark <- factor(scatter_long$mark, levels = mark_order)

p96a <- ggplot(scatter_long,
               aes(x = delta, y = RNA_log2FC_KOvWT)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_smooth(method = "lm", se = TRUE, color = "grey40",
              linewidth = 0.7, alpha = 0.15) +
  geom_point(aes(size = gene_length_kb), alpha = 0.6, color = "#D95F02") +
  geom_text(data = scatter_long %>%
              dplyr::distinct(mark, label),
            aes(label = label),
            x = Inf, y = -Inf, hjust = 1.1, vjust = -0.3,
            size = 3, lineheight = 0.9) +
  facet_wrap(~ mark, scales = "free_x", nrow = 2) +
  scale_size_continuous(range = c(1, 4), guide = "none") +
  labs(
    title = "Histone Modification Change vs Expression at Escapers",
    subtitle = sprintf(
      "%d genes | Facets ordered by |Spearman ρ| with RNA log2FC",
      nrow(gene_df)),
    x = "Signal delta (Mut − Ctrl)", y = "RNA log2FC (KO/WT)"
  ) +
  theme_biomodal() +
  theme(strip.text = element_text(face = "bold", size = 11))

save_plot(p96a, "96a_histone_vs_rna_scatter", w = 14, h = 9)

# =============================================================================
# PANEL 96b: CORRELATION COMPARISON BAR — ALL MARKS RANKED
# =============================================================================

cat("\n--- Panel 96b: Correlation comparison ---\n")

# Classify as histone or methylation
corr_results$type <- ifelse(
  corr_results$mark %in% c("adult_mC", "adult_hmC"),
  "Methylation", "Histone/Chromatin"
)

corr_results$mark_label <- corr_results$mark
corr_results$mark_label[corr_results$mark == "adult_mC"]  <- "5mC (gene body)"
corr_results$mark_label[corr_results$mark == "adult_hmC"] <- "5hmC (gene body)"

corr_results$sig <- ifelse(corr_results$p < 0.05, "p < 0.05", "n.s.")

p96b <- ggplot(corr_results,
               aes(x = reorder(mark_label, abs(rho)),
                   y = rho, fill = type)) +
  geom_hline(yintercept = 0, color = "grey50") +
  geom_col(width = 0.7, alpha = 0.85) +
  geom_text(aes(label = sprintf("%+.3f", rho),
                hjust = ifelse(rho >= 0, -0.1, 1.1)),
            size = 3.5, fontface = "bold") +
  geom_point(aes(shape = sig), y = 0, size = 2, show.legend = FALSE) +
  scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 1)) +
  scale_fill_manual(values = c("Histone/Chromatin" = "#4DAF4A",
                               "Methylation" = "#984EA3"),
                    name = NULL) +
  coord_flip() +
  labs(
    title = "Epigenetic Mark Correlation with Expression (Escapers)",
    subtitle = "Spearman ρ of mark delta vs RNA log2FC | Filled = p < 0.05",
    x = NULL, y = "Spearman ρ with RNA log2FC"
  ) +
  theme_biomodal()

save_plot(p96b, "96b_correlation_comparison", w = 10, h = 7)

# =============================================================================
# PANEL 96c: COMPOSITE
# =============================================================================

cat("\n--- Panel 96c: Composite ---\n")

p96c <- (p96a | p96b) +
  plot_layout(widths = c(2, 1)) +
  plot_annotation(
    title = "Section 96: Epigenetic Changes vs Expression at B-Compartment Escapers",
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 14))

save_plot(p96c, "96c_composite", w = 22, h = 10)

# =============================================================================
# OUTPUT TABLES
# =============================================================================

cat("\n--- Writing output tables ---\n")

# Histone signal per peak
write.table(histone_signal,
            file.path(TABLES_DIR, "96_escaper_histone_signal.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Correlation summary
write.table(corr_results,
            file.path(TABLES_DIR, "96_escaper_histone_rna_correlations.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("  Tables written to %s\n", TABLES_DIR))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 96 COMPLETE\n")
cat("================================================================================\n")
cat(sprintf("  Peaks: %d | Genes: %d\n", nrow(escapers), nrow(gene_df)))
cat("\n  Mark correlations with RNA (ranked by |ρ|):\n")
for (i in seq_len(nrow(corr_results))) {
  star <- ifelse(corr_results$p[i] < 0.05, "*", " ")
  cat(sprintf("    %s %-18s rho=%+.3f (%s)\n",
              star, corr_results$mark_label[i],
              corr_results$rho[i], fmt_p(corr_results$p[i])))
}
cat(sprintf("\n  Output: %s\n", SEC96_DIR))
cat("================================================================================\n")
