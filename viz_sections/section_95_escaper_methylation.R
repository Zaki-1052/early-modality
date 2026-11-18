# viz_sections/section_95_escaper_methylation.R
# Section 95: Methylation Status at B-Compartment Escaper Loci
#
# Tests whether the 113 K27ac peaks that gain signal in Bap1 KO despite sitting
# in B compartment also show changes in CG 5mC and 5hmC. Combines gene-body DMR
# lookup (formal significance from modality XPLR) with bigwig signal extraction
# at peak windows (400bp) and gene bodies. Both adult (P60) and P12 timepoints.
#
# Figures:
#   95a: DMR significance enrichment (escapers vs genome-wide)
#   95b: Methylation levels at escaper gene bodies (ctrl vs mut)
#   95c: mC vs hmC delta scatter (adult, colored by K27ac FC)
#   95d: Per-peak methylation delta heatmap
#   95e: Timepoint comparison (adult vs P12 methylation change)
#   95f: Composite
#
# Input:  escapers_FINAL.csv, adult + P12 DMR BEDs, adult + P12 methylation BigWigs
# Output: plots/visualizations/95_escaper_methylation/, tables/escaper_methylation_*.tsv

source("viz_sections/_shared_config.R")

# AnnotationDbi (via org.Mm.eg.db) masks dplyr::select; stats masks dplyr::filter.
select    <- dplyr::select
filter    <- dplyr::filter
slice_min <- dplyr::slice_min

# =============================================================================
# SECTION 95 CONFIGURATION
# =============================================================================

cat("================================================================================\n")
cat("SECTION 95: METHYLATION STATUS AT B-COMPARTMENT ESCAPER LOCI\n")
cat("  Do B-compartment peaks gaining K27ac/ATAC/expression also change methylation?\n")
cat("================================================================================\n\n")

SEC95_DIR <- file.path(OUTPUT_DIR, "95_escaper_methylation")
dir.create(SEC95_DIR, recursive = TRUE, showWarnings = FALSE)

ESCAPER_FILE <- file.path(BASE_DIR, "escapers_FINAL.csv")

# Adult (P60) DMR paths — run-5, gene body, CG context
ADULT_DMR_DIR <- file.path(
  REPO_ROOT,
  "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
  "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818"
)
ADULT_DMR_PATHS <- list(
  mc  = file.path(ADULT_DMR_DIR, "DMR_mc_control__mutant_20260402_191818.bed"),
  hmc = file.path(ADULT_DMR_DIR, "DMR_hmc_control__mutant_20260402_191818.bed")
)

# P12 DMR paths (from _shared_config DATA_PATHS)
P12_DMR_PATHS <- list(
  mc  = DATA_PATHS$mc_dmr,
  hmc = DATA_PATHS$hmc_dmr
)

# P12 methylation bigwigs (per-CpG resolution, in-repo)
P12_METH_BW <- list(
  mc_ctrl  = file.path(BASE_DIR, "bw/merged_percpg/CG_mc_ctrl.bw"),
  mc_mut   = file.path(BASE_DIR, "bw/merged_percpg/CG_mc_mut.bw"),
  hmc_ctrl = file.path(BASE_DIR, "bw/merged_percpg/CG_hmc_ctrl.bw"),
  hmc_mut  = file.path(BASE_DIR, "bw/merged_percpg/CG_hmc_mut.bw")
)

# Adult methylation bigwigs (from _shared_config METHYLATION_BIGWIGS)
ADULT_METH_BW <- list(
  mc_ctrl  = METHYLATION_BIGWIGS$cg_mc_ctrl,
  mc_mut   = METHYLATION_BIGWIGS$cg_mc_mut,
  hmc_ctrl = METHYLATION_BIGWIGS$cg_hmc_ctrl,
  hmc_mut  = METHYLATION_BIGWIGS$cg_hmc_mut
)

PEAK_SIGNAL_CACHE <- file.path(TABLES_DIR, "95_escaper_peak_signal.tsv")
GENE_SIGNAL_CACHE <- file.path(TABLES_DIR, "95_escaper_gene_signal.tsv")

fmt_p <- function(p) {
  if (is.na(p) || !is.finite(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC95_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# STEP 1: LOAD AND PREPARE LOCI
# =============================================================================

cat("--- Loading escaper loci ---\n")
escapers <- read.csv(ESCAPER_FILE, stringsAsFactors = FALSE)
n_total <- nrow(escapers)
has_gene <- escapers$gene_symbol != "" & !is.na(escapers$gene_symbol)
n_annotated <- sum(has_gene)
cat(sprintf("  %d peaks total, %d with gene annotations, %d intergenic\n",
            n_total, n_annotated, n_total - n_annotated))

# Peak GRanges — all 113 peaks (400 bp windows)
peak_gr <- GRanges(
  seqnames = escapers$peak_chrom,
  ranges   = IRanges(start = escapers$peak_start, end = escapers$peak_end)
)
mcols(peak_gr)$gene_symbol <- escapers$gene_symbol
mcols(peak_gr)$peak_idx    <- seq_len(n_total)

# Gene-body GRanges — annotated loci, one per unique gene
annotated <- escapers[has_gene, ]
gene_dedup <- annotated %>%
  dplyr::distinct(gene_symbol, .keep_all = TRUE)

gene_gr <- GRanges(
  seqnames = gene_dedup$peak_chrom,
  ranges   = IRanges(
    start = as.integer(pmin(gene_dedup$gene_start, gene_dedup$gene_end)),
    end   = as.integer(pmax(gene_dedup$gene_start, gene_dedup$gene_end))
  )
)
mcols(gene_gr)$gene_symbol <- gene_dedup$gene_symbol
n_unique_genes <- length(gene_gr)
cat(sprintf("  %d unique genes for gene-body analysis\n\n", n_unique_genes))

# =============================================================================
# STEP 2: GENE-BODY DMR LOOKUP
# =============================================================================

cat("--- Loading DMR tables ---\n")
adult_mc  <- load_dmr_bed(ADULT_DMR_PATHS$mc)
adult_hmc <- load_dmr_bed(ADULT_DMR_PATHS$hmc)
p12_mc    <- load_dmr_bed(P12_DMR_PATHS$mc)
p12_hmc   <- load_dmr_bed(P12_DMR_PATHS$hmc)

cat(sprintf("  Adult mC: %d genes | Adult hmC: %d genes\n", nrow(adult_mc), nrow(adult_hmc)))
cat(sprintf("  P12 mC:   %d genes | P12 hmC:   %d genes\n", nrow(p12_mc), nrow(p12_hmc)))

lookup_dmr <- function(dmr_df, genes, prefix) {
  matched <- dmr_df %>%
    filter(gene %in% genes) %>%
    group_by(gene) %>%
    slice_min(dmr_qvalue, n = 1, with_ties = FALSE) %>%
    ungroup()

  cat(sprintf("  %s: matched %d / %d escaper genes", prefix, nrow(matched), length(genes)))
  unmatched <- setdiff(genes, matched$gene)
  if (length(unmatched) > 0) {
    cat(sprintf(" (unmatched: %s)", paste(head(unmatched, 5), collapse = ", ")))
    if (length(unmatched) > 5) cat(sprintf(" +%d more", length(unmatched) - 5))
  }
  cat("\n")

  out <- data.frame(gene = matched$gene, stringsAsFactors = FALSE)
  out[[paste0(prefix, "_ctrl")]] <- matched$mean_mod_group1
  out[[paste0(prefix, "_mut")]]  <- matched$mean_mod_group2
  out[[paste0(prefix, "_diff")]] <- matched$mod_difference
  out[[paste0(prefix, "_qval")]] <- matched$dmr_qvalue
  out[[paste0(prefix, "_sig")]]  <- matched$significant
  out
}

cat("\n--- Matching escaper genes to DMR tables ---\n")
escaper_genes <- unique(annotated$gene_symbol)

adult_mc_lu  <- lookup_dmr(adult_mc,  escaper_genes, "adult_mC")
adult_hmc_lu <- lookup_dmr(adult_hmc, escaper_genes, "adult_hmC")
p12_mc_lu    <- lookup_dmr(p12_mc,    escaper_genes, "p12_mC")
p12_hmc_lu   <- lookup_dmr(p12_hmc,   escaper_genes, "p12_hmC")

dmr_merged <- adult_mc_lu %>%
  full_join(adult_hmc_lu, by = "gene") %>%
  full_join(p12_mc_lu, by = "gene") %>%
  full_join(p12_hmc_lu, by = "gene")

escaper_meta <- gene_dedup %>%
  select(gene_symbol, gene_length_kb, gene_strand,
         K27ac_log2FC_KOvWT, K27ac_FDR,
         RNA_log2FC_KOvWT, RNA_padj,
         ATAC_log2FC_KOvWT, delta_ATAC_bigwig,
         adult_PC1_WT, adult_PC1_KO)

dmr_merged <- dmr_merged %>%
  left_join(escaper_meta, by = c("gene" = "gene_symbol"))

cat(sprintf("\n  Merged DMR table: %d genes × %d columns\n", nrow(dmr_merged), ncol(dmr_merged)))

# =============================================================================
# STEP 3: GENOME-WIDE BACKGROUND STATISTICS
# =============================================================================

cat("\n--- Genome-wide background ---\n")

gw_list <- list(
  adult_mC = adult_mc, adult_hmC = adult_hmc,
  p12_mC   = p12_mc,   p12_hmC   = p12_hmc
)

gw_stats <- data.frame(
  mark     = names(gw_list),
  n_genes  = sapply(gw_list, nrow),
  n_sig    = sapply(gw_list, function(d) sum(d$significant)),
  med_diff = sapply(gw_list, function(d) median(d$mod_difference, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
gw_stats$frac_sig <- gw_stats$n_sig / gw_stats$n_genes

# Escaper significance rates
n_esc <- nrow(dmr_merged)
esc_sig_cols <- c("adult_mC_sig", "adult_hmC_sig", "p12_mC_sig", "p12_hmC_sig")
esc_n_sig <- sapply(esc_sig_cols, function(col) sum(dmr_merged[[col]], na.rm = TRUE))
esc_frac  <- esc_n_sig / n_esc

# Fisher's exact tests
fisher_results <- mapply(function(esc_s, gw_s, gw_n) {
  mat <- matrix(c(esc_s, n_esc - esc_s, gw_s, gw_n - gw_s), nrow = 2)
  ft <- fisher.test(mat)
  data.frame(or = as.numeric(ft$estimate), p = ft$p.value)
}, esc_n_sig, gw_stats$n_sig, gw_stats$n_genes, SIMPLIFY = FALSE)
fisher_df <- do.call(rbind, fisher_results)
fisher_df$mark <- gw_stats$mark

cat("  Enrichment of significant DMRs among escapers:\n")
for (i in seq_len(nrow(gw_stats))) {
  cat(sprintf("    %s: genome-wide %.1f%%, escapers %.1f%% (OR=%.2f, %s)\n",
              gw_stats$mark[i],
              gw_stats$frac_sig[i] * 100,
              esc_frac[i] * 100,
              fisher_df$or[i],
              fmt_p(fisher_df$p[i])))
}

# =============================================================================
# STEP 4: BIGWIG SIGNAL EXTRACTION
# =============================================================================

extract_bw_signal <- function(bw_path, query_gr, label) {
  if (!file.exists(bw_path)) {
    cat(sprintf("  SKIP %s — file not found: %s\n", label, bw_path))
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
  cat(sprintf(" median=%.4f, valid=%d/%d\n",
              median(result, na.rm = TRUE), n_valid, length(result)))
  result
}

# --- Peak-level extraction (113 peaks × 8 bigwigs) ---
if (file.exists(PEAK_SIGNAL_CACHE)) {
  cat("\n--- Loading cached peak signal ---\n")
  peak_signal <- read.table(PEAK_SIGNAL_CACHE, header = TRUE, sep = "\t",
                            stringsAsFactors = FALSE)
  cat(sprintf("  Loaded %d peaks × %d columns\n", nrow(peak_signal), ncol(peak_signal)))
} else {
  cat("\n--- Extracting BigWig signal at 113 escaper peaks ---\n\n")
  peak_signal <- data.frame(
    peak_chrom = escapers$peak_chrom,
    peak_start = escapers$peak_start,
    peak_end   = escapers$peak_end,
    gene_symbol = escapers$gene_symbol,
    stringsAsFactors = FALSE
  )

  cat("  Adult BigWigs:\n")
  peak_signal$adult_mC_ctrl  <- extract_bw_signal(ADULT_METH_BW$mc_ctrl,  peak_gr, "adult_mC_ctrl")
  peak_signal$adult_mC_mut   <- extract_bw_signal(ADULT_METH_BW$mc_mut,   peak_gr, "adult_mC_mut")
  peak_signal$adult_hmC_ctrl <- extract_bw_signal(ADULT_METH_BW$hmc_ctrl, peak_gr, "adult_hmC_ctrl")
  peak_signal$adult_hmC_mut  <- extract_bw_signal(ADULT_METH_BW$hmc_mut,  peak_gr, "adult_hmC_mut")

  cat("\n  P12 BigWigs:\n")
  peak_signal$p12_mC_ctrl  <- extract_bw_signal(P12_METH_BW$mc_ctrl,  peak_gr, "p12_mC_ctrl")
  peak_signal$p12_mC_mut   <- extract_bw_signal(P12_METH_BW$mc_mut,   peak_gr, "p12_mC_mut")
  peak_signal$p12_hmC_ctrl <- extract_bw_signal(P12_METH_BW$hmc_ctrl, peak_gr, "p12_hmC_ctrl")
  peak_signal$p12_hmC_mut  <- extract_bw_signal(P12_METH_BW$hmc_mut,  peak_gr, "p12_hmC_mut")

  peak_signal$adult_mC_delta  <- peak_signal$adult_mC_mut  - peak_signal$adult_mC_ctrl
  peak_signal$adult_hmC_delta <- peak_signal$adult_hmC_mut - peak_signal$adult_hmC_ctrl
  peak_signal$p12_mC_delta    <- peak_signal$p12_mC_mut    - peak_signal$p12_mC_ctrl
  peak_signal$p12_hmC_delta   <- peak_signal$p12_hmC_mut   - peak_signal$p12_hmC_ctrl

  write.table(peak_signal, PEAK_SIGNAL_CACHE, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("\n  Cached to %s\n", PEAK_SIGNAL_CACHE))
}

# --- Gene-body extraction (~70 genes × 8 bigwigs) ---
if (file.exists(GENE_SIGNAL_CACHE)) {
  cat("\n--- Loading cached gene-body signal ---\n")
  gene_signal <- read.table(GENE_SIGNAL_CACHE, header = TRUE, sep = "\t",
                            stringsAsFactors = FALSE)
  cat(sprintf("  Loaded %d genes × %d columns\n", nrow(gene_signal), ncol(gene_signal)))
} else {
  cat("\n--- Extracting BigWig signal at escaper gene bodies ---\n\n")
  gene_signal <- data.frame(
    gene_symbol = gene_dedup$gene_symbol,
    gene_length_kb = gene_dedup$gene_length_kb,
    stringsAsFactors = FALSE
  )

  cat("  Adult BigWigs:\n")
  gene_signal$adult_mC_ctrl  <- extract_bw_signal(ADULT_METH_BW$mc_ctrl,  gene_gr, "adult_mC_ctrl")
  gene_signal$adult_mC_mut   <- extract_bw_signal(ADULT_METH_BW$mc_mut,   gene_gr, "adult_mC_mut")
  gene_signal$adult_hmC_ctrl <- extract_bw_signal(ADULT_METH_BW$hmc_ctrl, gene_gr, "adult_hmC_ctrl")
  gene_signal$adult_hmC_mut  <- extract_bw_signal(ADULT_METH_BW$hmc_mut,  gene_gr, "adult_hmC_mut")

  cat("\n  P12 BigWigs:\n")
  gene_signal$p12_mC_ctrl  <- extract_bw_signal(P12_METH_BW$mc_ctrl,  gene_gr, "p12_mC_ctrl")
  gene_signal$p12_mC_mut   <- extract_bw_signal(P12_METH_BW$mc_mut,   gene_gr, "p12_mC_mut")
  gene_signal$p12_hmC_ctrl <- extract_bw_signal(P12_METH_BW$hmc_ctrl, gene_gr, "p12_hmC_ctrl")
  gene_signal$p12_hmC_mut  <- extract_bw_signal(P12_METH_BW$hmc_mut,  gene_gr, "p12_hmC_mut")

  gene_signal$adult_mC_delta  <- gene_signal$adult_mC_mut  - gene_signal$adult_mC_ctrl
  gene_signal$adult_hmC_delta <- gene_signal$adult_hmC_mut - gene_signal$adult_hmC_ctrl
  gene_signal$p12_mC_delta    <- gene_signal$p12_mC_mut    - gene_signal$p12_mC_ctrl
  gene_signal$p12_hmC_delta   <- gene_signal$p12_hmC_mut   - gene_signal$p12_hmC_ctrl

  write.table(gene_signal, GENE_SIGNAL_CACHE, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("\n  Cached to %s\n", GENE_SIGNAL_CACHE))
}

# =============================================================================
# PANEL A: DMR SIGNIFICANCE ENRICHMENT
# =============================================================================

cat("\n--- Panel A: DMR significance enrichment ---\n")

enrich_df <- data.frame(
  mark      = rep(c("5mC", "5hmC", "5mC", "5hmC"), 2),
  timepoint = rep(c("Adult", "Adult", "P12", "P12"), 2),
  group     = c(rep("Escapers", 4), rep("Genome-wide", 4)),
  frac_sig  = c(esc_frac, gw_stats$frac_sig),
  stringsAsFactors = FALSE
)
enrich_df$label <- paste(enrich_df$timepoint, enrich_df$mark)

# Add Fisher p-values for annotation
enrich_df$fisher_p <- NA
enrich_df$fisher_p[enrich_df$group == "Escapers"] <- fisher_df$p

p95a <- ggplot(enrich_df, aes(x = label, y = frac_sig * 100, fill = group)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Escapers" = "#D95F02", "Genome-wide" = "grey60"),
                    name = NULL) +
  geom_text(data = enrich_df %>% filter(group == "Escapers"),
            aes(label = sprintf("%.0f%%", frac_sig * 100)),
            position = position_dodge(0.8), vjust = -0.5, size = 3.5, fontface = "bold") +
  geom_text(data = enrich_df %>% filter(group == "Escapers" & !is.na(fisher_p)),
            aes(label = ifelse(fisher_p < 0.001,
                               sprintf("OR=%.1f\n%s", fisher_df$or, sapply(fisher_p, fmt_p)),
                               sprintf("OR=%.1f\np=%.3f", fisher_df$or, fisher_p)),
                y = frac_sig * 100 + 8),
            position = position_dodge(0.8), size = 2.8, lineheight = 0.9) +
  labs(
    title = "Methylation DMR Enrichment Among B-Compartment Escapers",
    subtitle = sprintf("Escapers: %d genes | Fisher's exact test vs genome-wide rate", n_esc),
    x = NULL, y = "Genes with significant DMR (%)"
  ) +
  theme_biomodal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_plot(p95a, "95a_dmr_enrichment", w = 9, h = 6)

# =============================================================================
# PANEL B: METHYLATION LEVELS AT ESCAPER GENE BODIES
# =============================================================================

cat("\n--- Panel B: Methylation levels ---\n")

# Reshape DMR data for paired plotting
paired_data <- dmr_merged %>%
  select(gene, starts_with("adult_mC_ctrl"), starts_with("adult_mC_mut"),
         starts_with("adult_hmC_ctrl"), starts_with("adult_hmC_mut"),
         starts_with("p12_mC_ctrl"), starts_with("p12_mC_mut"),
         starts_with("p12_hmC_ctrl"), starts_with("p12_hmC_mut")) %>%
  pivot_longer(
    cols = -gene,
    names_to = c("timepoint", "mark", "condition"),
    names_pattern = "^(adult|p12)_(mC|hmC)_(ctrl|mut)$",
    values_to = "methylation"
  ) %>%
  filter(!is.na(methylation)) %>%
  mutate(
    timepoint = factor(ifelse(timepoint == "adult", "Adult", "P12"),
                       levels = c("Adult", "P12")),
    mark = factor(ifelse(mark == "mC", "5mC", "5hmC"), levels = c("5mC", "5hmC")),
    condition = factor(ifelse(condition == "ctrl", "Control", "Mutant"),
                       levels = c("Control", "Mutant"))
  )

p95b <- ggplot(paired_data, aes(x = condition, y = methylation)) +
  geom_line(aes(group = gene), alpha = 0.25, color = "grey50") +
  geom_point(aes(color = condition), size = 1.5, alpha = 0.6) +
  geom_boxplot(aes(fill = condition), alpha = 0.3, width = 0.5,
               outlier.shape = NA, color = "grey30") +
  facet_grid(mark ~ timepoint, scales = "free_y") +
  scale_color_manual(values = c("Control" = "#2166AC", "Mutant" = "#B2182B")) +
  scale_fill_manual(values = c("Control" = "#2166AC", "Mutant" = "#B2182B")) +
  labs(
    title = "Gene-Body Methylation at B-Compartment Escapers",
    subtitle = sprintf("%d genes | Paired lines connect the same gene across conditions", n_esc),
    x = NULL, y = "Mean methylation fraction"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

# Wilcoxon paired test per panel
paired_wide <- paired_data %>%
  tidyr::pivot_wider(id_cols = c(gene, timepoint, mark),
                     names_from = condition, values_from = methylation) %>%
  filter(!is.na(Control) & !is.na(Mutant))

test_results <- paired_wide %>%
  group_by(timepoint, mark) %>%
  summarise(
    n = n(),
    p = if (n() >= 3) wilcox.test(Mutant, Control, paired = TRUE)$p.value else NA_real_,
    med_diff = median(Mutant - Control, na.rm = TRUE),
    .groups = "drop"
  )

cat("  Paired Wilcoxon tests (Mut vs Ctrl at escaper gene bodies):\n")
for (i in seq_len(nrow(test_results))) {
  cat(sprintf("    %s %s: median Δ = %+.4f, %s\n",
              test_results$timepoint[i], test_results$mark[i],
              test_results$med_diff[i], fmt_p(test_results$p[i])))
}

# Add test annotation to panel B
test_labels <- test_results %>%
  mutate(
    label = sprintf("Δ = %+.4f\n%s", med_diff, sapply(p, fmt_p)),
    condition = factor("Mutant", levels = c("Control", "Mutant")),
    methylation = Inf
  )

p95b <- p95b +
  geom_text(data = test_labels,
            aes(label = label), vjust = 1.2, hjust = 1, size = 2.8,
            lineheight = 0.9, color = "grey30")

save_plot(p95b, "95b_methylation_levels", w = 8, h = 8)

# =============================================================================
# PANEL C: mC vs hmC DELTA SCATTER (ADULT)
# =============================================================================

cat("\n--- Panel C: mC vs hmC delta scatter ---\n")

scatter_df <- dmr_merged %>%
  filter(!is.na(adult_mC_diff) & !is.na(adult_hmC_diff))

# Genome-wide background density
gw_scatter <- adult_mc %>%
  inner_join(adult_hmc %>% select(gene, mod_difference),
             by = "gene", suffix = c("_mc", "_hmc"))

p95c <- ggplot() +
  # Genome-wide density background
  stat_density_2d(data = gw_scatter,
                  aes(x = mod_difference_mc, y = mod_difference_hmc),
                  color = "grey80", linewidth = 0.3, bins = 8) +
  # Reference lines
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  # Escaper points
  geom_point(data = scatter_df,
             aes(x = adult_mC_diff, y = adult_hmC_diff,
                 color = K27ac_log2FC_KOvWT, size = gene_length_kb),
             alpha = 0.8) +
  geom_text_repel(data = scatter_df %>%
                    filter(abs(adult_mC_diff) > quantile(abs(adult_mC_diff), 0.75) |
                           abs(adult_hmC_diff) > quantile(abs(adult_hmC_diff), 0.75)),
                  aes(x = adult_mC_diff, y = adult_hmC_diff, label = gene),
                  size = 2.5, max.overlaps = 15, segment.alpha = 0.4) +
  scale_color_distiller(palette = "RdYlBu", direction = -1,
                        name = "K27ac\nlog2FC") +
  scale_size_continuous(range = c(1.5, 5), name = "Gene\nlength (kb)") +
  labs(
    title = "Methylation Change at B-Compartment Escapers (Adult)",
    subtitle = "Grey contours = genome-wide gene-body DMR distribution",
    x = "5mC difference (Mut − Ctrl)",
    y = "5hmC difference (Mut − Ctrl)"
  ) +
  theme_biomodal()

save_plot(p95c, "95c_mc_vs_hmc_scatter_adult", w = 10, h = 8)

# =============================================================================
# PANEL D: PER-PEAK METHYLATION DELTA HEATMAP
# =============================================================================

cat("\n--- Panel D: Per-peak methylation delta heatmap ---\n")

# Prepare heatmap data — merge peak signal with escaper metadata
heat_df <- peak_signal %>%
  left_join(
    escapers %>% select(peak_chrom, peak_start, peak_end, gene_symbol,
                        gene_length_kb, K27ac_log2FC_KOvWT, RNA_log2FC_KOvWT),
    by = c("peak_chrom", "peak_start", "peak_end", "gene_symbol")
  )

# Sort: annotated genes by gene_length_kb (longest first), intergenic at bottom
heat_df <- heat_df %>%
  mutate(
    sort_key = ifelse(gene_symbol == "" | is.na(gene_symbol), 0, gene_length_kb),
    is_intergenic = gene_symbol == "" | is.na(gene_symbol)
  ) %>%
  arrange(is_intergenic, desc(sort_key))

heat_df$row_label <- ifelse(
  heat_df$gene_symbol != "" & !is.na(heat_df$gene_symbol),
  heat_df$gene_symbol,
  paste0(heat_df$peak_chrom, ":", heat_df$peak_start)
)
heat_df$row_order <- seq_len(nrow(heat_df))

# Reshape for ggplot heatmap — delta values only
heat_long <- heat_df %>%
  select(row_order, row_label,
         adult_mC_delta, adult_hmC_delta,
         p12_mC_delta, p12_hmC_delta) %>%
  pivot_longer(cols = ends_with("_delta"),
               names_to = "measure", values_to = "delta") %>%
  mutate(measure = factor(measure,
    levels = c("adult_mC_delta", "adult_hmC_delta", "p12_mC_delta", "p12_hmC_delta"),
    labels = c("Adult 5mC Δ", "Adult 5hmC Δ", "P12 5mC Δ", "P12 5hmC Δ")))

# Cap extreme values for visualization
delta_cap <- quantile(abs(heat_long$delta), 0.98, na.rm = TRUE)
heat_long$delta_capped <- pmax(pmin(heat_long$delta, delta_cap), -delta_cap)

p95d <- ggplot(heat_long,
               aes(x = measure, y = reorder(row_label, -row_order), fill = delta_capped)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_distiller(palette = "RdBu", direction = -1, limits = c(-delta_cap, delta_cap),
                       name = "Δ methylation\n(Mut − Ctrl)") +
  labs(
    title = "Per-Peak Methylation Change at Escaper Loci",
    subtitle = sprintf("%d peaks sorted by gene length (longest on top, intergenic at bottom)", n_total),
    x = NULL, y = NULL
  ) +
  theme_biomodal(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 5),
    panel.grid = element_blank()
  )

save_plot(p95d, "95d_peak_delta_heatmap", w = 8, h = 14)

# =============================================================================
# PANEL E: TIMEPOINT COMPARISON (ADULT vs P12)
# =============================================================================

cat("\n--- Panel E: Timepoint comparison ---\n")

tc_df <- dmr_merged %>%
  filter(!is.na(adult_mC_diff) & !is.na(p12_mC_diff))

tc_mc <- ggplot(tc_df, aes(x = adult_mC_diff, y = p12_mC_diff)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40") +
  geom_point(aes(color = gene_length_kb), size = 2.5, alpha = 0.7) +
  geom_text_repel(aes(label = gene), size = 2.3, max.overlaps = 12,
                  segment.alpha = 0.3) +
  scale_color_viridis_c(name = "Gene length\n(kb)", option = "plasma") +
  labs(title = "5mC change", x = "Adult Δ (Mut − Ctrl)", y = "P12 Δ (Mut − Ctrl)") +
  theme_biomodal()

tc_hmc_df <- dmr_merged %>%
  filter(!is.na(adult_hmC_diff) & !is.na(p12_hmC_diff))

tc_hmc <- ggplot(tc_hmc_df, aes(x = adult_hmC_diff, y = p12_hmC_diff)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40") +
  geom_point(aes(color = gene_length_kb), size = 2.5, alpha = 0.7) +
  geom_text_repel(aes(label = gene), size = 2.3, max.overlaps = 12,
                  segment.alpha = 0.3) +
  scale_color_viridis_c(name = "Gene length\n(kb)", option = "plasma") +
  labs(title = "5hmC change", x = "Adult Δ (Mut − Ctrl)", y = "P12 Δ (Mut − Ctrl)") +
  theme_biomodal()

p95e <- tc_mc + tc_hmc +
  plot_annotation(
    title = "Methylation Change at Escapers: Adult vs P12",
    subtitle = "Diagonal = concordant change across timepoints"
  )

save_plot(p95e, "95e_timepoint_comparison", w = 14, h = 7)

# =============================================================================
# RNA-METHYLATION CORRELATION ANALYSIS
# =============================================================================

cat("\n--- RNA vs methylation correlation ---\n")

rna_corr_df <- dmr_merged %>%
  filter(!is.na(RNA_log2FC_KOvWT))

rna_corrs <- list()
for (col in c("adult_mC_diff", "adult_hmC_diff", "p12_mC_diff", "p12_hmC_diff")) {
  ok <- !is.na(rna_corr_df[[col]])
  ct <- cor.test(rna_corr_df$RNA_log2FC_KOvWT[ok], rna_corr_df[[col]][ok],
                 method = "spearman")
  rna_corrs[[col]] <- list(rho = as.numeric(ct$estimate), p = ct$p.value, n = sum(ok))
  cat(sprintf("  RNA vs %s: rho=%.3f, %s (n=%d)\n",
              col, ct$estimate, fmt_p(ct$p.value), sum(ok)))
}

# Genome-wide effect size context
gw_mc_med_sig  <- median(adult_mc$mod_difference[adult_mc$significant], na.rm = TRUE)
gw_hmc_med_sig <- median(adult_hmc$mod_difference[adult_hmc$significant], na.rm = TRUE)
cat(sprintf("\n  Genome-wide adult significant gene median: mC Δ=%+.4f, hmC Δ=%+.4f\n",
            gw_mc_med_sig, gw_hmc_med_sig))
cat(sprintf("  Escaper median: mC Δ=%+.4f, hmC Δ=%+.4f (opposite direction)\n",
            median(dmr_merged$adult_mC_diff, na.rm = TRUE),
            median(dmr_merged$adult_hmC_diff, na.rm = TRUE)))

# Count genes in the validated set (sig hmC + sig RNA up)
validated <- dmr_merged %>%
  filter(adult_hmC_sig == TRUE & !is.na(RNA_padj) & RNA_padj < 0.05 &
         RNA_log2FC_KOvWT > 0 & adult_hmC_diff > 0)
cat(sprintf("  Validated set (sig hmC UP + sig RNA UP): %d / %d genes\n",
            nrow(validated), nrow(dmr_merged)))

# =============================================================================
# PANEL G: RNA vs METHYLATION CORRELATION SCATTER
# =============================================================================

cat("\n--- Panel G: RNA vs methylation scatter ---\n")

# Left: RNA vs adult mC delta
rna_mc <- ggplot(rna_corr_df, aes(x = adult_mC_diff, y = RNA_log2FC_KOvWT)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_smooth(method = "lm", se = TRUE, color = "grey40", linewidth = 0.8, alpha = 0.2) +
  geom_point(aes(color = adult_hmC_diff, size = gene_length_kb), alpha = 0.7) +
  geom_text_repel(
    data = rna_corr_df %>%
      filter(abs(adult_mC_diff) > quantile(abs(adult_mC_diff), 0.80, na.rm = TRUE) |
             abs(RNA_log2FC_KOvWT) > quantile(abs(RNA_log2FC_KOvWT), 0.80, na.rm = TRUE)),
    aes(label = gene), size = 2.5, max.overlaps = 15, segment.alpha = 0.3) +
  scale_color_distiller(palette = "PuOr", direction = -1, name = "5hmC Δ") +
  scale_size_continuous(range = c(1.5, 5), guide = "none") +
  annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5, size = 3.5,
           label = sprintf("ρ = %.3f\n%s",
                           rna_corrs$adult_mC_diff$rho,
                           fmt_p(rna_corrs$adult_mC_diff$p))) +
  labs(title = "5mC change vs expression",
       x = "Adult 5mC Δ (Mut − Ctrl)", y = "RNA log2FC (KO/WT)") +
  theme_biomodal()

# Right: RNA vs adult hmC delta
rna_hmc <- ggplot(rna_corr_df, aes(x = adult_hmC_diff, y = RNA_log2FC_KOvWT)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_smooth(method = "lm", se = TRUE, color = "grey40", linewidth = 0.8, alpha = 0.2) +
  geom_point(aes(color = adult_mC_diff, size = gene_length_kb), alpha = 0.7) +
  geom_text_repel(
    data = rna_corr_df %>%
      filter(abs(adult_hmC_diff) > quantile(abs(adult_hmC_diff), 0.80, na.rm = TRUE) |
             abs(RNA_log2FC_KOvWT) > quantile(abs(RNA_log2FC_KOvWT), 0.80, na.rm = TRUE)),
    aes(label = gene), size = 2.5, max.overlaps = 15, segment.alpha = 0.3) +
  scale_color_distiller(palette = "PuOr", name = "5mC Δ") +
  scale_size_continuous(range = c(1.5, 5), guide = "none") +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.1, vjust = -0.5, size = 3.5,
           label = sprintf("ρ = %.3f\n%s",
                           rna_corrs$adult_hmC_diff$rho,
                           fmt_p(rna_corrs$adult_hmC_diff$p))) +
  labs(title = "5hmC change vs expression",
       x = "Adult 5hmC Δ (Mut − Ctrl)", y = "RNA log2FC (KO/WT)") +
  theme_biomodal()

p95g <- rna_mc + rna_hmc +
  plot_annotation(
    title = "Expression Tracks with Methylation Change at Escaper Loci",
    subtitle = sprintf("Spearman correlation | %d genes with sig hmC + sig RNA up (all hmC↑/RNA↑)",
                       nrow(validated))
  )

save_plot(p95g, "95g_rna_vs_methylation", w = 16, h = 7)

# =============================================================================
# PANEL H: MEDIAN DELTAS BY GENE SET
# =============================================================================

cat("\n--- Panel H: Median deltas by gene set ---\n")

# Define the gene sets
validated_genes <- validated$gene
all_esc_genes <- dmr_merged$gene

# Build a long-form table of deltas per gene set per mark
build_set_summary <- function(dmr_full, genes, set_label) {
  sub <- dmr_full[dmr_full$gene %in% genes, ]
  data.frame(
    gene_set = set_label,
    mark = c("5mC", "5hmC", "5mC", "5hmC"),
    timepoint = c("Adult", "Adult", "P12", "P12"),
    median_delta = c(
      median(sub$adult_mC_diff, na.rm = TRUE),
      median(sub$adult_hmC_diff, na.rm = TRUE),
      median(sub$p12_mC_diff, na.rm = TRUE),
      median(sub$p12_hmC_diff, na.rm = TRUE)
    ),
    q25 = c(
      quantile(sub$adult_mC_diff, 0.25, na.rm = TRUE),
      quantile(sub$adult_hmC_diff, 0.25, na.rm = TRUE),
      quantile(sub$p12_mC_diff, 0.25, na.rm = TRUE),
      quantile(sub$p12_hmC_diff, 0.25, na.rm = TRUE)
    ),
    q75 = c(
      quantile(sub$adult_mC_diff, 0.75, na.rm = TRUE),
      quantile(sub$adult_hmC_diff, 0.75, na.rm = TRUE),
      quantile(sub$p12_mC_diff, 0.75, na.rm = TRUE),
      quantile(sub$p12_hmC_diff, 0.75, na.rm = TRUE)
    ),
    n = nrow(sub),
    stringsAsFactors = FALSE
  )
}

# Genome-wide set from the adult DMR tables
gw_mc_hmc <- adult_mc %>%
  inner_join(adult_hmc %>% select(gene, mod_difference),
             by = "gene", suffix = c("_mc", "_hmc"),
             relationship = "many-to-many")
gw_p12 <- p12_mc %>%
  inner_join(p12_hmc %>% select(gene, mod_difference),
             by = "gene", suffix = c("_mc", "_hmc"),
             relationship = "many-to-many")

gw_summary <- data.frame(
  gene_set = sprintf("Genome-wide\n(n=%d)", nrow(adult_mc)),
  mark = c("5mC", "5hmC", "5mC", "5hmC"),
  timepoint = c("Adult", "Adult", "P12", "P12"),
  median_delta = c(
    median(adult_mc$mod_difference, na.rm = TRUE),
    median(adult_hmc$mod_difference, na.rm = TRUE),
    median(p12_mc$mod_difference, na.rm = TRUE),
    median(p12_hmc$mod_difference, na.rm = TRUE)
  ),
  q25 = c(
    quantile(adult_mc$mod_difference, 0.25, na.rm = TRUE),
    quantile(adult_hmc$mod_difference, 0.25, na.rm = TRUE),
    quantile(p12_mc$mod_difference, 0.25, na.rm = TRUE),
    quantile(p12_hmc$mod_difference, 0.25, na.rm = TRUE)
  ),
  q75 = c(
    quantile(adult_mc$mod_difference, 0.75, na.rm = TRUE),
    quantile(adult_hmc$mod_difference, 0.75, na.rm = TRUE),
    quantile(p12_mc$mod_difference, 0.75, na.rm = TRUE),
    quantile(p12_hmc$mod_difference, 0.75, na.rm = TRUE)
  ),
  n = nrow(adult_mc),
  stringsAsFactors = FALSE
)

set_df <- rbind(
  gw_summary,
  build_set_summary(dmr_merged, all_esc_genes,
                    sprintf("All escapers\n(n=%d)", length(all_esc_genes))),
  build_set_summary(dmr_merged, validated_genes,
                    sprintf("Validated\n(sig hmC↑ + RNA↑)\n(n=%d)", length(validated_genes)))
)

set_df$gene_set <- factor(set_df$gene_set, levels = unique(set_df$gene_set))
set_df$facet_label <- paste(set_df$timepoint, set_df$mark)
set_df$facet_label <- factor(set_df$facet_label,
  levels = c("Adult 5mC", "Adult 5hmC", "P12 5mC", "P12 5hmC"))

p95h <- ggplot(set_df, aes(x = gene_set, y = median_delta * 100,
                            fill = gene_set)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_col(width = 0.7, alpha = 0.85) +
  geom_errorbar(aes(ymin = q25 * 100, ymax = q75 * 100),
                width = 0.25, linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f%%", median_delta * 100),
                vjust = ifelse(median_delta >= 0, -0.8, 1.5)),
            size = 3.2, fontface = "bold") +
  facet_wrap(~ facet_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c("grey60",  "#D95F02", "#7570B3"),
                    guide = "none") +
  labs(
    title = "Methylation Effect Size by Gene Set",
    subtitle = paste0(
      "Bars = median Δ (Mut − Ctrl), ",
      "whiskers = IQR | ",
      "Validated = sig hmC DMR (q<0.05) + sig RNA up (padj<0.05)"),
    x = NULL, y = "Median Δ methylation (%)"
  ) +
  theme_biomodal() +
  theme(axis.text.x = element_text(size = 8, lineheight = 0.9))

save_plot(p95h, "95h_median_deltas_by_set", w = 14, h = 6)

# =============================================================================
# PANEL F: COMPOSITE
# =============================================================================

cat("\n--- Panel F: Composite ---\n")

p95f <- (p95a | p95b) / (p95c | p95g) +
  plot_annotation(
    title = "Section 95: Methylation at B-Compartment Escaper Loci",
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 14))

save_plot(p95f, "95f_composite", w = 20, h = 16)

# =============================================================================
# OUTPUT TABLES
# =============================================================================

cat("\n--- Writing output tables ---\n")

# Table 1: Per-gene DMR lookup with escaper metadata
dmr_out <- file.path(TABLES_DIR, "95_escaper_methylation_dmr_lookup.tsv")
write.table(dmr_merged, dmr_out, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  %s (%d genes)\n", dmr_out, nrow(dmr_merged)))

# Table 2: Per-peak bigwig signal (already written as cache, copy with full metadata)
peak_out <- file.path(TABLES_DIR, "95_escaper_methylation_peak_signal.tsv")
peak_full <- peak_signal %>%
  left_join(
    escapers %>% select(peak_chrom, peak_start, peak_end, gene_symbol,
                        gene_length_kb, peak_dist_to_TSS,
                        K27ac_log2FC_KOvWT, RNA_log2FC_KOvWT,
                        ATAC_log2FC_KOvWT, adult_PC1_WT, adult_PC1_KO),
    by = c("peak_chrom", "peak_start", "peak_end", "gene_symbol")
  )
write.table(peak_full, peak_out, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  %s (%d peaks)\n", peak_out, nrow(peak_full)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 95 COMPLETE\n")
cat("================================================================================\n")
cat(sprintf("  Escaper loci: %d peaks, %d unique genes\n", n_total, n_unique_genes))
cat(sprintf("  DMR lookup: %d genes matched across all 4 tables\n", nrow(dmr_merged)))
cat("\n  Methylation changes (paired Wilcoxon):\n")
for (i in seq_len(nrow(test_results))) {
  sig_label <- ifelse(test_results$p[i] < 0.05, "SIGNIFICANT", "n.s.")
  cat(sprintf("    %s %s: median Δ = %+.4f (%s)\n",
              test_results$timepoint[i], test_results$mark[i],
              test_results$med_diff[i], sig_label))
}
cat("\n  RNA-methylation correlations (adult, Spearman):\n")
cat(sprintf("    RNA vs mC Δ:  rho=%.3f (%s)\n",
            rna_corrs$adult_mC_diff$rho, fmt_p(rna_corrs$adult_mC_diff$p)))
cat(sprintf("    RNA vs hmC Δ: rho=%.3f (%s)\n",
            rna_corrs$adult_hmC_diff$rho, fmt_p(rna_corrs$adult_hmC_diff$p)))
cat(sprintf("    Validated (sig hmC↑ + sig RNA↑): %d / %d genes\n",
            nrow(validated), nrow(dmr_merged)))
cat(sprintf("\n  Output: %s\n", SEC95_DIR))
cat("================================================================================\n")
